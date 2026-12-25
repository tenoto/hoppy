"""Offline regression/integration tests. No HEASoft or user data modified."""
import copy
import importlib.util
import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import shutil
import sys
import tempfile
import types
import unittest
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parents[1]/'src/hoppy/missions/xrism'

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m;spec.loader.exec_module(m);return m

# Isolate imports from the user's installed HOPPY and build a tiny package tree.
for name in ('hoppy','hoppy.execution','hoppy.missions','hoppy.missions.xrism'):
    m=types.ModuleType(name);m.__path__=[];sys.modules[name]=m
w=load('hoppy.execution.workflow',HERE/'test_fixtures/workflow.py')
dr=load('hoppy.missions.xrism.xtend_regions',SOURCE/'xtend_regions.py')
x=load('hoppy.missions.xrism.xtend_pipeline',SOURCE/'xtend_pipeline.py')
ab=load('hoppy.missions.xrism.xtend_auto_bounds',SOURCE/'xtend_auto_bounds.py')
xe=load('hoppy.missions.xrism.xtend_extract',SOURCE/'xtend_extract.py')
xr=load('hoppy.missions.xrism.xtend_response',SOURCE/'xtend_response.py')
xfp=load('hoppy.missions.xrism.xtend_fit_plot',SOURCE/'xtend_fit_plot.py')
xf=load('hoppy.missions.xrism.xtend_fit',SOURCE/'xtend_fit.py')
xq=load('hoppy.missions.xrism.xtend_qlcheck',SOURCE/'xtend_qlcheck.py')

CFG={'obsid':'000145000','target':'3C273','source':{'ra_deg':187.27791594,'dec_deg':2.05238823,
     'radius_arcmin':1.4,'background_radius_arcmin':2.,'background_offset_arcmin':6.},'image_pi':[83,1665],'image_bin':4}

def image(path):
    wc=WCS(naxis=2);wc.wcs.crpix=[32,32];wc.wcs.crval=[187.27791594,2.05238823]
    wc.wcs.cdelt=[-.002,.002];wc.wcs.ctype=['RA---TAN','DEC--TAN']
    data=np.ones((64,64),dtype=np.float32);data[31:33,31:33]=100
    fits.PrimaryHDU(data,wc.to_header()).writeto(path)

def events(path,obsid='000145000'):
    cols=[fits.Column(name=k,format='D' if k=='TIME' else 'J',array=v) for k,v in
          [('TIME',[1.,2.]),('PI',[100,200]),('X',[10,20]),('Y',[10,20]),
           ('DETX',[734,734]),('DETY',[732,410]),('CCD_ID',[0,0])]]
    ev=fits.BinTableHDU.from_columns(cols,name='EVENTS');ev.header.update(OBS_ID=obsid,INSTRUME='XTEND',EXPOSURE=3.)
    g=fits.BinTableHDU.from_columns([fits.Column(name='START',format='D',array=[0.]),fits.Column(name='STOP',format='D',array=[3.])],name='GTI')
    fits.HDUList([fits.PrimaryHDU(),ev,g]).writeto(path)

class Tests(unittest.TestCase):
    def setUp(self):self.t=tempfile.TemporaryDirectory();self.root=Path(self.t.name)
    def tearDown(self):self.t.cleanup()
    def test_config_and_overlap(self):
        p=self.root/'config.yaml';w.save(p,CFG);self.assertEqual(x.read_config(p)['obsid'],'000145000')
        c=copy.deepcopy(CFG);c['region']={'background_offset_arcmin':1};w.save(p,c)
        with self.assertRaises(ValueError):x.read_config(p)
    def test_archive_manifest_corruption_and_traversal(self):
        s=self.root/'archive';(s/'.hoppy').mkdir(parents=True);(s/'xtend/event_uf').mkdir(parents=True);(s/'auxil').mkdir()
        p=s/'xtend/event_uf/xa000145000xtd_p0_uf.evt';p.write_bytes(b'fixture')
        m={'status':'complete','obsid':'000145000','files':[{'path':str(p.relative_to(s)),'status':'complete','size':7,'sha256':x.sha(p)}]}
        w.save(s/'.hoppy/download.yaml',m);self.assertEqual(x.check_archive(s,'000145000')['files'],1)
        p.write_bytes(b'corrupt')
        with self.assertRaises(ValueError):x.check_archive(s,'000145000')
        m['files'][0]['path']='../escape';w.save(s/'.hoppy/download.yaml',m)
        with self.assertRaises(ValueError):x.check_archive(s,'000145000')
    def test_event_validation(self):
        p=self.root/'test.evt';events(p);self.assertEqual(x.event_info(p,'000145000')['events'],2)
        with self.assertRaises(ValueError):x.event_info(p,'201131010')
    def test_parameter_whitespace_and_script_safety(self):
        p=self.root/'test.par';p.write_text('infile    , f, a, "" , , , "Input"\nnumerrs , i,h,0,,,"Errors"\n')
        self.assertEqual(x.pars(p),{'infile':'','numerrs':'0'})
        s=x.image_script('input.evt',[83,1665],4,'out.img');self.assertIn('filter pha_cutoff 83 1665',s)
        with self.assertRaises(ValueError):x.image_script('bad\nexit',[83,1665],4,'out.img')
    def test_candidate_separation(self):
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        r=x.candidates(CFG);s=SkyCoord(r[0]['ra_deg']*u.deg,r[0]['dec_deg']*u.deg)
        for b in r[1:]:self.assertAlmostEqual(s.separation(SkyCoord(b['ra_deg']*u.deg,b['dec_deg']*u.deg)).arcmin,6.,places=7)
    def test_image_render_and_reject_blank(self):
        p=self.root/'sky.img';image(p);x.plot_image(p,self.root/'regions','Fixture',x.candidates(CFG))
        self.assertTrue((self.root/'regions.pdf').read_bytes().startswith(b'%PDF'))
        self.assertTrue((self.root/'regions.png').read_bytes().startswith(b'\x89PNG'))
        fits.PrimaryHDU(np.zeros((4,4))).writeto(self.root/'blank.img')
        with self.assertRaises(ValueError):x.image_data(self.root/'blank.img')
    def test_collision_and_stale_dependency(self):
        a=x.allocate(self.root,'30');a.mkdir();self.assertNotEqual(x.allocate(self.root,'30'),a)
        wf=w.fresh('000145000','3C273');wf['adopted']={'30':{'directory':'new','dependencies':{}},'31':{'directory':'image','dependencies':{'30':'old'}}}
        with self.assertRaises(ValueError):w.adopted(wf,'31')
    def test_success_and_failure_records_preserve_resolve(self):
        obs=self.root/'process/xrism/000145000';obs.mkdir(parents=True)
        wf=w.fresh('000145000','3C273');wf['adopted']['01']={'directory':'existing_resolve','dependencies':{}}
        w.save(obs/'workflow.yaml',wf)
        def fake(root,dest,cfg,execute,result):
            (dest/'output').mkdir();(dest/'output/test.txt').write_text('ok');result['validated']=True
        with patch.object(x,'reprocess',side_effect=fake),redirect_stdout(io.StringIO()):x.run(self.root,CFG,'30',True)
        state=w.read(obs/'workflow.yaml');adopted=copy.deepcopy(state['adopted'])
        step=obs/adopted['30']['directory'];self.assertEqual(len(list(step.glob('*.yaml'))),3)
        self.assertEqual(state['adopted']['01'],wf['adopted']['01'])
        with patch.object(x,'reprocess',side_effect=RuntimeError('test failure')):
            with self.assertRaises(RuntimeError):x.run(self.root,CFG,'30',True)
        state=w.read(obs/'workflow.yaml');self.assertEqual(state['adopted'],adopted);self.assertEqual(state['attempts'][-1]['status'],'failed')
    def test_v1_region_input_rejected(self):
        img=self.root/'31';img.mkdir()
        w.save(img/'results.yaml',{'images':[{'file':'old_sky.img'}]})
        with patch.object(x,'dependency',return_value=img):
            with self.assertRaisesRegex(ValueError,'Rerun 31'):x.regions(self.root,{},self.root,CFG,False,{})

    def fixture_det(self):
        rng=np.random.default_rng(42);n=5000
        # Event physical SKY=(1000,2000) maps to DET=(700,800).
        xy=rng.normal(0,6,(n,2));X=1000+xy[:,0];Y=2000+xy[:,1]
        cols=[fits.Column(name=k,format='D',array=v) for k,v in
              [('X',X),('Y',Y),('DETX',700-xy[:,0]),('DETY',800+xy[:,1]),('PI',np.full(n,500.))]]
        evt=self.root/'input.evt';fits.HDUList([fits.PrimaryHDU(),fits.BinTableHDU.from_columns(cols,name='EVENTS')]).writeto(evt)
        wc=WCS(naxis=2);wc.wcs.crpix=[32.,32.];wc.wcs.crval=[CFG['source']['ra_deg'],CFG['source']['dec_deg']]
        wc.wcs.cdelt=[-1.768*4/3600,1.768*4/3600];wc.wcs.ctype=['RA---TAN','DEC--TAN']
        h=wc.to_header();h['LTM1_1']=h['LTM2_2']=.25;h['LTV1']=32-1000/4;h['LTV2']=32-2000/4
        sky=self.root/'sky.img';fits.PrimaryHDU(np.ones((64,64)),h).writeto(sky)
        return evt,sky

    def test_centroid_mapping_and_bin_physical_transform(self):
        evt,sky=self.fixture_det();s=dr.options(CFG)
        center,meta=dr.seed_and_peak(evt,sky,CFG,s)
        np.testing.assert_allclose(meta['seed_det'],[700,800],atol=1e-5)
        self.assertLess(np.linalg.norm(center-[700,800]),5)
        self.assertLess(meta['mapping_rms_pixel'],1e-5)
        other=copy.deepcopy(CFG);other['source']['ra_deg']+=1
        self.assertIsNone(dr.seed_and_peak(evt,sky,other,s)[0])

    def test_missing_binned_transform_is_rejected(self):
        evt,sky=self.fixture_det()
        with fits.open(sky,mode='update') as hd:
            del hd[0].header['LTM1_1']
        with self.assertRaisesRegex(ValueError,'physical-coordinate transform'):
            dr.seed_and_peak(evt,sky,CFG,dr.options(CFG))

    def test_det_image_counts_and_ds9_alignment(self):
        evt,_=self.fixture_det();out=self.root/'det.img';dr.write_det_image(evt,out,[83,1665],4)
        with fits.open(out) as hd:
            h=hd[0].header;self.assertEqual(hd[0].data.sum(),5000)
            self.assertAlmostEqual(h['CRVAL1']*h['LTM1_1']+h['LTV1'],1.)
            self.assertAlmostEqual(h['CRVAL2']*h['LTM2_2']+h['LTV2'],1.)
        rows=dr.propose([700,800],'window',dr.options(CFG))
        dr.plot_det(out,self.root/'plot','Candidate fixture',rows)
        self.assertTrue((self.root/'plot.pdf').read_bytes().startswith(b'%PDF'))

    def test_modes_clipping_and_background_geometry(self):
        s=dr.options(CFG)
        self.assertEqual(dr.mode_for({'keywords':{'DATAMODE':'WINDOW2BURST'}},s)[0],'window')
        self.assertEqual(dr.mode_for({'keywords':{'DATAMODE':'WINDOW1'}},s)[0],'full')
        with self.assertRaises(ValueError):dr.mode_for({'keywords':{}},s)
        full=dr.propose([700,800],'full',s)
        self.assertEqual(full[0]['shape'],'circle');self.assertAlmostEqual(full[0]['radius_pixel']*1.768/60,2.5)
        window=dr.propose([700,800],'window',s)
        self.assertEqual(window[0]['shape'],'box');self.assertEqual(len(window),3)
        self.assertAlmostEqual(window[0]['length_pixel']*1.768/60,5.)
        s['shape']='circle';s['center_exclusion_arcsec']=18
        rows=dr.propose([700,800],'window',s,[600,800,770,830])
        pts=np.array(rows[0]['polygon']);self.assertTrue(np.all((pts[:,1]>=770)&(pts[:,1]<=830)))
        self.assertAlmostEqual(rows[0]['radius_pixel']*1.768/60,2.)
        self.assertIn('polygon(',dr.ds9_text(rows[0]));self.assertIn('-circle(',dr.ds9_text(rows[0]))
        self.assertFalse(window[0]['boundary_verified'])
        self.assertEqual(dr.clip_polygon([[0,0],[1,0],[1,1],[0,1]],[2,3,2,3]),[])

    def test_3c273_large_backgrounds_avoid_plotted_gap(self):
        config=w.read(HERE.parents[1]/'examples/xrayproj/xtend_3c273.yaml');s=dr.options(config)
        gap=s['excluded_det_rectangles_by_file']['xa000145000xtd_p031100010_cl.evt']
        center=[734.02461376,732.47744116]
        rows=dr.propose(center,'window',s,excluded=gap)
        self.assertEqual([r['name'] for r in rows],
                         ['src_candidate','bgd_candidate_below','bgd_candidate_above'])
        for row in rows[1:]:
            self.assertAlmostEqual(row['length_arcmin'],7.)
            self.assertAlmostEqual(abs(row['center_det'][1]-center[1])*s['pixel_scale_arcsec']/60,9.5)
            self.assertGreater(row['width_arcmin']*row['length_arcmin'],10.)
            self.assertFalse(any(dr.polygon_area(dr.clip_polygon(row['polygon'],b))>0 for b in gap))
        self.assertLess(max(p[1] for p in rows[1]['polygon']),gap[0][2])
        self.assertGreater(min(p[1] for p in rows[2]['polygon']),gap[0][3])
        # In a changed observation, a candidate crossing the exclusion is removed.
        shifted=dr.propose([734,620],'window',s,excluded=gap)
        self.assertEqual([r['name'] for r in shifted],['src_candidate','bgd_candidate_below'])
        with self.assertRaisesRegex(ValueError,'No background candidate'):
            dr.propose(center,'window',s,excluded=[[680,790,0,1600]])
        c=copy.deepcopy(config);c['region']['excluded_det_rectangles_by_file']['bad.evt']=[[2,1,0,5]]
        with self.assertRaisesRegex(ValueError,'Excluded DET rectangle'):dr.options(c)

    def test_region_execution_candidate_only_and_three_yaml(self):
        evt,sky=self.fixture_det();rep=self.root/'30';(rep/'output').mkdir(parents=True)
        target=rep/'output'/evt.name;shutil.copy2(evt,target)
        img=self.root/'31';(img/'output').mkdir(parents=True);shutil.copy2(sky,img/'output/a_sky.img')
        dr.write_det_image(target,img/'output/a_det.img',[83,1665],4)
        w.save(img/'results.yaml',{'images':[{'file':'a_sky.img','det_file':'a_det.img','input':str(target),
            'input_sha256':x.sha(target),'event_info':{'keywords':{'DATAMODE':'WINDOW2'}}}]})
        dest=self.root/'32';(dest/'output').mkdir(parents=True);result={}
        def dep(obs,wf,n):return img if n=='31' else rep
        with patch.object(x,'dependency',side_effect=dep),redirect_stdout(io.StringIO()):x.regions(self.root,{},dest,CFG,True,result)
        self.assertFalse(result['approved_for_extraction']);self.assertEqual(len(list((dest/'output').glob('*.reg'))),3)
        self.assertEqual(result['images'][0]['boundary_status'],'UNVERIFIED')
        self.assertEqual(list(dest.glob('*.yaml')),[])
        w.save(dest/'results.yaml',result)
        self.assertEqual(w.read(dest/'results.yaml')['images'][0]['regions'][0]['name'],'src_candidate')

    def test_dryrun_creates_no_steps(self):
        with patch.object(x,'reprocess'),redirect_stdout(io.StringIO()):x.run(self.root,CFG,'30',False)
        self.assertFalse((self.root/'process').exists())

    def fixture_step33(self):
        obs=self.root/'process/xrism/000145000';obs.mkdir(parents=True)
        wf=w.fresh('000145000','3C273')
        for num,deps in [('30',{}),('31',{'30':'30_data'}),
                         ('32',{'30':'30_data','31':'31_images'})]:
            name={'30':'30_data','31':'31_images','32':'32_regions'}[num]
            directory=obs/name;(directory/'output').mkdir(parents=True)
            w.save(directory/'step.yaml',{'status':'complete','output_hashes':{}})
            wf['adopted'][num]={'directory':name,'dependencies':deps}
        name='xa000145000xtd_p031100010_cl.evt'
        event=obs/'30_data/output'/name;events(event)
        config=w.read(HERE.parents[1]/'examples/xrayproj/xtend_3c273.yaml')
        config['extraction']['region_policy']='manual_reviewed'
        selected=dr.propose([734.0246,732.4774],'window',dr.options(config),
                            excluded=config['region']['excluded_det_rectangles_by_file'][name])
        w.save(obs/'32_regions/results.yaml',{'images':[{'input':str(event),
            'input_sha256':x.sha(event),'mode':'window','regions':selected,
            'excluded_det_rectangles':[[680,790,825,920]]}]})
        w.save(obs/'workflow.yaml',wf)
        config['extraction'].update(approved_for_extraction=True,reviewer='Reviewer',
            review_note='Checked DET window and exposure map; selected lower region.',
            source_bounds_det=[695,770,650,820],background_bounds_det=[705,760,280,550])
        return obs,wf,config

    def test_step33_review_gate_geometry_and_command(self):
        obs,wf,cfg=self.fixture_step33()
        cfg['extraction']['approved_for_extraction']=False
        with self.assertRaisesRegex(ValueError,'approved_for_extraction'):xe.plan(self.root,obs,wf,cfg)
        cfg['extraction']['approved_for_extraction']=True
        p=xe.plan(self.root,obs,wf,cfg)
        self.assertEqual(p['ccd_counts'],{'src':{0:1},'bgd':{0:1}})
        self.assertLess(p['regions']['src']['fraction_of_candidate'],1.)
        self.assertLess(p['regions']['bgd']['fraction_of_candidate'],1.)
        self.assertIn('physical\npolygon(',xe.region_text(p['regions']['src']['polygon_det']))
        script=xe.xselect_script('input.evt','src.reg','src.lc','src.pi',[83,1665],128.)
        self.assertIn('set image det\n',script)
        self.assertIn('extract "image curve" exposure=0\n',script)
        self.assertNotIn('input.evt\nyes\n',script)
        with self.assertRaisesRegex(ValueError,'lc_min_exposure_fraction'):
            cfg['extraction']['lc_min_exposure_fraction']=1.1
            xe.plan(self.root,obs,wf,cfg)
        del cfg['extraction']['lc_min_exposure_fraction']
        self.assertLess(script.index('clear pha_cutoff'),script.index('extract "image spectrum"'))
        self.assertIn('filter region src.reg',script)
        cfg['extraction']['source_bounds_det']=None
        with self.assertRaisesRegex(ValueError,'source_bounds_det'):xe.plan(self.root,obs,wf,cfg)
        cfg['extraction']['source_bounds_det']=[695,770,650,820]
        cfg['extraction']['excluded_det_rectangles']=[[700,760,700,760]]
        with self.assertRaisesRegex(ValueError,'overlaps an excluded'):xe.plan(self.root,obs,wf,cfg)
        cfg['extraction']['excluded_det_rectangles']=[]
        evt=obs/'30_data/output/xa000145000xtd_p031100010_cl.evt'
        with fits.open(evt,mode='update') as hd:hd['EVENTS'].data['CCD_ID'][1]=1
        state=w.read(obs/'32_regions/results.yaml')
        state['images'][0]['input_sha256']=x.sha(evt)
        w.save(obs/'32_regions/results.yaml',state)
        with self.assertRaisesRegex(ValueError,'CCD_ID differ'):xe.plan(self.root,obs,wf,cfg)
        cfg['extraction']['allow_different_ccd']=True
        self.assertEqual(xe.plan(self.root,obs,wf,cfg)['ccd_counts']['bgd'],{1:1})

    def test_step33_products_and_backscal(self):
        spec=self.root/'spec.pi';lc=self.root/'curve.lc'
        a=fits.BinTableHDU.from_columns([fits.Column(name='COUNTS',array=[3,4],format='J')],name='SPECTRUM')
        a.header['EXPOSURE']=128.;a.header['BACKSCAL']=.02
        fits.HDUList([fits.PrimaryHDU(),a]).writeto(spec)
        b=fits.BinTableHDU.from_columns([fits.Column(name='TIME',array=[1.,2.],format='D'),
             fits.Column(name='RATE',array=[.2,.3],format='D')])
        b.header['EXPOSURE']=128.;b.header['TIMEDEL']=64.
        fits.HDUList([fits.PrimaryHDU(),b]).writeto(lc)
        self.assertEqual(xe.product_info(spec,'spec')['counts'],7.)
        self.assertEqual(xe.product_info(lc,'lc')['bins'],2)
        empty=self.root/'empty.lc'
        table=fits.BinTableHDU.from_columns([
            fits.Column(name='TIME',format='D',array=np.array([],dtype=float)),
            fits.Column(name='RATE',format='E',array=np.array([],dtype=float)),
            fits.Column(name='FRACEXP',format='E',array=np.array([],dtype=float))],name='RATE')
        table.header['EXPOSURE']=86688.87091
        fits.HDUList([fits.PrimaryHDU(),table]).writeto(empty)
        with self.assertRaisesRegex(ValueError,'No light curve bins survive'):
            xe.product_info(empty,'lc')
        frac=self.root/'fractional.lc'
        table=fits.BinTableHDU.from_columns([
            fits.Column(name='TIME',format='D',array=[1.,2.]),
            fits.Column(name='RATE',format='E',array=[.2,.3]),
            fits.Column(name='FRACEXP',format='E',array=[.25,.75])],name='RATE')
        table.header['EXPOSURE']=128.
        fits.HDUList([fits.PrimaryHDU(),table]).writeto(frac)
        self.assertEqual(xe.product_info(frac,'lc')['bins_below_half_exposure'],1)
        with fits.open(spec,mode='update') as hd:hd[1].header['BACKSCAL']=0.
        with self.assertRaisesRegex(ValueError,'BACKSCAL'):xe.product_info(spec,'spec')

    def test_step33_lightcurve_plot_matches_bins_and_exposures(self):
        def curve(path,times):
            h=fits.BinTableHDU.from_columns([
                fits.Column(name='TIME',format='D',array=times),
                fits.Column(name='RATE',format='E',array=[4.,5.,6.]),
                fits.Column(name='ERROR',format='E',array=[.3,.3,.4]),
                fits.Column(name='FRACEXP',format='E',array=[.8,.25,.95])],name='RATE')
            h.header['EXPOSURE']=256.
            fits.HDUList([fits.PrimaryHDU(),h]).writeto(path,overwrite=True)
        src=self.root/'src.lc';bgd=self.root/'bgd.lc'
        curve(src,[100.,228.,356.]);curve(bgd,[100.,228.,356.])
        info=xe.plot_lightcurves(src,bgd,self.root/'xa000145000xtd_p031100010_lc_b128',
                                 .61,'000145000','3C273','2024-01-06T00:40:11',
                                 [83,1665],128.,256.)
        self.assertEqual(info['bins_below_half_exposure'],1)
        self.assertTrue((self.root/info['pdf']).read_bytes().startswith(b'%PDF'))
        self.assertTrue((self.root/info['png']).read_bytes().startswith(b'\x89PNG'))
        curve(bgd,[100.,250.,356.])
        with self.assertRaisesRegex(ValueError,'bins or fractional exposures differ'):
            xe.plot_lightcurves(src,bgd,self.root/'bad',.61,'000145000','3C273',
                                '2024-01-06',[83,1665],128.,256.)

    def test_auto_badimg_geometry_without_manual_flags(self):
        obs,wf,cfg=self.fixture_step33()
        cfg['extraction'].update(region_policy='auto_badimg',approved_for_extraction=False,
                                 reviewer='',review_note='',source_bounds_det=None,background_bounds_det=None)
        event=obs/'30_data/output/xa000145000xtd_p031100010_cl.evt'
        with self.assertRaisesRegex(FileNotFoundError,'.bimg'):xe.plan(self.root,obs,wf,cfg)
        bad=obs/'30_data/output/xa000145000xtd_p031100010.bimg'
        a=np.full((1250,1000),-1,dtype=np.int16)
        a[249:825,689:775]=0
        a[920:1240,689:775]=0
        a[280,700]=2  # bad pixel is still inside the structural footprint
        h=fits.Header();h['CTYPE1']='DETX';h['CTYPE2']='DETY'
        h['CRPIX1']=h['CRPIX2']=1.;h['CRVAL1']=h['CRVAL2']=1.
        h['CDELT1']=h['CDELT2']=1.
        fits.PrimaryHDU(a,h).writeto(bad)
        p=xe.plan(self.root,obs,wf,cfg)
        self.assertEqual(p['region_policy'],'auto_badimg')
        self.assertFalse(p['science_approved'])
        self.assertGreater(p['badimg']['event_footprint_agreement'],.99)
        self.assertGreater(p['regions']['src']['fraction_of_candidate'],.3)
        self.assertTrue(689 < p['regions']['src']['bounds_det'][0] < 700)
        self.assertLess(p['regions']['bgd']['bounds_det'][3],825)
        count_image=self.root/'det_counts.img'
        dr.write_det_image(event,count_image,[83,1665],4)
        with fits.open(count_image) as hd:self.assertEqual(hd[0].data.sum(),2)
        ab.plot_review(bad,event,p['regions'],count_image,self.root/'auto_review',[83,1665])
        self.assertTrue((self.root/'auto_review.pdf').read_bytes().startswith(b'%PDF'))
        self.assertTrue((self.root/'auto_review.png').read_bytes().startswith(b'\x89PNG'))
        with fits.open(count_image,mode='update') as hd:hd[0].header['CTYPE1']='SKY'
        with self.assertRaisesRegex(ValueError,'DETX/DETY event-count image'):
            ab.plot_review(bad,event,p['regions'],count_image,self.root/'invalid_review',[83,1665])
        valid,maps,_=ab.load(bad,event)
        upper=next(r for r in dr.propose([734.0246,732.4774],'window',dr.options(cfg),
                     excluded=[[680,790,825,920]]) if r['name']=='bgd_candidate_above')
        self.assertGreater(ab.bounds_for(valid,maps,upper)[2],920)
        with fits.open(bad,mode='update') as hd:hd[0].header['CRVAL1']=100.
        with self.assertRaisesRegex(ValueError,'disagrees with cleaned events|Candidate center'):
            xe.plan(self.root,obs,wf,cfg)

    def test_response_link_grid_and_display(self):
        n=4096
        energy=np.arange(n)*.006
        eb=fits.BinTableHDU.from_columns([
            fits.Column(name='CHANNEL',format='J',array=np.arange(n,dtype=np.int32)),
            fits.Column(name='E_MIN',format='E',array=energy),
            fits.Column(name='E_MAX',format='E',array=energy+.006)],name='EBOUNDS')
        matrix=fits.BinTableHDU.from_columns([
            fits.Column(name='ENERG_LO',format='E',array=energy),
            fits.Column(name='ENERG_HI',format='E',array=energy+.006),
            fits.Column(name='MATRIX',format='E',array=np.ones(n,dtype=np.float32))],name='MATRIX')
        rmf=self.root/'xa000145000xtd_src.rmf'
        fits.HDUList([fits.PrimaryHDU(),matrix,eb]).writeto(rmf)
        arf=self.root/'xa000145000xtd_src.arf'
        area=fits.BinTableHDU.from_columns([
            fits.Column(name='ENERG_LO',format='E',array=energy),
            fits.Column(name='ENERG_HI',format='E',array=energy+.006),
            fits.Column(name='SPECRESP',format='E',array=np.ones(n,dtype=np.float32))],name='SPECRESP')
        fits.HDUList([fits.PrimaryHDU(),area]).writeto(arf)
        self.assertEqual(xr._verify_rmf(rmf,n)[0].shape,(n,))
        self.assertEqual(xr._verify_arf(arf,rmf)['positive_area_bins'],n)
        raw=[]
        for kind,backscal,counts in [('src',.003,60),('bgd',.005,15)]:
            primary=fits.PrimaryHDU(np.zeros((8,8),dtype=np.int16))
            primary.header['CTYPE1']='DETX';primary.header['CTYPE2']='DETY'
            spectrum=fits.BinTableHDU.from_columns([
                fits.Column(name='CHANNEL',format='J',array=np.arange(n,dtype=np.int32)),
                fits.Column(name='COUNTS',format='J',array=np.full(n,counts,dtype=np.int32))],name='SPECTRUM')
            spectrum.header.update(OBS_ID='000145000',INSTRUME='XTEND',EXPOSURE=86688.0,
                                   BACKSCAL=backscal,**{'DATE-OBS':'2024-01-06T00:41:20'})
            path=self.root/f'xa000145000xtd_{kind}.pi'
            fits.HDUList([primary,spectrum]).writeto(path);raw.append(path)
            self.assertEqual(xr._validate_pha(path,'000145000')['channels'],n)
        linked=self.root/'xa000145000xtd_src_spec.pi'
        xr._link_spectrum(raw[0],linked,RESPFILE=rmf.name,ANCRFILE=arf.name,BACKFILE=raw[1].name)
        with fits.open(linked) as hd:
            self.assertEqual(hd['SPECTRUM'].header['BACKFILE'],raw[1].name)
            self.assertEqual(hd['SPECTRUM'].data['COUNTS'].sum(),n*60)
        report=xr.plot_spectra(linked,raw[1],rmf,self.root/'spectrum','000145000','3C273')
        self.assertAlmostEqual(report['background_counts_scale'],.6)
        self.assertTrue((self.root/report['pdf']).read_bytes().startswith(b'%PDF'))
        self.assertTrue((self.root/report['png']).read_bytes().startswith(b'\x89PNG'))
        with fits.open(arf,mode='update') as hd:hd['SPECRESP'].data['ENERG_LO'][100]=9.
        with self.assertRaisesRegex(ValueError,'ARF ENERG_LO differs'):xr._verify_arf(arf,rmf)
        with fits.open(raw[0],mode='update') as hd:hd[0].header['CTYPE1']='SKY'
        with self.assertRaisesRegex(ValueError,'DET WMAP'):xr._validate_pha(raw[0],'000145000')

    def test_xtend_fit_config_and_native_plot_style(self):
        f=xf.settings(CFG)
        self.assertEqual(f['energy_keV'],[1.,12.])
        self.assertEqual(f['model'],'tbabs*powerlaw')
        self.assertTrue(f['parameters']['1']['frozen'])
        bad=copy.deepcopy(CFG);bad['fit']={'model':'powerlaw\nexit'}
        with self.assertRaisesRegex(ValueError,'model'):xf.settings(bad)
        meta=dict(target='3C273',instrument='XRISM/Xtend',obsid='000145000',
                  exposure_seconds=86688,date_obs='2024-01-06',date_end='2024-01-08',timesys='TT')
        commands=xfp.plot_commands(meta,f['model'],1234.,1000,None,(1,12),(1e-4,5),(-.5,.5))
        text='\n'.join(commands)
        for value in ('3C 273','XRISM/Xtend','86.7 ks','Background: local region',
                      'W-stat/dof = 1234.00/1000','chi2/dof = unavailable',
                      'color 2 on 3','lstyle 1 on 3','color 4 on 4','lstyle 4 on 4',
                      'label y Residual','Data - model'):
            self.assertIn(value,text)
        loc=[list(map(float,row.split()[1:])) for row in commands if row.startswith('location ')]
        self.assertEqual(loc[0][1],loc[1][3])

    def test_xtend_fit_checks_adopted_links_and_inputs(self):
        step=self.root/'process/xrism/000145000/34_xtd_response_fixture'
        out=step/'output';out.mkdir(parents=True)
        prefix='xa000145000xtd_p031100010'
        channels=np.arange(12,dtype=np.int32);energy=channels*.006
        eb=fits.BinTableHDU.from_columns([
            fits.Column(name='CHANNEL',format='J',array=channels),
            fits.Column(name='E_MIN',format='E',array=energy),
            fits.Column(name='E_MAX',format='E',array=energy+.006)],name='EBOUNDS')
        matrix=fits.BinTableHDU.from_columns([
            fits.Column(name='ENERG_LO',format='E',array=energy),
            fits.Column(name='ENERG_HI',format='E',array=energy+.006),
            fits.Column(name='MATRIX',format='E',array=np.ones(12,dtype=np.float32))],name='MATRIX')
        rmf=out/(prefix+'_src.rmf');fits.HDUList([fits.PrimaryHDU(),matrix,eb]).writeto(rmf)
        area=fits.BinTableHDU.from_columns([
            fits.Column(name='ENERG_LO',format='E',array=energy),
            fits.Column(name='ENERG_HI',format='E',array=energy+.006),
            fits.Column(name='SPECRESP',format='E',array=np.ones(12,dtype=np.float32))],name='SPECRESP')
        arf=out/(prefix+'_src.arf');fits.HDUList([fits.PrimaryHDU(),area]).writeto(arf)
        products={'rmf':rmf,'arf':arf}
        for kind,scale in [('source_spectrum',.003),('background_spectrum',.005)]:
            h=fits.BinTableHDU.from_columns([
                fits.Column(name='CHANNEL',format='J',array=channels),
                fits.Column(name='COUNTS',format='J',array=np.ones(12,dtype=np.int32))],name='SPECTRUM')
            h.header.update(TELESCOP='XRISM',INSTRUME='XTEND',OBS_ID='000145000',
                BACKSCAL=scale,AREASCAL=1.,EXPOSURE=10000.,TIMESYS='TT',
                **{'DATE-OBS':'2024-01-06','DATE-END':'2024-01-08'})
            if kind=='source_spectrum':
                h.header.update(BACKFILE=prefix+'_bgd_spec.pi',RESPFILE=rmf.name,ANCRFILE=arf.name)
            p=out/(prefix+('_src_spec.pi' if kind=='source_spectrum' else '_bgd_spec.pi'))
            fits.HDUList([fits.PrimaryHDU(),h]).writeto(p);products[kind]=p
        event=self.root/'event.evt';events(event)
        record={'products':{key:{'file':path.name,'sha256':x.sha(path)} for key,path in products.items()},
                'inputs':{'event':{'file':str(event),'sha256':x.sha(event)}}}
        w.save(step/'results.yaml',record)
        ql=step.parent/'35_xtd_qlcheck_fixture';ql.mkdir()
        w.save(ql/'results.yaml',{'science_validation':'manual_review_pending',
                                  'manual_review_required':True,'fit_band_keV':[1.,12.]})
        with patch.object(x,'dependency',side_effect=lambda obs,wf,num: ql if num=='35' else step),\
             patch.object(xf.fp,'ghostscript',return_value='/usr/bin/gs'),\
             patch.object(xf.fp,'qdp_executable',return_value='/usr/bin/qdp'),\
             patch.object(xf,'python_with_xspec',return_value='/usr/bin/python'):
            p=xf.plan(self.root,step.parent,{},CFG)
            self.assertEqual(p['stem'],prefix+'_src')
            self.assertEqual(p['meta']['exposure_seconds'],10000.)
            with fits.open(products['source_spectrum'],mode='update') as hd:
                hd['SPECTRUM'].header['BACKFILE']='wrong.pi'
            record['products']['source_spectrum']['sha256']=x.sha(products['source_spectrum'])
            w.save(step/'results.yaml',record)
            with self.assertRaisesRegex(ValueError,'BACKFILE'):xf.plan(self.root,step.parent,{},CFG)

    def test_xtend_fit_worker_background_wstat_session(self):
        worker=load('xtend_worker_fixture',SOURCE/'xtend_fit_worker.py')
        s=xf.settings(CFG)
        s.update(pha_name='xa000145000xtd_src_spec.pi',background_name='xa000145000xtd_bgd_spec.pi',
                 rmf_name='xa000145000xtd_src.rmf',arf_name='xa000145000xtd_src.arf',
                 product_prefix='xa000145000xtd_p031100010_src',metadata={'target':'3C273'})
        cfg=self.root/'cfg.json';cfg.write_text(json.dumps(s))
        out=self.root/'output';out.mkdir();(self.root/'logs').mkdir()
        events=[]
        class Response:
            def __init__(self):self.arf=None
        class Spectrum:
            def __init__(self,name):
                events.append(('source',name));self._response=Response();self._background=None
            @property
            def response(self):return self._response
            @response.setter
            def response(self,value):events.append(('response',value));self._response=Response()
            @property
            def background(self):return self._background
            @background.setter
            def background(self,value):events.append(('background',value));self._background=value
            def ignore(self,band):events.append(('ignore',band))
        class Parameter:
            name='PhoIndex';values=[1.7,.01,-3.,-2.,9.,10.];frozen=False;error=[]
        class Model:
            nParameters=3
            def __init__(self,name):events.append(('model',name));self.parameters={i:Parameter() for i in range(1,4)}
            def __call__(self,i):return self.parameters[i]
        class Fit:
            statistic=100.;dof=1000;statMethod='chi';statTest='chi';testStatistic=1234.
            query='yes';nIterations=0;calls=0
            def perform(self):
                self.calls+=1;self.statistic=100.0 if self.calls>=2 else 100.002
        class Plot:
            xAxis='channel';background=False
            def __call__(self,*args):events.append(('plot',args))
            def setRebin(self,*args):events.append(('rebin',args))
            def x(self):return [1.,2.]
            def xErr(self):return [.1,.1]
            def y(self,plotWindow=1):return [1.,2.] if plotWindow==1 else [.1,.2]
            def yErr(self,plotWindow=1):return [.2,.2]
            def model(self):return [.9,1.8]
            def backgroundVals(self):return [.01,.02] if self.background else []
        class Xset:
            version=('2.2.0','13.0.1');abund='wilm';xsect='vern'
            def openLog(self,path):events.append(('log',path))
            def closeLog(self):pass
            def save(self,path,info):Path(path).write_text('data '+s['pha_name'])
        fake=types.SimpleNamespace(AllData=types.SimpleNamespace(clear=lambda:None,ignore=lambda value:events.append(('ignore_all',value))),
            AllModels=types.SimpleNamespace(clear=lambda:None),Spectrum=Spectrum,Model=Model,
            Fit=Fit(),Plot=Plot(),Xset=Xset())
        before=Path.cwd()
        try:
            os.chdir(out)
            with patch.dict(sys.modules,{'xspec':fake}),patch.object(sys,'argv',['worker',str(cfg)]):
                worker.main()
        finally:os.chdir(before)
        self.assertIn(('source',s['pha_name']),events)
        self.assertIn(('background',s['background_name']),events)
        self.assertIn(('response',s['rmf_name']),events)
        self.assertIn(('model','tbabs*powerlaw'),events)
        self.assertIn(('ignore_all','bad'),events)
        self.assertIn(('plot',('data','resid')),events)
        self.assertEqual(fake.Fit.statMethod,'cstat')
        self.assertEqual(fake.Fit.query,'no')
        self.assertEqual(fake.Fit.calls,2)
        self.assertTrue(fake.Plot.background)
        result=json.loads((out/(s['product_prefix']+'_fit_result.json')).read_text())
        self.assertEqual(result['plot']['background'],[.01,.02])
        self.assertEqual(result['convergence']['status'],'stable_repeat_fit_review_required')

    def test_step35_report_is_exploratory_and_read_only_in_dry_run(self):
        obs=self.root/'process/xrism/000145000'
        ext=obs/'33_xtd_extract_fixture';rsp=obs/'34_xtd_response_fixture'
        for path in (ext,rsp):path.mkdir(parents=True)
        p=dict(ext=ext,rsp=rsp,stem='xa000145000xtd_p031100010',files={},
               ext_result={'region_policy':'auto_badimg'},rsp_result={'pixgtifile':'NONE'},
               metrics={'energy_keV':[1.,12.],'arf_positive_fraction':1.,
                        'source_counts':340000.,'background_counts_scaled':1300.,
                        'background_fraction_of_source':.0038,'empty_background_channels':703},
               src={'meta':{'counts':518499.,'exposure_seconds':86688.},'wmap_pixels':123,'gti':np.zeros((2,2))},
               bgd={'meta':{'counts':20469.},'wmap_pixels':222},
               exposure={'positive_pixels':1000,'nonfinite_pixels':0,'max_seconds':100000.},
               difference=.03,ratio=.62,area_ratio=.60)
        dest=obs/'35_xtd_qlcheck_fixture';result={}
        with patch.object(xq,'plan',return_value=p):
            xq.check(self.root,obs,{},dest,CFG,False,result)
            self.assertFalse(dest.exists())
            (dest/'output').mkdir(parents=True)
            xq.check(self.root,obs,{},dest,CFG,True,result)
        self.assertEqual(result['science_validation'],'manual_review_pending')
        self.assertTrue(result['manual_review_required'])
        self.assertTrue(any(row['status']=='review' for row in result['checks']))
        report=dest/'output/xa000145000xtd_p031100010_qlcheck.html'
        self.assertIn('Background contamination',report.read_text())
        self.assertEqual(json.loads(report.with_suffix('.json').read_text())['status'],'automated_checks_passed')

    def test_adopting_35_retains_legacy_fit_history_and_requires_35_for_new_fit(self):
        obs=self.root/'process/xrism/000145000';obs.mkdir(parents=True)
        wf=w.fresh('000145000','3C273')
        for num in ('30','33','34'):
            name=num+'_fixture';(obs/name).mkdir()
            w.save(obs/name/'step.yaml',{'status':'complete','output_hashes':{}})
            wf['adopted'][num]={'directory':name,'dependencies':{}}
        wf['adopted']['36']={'directory':'36_xtd_fit_old','dependencies':{'34':'34_fixture'}}
        wf['attempts'].append({'step':'36','directory':'36_xtd_fit_old','status':'complete'})
        w.save(obs/'workflow.yaml',wf)
        def qc(root,obs,wf,dest,cfg,execute,result):
            (dest/'output/summary.html').write_text('review pending')
            result['science_validation']='manual_review_pending'
        with patch.object(xq,'check',side_effect=qc),redirect_stdout(io.StringIO()):
            x.run(self.root,CFG,'35',True)
        state=w.read(obs/'workflow.yaml')
        self.assertIn('35',state['adopted']);self.assertNotIn('36',state['adopted'])
        self.assertEqual(state['attempts'][0]['directory'],'36_xtd_fit_old')
        self.assertEqual(x.DEPS['36'],['34','35'])

if __name__=='__main__':unittest.main(verbosity=2)
