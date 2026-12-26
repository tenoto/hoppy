"""Resolve light curves, mean PHA, split X RMF/ARFs and reviewable quality records."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import html
import os
from pathlib import Path
import re
import shutil
import subprocess
import uuid

import numpy as np
import yaml
from astropy.io import fits
from .screen_events import merged, intervals, duration, time_reference


def now(): return datetime.now(timezone.utc).isoformat()
def read(path): return yaml.safe_load(Path(path).read_text())
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024**2),b''):h.update(b)
    return h.hexdigest()
def save(path,data):
    tmp=Path(str(path)+'.tmp');tmp.write_text(yaml.safe_dump(data,sort_keys=False,allow_unicode=True));tmp.replace(path)
def ident(value):
    if not isinstance(value,str) or not re.fullmatch(r'[A-Za-z0-9_-]+',value):raise ValueError('Invalid ID')
    return value

def inside(path,root):
    path=path.resolve()
    if root.resolve() not in path.parents:raise ValueError(f'Path outside project: {path}')
    return path

def parread(path):
    with path.open() as f:
        return {r[0].strip():r[3].strip() for r in csv.reader(f,skipinitialspace=True)
                if len(r)>=4 and r[0].strip() and not r[0].lstrip().startswith('#')}

def toolchain(names):
    headas=Path(os.environ.get('HEADAS','/nonexistent'))
    dirs=[headas/'syspfiles']+[Path(x) for x in os.environ.get('PFILES','').partition(';')[2].split(':') if x]
    result={}
    for name in names:
        exe=shutil.which(name)
        par=next((d/(name+'.par') for d in dirs if (d/(name+'.par')).is_file()),None)
        if not exe or par is None:raise RuntimeError(f'{name} or system .par missing; run hea')
        result[name]={'exe':exe,'par':str(par),'defaults':parread(par)}
    return result,dirs


class Step:
    def __init__(self,path,tools,dirs,config,inputs):
        self.path=path;path.mkdir(parents=True,exist_ok=False)
        for name in ('logs','pfiles','output','work'):(path/name).mkdir()
        self.tools=tools
        self.env=os.environ.copy();self.env.update(PFILES=str(path/'pfiles')+';'+':'.join(map(str,dirs)),HEADASNOQUERY='1',HEADASPROMPT='/dev/null')
        for info in tools.values():shutil.copy2(info['par'],path/'pfiles'/Path(info['par']).name)
        self.state={'schema_version':1,'status':'running','started_at':now(),'science_validation':'pending',
                    'inputs':{str(p):sha(p) for p in inputs},'commands':[],'products':{},'module_sha256':sha(__file__)}
        save(path/'config.yaml',config)
        save(path/'environment.yaml',{'HEADAS':os.environ.get('HEADAS'),'CALDB':os.environ.get('CALDB'),
             'CALDBCONFIG':os.environ.get('CALDBCONFIG'),'tools':tools})
        save(path/'step.yaml',self.state)
    def link(self,name,path):
        target=self.path/'work'/name;target.symlink_to(os.path.relpath(path.resolve(),target.parent));return name
    def call(self,tool,params,label):
        missing=set(params)-self.tools[tool]['defaults'].keys()
        if missing:raise ValueError(f'{tool} unsupported parameters: {sorted(missing)}')
        cmd=[self.tools[tool]['exe']]+[f'{k}={v}' for k,v in params.items()]
        print('Running:',label,flush=True)
        self.state['commands'].append(cmd);save(self.path/'step.yaml',self.state)
        save(self.path/'logs'/f'{label}.parameters.yaml',{'explicit':params,'system_defaults':self.tools[tool]['defaults']})
        with (self.path/'logs'/f'{label}.stdout.log').open('w') as out,(self.path/'logs'/f'{label}.stderr.log').open('w') as err:
            result=subprocess.run(cmd,cwd=self.path/'work',env=self.env,stdout=out,stderr=err)
        text='\n'.join((self.path/'logs'/f'{label}.{kind}.log').read_text(errors='replace') for kind in ('stdout','stderr'))
        if result.returncode or re.search(r'Error Status Returned\s*:\s*[1-9]|FITSIO Error Stack|\bFATAL\b|Final Return Code\s*-\s*[1-9]',text,re.I):
            raise RuntimeError(f'{label} failed (exit {result.returncode}); see {self.path/"logs"}')
        learned=self.path/'pfiles'/f'{tool}.par'
        if learned.exists():save(self.path/'logs'/f'{label}.learned.yaml',parread(learned))
    def verify(self,path):
        # Force proof that ftverify updated the output error count.
        par=self.path/'pfiles/ftverify.par'
        with par.open() as f: rows=list(csv.reader(f,skipinitialspace=True))
        found=False
        for row in rows:
            if len(row)>=4 and row[0].strip()=='numerrs':row[3]='-1';found=True
        if not found:raise ValueError('ftverify lacks numerrs')
        with par.open('w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(rows)
        name='verify_'+path.stem
        self.call('ftverify',dict(infile=str(path),outfile='STDOUT',prstat='yes'),name)
        if int(parread(par).get('numerrs','-1'))!=0:raise RuntimeError('FITS verification failed: '+str(path))
        with fits.open(path) as h:h.verify('exception')
    def finish(self,error=None):
        self.state.update(status='failed' if error else 'complete',finished_at=now())
        if error:self.state['error']=str(error)
        try:
            self.state['input_hashes_unchanged']=all(sha(p)==s for p,s in self.state['inputs'].items())
            if not self.state['input_hashes_unchanged']:self.state.update(status='failed',error='Inputs changed')
            for p in sorted((self.path/'output').rglob('*')):
                if p.is_file():self.state['products'][p.relative_to(self.path).as_posix()]={'bytes':p.stat().st_size,'sha256':sha(p)}
        except Exception as exc:self.state.update(status='failed',error=str(exc))
        save(self.path/'step.yaml',self.state);make_html(self.path,self.state)
        print('Status:',self.state['status']);print('HTML:',self.path/'index.html',flush=True)
        if not error and self.state['status']!='complete':raise RuntimeError(self.state.get('error'))


def make_html(path,state):
    rows=''.join('<tr><td>'+html.escape(str(k))+'</td><td>'+html.escape(str(v))+'</td></tr>' for k,v in state.items() if k not in ('commands','products','science_validation'))
    links=''.join(f'<li><a href="{html.escape(p.relative_to(path).as_posix(),quote=True)}">{html.escape(p.relative_to(path).as_posix())}</a></li>'
                  for p in sorted(path.rglob('*')) if p.is_file() and not p.is_symlink() and p.name!='index.html')
    imgs=''.join(f'<img style="max-width:100%" src="{p.relative_to(path).as_posix()}">' for p in sorted((path/'output').glob('*.png')))
    (path/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>HOPPY products</title>'
      '<style>body{font-family:sans-serif;margin:2em}td{border:1px solid #ccc;padding:.4em;overflow-wrap:anywhere}table{border-collapse:collapse}</style>'
      '<h1>'+path.parent.name+'</h1><p>Counts/response previews; no background subtraction or spectral fit.</p><table>'+rows+'</table>'+imgs+'<ul>'+links+'</ul>')


def in_gti(times,gti):
    a=np.asarray(merged(gti));t=np.asarray(times)
    if len(a)==0:return np.zeros(len(t),bool)
    k=np.searchsorted(a[:,0],t,side='right')-1
    return (k>=0)&(t<=a[np.maximum(k,0),1])&np.isfinite(t)


def lc_arrays(times,gti,binsec):
    if not np.isfinite(binsec) or binsec<=0:raise ValueError('Invalid time bin')
    gti=merged(gti)
    if not gti:raise ValueError('Empty GTI')
    n=int(np.ceil((gti[-1][1]-gti[0][0])/binsec))
    if n<1 or n>1000000:raise ValueError('Light curve bin count out of bounds')
    edges=gti[0][0]+np.arange(n+1)*binsec
    exposure=np.zeros(n)
    for a,b in gti:exposure+=np.maximum(0,np.minimum(edges[1:],b)-np.maximum(edges[:-1],a))
    counts=np.histogram(np.asarray(times)[in_gti(times,gti)],bins=edges)[0]
    rate=np.divide(counts,exposure,out=np.full(n,np.nan),where=exposure>0)
    error=np.divide(np.sqrt(counts),exposure,out=np.full(n,np.nan),where=exposure>0)
    return edges,exposure,counts,rate,error


def write_lc(path,data,header,gti,cfg):
    edges,exposure,n,rate,error=lc_arrays(data['TIME'],gti,cfg['bin_seconds'])
    tab=fits.BinTableHDU.from_columns([
        fits.Column(name='TIME',format='D',unit='s',array=(edges[1:]+edges[:-1])/2),
        fits.Column(name='RATE',format='D',unit='count/s',array=rate),
        fits.Column(name='ERROR',format='D',unit='count/s',array=error),
        fits.Column(name='COUNTS',format='J',unit='count',array=n),
        fits.Column(name='FRACEXP',format='D',array=exposure/cfg['bin_seconds']),
        fits.Column(name='EXPOSURE',format='D',unit='s',array=exposure)],name='RATE')
    for key in ('TELESCOP','INSTRUME','OBS_ID','OBJECT','MJDREF','MJDREFI','MJDREFF','TIMESYS','TIMEUNIT','TIMEREF'):
        if key in header:tab.header[key]=header[key]
    tab.header.update(TIMEZERO=0.,TIMEPIXR=0.5,TIMEDEL=cfg['bin_seconds'],TSTART=edges[0],TSTOP=edges[-1],
                      EXPOSURE=duration(gti),HDUCLASS='OGIP',HDUCLAS1='LIGHTCURVE',HDUCLAS2='TOTAL',HDUCLAS3='RATE')
    tab.header.add_history('HOPPY: GTI-overlap exposure only. No deadtime, background or grade-loss correction.')
    tab.header.add_history(f'PI band [{cfg["emin_keV"]}, {cfg["emax_keV"]}) keV; empty-GTI bins have NaN rate.')
    gt=fits.BinTableHDU.from_columns([fits.Column(name='START',format='D',unit='s',array=np.array(gti)[:,0]),fits.Column(name='STOP',format='D',unit='s',array=np.array(gti)[:,1])],name='GTI')
    for key in ('MJDREF','MJDREFI','MJDREFF','TIMESYS','TIMEUNIT','TIMEREF'):
        if key in header:gt.header[key]=header[key]
    fits.HDUList([fits.PrimaryHDU(),tab,gt]).writeto(path,checksum=True)
    return int(n.sum())


def load_events(path,obsid):
    with fits.open(path) as h:
        time_reference(h)
        e=h['EVENTS'];hdr=h[0].header.copy();hdr.extend(e.header,update=True)
        if str(hdr.get('OBS_ID'))!=obsid or hdr.get('INSTRUME')!='RESOLVE':raise ValueError('Wrong observation/instrument')
        data=e.data.copy();gti=merged(intervals(h['GTI']))
        # Current workflow assumes common exposure without extra live-time correction.
        if not np.isclose(duration(gti),float(hdr['EXPOSURE']),atol=1e-4,rtol=0):raise ValueError('Exposure differs from GTI; explicit live-time treatment required')
        i=e.columns.names.index('PI')+1
        if e.header.get(f'TLMIN{i}')!=0 or e.header.get(f'TLMAX{i}')!=59999:raise ValueError('Expected Resolve PI range 0..59999')
    return data,hdr,gti


def unique_file(directory,pattern):
    found=sorted(directory.glob(pattern))
    if len(found)!=1:raise ValueError(f'Expected one {pattern} in {directory}; found {len(found)}')
    return found[0]


def extraction(run,tag,ctx,cfg,tools,dirs,destination=None):
    st=Step(destination or run/'03_extract'/tag,tools,dirs,cfg,[ctx['hp'],ctx['all']]);error=None
    try:
        st.link('hp.evt',ctx['hp'])
        st.call('extractor',extractor_params(),'extract_hp_spectrum')
        pha=st.path/'output/hp.pi'
        with fits.open(pha) as h:
            s=h['SPECTRUM'];expected=np.bincount(ctx['hp_data']['PI'],minlength=60000)
            np.testing.assert_array_equal(s.data['CHANNEL'],np.arange(60000))
            np.testing.assert_array_equal(s.data['COUNTS'],expected)
            if not np.isclose(s.header['EXPOSURE'],duration(ctx['gti']),atol=1e-3,rtol=0):raise ValueError('PHA exposure mismatch')
        st.verify(pha)
        lc=cfg['lightcurve'];band=(ctx['all_data']['PI']>=lc['emin_keV']*2000)&(ctx['all_data']['PI']<lc['emax_keV']*2000)
        counts={}
        for name,mask in [('allgrades',band),('no_ls',band&(ctx['all_data']['ITYPE']<4)),('hp',band&(ctx['all_data']['ITYPE']==0))]:
            f=st.path/'output'/f'{name}_2to10keV.lc'
            counts[name]=write_lc(f,ctx['all_data'][mask],ctx['header'],ctx['gti'],lc);st.verify(f)
        save(st.path/'output/summary.yaml',{'hp_spectrum_counts':len(ctx['hp_data']),'exposure_seconds':duration(ctx['gti']),
              'lightcurve_counts':counts,'lightcurve_corrections':'GTI overlap only; no background or grade-loss correction'})
        plot_extract(st.path/'output',lc)
    except BaseException as exc:error=exc;raise
    finally:st.finish(error)
    return st.path


def extractor_params():
    return dict(filename='hp.evt',eventsout='NONE',imgfile='NONE',phafile='../output/hp.pi',specbin=1,wtmapb='no',
        fitsbinlc='NONE',qdpfile='NONE',unbinlc='NONE',regionfile='NONE',timefile='NONE',adjustgti='no',
        xcolf='DETX',ycolf='DETY',xcolh='DETX',ycolh='DETY',tcol='TIME',ecol='PI',ccol='NONE',gcol='ITYPE',gstring='0',
        events='EVENTS',gti='GTI',timeorder='yes',copyall='yes',clobber='no')


def plot_extract(out,cfg):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(10,4))
    for name in ('allgrades','no_ls','hp'):
        with fits.open(out/f'{name}_2to10keV.lc') as h:
            d=h['RATE'].data;keep=(d['FRACEXP']>=cfg['plot_min_fracexp'])&np.isfinite(d['RATE'])
            ax.errorbar((d['TIME'][keep]-d['TIME'][0])/1000,d['RATE'][keep],yerr=d['ERROR'][keep],fmt='.',ms=2,alpha=.6,label=name)
    ax.set(xlabel='Time from first bin (ks)',ylabel='Gross detector rate (count/s)',title='2-10 keV; GTI correction only');ax.legend();fig.tight_layout();fig.savefig(out/'lightcurves.png',dpi=150);plt.close(fig)
    with fits.open(out/'hp.pi') as h:d=h['SPECTRUM'].data;n=np.asarray(d['COUNTS']);exp=h['SPECTRUM'].header['EXPOSURE']
    fig,ax=plt.subplots(figsize=(10,4));binning=100
    c=n.reshape(-1,binning).sum(axis=1);en=(np.arange(len(c))+.5)*binning*.0005
    ax.step(en,c/exp/(binning*.0005),where='mid');ax.set(xlim=(1.5,12),yscale='log',xlabel='PI energy (keV)',ylabel='count/s/keV',title='Mean Hp spectrum (50 eV display bins; no background subtraction)')
    fig.tight_layout();fig.savefig(out/'mean_spectrum.png',dpi=150);plt.close(fig)


def weight_summary(data,emin,emax,exclude_ls):
    mask=(data['PI']>=emin*2000)&(data['PI']<=emax*2000)
    if exclude_ls:mask &= data['ITYPE']<4
    d=data[mask]
    if len(d)==0 or np.sum(d['ITYPE']==0)==0:raise ValueError('Empty response-weight sample')
    per={}
    for pix in sorted(set(d['PIXEL'].tolist())):
        values=d[d['PIXEL']==pix];per[int(pix)]={'counts':len(values),'hp_fraction':float(np.mean(values['ITYPE']==0))}
    return mask,{'events':len(d),'hp_fraction':float(np.mean(d['ITYPE']==0)),'per_pixel':per,
                 'assumption':'Ls excluded as non-source' if exclude_ls else 'Ls retained as source',
                 'scientific_validation':'pending: inspect energy/pixel dependence; use rslmkrsp if spatial variation is material'}


def rmf_parameters(cfg):
    return dict(infile='weights.evt',outfileroot='../output/hp',resolist='0',regmode='DET',regionfile='NONE',
        pixlist='0-11,13-26,28-35',pixeltest='CENTER',whichrmf='X',splitrmf='yes',splitcomb='no',
        elcbinfac=cfg['response']['elcbinfac'],eminin=0,dein=.5,nchanin=60000,useingrd='no',eminout=0,deout=.5,nchanout=60000,
        outrsp='no',rmfparamfile='CALDB',teldeffile='CALDB',cleanup='no',clobber='no',history='yes',logfile='rslmkrmf.log')


def exp_parameters(cfg):
    return dict(ehkfile='input.ehk',gtifile='all.evt',instrume='RESOLVE',badimgfile='NONE',pixgtifile='pixel_exp.gti',
        outfile='../output/resolve.expo',outmaptype='EXPOSURE',delta=cfg['response']['exposure_delta_arcmin'],
        numphi=cfg['response']['exposure_numphi'],stopsys='SKY',instmap='CALDB',fwtype='FILE',clobber='no',logfile='xaexpmap.log')


def arf_parameters(cfg,suffix):
    r=cfg['response']
    pars=dict(xrtevtfile='raytrace.fits',source_ra=r['source_ra_deg'],source_dec=r['source_dec_deg'],telescop='XRISM',instrume='RESOLVE',
        emapfile='../output/resolve.expo',regmode='DET',regionfile='pixels.reg',sourcetype='POINT',
        rmffile=f'../output/hp{suffix}.rmf',outfile=f'../output/hp{suffix}.arf',erange=r['erange'],
        numphoton=r['numphoton'],minphoton=100,seed=r['seed'],imgfile='NONE',rslgapreg='no',
        clobber='no',logfile='xaarfgen'+suffix+'.log')
    for name in ('teldeffile','qefile','contamifile','obffile','fwfile','gatevalvefile','onaxisffile','onaxiscfile','mirrorfile','obstructfile','frontreffile','backreffile','pcolreffile','scatterfile'):pars[name]='CALDB'
    return pars


def response_check(pha,rmf,arf):
    with fits.open(pha) as p,fits.open(rmf,memmap=True) as r,fits.open(arf) as a:
        eb=r['EBOUNDS'];mat=r['MATRIX'];area=a['SPECRESP']
        np.testing.assert_array_equal(p['SPECTRUM'].data['CHANNEL'],eb.data['CHANNEL'])
        lower=eb.data['E_MIN']
        if not np.any(np.isclose(lower[0],[0.,.00005],atol=1e-8,rtol=0)):raise ValueError('Unexpected E_MIN[0]')
        np.testing.assert_allclose(lower[1:],np.arange(1,60000)*.0005,rtol=1e-5,atol=1e-6)
        np.testing.assert_allclose(eb.data['E_MAX'],(np.arange(60000)+1)*.0005,rtol=1e-5,atol=1e-6)
        for key in ('ENERG_LO','ENERG_HI'):np.testing.assert_allclose(mat.data[key],area.data[key],rtol=1e-6,atol=1e-7)
        v=area.data['SPECRESP']
        if not np.isfinite(v).all() or np.any(v<0):raise ValueError('Invalid ARF')
        band=(area.data['ENERG_LO']>=2)&(area.data['ENERG_HI']<=10)
        if not band.any() or np.any(v[band]<=0):raise ValueError('ARF missing area in 2-10 keV')
        # Row normalization is intentionally below unity for Hp-only spectra.
        sums=[]
        for row in mat.data:
            values=np.asarray(row['MATRIX'])
            if not np.isfinite(values).all() or np.any(values<0):raise ValueError('Invalid RMF entries')
            sums.append(float(values.sum()))
        return {'input_energy_bins':len(mat.data),'output_channels':len(eb.data),
                'arf_max_cm2':float(v.max()),'rmf_row_sum_min':min(sums),'rmf_row_sum_max':max(sums)}


def responses(run,tag,ctx,cfg,tools,dirs,extract,reference,destination=None):
    pha=extract/'output/hp.pi'
    st=Step(destination or run/'04_response'/tag,tools,dirs,cfg,[ctx['all'],ctx['ehk'],ctx['pixgti'],pha]);error=None
    try:
        st.link('all.evt',ctx['all']);st.link('input.ehk',ctx['ehk']);st.link('pixel_exp.gti',ctx['pixgti'])
        shutil.copy2(reference/'pixels.reg',st.path/'work/pixels.reg')
        rc=cfg['response'];mask,summary=weight_summary(ctx['all_data'],rc['weight_emin_keV'],rc['weight_emax_keV'],rc['exclude_ls_from_weights'])
        save(st.path/'output/weights_summary.yaml',summary)
        expr=f'(PI>={rc["weight_emin_keV"]*2000:g})&&(PI<={rc["weight_emax_keV"]*2000:g})'
        if rc['exclude_ls_from_weights']:expr+='&&(ITYPE<4)'
        st.call('ftselect',dict(infile='all.evt[EVENTS]',outfile='weights.evt',expression=expr,copyall='yes',clobber='no',history='yes'),'response_weight_events')
        with fits.open(st.path/'work/weights.evt') as h:
            for col in ('TIME','PI','ITYPE','PIXEL'):np.testing.assert_equal(h['EVENTS'].data[col],ctx['all_data'][col][mask])
        st.call('rslmkrmf',rmf_parameters(cfg),'split_X_rmf')
        for suffix in ('','_elc'):st.verify(st.path/'output'/f'hp{suffix}.rmf')
        st.call('xaexpmap',exp_parameters(cfg),'exposure_map')
        st.verify(st.path/'output/resolve.expo')
        with fits.open(st.path/'output/resolve.expo') as h:
            summary['exposure_map_headers']={key:h[0].header.get(key) for key in ('OPTAOFFX','OPTAOFFY','EXPOSURE')}
        checks={}
        for suffix in ('','_elc'):
            st.call('xaarfgen',arf_parameters(cfg,suffix),'arf'+suffix)
            arf=st.path/'output'/f'hp{suffix}.arf';st.verify(arf)
            checks[suffix or 'core']=response_check(pha,st.path/'output'/f'hp{suffix}.rmf',arf)
        save(st.path/'output/response_validation.yaml',checks)
        save(st.path/'output/response_assumptions.yaml',summary)
        # Bundle one PHA with BOTH response components. No duplicated data set.
        shutil.copy2(pha,st.path/'output/hp.pi')
        with fits.open(st.path/'output/hp.pi',mode='update',checksum=True) as h:
            for key in ('BACKFILE','RESPFILE','ANCRFILE'):h['SPECTRUM'].header[key]='NONE'
            for hd in h:hd.add_checksum()
        st.verify(st.path/'output/hp.pi')
        (st.path/'output/load_xspec.xcm').write_text('data 1:1 hp.pi\nresponse 1:1 hp.rmf\narf 1:1 hp.arf\nresponse 2:1 hp_elc.rmf\narf 2:1 hp_elc.arf\nignore **-2.0 10.0-**\n')
        (st.path/'output/XSPEC_NOTES.txt').write_text('Run XSPEC from this directory and @load_xspec.xcm. One spectrum, two additive response components.\nBoth source models must represent the SAME physical spectrum with tied parameters; do not fit them independently.\nNo source model, background or fit is supplied. Keep BOTH core and ELC response components.\n')
        plot_response(st.path/'output')
        folder=st.path/'output'
        script=folder/'load_xspec.xcm'
        commands=script.read_text()
        for suffix,component in [('', 'core'),('_elc','elc')]:
            for ext in ('rmf','arf'):
                old=f'hp{suffix}.{ext}'
                new=f"xa{cfg['obsid']}_resolve_hp_{component}.{ext}"
                (folder/old).rename(folder/new)
                commands=commands.replace(old,new)
        script.write_text(commands)
    except BaseException as exc:error=exc;raise
    finally:st.finish(error)
    return st.path


def plot_response(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(9,4))
    for suffix in ('','_elc'):
        with fits.open(out/f'hp{suffix}.arf') as h:
            d=h['SPECRESP'].data;ax.plot((d['ENERG_LO']+d['ENERG_HI'])/2,d['SPECRESP'],label='ELC grid' if suffix else 'core grid')
    ax.set(xlim=(1.5,18),xlabel='Energy (keV)',ylabel='ARF area (cm2)',title='ARF grids: do not add these curves');ax.legend();fig.tight_layout();fig.savefig(out/'arf.png',dpi=150);plt.close(fig)


def quality(run,tag,ctx,cfg,tools,dirs,reference,destination=None,reprocess_dir=None):
    reprocess_dir = reprocess_dir or run/'01_reprocess'
    sources=list(reference.glob('*'))
    st=Step(destination or run/'05_qlcheck'/tag,tools,dirs,cfg,[p for p in sources if p.is_file()]+[ctx['all'],ctx['hp']]);error=None
    try:
        for f in sources:
            if f.is_file():shutil.copy2(f,st.path/'output'/f.name)
        record=read(reference/'quality_review.yaml')
        record['official_gain_report']['attachment_present'] = (reference/record['official_gain_report']['file']).is_file()
        from astropy.time import Time
        # GTI values have already passed the TT/seconds audit in screening.
        hdr=ctx['header']
        if 'mn_k_fiducial_gap_utc' in record['operation_logs'] and hdr.get('TIMESYS')=='TT' and hdr.get('TIMEUNIT')=='s' and float(hdr.get('TIMEZERO',0))==0:
            from .screen_events import intersection
            from astropy import units as u
            epoch=Time(hdr['MJDREF'],format='mjd',scale='tt') if 'MJDREF' in hdr else Time(hdr['MJDREFI'],hdr['MJDREFF'],format='mjd',scale='tt')
            edges=Time(record['operation_logs']['mn_k_fiducial_gap_utc'],format='isot',scale='utc')
            cut=intersection(ctx['gti'],[(edges.tt-epoch).to_value(u.s).tolist()])
            record['operation_logs']['overlap_with_selected_gti_seconds']=duration(cut)
            record['operation_logs']['gti_action']='evaluate_only'
        record['local_observation']={k:ctx['header'].get(k) for k in ('OBS_ID','DATE-OBS','DATE-END','EXPOSURE','FILTER','GATEVALV','PROCVER')}
        record['selected_pixels']=[i for i in range(36) if i not in (12,27)]
        record['gain_history_files']=[{'path':str(p.relative_to(run)),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted((reprocess_dir/'output').glob('*.ghf*'))]
        record['local_log_flags']=[]
        for f in sorted((reprocess_dir/'logs').glob('*.log')):
            matches=[line for line in f.read_text(errors='replace').splitlines() if re.search(r'warning|failed|error',line,re.I)]
            if matches:record['local_log_flags'].append({'file':f.name,'lines':matches[-80:]})
        rc=cfg['response'];_,record['branching_ratio_review']=weight_summary(ctx['all_data'],rc['weight_emin_keV'],rc['weight_emax_keV'],rc['exclude_ls_from_weights'])
        if destination:
            from .pipeline_plots import gain_plots,pixel_rate_maps
            record['local_gain'] = gain_plots(reprocess_dir/'output', st.path/'output', ctx['header'])
            record['pixel_rates'] = pixel_rate_maps(st.path/'output',ctx)
        save(st.path/'output/quality_review.yaml',record)
        files=sorted((reprocess_dir/'output').glob('*p0px5000_cl.evt*'))
        if len(files)==1:
            with fits.open(files[0]) as h:
                d=h['EVENTS'].data;d=d[(d['ITYPE']==0)&~np.isin(d['PIXEL'],[12,27])]
                counts,edges=np.histogram(d['PI']*.0005,bins=np.arange(5.7,6.102,.002))
                import matplotlib
                matplotlib.use('Agg')
                import matplotlib.pyplot as plt
                fig,ax=plt.subplots(figsize=(9,4));ax.step((edges[:-1]+edges[1:])/2,counts,where='mid')
                ax.set(xlabel='PI energy (keV)',ylabel='counts / 2 eV',title='Local FW Fe55 Hp preview; no centroid/FWHM fit')
                fig.tight_layout();fig.savefig(st.path/'output/local_fe55_preview.png',dpi=150);plt.close(fig)
            save(st.path/'output/local_fe55.yaml',{'source':str(files[0]),'sha256':sha(files[0]),'grade':'Hp','excluded_pixels':[12,27],
                  'note':'Histogram only; not an energy-scale or resolution measurement.'})
        else:save(st.path/'output/local_fe55.yaml',{'status':'not_available','candidates':list(map(str,files))})
    except BaseException as exc:error=exc;raise
    finally:st.finish(error)
    return st.path


def validate_config(cfg):
    if cfg.get('schema_version')!=1 or cfg.get('obsid') not in ('000145000','201131010','300057020'):raise ValueError('Unsupported Resolve recipe or ObsID')
    ident(cfg['run_id']);ident(cfg['selection_id'])
    lc=cfg['lightcurve'];r=cfg['response']
    if not (0<lc['bin_seconds'] and np.isfinite(lc['bin_seconds']) and 0<lc['plot_min_fracexp']<=1):raise ValueError('Bad LC settings')
    if (lc['emin_keV'],lc['emax_keV'])!=(2.,10.):raise ValueError('This release labels light curves as 2-10 keV')
    if not 0<r['weight_emin_keV']<r['weight_emax_keV']<=30:raise ValueError('Bad weight band')
    if not isinstance(r['exclude_ls_from_weights'],bool):raise ValueError('Boolean Ls policy required')
    if not isinstance(r['elcbinfac'],int) or r['elcbinfac']<=0 or 60000%r['elcbinfac']:raise ValueError('ELC factor must divide 60000')
    if r['numphoton']<100 or not 0<=r['source_ra_deg']<360 or not -90<=r['source_dec_deg']<=90:raise ValueError('Invalid ARF settings')
    if r['optical_axis_policy']!='installed_calibration_no_override':raise ValueError('Unsupported offset policy')


def prepare(root,cfg):
    run=inside(root/'process/xrism'/cfg['obsid']/'resolve/runs'/cfg['run_id'],root)
    sel=inside(run/'02_screen/selections'/cfg['selection_id'],root)
    state=read(sel/'step.yaml')
    if state.get('status')!='complete' or state.get('obsid')!=cfg['obsid'] or state.get('source_run_id')!=cfg['run_id'] or state.get('input_hashes_unchanged') is not True:raise ValueError('Selection is not verified complete')
    ctx={}
    for key,name in [('all','05_pixels_allgrades'),('hp','06_pixels_hp')]:
        rec=state['products'][name];p=inside(sel/rec['path'],root)
        if sha(p)!=rec['sha256']:raise ValueError('Selection checksum mismatch')
        d,h,g=load_events(p,cfg['obsid']);ctx[key]=p;ctx[key+'_data']=d
        if np.any(np.isin(d['PIXEL'],[12,27])) or np.any((d['ITYPE']<0)|(d['ITYPE']>4)):raise ValueError('Wrong pixel/grade selection')
        if np.any(np.diff(d['TIME'])<0):raise ValueError('Events must be time sorted')
        if not np.all(in_gti(d['TIME'],g)):raise ValueError('Events outside GTI')
        if key=='all':ctx.update(header=h,gti=g)
        else:
            if np.any(d['ITYPE']!=0) or g!=ctx['gti']:raise ValueError('Hp/GTI mismatch')
            for col in ('TIME','PI','PIXEL'):np.testing.assert_equal(d[col],ctx['all_data'][col][ctx['all_data']['ITYPE']==0])
    out=run/'01_reprocess/output'
    ctx['ehk']=unique_file(out,f'xa{cfg["obsid"]}.ehk*')
    ctx['pixgti']=unique_file(out,f'xa{cfg["obsid"]}rsl_px1000_exp.gti*')
    return run,ctx


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root',type=Path,required=True);p.add_argument('--config',type=Path,required=True)
    p.add_argument('--stage',choices=['all','quality','extract','response'],default='all')
    p.add_argument('--extraction-id',help='Required for response-only; completed 03_extract ID')
    mode=p.add_mutually_exclusive_group();mode.add_argument('--execute',action='store_true');mode.add_argument('--dry-run',action='store_true')
    args=p.parse_args(argv);root=args.project_root.expanduser().resolve();cfg=read(args.config);validate_config(cfg)
    run,ctx=prepare(root,cfg)
    reference=root/'scripts/3c273_reference'
    for name in ('quality_review.yaml','pixels.reg','000145000_gain_report.pdf','sources.yaml'):
        if not (reference/name).is_file():raise FileNotFoundError(reference/name)
    import matplotlib
    names=['ftverify']
    if args.stage in ('all','extract'):names+=['extractor']
    if args.stage in ('all','response'):names+=['ftselect','rslmkrmf','xaexpmap','xaarfgen']
    tools,dirs=toolchain(names)
    # Check all planned explicit parameters against the installed .par before work.
    plans={}
    if 'extractor' in tools:plans['extractor']=extractor_params()
    if 'rslmkrmf' in tools:plans.update(rslmkrmf=rmf_parameters(cfg),xaexpmap=exp_parameters(cfg),xaarfgen=arf_parameters(cfg,''))
    for name,params in plans.items():
        missing=set(params)-tools[name]['defaults'].keys()
        if missing:raise ValueError(f'{name} lacks {sorted(missing)}')
    extract=None
    if args.stage=='response':
        if not args.extraction_id:p.error('--extraction-id is required for response-only')
        extract=inside(run/'03_extract'/ident(args.extraction_id),root);s=read(extract/'step.yaml')
        if s.get('status')!='complete' or sha(extract/'output/hp.pi')!=s['products']['output/hp.pi']['sha256']:raise ValueError('Extraction not verified')
        if s['inputs'].get(str(ctx['hp']))!=sha(ctx['hp']):raise ValueError('Extraction belongs to different input')
    print('Observation:',cfg['obsid'],'Stage:',args.stage)
    print('Hp events:',len(ctx['hp_data']),'GTI exposure (s):',duration(ctx['gti']))
    print('Input selection:',cfg['selection_id'])
    print('Response: X split core/ELC; weights 3-10 keV excluding Ls by default; scientific review pending')
    print('Official gain report is older than this local reprocessing; anomaly log coverage is incomplete for Jan 6, 2024.')
    print('Explicit commands:',yaml.safe_dump(plans,sort_keys=False))
    if not args.execute:print('Preflight passed; no output created. Use --execute.');return 0
    if args.stage in ('all','response') and shutil.disk_usage(run).free<10*1024**3:raise RuntimeError('At least 10 GiB free required for response work')
    tag=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_')+uuid.uuid4().hex[:8]
    print('Product ID:',tag,flush=True)
    if args.stage in ('all','quality'):quality(run,tag,ctx,cfg,tools,dirs,reference)
    if args.stage in ('all','extract'):extract=extraction(run,tag,ctx,cfg,tools,dirs)
    if args.stage in ('all','response'):responses(run,tag,ctx,cfg,tools,dirs,extract,reference)
    print('Product ID:',tag,'completed. Scientific validation remains pending.');return 0

if __name__=='__main__':raise SystemExit(main())
