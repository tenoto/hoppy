"""Xtend step 06: machine-checkable prefit QC, with explicit science-review items.

Never promotes an automatic region or a plausible fit to scientific approval.
"""
import json
import math
from pathlib import Path
import re

import numpy as np
from astropy.io import fits

from . import xtend_response as xr


def _spectrum(path, obsid):
    meta=xr._validate_pha(path,obsid)
    with fits.open(path,memmap=False) as hd:
        h=hd['SPECTRUM'].header
        d=hd['SPECTRUM'].data
        channels=np.asarray(d['CHANNEL'],dtype=np.int64)
        counts=np.asarray(d['COUNTS'],dtype=np.float64)
        if not np.allclose(counts,np.round(counts),rtol=0,atol=1e-6):
            raise ValueError('W-stat requires integer count spectra')
        if 'RATE' in d.names:raise ValueError('RATE spectrum is not the expected Poisson input')
        if any(name in d.names for name in ('BACKSCAL','AREASCAL')):
            raise ValueError('Vector BACKSCAL/AREASCAL needs a separate review')
        if not math.isclose(float(h.get('AREASCAL',1.)),1.,abs_tol=1e-6):
            raise ValueError('Non-unit AREASCAL needs a separate review')
        gti=hd['GTI'].data
        if gti is None or not {'START','STOP'}<=set(gti.names):
            raise ValueError('Missing source/background GTI')
        intervals=np.column_stack((gti['START'],gti['STOP']))
        if not np.isfinite(intervals).all() or np.any(intervals[:,1]<intervals[:,0]):
            raise ValueError('Invalid spectrum GTI')
        wmap=np.asarray(hd[0].data,dtype=float)
        selected=(wmap>=0)&np.isfinite(wmap)
        if not selected.any() or not np.isfinite(wmap[selected]).all():
            raise ValueError('Empty or invalid DET WMAP')
        return {'meta':meta,'channels':channels,'counts':counts,'gti':intervals,
                'wmap_pixels':int(selected.sum()),'wmap_counts':float(wmap[selected].sum()),
                'timesys':str(h.get('TIMESYS','')),'mjdref':(h.get('MJDREFI'),h.get('MJDREFF'))}


def _band_counts(src,bgd,rmf,arf,lo,hi):
    with fits.open(rmf,memmap=False) as hd, fits.open(arf,memmap=False) as ah:
        eb=hd['EBOUNDS'].data
        np.testing.assert_array_equal(src['channels'],eb['CHANNEL'])
        np.testing.assert_array_equal(bgd['channels'],eb['CHANNEL'])
        centers=(np.asarray(eb['E_MIN'],float)+np.asarray(eb['E_MAX'],float))/2
        mask=(centers>=lo)&(centers<=hi)
        if mask.sum()<10:raise ValueError('No useful response channels inside the fit band')
        a=ah['SPECRESP'].data
        mid=(np.asarray(a['ENERG_LO'],float)+np.asarray(a['ENERG_HI'],float))/2
        arf_band=(mid>=lo)&(mid<=hi)
        if not arf_band.any():raise ValueError('ARF does not cover the proposed fit band')
        area=np.asarray(a['SPECRESP'],float)[arf_band]
        coverage=float(np.count_nonzero(area>0)/len(area))
        if coverage<.99:raise ValueError(f'ARF positive coverage {coverage:.1%} inside fit band; regenerate response')
    scale=(src['meta']['backscal']/bgd['meta']['backscal'] *
           src['meta']['exposure_seconds']/bgd['meta']['exposure_seconds'])
    source=float(src['counts'][mask].sum());background=float(bgd['counts'][mask].sum());scaled=scale*background
    return dict(energy_keV=[float(lo),float(hi)],channels=int(mask.sum()),
                source_counts=source,background_counts=background,
                background_counts_scaled=scaled,background_scale=scale,
                background_fraction_of_source=scaled/source if source else None,
                empty_background_channels=int(np.count_nonzero(bgd['counts'][mask]==0)),
                arf_positive_fraction=coverage)


def plan(root,obs,wf,cfg):
    from . import xtend_pipeline as xp
    rep=xp.dependency(obs,wf,'01')
    ext=xp.dependency(obs,wf,'04')
    rsp=xp.dependency(obs,wf,'05')
    ext_result=xp.w.read(ext/'results.yaml')
    rsp_result=xp.w.read(rsp/'results.yaml')
    output=rsp/'output'
    products=rsp_result.get('products',{})
    required=('source_spectrum','background_spectrum','rmf','arf','exposure_map')
    if not all(name in products for name in required):raise ValueError('Step 05 lacks source/background PI and response')
    files={key:xp.inside(output/products[key]['file'],rsp) for key in required}
    for key,path in files.items():
        if not path.is_file() or xp.sha(path)!=products[key]['sha256']:
            raise ValueError(f'Step-05 {key} file has changed')
    src=_spectrum(files['source_spectrum'],cfg['obsid'])
    bgd=_spectrum(files['background_spectrum'],cfg['obsid'])
    if not np.array_equal(src['channels'],bgd['channels']):raise ValueError('Different source/background PI channels')
    if not np.array_equal(src['gti'],bgd['gti']):raise ValueError('Source/background spectra use different GTIs')
    if src['timesys']!=bgd['timesys'] or src['mjdref']!=bgd['mjdref']:
        raise ValueError('Source/background time references differ')
    if not math.isclose(src['meta']['exposure_seconds'],bgd['meta']['exposure_seconds'],rel_tol=1e-6):
        raise ValueError('Source/background exposures differ')
    with fits.open(files['source_spectrum'],memmap=False) as hd:
        h=hd['SPECTRUM'].header
        for key,target in (('BACKFILE',files['background_spectrum']),
                           ('RESPFILE',files['rmf']),('ANCRFILE',files['arf'])):
            if h.get(key)!=target.name:raise ValueError(f'Step-05 source {key} does not identify {target.name}')
    xr._verify_rmf(files['rmf'],len(src['channels']))
    xr._verify_arf(files['arf'],files['rmf'])
    stem=files['source_spectrum'].name.removesuffix('_src_spec.pi')
    if not re.fullmatch('xa'+re.escape(cfg['obsid'])+r'xtd_p\d+',stem):
        raise ValueError('Unexpected source spectrum pointing name')
    reg=xp.inside(ext/'output'/(stem+'_src_det.reg'),ext)
    bgreg=xp.inside(ext/'output'/(stem+'_bgd_det.reg'),ext)
    for path in (reg,bgreg):
        if not path.is_file() or not path.read_text().startswith('# DS9 region; XSELECT set image det;'):
            raise ValueError('Missing or changed DET extraction region')
    if not math.isfinite(float(ext_result['planned_area_ratio_src_over_bgd'])):
        raise ValueError('No detector polygon area ratio')
    ratio=src['meta']['backscal']/bgd['meta']['backscal']
    area_ratio=float(ext_result['planned_area_ratio_src_over_bgd'])
    difference=abs(ratio/area_ratio-1)
    band=cfg.get('fit',{}).get('energy_keV',[1.,12.])
    if not isinstance(band,(list,tuple)) or len(band)!=2 or not .3<=float(band[0])<float(band[1])<=17.5:
        raise ValueError('Invalid proposed fit band')
    metrics=_band_counts(src,bgd,files['rmf'],files['arf'],*map(float,band))
    with fits.open(files['exposure_map'],memmap=False) as hd:
        hd.verify('exception')
        images=[(h.name,np.asarray(h.data,dtype=float)) for h in hd
                if isinstance(h,(fits.PrimaryHDU,fits.ImageHDU)) and h.data is not None and h.data.ndim==2]
        if len(images)!=1:raise ValueError('Expected exactly one 2D exposure map image')
        extname,data=images[0]
        positive=data[np.isfinite(data)&(data>0)]
        if not positive.size:raise ValueError('Exposure map has no finite positive pixels')
        exposure={'extension':extname,'shape':list(data.shape),
                  'positive_pixels':int(positive.size),'nonfinite_pixels':int(np.count_nonzero(~np.isfinite(data))),
                  'max_seconds':float(positive.max())}
    if rsp_result.get('response_model')!='POINT' or rsp_result.get('region_coordinate')!='DET':
        raise ValueError('Response must use the DET point-source recipe recorded in step 05')
    event=xp.inside(Path(ext_result['event']),root)
    if not event.is_file() or xp.sha(event)!=ext_result['event_sha256']:
        raise ValueError('Extracted event file has changed')
    return locals()


def check(root,obs,wf,dest,cfg,execute,result):
    from . import xtend_pipeline as xp
    p=plan(root,obs,wf,cfg)
    e=p['ext_result'];r=p['rsp_result'];m=p['metrics'];src=p['src'];bgd=p['bgd']
    result.update(instrument='XTEND',obsid=cfg['obsid'],
        inputs={key:{'path':str(path),'sha256':xp.sha(path)} for key,path in p['files'].items()},
        fit_band_keV=m['energy_keV'],metrics=m,exposure_map=p['exposure'],
        region_policy=e.get('region_policy'),
        science_validation='manual_review_pending',
        manual_review_required=True)
    rows=[
        ('Observation / spectra','pass',f"ObsID {cfg['obsid']} source {src['meta']['counts']:.0f} counts; background {bgd['meta']['counts']:.0f} counts"),
        ('Source/background GTI','pass',f"same {len(src['gti'])} intervals, {src['meta']['exposure_seconds']/1000:.1f} ks"),
        ('DET WMAP','pass',f"source {src['wmap_pixels']} pixels; background {bgd['wmap_pixels']} pixels"),
        ('RMF/ARF grid','pass',f"matching energy grids; positive ARF over {m['arf_positive_fraction']:.1%} of fit band"),
        ('Exposure map','review' if p['exposure']['nonfinite_pixels'] else 'pass',
            f"{p['exposure']['positive_pixels']} positive pixels; {p['exposure']['nonfinite_pixels']} nonfinite pixels; maximum {p['exposure']['max_seconds']:.1f} s"),
        ('BACKSCAL and polygon ratio','review' if p['difference']>.2 else 'pass',
            f"BACKSCAL ratio {p['ratio']:.4g}; polygon ratio {p['area_ratio']:.4g}; discrepancy {p['difference']:.1%}"),
        ('Background in fit band','review',f"source {m['source_counts']:.0f}, scaled background {m['background_counts_scaled']:.0f} "
            f"({(m['background_fraction_of_source'] or 0):.1%} of source); {m['empty_background_channels']} empty background channels"),
        ('Pile-up and PSF core','review','Not measured by this step. Inspect grade/brightness/core profile and consider a core-excluded extraction.'),
        ('Background contamination','review','Inspect background DET region and line-like structures; count ratio alone does not certify source-free background.'),
        ('Calibration and anomalous pixels','review','Inspect TTWOF and xtdpixclip status; pixgtifile='+str(r.get('pixgtifile','unrecorded'))),
        ('Geometry and point-source assumption','review','Check region/window/chip, target coordinates and ARF; policy='+str(e.get('region_policy','unknown'))),
    ]
    result['checks']=[{'item':k,'status':status,'detail':detail} for k,status,detail in rows]
    print('Xtend prefit QC:',len(rows),'checks;',sum(s=='review' for _,s,_ in rows),'require review',flush=True)
    if not execute:return
    out=dest/'output';name=p['stem']+'_qlcheck'
    summary={'schema_version':1,'obsid':cfg['obsid'],'status':'automated_checks_passed',
             'science_validation':'manual_review_pending','metrics':m,'checks':result['checks'],
             'dependencies':{'04':p['ext'].name,'05':p['rsp'].name}}
    (out/(name+'.json')).write_text(json.dumps(summary,indent=2,allow_nan=False))
    page=out/(name+'.html')
    links=[('Step 04 DET review',p['ext']/'output'/(p['stem']+'_region_review.pdf')),
           ('Step 05 spectrum comparison',p['rsp']/'output'/(p['stem']+'_spec_compare.pdf'))]
    xp.w.page(page, 'Xtend quality check | '+cfg['obsid'],
        '<p><strong>Automated FITS/response checks passed. Science review is pending.</strong></p>'+
        xp.w.table(['Item','Status','Evidence'],[[xp.w.esc(k),
            '<span style="color:'+('#166534' if status=='pass' else '#92400e')+'">'+xp.w.esc(status)+'</span>',
            xp.w.esc(detail)] for k,status,detail in rows])+
        '<p>'+ ' | '.join(xp.w.link(page,path,label) for label,path in links if path.is_file()) +'</p>'+
        '<p>Review pile-up, background sources, pixel anomalies, extraction geometry and model residuals before scientific use.</p>')
    result['report']={'html':page.name,'json':name+'.json'}
