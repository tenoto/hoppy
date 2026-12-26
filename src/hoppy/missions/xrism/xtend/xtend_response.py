"""Xtend step 05: RMF, exposure map, point-source ARF, linked PI and QC plot.

Uses the step-04 DET source polygon and its unmodified source/background PI.
The ARF represents a point source at the configured ICRS position; science
validation (including pile-up and background) remains the observer's decision.
"""
import math
from pathlib import Path
import re
import shutil

import numpy as np
from astropy.io import fits

from . import xtend_auto_bounds as ab


def _unique(paths, label):
    paths = sorted(set(p.resolve() for p in paths if p.is_file()))
    if len(paths) != 1:
        raise ValueError(f'Expected exactly one {label}, found {len(paths)}: {paths}')
    return paths[0]


def _system_par(name, info):
    return _unique([Path(p)/(name+'.par') for p in info['system_pfiles']], name+'.par')


def _params(name, pairs, info):
    from . import xtend_pipeline as xp
    defaults = xp.pars(_system_par(name, info))
    missing = set(pairs) - set(defaults)
    if missing: raise ValueError(f'{name} installed .par lacks {sorted(missing)}')
    return defaults


def _validate_pha(path, obsid):
    with fits.open(path, memmap=False) as hd:
        hd.verify('exception')
        h=hd['SPECTRUM'].header
        if str(h.get('OBS_ID','')).strip()!=obsid or str(h.get('INSTRUME','')).upper()!='XTEND':
            raise ValueError(f'Incorrect spectrum observation or instrument: {path}')
        if hd[0].data is None or hd[0].data.ndim!=2 or hd[0].header.get('CTYPE1')!='DETX' or hd[0].header.get('CTYPE2')!='DETY':
            raise ValueError(f'xtdrmf requires a DET WMAP in the primary HDU: {path}')
        data=hd['SPECTRUM'].data
        if data is None or not {'CHANNEL','COUNTS'}<=set(data.names):raise ValueError(f'Invalid PI spectrum: {path}')
        counts=np.asarray(data['COUNTS'],dtype=float)
        if not np.isfinite(counts).all() or (counts<0).any():raise ValueError(f'Invalid spectral counts: {path}')
        exp=float(h.get('EXPOSURE',0));back=float(h.get('BACKSCAL',0))
        if not math.isfinite(exp*back) or min(exp,back)<=0:raise ValueError(f'Invalid exposure/BACKSCAL: {path}')
        return {'sha256':None,'counts':float(counts.sum()),'exposure_seconds':exp,'backscal':back,
                'date_obs':h.get('DATE-OBS','unknown'),'channels':int(len(counts))}


def plan(root,obs,wf,cfg):
    from . import xtend_pipeline as xp
    from ..resolve import reprocess as rp
    rep=xp.dependency(obs,wf,'01'); ext=xp.dependency(obs,wf,'04')
    rec=xp.w.read(ext/'results.yaml')
    stem=Path(rec.get('event','')).name.removesuffix('.gz').removesuffix('_cl.evt')
    if not re.fullmatch(r'xa'+re.escape(cfg['obsid'])+r'xtd_p\d+',stem):raise ValueError('Incorrect adopted step-04 event')
    event=xp.inside(rep/'output'/(stem+'_cl.evt'),rep)
    if not event.is_file() and (rep/'output'/(stem+'_cl.evt.gz')).is_file():event=xp.inside(rep/'output'/(stem+'_cl.evt.gz'),rep)
    if not event.is_file() or xp.sha(event)!=rec.get('event_sha256'):raise ValueError('Step-04 source event has changed')
    src=xp.inside(ext/'output'/(stem+'_src.pi'),ext);bgd=xp.inside(ext/'output'/(stem+'_bgd.pi'),ext)
    region=xp.inside(ext/'output'/(stem+'_src_det.reg'),ext)
    if not region.is_file() or not region.read_text().startswith('# DS9 region; XSELECT set image det;'):
        raise ValueError('Source DET region missing or unexpected')
    if not rec.get('products') or set(rec['products'])!={'src','bgd'}:raise ValueError('No adopted source/background spectra')
    details={k:_validate_pha(p,cfg['obsid']) for k,p in (('src',src),('bgd',bgd))}
    for k,p in (('src',src),('bgd',bgd)):
        if p.name!=rec['products'][k]['spec']['file'] or xp.sha(p)!=rec['products'][k]['spec']['sha256']:
            raise ValueError(f'Step-04 {k} PI has changed')
        details[k]['sha256']=xp.sha(p)
    badimg=ab.find_badimg(root,rep,cfg['obsid'],stem)
    if xp.sha(badimg)!=rec.get('badimg',{}).get('sha256'):
        raise ValueError('Step-04 bad pixel image has changed')
    from hoppy.config.project import observation_archive
    archive=observation_archive(root,cfg['obsid'])
    ehk=_unique(archive.glob('auxil/**/xa'+cfg['obsid']+'.ehk*'),'observation EHK')
    if not (ehk.name.endswith('.ehk') or ehk.name.endswith('.ehk.gz')):raise ValueError('Unexpected EHK extension')
    settings=cfg.get('response',{})
    if settings and not isinstance(settings,dict):raise ValueError('response must be a mapping')
    photon=settings.get('numphoton',600000);seed=settings.get('seed',7)
    if type(photon) is not int or photon<10000 or photon>10000000:raise ValueError('numphoton must be 10000..10000000')
    if type(seed) is not int or seed<1:raise ValueError('seed must be positive integer')
    _,info,_,_=rp.environment()
    executables={key:shutil.which(key) for key in ('xtdrmf','xaexpmap','xaarfgen')}
    if not all(executables.values()):raise RuntimeError('Missing Xtend response tools; initialize HEASoft')
    return locals()


def _verify_rmf(rmf, nchan):
    with fits.open(rmf,memmap=False) as hd:
        hd.verify('exception')
        eb=hd['EBOUNDS'].data
        if eb is None or len(eb)!=nchan or not {'CHANNEL','E_MIN','E_MAX'}<=set(eb.names):
            raise ValueError('RMF EBOUNDS do not match spectrum channels')
        lo=np.asarray(eb['E_MIN'],dtype=float);hi=np.asarray(eb['E_MAX'],dtype=float)
        if not np.isfinite(lo+hi).all() or not (hi>lo).all() or not (np.diff(lo)>=0).all():
            raise ValueError('RMF EBOUNDS invalid')
        matrix=hd['MATRIX'].data
        if matrix is None or not len(matrix):raise ValueError('RMF lacks MATRIX')
        return lo,hi


def _verify_arf(arf, rmf):
    with fits.open(arf,memmap=False) as hd, fits.open(rmf,memmap=False) as rh:
        hd.verify('exception')
        ar=hd['SPECRESP'].data; mat=rh['MATRIX'].data
        if ar is None or len(ar)!=len(mat) or not {'ENERG_LO','ENERG_HI','SPECRESP'}<=set(ar.names):
            raise ValueError('ARF grid differs from RMF MATRIX')
        area=np.asarray(ar['SPECRESP'],dtype=float)
        if not np.isfinite(area).all() or not (area>0).any() or (area<0).any():
            raise ValueError('ARF effective area invalid')
        for col in ('ENERG_LO','ENERG_HI'):
            if not np.allclose(ar[col],mat[col],rtol=1e-4,atol=1e-5):
                raise ValueError(f'ARF {col} differs from RMF grid')
        return {'energy_bins':int(len(ar)),'positive_area_bins':int(np.count_nonzero(area))}


def _link_spectrum(source, target, **links):
    with fits.open(source,memmap=False) as hd:
        hd.verify('exception')
        for key,value in links.items():
            if Path(value).name!=value:raise ValueError('FITS links must use basenames')
            hd['SPECTRUM'].header[key]=value
        hd.writeto(target,checksum=True,output_verify='exception')
    with fits.open(target) as hd:
        for key,value in links.items():
            if hd['SPECTRUM'].header[key]!=value:raise ValueError(f'Spectrum link {key} not stored')


def plot_spectra(src,bgd,rmf,output,obsid,target,bin_channels=16):
    from matplotlib import pyplot as plt
    lo,hi=_verify_rmf(rmf,len(fits.getdata(src,'SPECTRUM')))
    with fits.open(src) as s, fits.open(bgd) as b:
        sh=s['SPECTRUM'].header;bh=b['SPECTRUM'].header
        if not np.array_equal(s['SPECTRUM'].data['CHANNEL'],b['SPECTRUM'].data['CHANNEL']):
            raise ValueError('Source and background PI channels differ')
        sc=np.asarray(s['SPECTRUM'].data['COUNTS'],dtype=float);bc=np.asarray(b['SPECTRUM'].data['COUNTS'],dtype=float)
        scale=float(sh['BACKSCAL']/bh['BACKSCAL']*sh['EXPOSURE']/bh['EXPOSURE'])
        exp=float(sh['EXPOSURE']);date=sh.get('DATE-OBS','unknown')
    if not 1<=bin_channels<=256:raise ValueError('Invalid display binning')
    n=len(sc)//bin_channels
    if not n:raise ValueError('No spectrum bins')
    r=lambda a:np.asarray(a[:n*bin_channels]).reshape(n,bin_channels)
    energy=(r(lo)[:,0]+r(hi)[:,-1])/2;width=r(hi)[:,-1]-r(lo)[:,0]
    raw=r(sc).sum(axis=1);bg=r(bc).sum(axis=1)*scale
    rate=raw/(exp*width);back=bg/(exp*width);net=rate-back
    err=np.sqrt(raw+scale**2*r(bc).sum(axis=1))/(exp*width)
    m=(energy>=.5)&(energy<=12)
    fig,(ax,bot)=plt.subplots(2,1,sharex=True,figsize=(10,7),gridspec_kw={'height_ratios':[3,1.25],'hspace':.04})
    try:
        ax.step(energy[m],rate[m],where='mid',color='0.25',lw=1,label='Source')
        ax.step(energy[m],back[m],where='mid',color='#2872a7',ls='--',lw=1,label='Background × BACKSCAL/exposure')
        ax.set_yscale('log');ax.set_ylabel('Count rate [s$^{-1}$ keV$^{-1}$]');ax.legend(fontsize=9)
        ax.set_title(f'{target} | ObsID {obsid} | XRISM/Xtend\nDATE-OBS {date[:19]}  ·  exposure {exp/1000:.1f} ks',loc='left')
        bot.errorbar(energy[m],net[m],yerr=err[m],fmt='.',color='#b54e32',ms=2,elinewidth=.35)
        bot.axhline(0,color='0.3',ls='--',lw=.8)
        bot.set_ylabel('Net rate [s$^{-1}$ keV$^{-1}$]');bot.set_xlabel('Energy [keV]')
        for a in (ax,bot):a.grid(alpha=.18)
        fig.text(.5,.015,'Display binning only; source/background PI files retain native channels. Science review pending.',ha='center',fontsize=8)
        fig.subplots_adjust(left=.13,right=.97,top=.88,bottom=.13)
        fig.savefig(output.with_suffix('.pdf'));fig.savefig(output.with_suffix('.png'),dpi=160)
    finally:plt.close(fig)
    return {'pdf':output.with_suffix('.pdf').name,'png':output.with_suffix('.png').name,
            'display_bin_channels':bin_channels,'background_counts_scale':scale,'native_channels':len(sc)}


def response(root,obs,wf,dest,cfg,execute,result):
    from . import xtend_pipeline as xp
    p=plan(root,obs,wf,cfg);stem=p['stem'];info=p['info']
    out=dest/'output';work=dest/'work'
    names={k:stem+'_'+k for k in ('src','bgd')}
    rmf=out/(names['src']+'.rmf');expo=out/(stem+'.expo');arf=out/(names['src']+'.arf')
    result.update(inputs={k:{'file':str(v),'sha256':xp.sha(v)} for k,v in
                   [('src',p['src']),('bgd',p['bgd']),('event',p['event']),('badimg',p['badimg']),('ehk',p['ehk']),('region',p['region'])]},
                  source=p['cfg']['source'],response_model='POINT',region_coordinate='DET',
                  pixgtifile='NONE; no xtdpixclip .fpix adopted',
                  science_validation='pending: verify target position, chip/window, pile-up, ARF, source-free background',
                  tools=p['executables'],system_parameters={},products={})
    rmf_args=dict(infile=str(p['src']),outfile=str(rmf),rmfparam='CALDB',clobber='no',
                  logfile=str(dest/'logs/xtdrmf.task.log'))
    exp_args=dict(ehkfile=str(p['ehk']),gtifile=str(p['event']),instrume='XTEND',
                  badimgfile=str(p['badimg']),pixgtifile='NONE',outfile=str(expo),
                  outmaptype='EXPOSURE',delta=20.0,numphi=1,clobber='no',logfile=str(dest/'logs/xaexpmap.task.log'))
    arf_args=dict(xrtevtfile=str(work/(stem+'_raytrace.fits')),
                  source_ra=p['cfg']['source']['ra_deg'],source_dec=p['cfg']['source']['dec_deg'],
                  telescop='XRISM',instrume='XTEND',emapfile=str(expo),regmode='DET',regionfile=str(p['region']),
                  sourcetype='POINT',rmffile=str(rmf),erange='0.3 15.0 0 0',outfile=str(arf),
                  numphoton=p['photon'],minphoton=100,seed=p['seed'],imgfile='NONE',
                  teldeffile='CALDB',qefile='CALDB',contamifile='CALDB',obffile='CALDB',fwfile='CALDB',
                  gatevalvefile='CALDB',onaxisffile='CALDB',onaxiscfile='CALDB',mirrorfile='CALDB',
                  obstructfile='CALDB',frontreffile='CALDB',backreffile='CALDB',pcolreffile='CALDB',
                  scatterfile='CALDB',clobber='no',logfile=str(dest/'logs/xaarfgen.task.log'))
    for name,args in [('xtdrmf',rmf_args),('xaexpmap',exp_args),('xaarfgen',arf_args)]:
        result['system_parameters'][name]=_params(name,args,info)
    if not execute:
        for name,args in [('xtdrmf',rmf_args),('xaexpmap',exp_args),('xaarfgen',arf_args)]:
            print(name,*(f'{k}={v}' for k,v in args.items()),flush=True)
        return
    env=xp.env_for(dest,info)
    for name,args in [('xtdrmf',rmf_args),('xaexpmap',exp_args),('xaarfgen',arf_args)]:
        xp.command(dest,name,[p['executables'][name]]+[f'{k}={v}' for k,v in args.items()],env,result,timeout=21600)
        target={'xtdrmf':rmf,'xaexpmap':expo,'xaarfgen':arf}[name]
        if not target.is_file() or not target.stat().st_size:raise RuntimeError(f'{name} did not produce {target}')
        with fits.open(target) as hd:hd.verify('exception')
        if name=='xtdrmf':_verify_rmf(rmf,p['details']['src']['channels'])
        if name=='xaarfgen':result['arf_verification']=_verify_arf(arf,rmf)
    linked_src=out/(names['src']+'_spec.pi');linked_bgd=out/(names['bgd']+'_spec.pi')
    _link_spectrum(p['bgd'],linked_bgd)
    _link_spectrum(p['src'],linked_src,RESPFILE=rmf.name,ANCRFILE=arf.name,BACKFILE=linked_bgd.name)
    result['spectrum_plot']=plot_spectra(linked_src,linked_bgd,rmf,out/(stem+'_spec_compare'),
                                        cfg['obsid'],cfg['target'],p['settings'].get('plot_bin_channels',16))
    result['products']={k:{'file':v.name,'sha256':xp.sha(v)} for k,v in
                        [('source_spectrum',linked_src),('background_spectrum',linked_bgd),('rmf',rmf),('arf',arf),('exposure_map',expo)]}
    (out/'REVIEW.txt').write_text('POINT-source ARF from the step-04 DET region.\n'
        'Inspect the region, WMAP, background, pile-up, target coordinates, exposure map, RMF/ARF and logs.\n'
        'The source PI links BACKFILE/RESPFILE/ANCRFILE to the files in this directory.\n'
        'The spectral plot is for quality control; science validation is pending.\n')
