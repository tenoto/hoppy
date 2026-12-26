"""Recorded Resolve workflow. Legacy commands remain available."""
import argparse
from pathlib import Path
import os
import shutil
import sys
import traceback
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from hoppy.execution import workflow as w
from hoppy.config.project import observation_archive
from . import reprocess,screen_diagnostics_multi,screen_events,science_products as sp


def position(root, response):
    ra, dec = response['source_ra_deg'], response['source_dec_deg']
    if ra is not None and dec is not None:
        return float(ra), float(dec), 'Explicit ICRS values in pipeline_vela.yaml'
    obsid = '201131010'
    archive = observation_archive(root, obsid)
    for path in sorted(archive.rglob('*p0px1000_cl.evt*')) + sorted(archive.rglob('*p0px1000_uf.evt*')):
        with fits.open(path) as hdus:
            hdr = hdus[0].header.copy()
            hdr.extend(hdus['EVENTS'].header, update=True)
            if str(hdr.get('OBS_ID')) != obsid:
                continue
            if hdr.get('RADECSYS', hdr.get('RADESYS','ICRS')).strip().upper() not in ('ICRS','FK5'):
                continue
            for pair in [('RA_OBJ','DEC_OBJ'),('RA_TARG','DEC_TARG')]:
                try:
                    ra, dec = (float(hdr[k]) for k in pair)
                except (TypeError, ValueError, KeyError):
                    continue
                if 134 < ra < 137 and -42 < dec < -39:
                    return ra, dec, f'{path} EVENTS/PRIMARY {pair}'
    coord = SkyCoord.from_name('Vela X-1').icrs
    return float(coord.ra.deg), float(coord.dec.deg), 'CDS Sesame: Vela X-1 (ICRS)'


def config(path):
    cfg=w.read(path)
    if cfg.get('obsid')=='201131010':
        r=cfg['response']
        ra,dec,ref=position(Path(path).resolve().parent,r)
        r.update(source_ra_deg=ra,source_dec_deg=dec,position_reference=ref)
    # Reuse existing scientific recipe validation without legacy directory names.
    sp.validate_config({**cfg,'run_id':'flat','selection_id':'flat'})
    known={'201131010':'Vela X-1','000145000':'3C273','300057020':'Vela X-1'}
    if cfg.get('target') != known.get(cfg['obsid']):raise ValueError('Target / ObsID mismatch')
    if cfg.get('psp_policy')!='evaluate_only':raise ValueError('PSP application requires a separately reviewed recipe')
    return cfg


def caldb_check():
    """Check locally indexed usable RMF parameter files, not a guessed version."""
    root=Path(os.environ.get('CALDB','/nonexistent'))
    index=root/'data/xrism/resolve/caldb.indx'
    if not index.is_file():raise FileNotFoundError(index)
    found=[];missing=[]
    with fits.open(index) as hdus:
        for h in hdus:
            if not hasattr(h,'columns') or not {'CAL_FILE','CAL_DIR','CAL_QUAL'}<=set(h.columns.names):continue
            for row in h.data:
                name=str(row['CAL_FILE']).strip()
                if 'rmfparam' not in name.lower() or int(row['CAL_QUAL'])!=0:continue
                path=root/str(row['CAL_DIR']).strip()/name
                if not path.exists() and Path(str(path)+'.gz').exists():path=Path(str(path)+'.gz')
                if not path.is_file():missing.append(str(path));continue
                with fits.open(path) as f:
                    if 'GAUSFWHM1' not in f:raise ValueError(f'Unexpected RMF calibration structure: {path}')
                found.append(str(path))
    if missing:raise FileNotFoundError('CALDB index references missing RMF files:\n'+'\n'.join(sorted(set(missing))))
    if not found:raise ValueError('No usable RMF parameter entries in Resolve CALDB index')
    print('Indexed RMF parameter files: present/readable',flush=True)
    return {'index':str(index),'index_sha256':sp.sha(index),'rmf_files':sorted(set(found)),
            'scope':'Local index/file consistency only; not proof that CALDB is the newest remote release.'}


def context(root,obs,wf):
    selection=obs/w.adopted(wf,'03')['directory'];s=w.read(selection/'step.yaml')
    if s.get('status')!='complete' or s.get('input_hashes_unchanged') is not True:raise ValueError('Selection is not verified complete')
    ctx={}
    for key,name in [('all','05_pixels_allgrades'),('hp','06_pixels_hp')]:
        rec=s['products'][name];p=sp.inside(selection/rec['path'],root)
        if sp.sha(p)!=rec['sha256']:raise ValueError('Selected event checksum mismatch')
        d,h,g=sp.load_events(p,wf['obsid']);ctx[key]=p;ctx[key+'_data']=d
        if np.any(np.isin(d['PIXEL'],[12,27])) or np.any((d['PIXEL']<0)|(d['PIXEL']>35)) or np.any((d['ITYPE']<0)|(d['ITYPE']>4)):raise ValueError('Pixel/grade mismatch')
        if np.any(np.diff(d['TIME'])<0) or not np.all(sp.in_gti(d['TIME'],g)):raise ValueError('Invalid event times')
        if key=='all':ctx.update(header=h,gti=g)
        else:
            if np.any(d['ITYPE']!=0) or g!=ctx['gti']:raise ValueError('Hp GTI/grade mismatch')
            for col in ('TIME','PI','PIXEL'):np.testing.assert_equal(d[col],ctx['all_data'][col][ctx['all_data']['ITYPE']==0])
    rep=obs/w.adopted(wf,'01')['directory'];out=rep/'output'
    ctx['ehk']=sp.unique_file(out,f'xa{wf["obsid"]}.ehk*')
    ctx['pixgti']=sp.unique_file(out,f'xa{wf["obsid"]}rsl_px1000_exp.gti*')
    return ctx,rep


def verify_step(obs,entry):
    path=obs/entry['directory'];s=w.read(path/'step.yaml')
    if s.get('status')!='complete':raise ValueError(f'Not complete: {path}')
    for rel,expected in s.get('output_hashes',{}).items():
        f=path/rel
        if not f.is_file() or sp.sha(f)!=expected:raise ValueError(f'Output changed/missing: {f}')


def dispatch(root,obs,wf,cfg,num,dest,execute):
    dependencies={k:w.adopted(wf,k)['directory'] for k in w.DEPS[num]}
    for key in dependencies:verify_step(obs,wf['adopted'][key])
    mode='--execute' if execute else '--dry-run'
    if num=='01':
        caldb_check()
        return reprocess.reprocess(root,cfg['obsid'],root/cfg['reprocess_settings'],execute,dest.name,destination=dest)
    common=['--project-root',str(root),'--obsid',cfg['obsid'],'--run-id',w.adopted(wf,'01')['directory'],'--flat','--destination',str(dest),mode]
    if num=='02':
        code=screen_diagnostics_multi.main(common+['--lcbin',str(cfg['lightcurve']['bin_seconds'])])
        if code:raise RuntimeError('Diagnostics failed')
        return
    if num=='03':
        code=screen_events.main(common+['--diagnostic-id',dependencies['02']])
        if code:raise RuntimeError('Selection failed')
        return
    if num=='07':
        from .pipeline_fit import run_fit,probe
        python=probe(cfg['fit'])
        if execute:return run_fit(dest,obs/dependencies['05'],cfg,python)
        print('07 fit: PyXspec available; input responses verified.');return
    ctx,rep=context(root,obs,wf)
    default_ref={'201131010':'vela_reference','000145000':'3c273_reference',
                 '300057020':'300057020_reference'}[cfg['obsid']]
    reference=root/'scripts'/cfg.get('reference_dir',default_ref)
    if root not in reference.resolve().parents:raise ValueError('Reference directory escapes project')
    if num=='05b':
        from .resolve_nxb import extract
        return extract(root,dest,ctx,cfg,obs/dependencies['04']/'output/hp.pi',execute)
    names={'04':['extractor','ftverify'],'05':['ftselect','rslmkrmf','xaexpmap','xaarfgen','ftverify'],'06':[]}[num]
    tools,dirs=sp.toolchain(names)
    if num=='05':
        caldb_check()
        if shutil.disk_usage(root).free<10*1024**3:raise RuntimeError('Response work requires at least 10 GiB free')
        for tool,pars in [('rslmkrmf',sp.rmf_parameters(cfg)),('xaexpmap',sp.exp_parameters(cfg)),('xaarfgen',sp.arf_parameters(cfg,''))]:
            missing=set(pars)-tools[tool]['defaults'].keys()
            if missing:raise ValueError(f'{tool} lacks {missing}')
    if num=='04':
        missing=set(sp.extractor_params())-tools['extractor']['defaults'].keys()
        if missing:raise ValueError(f'extractor lacks {missing}')
    for name in ({'04':[],'05':['pixels.reg'],'06':['quality_review.yaml','sources.yaml']}[num]):
        if not (reference/name).is_file():raise FileNotFoundError(reference/name)
    if not execute:print(num,'preflight passed; no products created.');return
    if num=='04':return sp.extraction(obs,dest.name,ctx,cfg,tools,dirs,destination=dest)
    if num=='05':return sp.responses(obs,dest.name,ctx,cfg,tools,dirs,obs/dependencies['04'],reference,destination=dest)
    if num=='06':return sp.quality(obs,dest.name,ctx,cfg,tools,dirs,reference,destination=dest,reprocess_dir=rep)


def run_step(root,obs,wf,cfg,num,execute):
    dest=w.allocate(obs,num)
    if not execute:return dispatch(root,obs,wf,cfg,num,dest,False)
    (root/'analysis/xrism'/cfg['obsid']/'resolve').mkdir(parents=True,exist_ok=True)
    deps={k:w.adopted(wf,k)['directory'] for k in w.DEPS[num]}
    attempt={'step':num,'directory':dest.name,'status':'running','started_at':w.now(),'dependencies':deps}
    wf['attempts'].append(attempt);wf['updated_at']=w.now();w.save(obs/'workflow.yaml',wf);w.render(root)
    error=None
    try:
        dispatch(root,obs,wf,cfg,num,dest,True)
        state=w.read(dest/'step.yaml')
        if state.get('status')!='complete':raise RuntimeError(f'{num}: engine did not validate completion')
    except BaseException as exc:
        error=exc
        dest.mkdir(parents=True,exist_ok=True)
        (dest/'logs').mkdir(exist_ok=True)
        (dest/'logs/wrapper_error.log').write_text(traceback.format_exc())
    finally:
        for sub in ('output','logs','pfiles','work'):(dest/sub).mkdir(parents=True,exist_ok=True)
        state=w.read(dest/'step.yaml') if (dest/'step.yaml').exists() else {}
        state.update(w.observation_metadata(root,cfg['obsid'],'RESOLVE'))
        state.update(schema_version=2,obsid=cfg['obsid'],target=cfg['target'],step=num,directory=dest.name,
            dependencies=deps,started_at=attempt['started_at'],finished_at=w.now(),science_validation='pending',
            status=('interrupted' if isinstance(error,KeyboardInterrupt) else 'failed') if error else 'complete')
        if error:state['error']=str(error) or type(error).__name__
        # Capture all products used by subsequent steps; relative keys survive migration.
        from .compact_records import compact
        w.save(dest/'pipeline_config.yaml',cfg)
        compact(dest)
        if not error:
            try:state['output_hashes']={p.relative_to(dest).as_posix():sp.sha(p) for p in (dest/'output').rglob('*') if p.is_file()}
            except Exception as exc:error=exc;state.update(status='failed',error=str(exc))
        w.save(dest/'step.yaml',state)
        attempt.update(status=state['status'],finished_at=state['finished_at'])
        if error:attempt['error']=state['error']
        else:wf['adopted'][num]={'directory':dest.name,'dependencies':deps}
        wf['updated_at']=w.now();w.save(obs/'workflow.yaml',wf);w.step_page(dest,state);w.render(root)
    if error:raise error
    print('Completed:',dest/'index.html',flush=True)


def reset(root,cfg,execute):
    obs=root/'process/xrism'/cfg['obsid']/'resolve'
    # Complete 01 dry-run first, including archive integrity and indexed RMF files.
    wf=w.fresh(cfg['obsid'],cfg['target'])
    dispatch(root,obs,wf,cfg,'01',w.allocate(obs,'01'),False)
    print('Reset target ONLY:',obs)
    if not execute:print('No deletion. Use --reset --execute to remove this ObsID process tree.');return
    if obs.is_symlink() or obs.resolve()!=root/'process/xrism'/cfg['obsid']/'resolve':raise ValueError('Reset target must be a real observation directory')
    if obs.exists():shutil.rmtree(obs)
    obs.mkdir(parents=True);w.save(obs/'workflow.yaml',wf);w.render(root)
    print('Reset complete. Archive and other ObsIDs preserved.')


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root',type=Path,required=True);p.add_argument('--config',type=Path,required=True)
    action=p.add_mutually_exclusive_group();action.add_argument('--step',choices=list(w.STEPS)+['all'],default='01');action.add_argument('--reset',action='store_true');action.add_argument('--refresh',action='store_true')
    mode=p.add_mutually_exclusive_group();mode.add_argument('--execute',action='store_true');mode.add_argument('--dry-run',action='store_true')
    args=p.parse_args(argv);root=args.project_root.expanduser().resolve();cfg=config(args.config)
    if not root.is_dir():raise FileNotFoundError(root)
    obs=root/'process/xrism'/cfg['obsid']/'resolve'
    with w.lock(root):
        if args.refresh:w.render(root);print(root/'process/index.html');return 0
        from hoppy.missions.xrism.register import ensure_observation
        prepared=ensure_observation(root,cfg['obsid'],scope='all',dry_run=not args.execute)
        if prepared.get('status')=='planned':
            print('Observation archive preparation planned; run --execute to acquire/register before processing.')
            return 0
        if args.reset:reset(root,cfg,args.execute);return 0
        wf=w.read(obs/'workflow.yaml') if (obs/'workflow.yaml').exists() else w.fresh(cfg['obsid'],cfg['target'])
        if args.execute:obs.mkdir(parents=True,exist_ok=True)
        if args.step=='all' and not args.execute:
            run_step(root,obs,wf,cfg,'01',False)
            from .pipeline_fit import probe
            probe(cfg['fit'])
            sp.toolchain(['extractor','ftverify','rslbratios','ftselect','ftchecksum','rslmkrmf','xaexpmap','xaarfgen'])
            print('Environment checks passed. Steps 02–07 require new outputs; each is validated before execution.');return 0
        for num in (list(w.STEPS) if args.step=='all' else [args.step]):run_step(root,obs,wf,cfg,num,args.execute)
    return 0

if __name__=='__main__':
    try:raise SystemExit(main())
    except (Exception,KeyboardInterrupt) as exc:print('ERROR:',str(exc) or type(exc).__name__,file=sys.stderr);raise SystemExit(1)
