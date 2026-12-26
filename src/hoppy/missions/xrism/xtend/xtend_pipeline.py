"""Xtend 01--07: extraction, responses, quality review, and fit.

Region candidates are NOT approved extraction regions. No science extraction
is run until the user has reviewed window boundaries, pile-up and other sources.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import traceback

import numpy as np
import yaml
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from hoppy.execution import workflow as w
from hoppy.config.project import observation_archive, observation_record
from . import xtend_regions as dr

STEPS = {'01': 'reprocess', '02': 'image', '03': 'region', '04':'extract', '05':'response', '06':'qlcheck', '07':'fit'}
DEPS = {'01': [], '02': ['01'], '03': ['01', '02'], '04':['01','02','03'], '05':['01','04'], '06':['01','04','05'], '07':['05','06']}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''): h.update(block)
    return h.hexdigest()


def inside(path, root):
    path = Path(path).resolve()
    if not path.is_relative_to(Path(root).resolve()): raise ValueError(f'Path escapes root: {path}')
    return path


def read_config(path):
    c = w.read(path)
    if not re.fullmatch(r'\d{9}', str(c.get('obsid', ''))): raise ValueError('obsid must be a quoted 9-digit string')
    if not isinstance(c.get('target'), str) or not c['target']: raise ValueError('target required')
    dr.options(c)
    s = c['source']
    if not (0 <= s['ra_deg'] < 360 and -90 <= s['dec_deg'] <= 90): raise ValueError('Invalid source coordinates')
    if c.get('image_pi') != [83, 1665]: raise ValueError('image PI recipe is 83..1665 (nominal 0.5--10 keV)')
    if not isinstance(c['image_bin'], int) or not 1 <= c['image_bin'] <= 16: raise ValueError('image_bin must be 1..16')
    return c


def pars(path):
    with Path(path).open() as f:
        return {r[0].strip(): r[3].strip().strip('"') for r in csv.reader(f, skipinitialspace=True)
                if len(r) >= 4 and r[0].strip() and not r[0].lstrip().startswith('#')}


def check_archive(source, obsid, manifest):
    m = w.read(manifest)
    if m.get('status') != 'complete' or str(m.get('obsid')) != obsid: raise ValueError('Completed download manifest required')
    rows = m.get('files', [])
    if not rows: raise ValueError('Empty download manifest')
    names = set()
    for r in rows:
        p = inside(source/r['path'], source)
        if r['path'] in names or (source/r['path']).is_symlink(): raise ValueError('Duplicate/symlink archive member')
        names.add(r['path'])
        if r.get('status') != 'complete' or not p.is_file() or p.stat().st_size != r['size'] or sha(p) != r['sha256']:
            raise ValueError(f'Archive integrity failure: {p}')
    actual = {p.relative_to(source).as_posix() for p in source.rglob('*') if p.is_file() and '.hoppy' not in p.relative_to(source).parts}
    if names != actual: raise ValueError('Archive has missing or untracked files')
    if not list((source/'xtend/event_uf').glob('*_uf.evt*')) or not (source/'auxil').is_dir():
        raise ValueError('Xtend event_uf / auxil missing; download Xtend data first')
    return {'manifest_sha256': sha(manifest), 'files': len(rows), 'bytes': sum(r['size'] for r in rows)}


def event_info(path, obsid):
    with fits.open(path, memmap=False) as hd:
        hd.verify('exception')
        h = hd[0].header.copy(); h.update(hd['EVENTS'].header)
        if str(h.get('OBS_ID', '')).strip() != obsid or str(h.get('INSTRUME', '')).strip().upper() != 'XTEND':
            raise ValueError(f'Wrong OBS_ID/INSTRUME: {path}')
        cols = set(hd['EVENTS'].columns.names)
        if not {'TIME', 'PI', 'X', 'Y', 'CCD_ID'} <= cols: raise ValueError(f'Missing Xtend columns: {path}')
        g = [x for x in hd if hasattr(x, 'columns') and {'START', 'STOP'} <= set(x.columns.names)]
        if not g: raise ValueError(f'Missing GTI: {path}')
        for x in g:
            if np.any(~np.isfinite(x.data['START'])) or np.any(~np.isfinite(x.data['STOP'])) or np.any(x.data['STOP'] < x.data['START']):
                raise ValueError('Invalid GTI')
        return {'file': path.name, 'events': len(hd['EVENTS'].data),
                'ccd_ids': [int(v) for v in np.unique(hd['EVENTS'].data['CCD_ID'])],
                'keywords': {k: h[k] for k in ('OBS_ID','INSTRUME','DATAMODE','DATACLAS','OBS_MODE','WINDOW1','WIN_ST','WIN_SIZ','TIMEDEL','EXPOSURE','DATE-OBS','DATE-END') if k in h},
                'sha256': sha(path)}


def env_for(dest, info):
    env = os.environ.copy()
    env.update(PFILES=str(dest/'pfiles')+';'+':'.join(info['system_pfiles']), HEADASNOQUERY='1', HEADASPROMPT='/dev/null')
    return env


def command(dest, name, argv, env, result, cwd=None, stdin=None, timeout=None):
    record = {'name': name, 'argv': list(argv), 'cwd': str(cwd or dest/'work')}
    if stdin is not None: record['stdin'] = stdin
    result.setdefault('commands', []).append(record)
    w.save(dest/'results.yaml', result)
    print('Running:', name, flush=True)
    with (dest/'logs'/f'{name}.stdout.log').open('w') as out, (dest/'logs'/f'{name}.stderr.log').open('w') as err:
        p = subprocess.run(argv, cwd=cwd or dest/'work', env=env, input=stdin, text=True, stdout=out, stderr=err, timeout=timeout)
    record['returncode'] = p.returncode
    w.save(dest/'results.yaml', result)
    if p.returncode: raise RuntimeError(f'{name} exited {p.returncode}; see logs')


def image_script(filename, pi, image_bin, output):
    # Input/output names are local safe basenames, not long absolute tool paths.
    for s in (filename, output):
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', s): raise ValueError('Unsafe XSELECT filename')
    return '\n'.join(['hoppy', 'read events', '.', filename, 'yes', 'set image sky',
                      f'set xybinsize {image_bin}', f'filter pha_cutoff {pi[0]} {pi[1]}',
                      'extract image', f'save image {output}', 'exit', 'no', ''])


def image_data(path):
    with fits.open(path) as hd:
        h = next((x for x in hd if x.data is not None and x.data.ndim == 2), None)
        if h is None: raise ValueError(f'No image: {path}')
        a = np.asarray(h.data, dtype=float); wc = WCS(h.header).celestial
        if not wc.has_celestial or not np.all(np.isfinite(a)) or np.any(a < 0): raise ValueError('Invalid image/WCS')
        if a.sum() <= 0: raise ValueError('Image has zero counts')
        return a, wc


def plot_image(image, output, title, regions=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    a, wc = image_data(image)
    fig = plt.figure(figsize=(9,8)); ax = fig.add_subplot(111, projection=wc)
    im = ax.imshow(np.ma.masked_less_equal(a, 0), origin='lower', cmap='magma', norm=LogNorm(vmin=1, vmax=max(2, float(a.max()))))
    fig.colorbar(im, ax=ax, label='Counts / image pixel', pad=.03)
    for region in regions or []:
        coord = SkyCoord(region['ra_deg']*u.deg, region['dec_deg']*u.deg)
        ring = coord.directional_offset_by(np.linspace(0,360,181)*u.deg, region['radius_arcmin']*u.arcmin)
        ax.plot(ring.ra.deg, ring.dec.deg, transform=ax.get_transform('icrs'), color=region['color'], lw=1.3, label=region['name'])
    # Candidate circles outside the image must not expand the displayed footprint.
    ax.set_xlim(-.5, a.shape[1]-.5); ax.set_ylim(-.5, a.shape[0]-.5)
    if regions: ax.legend(loc='upper right', fontsize=8)
    ax.set_xlabel('Right ascension'); ax.set_ylabel('Declination'); ax.set_title(title, fontsize=10)
    for ext in ('.png','.pdf'): fig.savefig(output.with_suffix(ext), bbox_inches='tight', dpi=150)
    plt.close(fig)


def candidates(cfg):
    s = cfg['source']; c = SkyCoord(s['ra_deg']*u.deg, s['dec_deg']*u.deg)
    rows = [{'name':'src_candidate', 'ra_deg':s['ra_deg'], 'dec_deg':s['dec_deg'], 'radius_arcmin':s['radius_arcmin'], 'color':'lime'}]
    for direction, angle in [('N',0),('E',90),('S',180),('W',270)]:
        b = c.directional_offset_by(angle*u.deg, s['background_offset_arcmin']*u.arcmin)
        rows.append({'name':f'bgd_candidate_{direction}', 'ra_deg':float(b.ra.deg), 'dec_deg':float(b.dec.deg), 'radius_arcmin':s['background_radius_arcmin'], 'color':'cyan'})
    return rows


def reprocess(root, dest, cfg, execute, result):
    from ..resolve import reprocess as rp
    source = observation_archive(root,cfg['obsid'])
    metadata=observation_record(root,cfg['obsid'])
    manifest=metadata/'download.yaml'
    with rp.input_lock(metadata):
        check = check_archive(source, cfg['obsid'],manifest)
        _, info, par, _ = rp.environment()
        index = Path(os.environ['CALDB'])/'data/xrism/xtend/caldb.indx'
        if not index.is_file(): raise FileNotFoundError(index)
        info['xtend_caldb_index_sha256'] = sha(index)
        params = dict(indir=str(source), outdir=str(dest/'output'), steminputs='xa'+cfg['obsid'], stemoutputs='DEFAULT',
                      instrument='XTEND', entry_stage=1, exit_stage=2, create_ehkmkf='no', calc_pointing='yes', calc_optaxis='yes',
                      verify_input='yes', clobber='no', history='yes', cleanup='yes', chatter=2, logfile=str(dest/'logs/xapipeline.log'))
        defaults = pars(par)
        if set(params)-defaults.keys(): raise ValueError('xapipeline parameter mismatch: '+str(set(params)-defaults.keys()))
        argv = [info['executables']['xapipeline']] + [f'{k}={v}' for k,v in params.items()]
        print(shlex.join(argv), flush=True)
        result.update(environment=info, parameters=params, installed_defaults=defaults, archive_before=check)
        if not execute: return
        if shutil.disk_usage(root).free < 3*check['bytes']+1024**3: raise RuntimeError('Insufficient free disk space (3 x archive + 1 GiB required)')
        shutil.copy2(par, dest/'pfiles/xapipeline.par')
        command(dest, 'xapipeline', argv, env_for(dest,info), result)
        learned = pars(dest/'pfiles/xapipeline.par'); result['learned_parameters'] = learned
        if 'numerrs' not in learned or int(learned['numerrs']) != 0: raise RuntimeError('xapipeline did not report numerrs=0')
        files = sorted((dest/'output').glob('*xtd_p*_cl.evt*'))
        if not files or not list((dest/'output').glob('*xtd*_uf.evt*')): raise ValueError('Missing Xtend uf/cl events')
        result['events'] = [event_info(p,cfg['obsid']) for p in files]
        for i,p in enumerate(files):
            command(dest, f'ftverify_{i}', [info['executables']['ftverify'],f'infile={p}','outfile=STDOUT','prstat=yes'],env_for(dest,info),result)
            fp=dest/'pfiles/ftverify.par'
            if not fp.exists() or int(pars(fp).get('numerrs','-1')) != 0: raise RuntimeError('ftverify did not report numerrs=0')
        result['archive_after'] = check_archive(source,cfg['obsid'],manifest)
        if result['archive_after'] != check: raise ValueError('Archive changed')


def dependency(obs, wf, num):
    entry = w.adopted(wf,num); p = inside(obs/entry['directory'], obs)
    state = w.read(p/'step.yaml')
    if state.get('status') != 'complete': raise ValueError(f'Incomplete step {num}')
    for rel,h in state.get('output_hashes',{}).items():
        if sha(inside(p/rel,p)) != h: raise ValueError(f'Changed output: {p/rel}')
    return p


def images(obs, wf, dest, cfg, execute, result):
    from ..resolve import reprocess as rp
    rep = dependency(obs,wf,'01')
    files = sorted((rep/'output').glob('*xtd_p*_cl.evt*'))
    if not files: raise ValueError('No pointing Xtend events')
    _,info,_,_ = rp.environment()
    exe = shutil.which('xselect')
    if not exe: raise RuntimeError('xselect not found; run hea')
    result.update(environment=info, image_pi=cfg['image_pi'], images=[], mode_policy='one event file per image; no mixed GTI')
    for i,p in enumerate(files):
        meta = event_info(p,cfg['obsid']); print('Image input:', p.name, meta['keywords'], flush=True)
        name = p.name.removesuffix('.gz').removesuffix('_cl.evt')+'_sky.img'
        script = image_script('input.evt.gz' if p.suffix=='.gz' else 'input.evt',cfg['image_pi'],cfg['image_bin'],name)
        if not execute: print(script); continue
        work = dest/'work'/f'image_{i}'; work.mkdir()
        (work/('input.evt.gz' if p.suffix=='.gz' else 'input.evt')).symlink_to(p)
        (work/'image.xco').write_text(script)
        command(dest,f'xselect_{i}',[exe],env_for(dest,info),result,cwd=work,stdin=script,timeout=1800)
        image = work/name
        image_data(image)  # Fail even if XSELECT returned zero but image is absent/invalid.
        shutil.move(str(image),dest/'output'/name)
        plot_image(dest/'output'/name,dest/'output'/name.replace('.img','_image'),f"{cfg['target']} | {cfg['obsid']} | XRISM/Xtend\n{p.name} | PI 83–1665")
        detname=name.replace('_sky.img','_det.img')
        dr.write_det_image(p,dest/'output'/detname,cfg['image_pi'],cfg['image_bin'])
        dr.plot_det(dest/'output'/detname,dest/'output'/detname.replace('.img','_image'),
                    f"{cfg['target']} | {cfg['obsid']} | XRISM/Xtend DET\nDisplay extent is NOT an active-window mask")
        result['images'].append({'file':name,'det_file':detname,'input':str(p),'input_sha256':meta['sha256'],'event_info':meta})


def regions(obs,wf,dest,cfg,execute,result):
    img=dependency(obs,wf,'02'); rep=dependency(obs,wf,'01')
    rows=w.read(img/'results.yaml')['images']; settings=dr.options(cfg)
    result.update(region_status='candidates_only',approved_for_extraction=False,
                  settings=settings,references=dr.REFERENCES,images=[],
                  review=['CCD/window boundary and gaps','other sources and PSF wings',
                          'pile-up / core exclusion','attitude smear and target identity',
                          'background source-free assessment; choose ONE candidate'])
    for row in rows:
        if 'det_file' not in row:raise ValueError('Step 02 has old image metadata. Rerun 02 before 03.')
        image=img/'output'/row['file'];det=img/'output'/row['det_file']
        event=inside(rep/'output'/Path(row['input']).name,rep)
        if sha(event)!=row['input_sha256']:raise ValueError('Changed input event file')
        center,centering=dr.seed_and_peak(event,image,cfg,settings)
        record={'input':str(event),'input_sha256':sha(event),'centering':centering,
                'image':str(det),'image_sha256':sha(det)}
        result['images'].append(record)
        if center is None:
            print('No usable local target position:',event.name,centering);continue
        mode,mode_source=dr.mode_for(row['event_info'],settings)
        bounds=settings.get('bounds_by_file',{}).get(event.name)
        excluded=settings.get('excluded_det_rectangles_by_file',{}).get(event.name,[])
        regs=dr.propose(center,mode,settings,bounds,excluded)
        record.update(mode=mode,mode_source=mode_source,bounds=bounds,excluded_det_rectangles=excluded,regions=regs,
                      boundary_status='user_supplied_verify_on_image' if bounds else 'UNVERIFIED',
                      background_status='candidates_only_not_source_free_verified',
                      excluded_candidates=sorted({'bgd_candidate_below','bgd_candidate_above'}-{r['name'] for r in regs}) if mode=='window' else [])
        print(event.name,mode,'center DET:',center,'boundary:',record['boundary_status'])
        if not execute:continue
        stem=row['file'].removesuffix('_sky.img')
        for r in regs:(dest/'output'/f'{stem}_{r["name"]}_det.reg').write_text(dr.ds9_text(r))
        # Physical mapping is supplied in DET FITS so DS9 physical regions align.
        out=dest/'output'/f'{stem}_regions_det'
        dr.plot_det(det,out,f"{cfg['target']} | {cfg['obsid']} | XRISM/Xtend | {mode}\nCANDIDATES ONLY — window boundary {record['boundary_status']}",regs,bounds,excluded)
        record['overlay']=out.with_suffix('.png').name
    if not any(r.get('regions') for r in result['images']):
        raise ValueError('No target region proposed. Check source coordinates, local counts and step 02 images.')
    if execute:
        (dest/'output/REVIEW.txt').write_text(
            'CANDIDATES ONLY. Open *_det.img from step 02 with *_det.reg from step 03.\n'
            'Never load DET regions on a SKY image. Zero counts do not define window edges.\n'
            'Without bounds_by_file, circles/rectangles are UNCLIPPED and boundary-unverified.\n'
            'Check the configured source radius against this observation and verify window clipping.\n'
            'Bounds are a user-verified rectangle, not a bad-pixel/CCD-gap mask.\n'
            'Excluded DET rectangles veto overlapping candidates; visually inferred zones are provisional.\n'
            'Review the peak, window/chip edges, other sources, PSF wings, pile-up and attitude smear.\n'
            'Choose/edit ONE background candidate; do not combine all proposals automatically.\n'
            'Use the same region for extraction and ARF; preserve bad-pixel/exposure corrections.\n'
            'Step 04 requires reviewed bounds, chosen background, and explicit approval.\n')


def allocate(obs,num):
    base=num+'_'+STEPS[num]+'_'+datetime.now(timezone.utc).strftime('%y%m%d%H%M')
    p=obs/base; n=2
    while p.exists():p=obs/f'{base}_{n:02d}';n+=1
    return p


def run(root,cfg,num,execute):
    obs=inside(root/'process/xrism'/cfg['obsid']/'xtend',root)
    wf=w.read(obs/'workflow.yaml') if (obs/'workflow.yaml').exists() else w.fresh(cfg['obsid'],cfg['target'],'XTEND')
    if wf['obsid']!=cfg['obsid'] or wf['target']!=cfg['target']:raise ValueError('Existing workflow target mismatch')
    deps={k:dependency(obs,wf,k).name for k in DEPS[num]}
    dest=allocate(obs,num); result={'code_sha256':{Path(__file__).name:sha(__file__),Path(dr.__file__).name:sha(dr.__file__)}}
    if num=='04':
        from . import xtend_extract as xe
        result['code_sha256'][Path(xe.__file__).name]=sha(xe.__file__)
        result['code_sha256'][Path(xe.ab.__file__).name]=sha(xe.ab.__file__)
    if num=='05':
        from . import xtend_response as xr
        result['code_sha256'][Path(xr.__file__).name]=sha(xr.__file__)
    if num=='07':
        from . import xtend_fit as xf
        for module in (xf,xf.fp): result['code_sha256'][Path(module.__file__).name]=sha(module.__file__)
        worker=Path(xf.__file__).with_name('xtend_fit_worker.py')
        result['code_sha256'][worker.name]=sha(worker)
    if num=='06':
        from . import xtend_qlcheck as xq
        result['code_sha256'][Path(xq.__file__).name]=sha(xq.__file__)
    def dispatch():
        if num=='01': reprocess(root,dest,cfg,execute,result)
        elif num=='02': images(obs,wf,dest,cfg,execute,result)
        elif num=='03': regions(obs,wf,dest,cfg,execute,result)
        elif num=='04': xe.extract(root,obs,wf,dest,cfg,execute,result)
        elif num=='05': xr.response(root,obs,wf,dest,cfg,execute,result)
        elif num=='06': xq.check(root,obs,wf,dest,cfg,execute,result)
        else: xf.fit(root,obs,wf,dest,cfg,execute,result)
    if not execute:
        dispatch(); print('Preflight passed; no step created.'); return
    (root/'analysis/xrism'/cfg['obsid']/'xtend').mkdir(parents=True,exist_ok=True)
    dest.mkdir(parents=True)
    for sub in ('work','pfiles','logs'):(dest/sub).mkdir()
    if num!='01':(dest/'output').mkdir()
    state={'schema_version':2,'obsid':cfg['obsid'],'target':cfg['target'],'instrument':'XTEND','step':num,'directory':dest.name,
           'dependencies':deps,'started_at':w.now(),'status':'running','science_validation':'pending'}
    state.update(w.observation_metadata(root,cfg['obsid'],'XTEND'))
    attempt=dict(state);wf['attempts'].append(attempt)
    w.save(dest/'config.yaml',cfg);w.save(dest/'step.yaml',state);w.save(dest/'results.yaml',result)
    w.save(obs/'workflow.yaml',wf);w.render(root)
    try:
        dispatch()
        state['output_hashes']={p.relative_to(dest).as_posix():sha(p) for p in sorted((dest/'output').rglob('*')) if p.is_file()}
        if not state['output_hashes']:raise ValueError('No outputs')
        state['status']='complete'
        wf['adopted'][num]={'directory':dest.name,'dependencies':deps}
        if num=='06' and '06' not in wf['adopted'].get('07',{}).get('dependencies',{}):
            old=wf['adopted'].pop('07',None)
            if old:result['superseded_legacy_fit_directory']=old['directory']
    except BaseException as e:
        state.update(status='interrupted' if isinstance(e,KeyboardInterrupt) else 'failed',error=str(e) or type(e).__name__)
        (dest/'logs/wrapper_error.log').write_text(traceback.format_exc());raise
    finally:
        state['finished_at']=w.now();attempt.update(state);wf['updated_at']=w.now()
        w.save(dest/'results.yaml',result);w.save(dest/'step.yaml',state);w.save(obs/'workflow.yaml',wf)
        w.step_page(dest,state);w.render(root)
    print('Completed:',dest/'index.html',flush=True)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root',type=Path,required=True);p.add_argument('--config',type=Path,required=True)
    p.add_argument('--step',choices=[*STEPS,'prepare'],required=True)
    m=p.add_mutually_exclusive_group();m.add_argument('--execute',action='store_true');m.add_argument('--dry-run',action='store_true')
    a=p.parse_args(argv);root=a.project_root.expanduser().resolve();cfg=read_config(a.config)
    if not root.is_dir():raise FileNotFoundError(root)
    with w.lock(root):
        from hoppy.missions.xrism.register import ensure_observation
        prepared=ensure_observation(root,cfg['obsid'],scope='all',dry_run=not a.execute)
        if prepared.get('status')=='planned':
            print('Observation archive preparation planned; run --execute to acquire/register before processing.')
            return 0
        if a.step=='prepare' and not a.execute:
            run(root,cfg,'01',False)
            if not shutil.which('xselect'):raise RuntimeError('xselect missing')
            import matplotlib
            print('02/03 inputs will be validated after 01 completes.');return 0
        for num in (('01','02','03') if a.step=='prepare' else [a.step]):run(root,cfg,num,a.execute)
    return 0

if __name__=='__main__':
    try:raise SystemExit(main())
    except (Exception,KeyboardInterrupt) as e:print('ERROR:',str(e) or type(e).__name__,file=sys.stderr);raise SystemExit(1)
