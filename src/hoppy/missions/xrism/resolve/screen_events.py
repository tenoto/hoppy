"""Traceable Resolve screening candidates; PSP comparison only, no GTI cut."""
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

PI = '(PI>=600)'
RISE = '(((((RISE_TIME+0.00075*DERIV_MAX)>46)&&((RISE_TIME+0.00075*DERIV_MAX)<58))&&(ITYPE<4))||(ITYPE==4))'
PROX = '(STATUS[4]==b0)'
PIXELS = '(PIXEL>=0)&&(PIXEL<=35)&&(PIXEL!=12)&&(PIXEL!=27)'
GRADES = '(ITYPE>=0)&&(ITYPE<=4)'
RECIPES = {
    '01_pi': PI,
    '02_rise': f'{PI}&&{RISE}',
    '03_proximity': f'{PI}&&{PROX}',
    '04_rise_proximity': f'{PI}&&{RISE}&&{PROX}',
    '05_pixels_allgrades': f'{PI}&&{RISE}&&{PROX}&&{PIXELS}&&{GRADES}',
    '06_pixels_hp': f'{PI}&&{RISE}&&{PROX}&&{PIXELS}&&(ITYPE==0)',
}


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()


def save(path, value):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(yaml.safe_dump(value, sort_keys=False, allow_unicode=True))
    tmp.replace(path)


def merged(intervals):
    a = np.asarray(intervals, dtype=float).reshape(-1, 2)
    if not np.isfinite(a).all() or np.any(a[:, 1] < a[:, 0]):
        raise ValueError('Invalid GTI intervals')
    out = []
    for start, stop in sorted(a.tolist()):
        if start == stop: continue
        if out and start <= out[-1][1]: out[-1][1] = max(stop, out[-1][1])
        else: out.append([start, stop])
    return out


def intersection(left, right):
    a, b = merged(left), merged(right)
    i = j = 0
    out = []
    while i < len(a) and j < len(b):
        start, stop = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if start < stop: out.append([start, stop])
        if a[i][1] <= b[j][1]: i += 1
        else: j += 1
    return out


def duration(gti):
    return float(sum(b-a for a,b in merged(gti)))


def intervals(hdu):
    return np.column_stack((hdu.data['START'], hdu.data['STOP']))


def time_reference(hdus):
    # Event time reference inherited by the source GTI if no override exists.
    header = dict(hdus[0].header)
    header.update(dict(hdus['EVENTS'].header))
    header.update(dict(hdus['GTI'].header))
    if 'MJDREF' in header: mjd = float(header['MJDREF'])
    elif 'MJDREFI' in header and 'MJDREFF' in header: mjd = float(header['MJDREFI']) + float(header['MJDREFF'])
    else: raise ValueError('Missing MJDREF')
    result = dict(mjdref=mjd, timesys=header.get('TIMESYS'),
                  timeunit=header.get('TIMEUNIT'), timezero=float(header.get('TIMEZERO', 0)))
    if result['timesys'] is None or result['timeunit'] != 's' or result['timezero'] != 0:
        raise ValueError(f'Unsupported or missing time reference: {result}')
    return result


def masks(data):
    required = {'PI','TIME','RISE_TIME','DERIV_MAX','ITYPE','PIXEL','STATUS'}
    if not required <= set(data.names): raise ValueError('Missing event columns')
    status = data['STATUS']
    if status.ndim != 2 or status.shape[1] < 4 or status.dtype.kind != 'b':
        raise ValueError('Expected FITS bit-vector STATUS')
    # CFITSIO vector subscripts start at 1: STATUS[4] is numpy column 3.
    pi = data['PI'] >= 600
    grade = data['ITYPE']
    value = data['RISE_TIME'].astype(float) + 0.00075*data['DERIV_MAX']
    rise = (((value > 46) & (value < 58)) & (grade < 4)) | (grade == 4)
    prox = ~status[:, 3]
    pixels = (data['PIXEL'] >= 0) & (data['PIXEL'] <= 35) & ~np.isin(data['PIXEL'], [12,27])
    both = pi & rise & prox
    return dict(zip(RECIPES, [pi, pi & rise, pi & prox, both,
                             both & pixels & (grade >= 0) & (grade <= 4),
                             both & pixels & (grade == 0)]))


def counts(data, mask):
    grade = data['ITYPE'][mask]
    pi = data['PI'][mask]
    # Resolve PI channel width = 0.5 eV. Half-open bands; no exposure correction.
    bands = [(0.3,2), (2,4), (4,6), (6,8), (8,12), (12,30)]
    return {'events': int(mask.sum()), 'hp_events': int((grade==0).sum()),
            'grade_counts': {int(g): int((grade==g).sum()) for g in np.unique(grade)},
            'energy_bands_keV': {f'{a:g}-{b:g}': int(((pi >= a*2000) & (pi < b*2000)).sum()) for a,b in bands}}


def par_values(path):
    with path.open() as f:
        return {r[0].strip():r[3].strip() for r in csv.reader(f,skipinitialspace=True)
                if len(r)>=4 and r[0].strip() and not r[0].lstrip().startswith('#')}


def report(dest, state, comparison):
    rows = []
    base = comparison.get('input', {}).get('events', 0)
    for name, value in comparison.items():
        if 'events' not in value: continue
        removed = 100*(1-value['events']/base) if base else 0
        rows.append(f'<tr><td>{html.escape(name)}</td><td>{value["events"]}</td><td>{value["hp_events"]}</td><td>{removed:.3f}</td></tr>')
    links = ''.join(f'<li><a href="{html.escape(f.relative_to(dest).as_posix(),quote=True)}">{html.escape(f.relative_to(dest).as_posix())}</a></li>'
                    for f in sorted(dest.rglob('*')) if f.is_file() and f.name != 'index.html' and not f.is_symlink())
    bands = ''.join('<tr><td>'+html.escape(k)+'</td>'+''.join('<td>'+str(v['energy_bands_keV'][k])+'</td>' for v in comparison.values())+'</tr>'
                    for k in comparison.get('input',{}).get('energy_bands_keV',{}))
    (dest/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>Resolve screening candidates</title>'
        '<style>body{font-family:sans-serif;margin:2em}td,th{border:1px solid #ccc;padding:.4em}table{border-collapse:collapse}</style>'
        '<h1>02_screen: screening candidates</h1><p>PSP GTI evaluated, not applied. Original GTI/exposure retained.</p>'
        '<pre>'+html.escape(yaml.safe_dump({k:v for k,v in state.items() if k!='science_validation'},allow_unicode=True,sort_keys=False))+'</pre>'
        '<table><tr><th>Selection</th><th>All grades</th><th>Hp</th><th>Removed vs input (%)</th></tr>'+''.join(rows)+'</table>'
        '<h2>Energy band counts (half-open bands)</h2><table><tr><th>keV</th>'+''.join('<th>'+html.escape(k)+'</th>' for k in comparison)+'</tr>'+bands+'</table>'
        '<h2>Files</h2><ul>'+links+'</ul>')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root',type=Path,required=True)
    parser.add_argument('--obsid',required=True)
    parser.add_argument('--run-id',required=True)
    parser.add_argument('--flat',action='store_true')
    parser.add_argument('--destination',type=Path)
    parser.add_argument('--diagnostic-id',required=True)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--execute',action='store_true')
    mode.add_argument('--dry-run',action='store_true')
    args=parser.parse_args(argv)
    if not re.fullmatch(r'[0-9]{9}',args.obsid): parser.error('Nine-digit ObsID required')
    for value in (args.run_id,args.diagnostic_id):
        if not re.fullmatch(r'[A-Za-z0-9_-]+',value):parser.error('Invalid run/diagnostic ID')
    root=args.project_root.expanduser().resolve()
    run=root/'process/xrism'/args.obsid/'resolve/runs'/args.run_id
    if args.flat: run=root/'process/xrism'/args.obsid/'resolve'
    before=run/args.run_id if args.flat else run/'01_reprocess'
    diag=run/args.diagnostic_id if args.flat else run/'02_screen/diagnostics'/args.diagnostic_id
    if root not in diag.resolve().parents:raise ValueError('Path escapes project')
    record=yaml.safe_load((diag/'step.yaml').read_text())
    if (record.get('status')!='complete' or record.get('obsid')!=args.obsid or
        record.get('source_run_id')!=args.run_id or record.get('input_hashes_unchanged') is not True):
        raise ValueError('Diagnostic provenance/status mismatch')
    rep=yaml.safe_load((before/'step.yaml').read_text())
    if rep.get('status')!='complete' or rep.get('returncode')!=0 or rep.get('obsid')!=args.obsid:
        raise ValueError('Reprocess is not complete or ObsID mismatch')
    sources={}
    expected=(yaml.safe_load((diag/'inputs.yaml').read_text()) if (diag/'inputs.yaml').exists() else yaml.safe_load((diag/'results.yaml').read_text())['inputs.yaml'])
    for kind in ('uf','cl'):
        f=before/'output'/f'xa{args.obsid}rsl_p0px1000_{kind}.evt'
        if not f.exists():f=Path(str(f)+'.gz')
        if root not in f.resolve().parents: raise ValueError('Source escapes project')
        if digest(f)!=expected[kind]['sha256']:raise ValueError(f'Diagnostic input hash mismatch: {f}')
        sources[kind]=f
    tools={name:shutil.which(name) for name in ('ftselect','ftchecksum','ftverify')}
    if not all(tools.values()):raise RuntimeError('Run hea first: ftselect/ftchecksum/ftverify required')
    system=[Path(os.environ.get('HEADAS','/nonexistent'))/'syspfiles']
    system += [Path(x) for x in os.environ.get('PFILES','').partition(';')[2].split(':') if x]
    pars={name:next((p/(name+'.par') for p in system if (p/(name+'.par')).is_file()),None) for name in tools}
    if not all(pars.values()):raise RuntimeError('Missing system parameter files')
    if 'numerrs' not in par_values(pars['ftverify']):
        raise RuntimeError('ftverify.par lacks numerrs')
    psp=diag/('output/uf/uf_psp_belowlimit.gti' if args.flat else 'uf/uf_psp_belowlimit.gti')
    psp_hash=digest(psp)
    diag_config=yaml.safe_load((diag/'config.yaml').read_text())
    defaults=diag_config['system_parameter_defaults']
    with fits.open(sources['uf']) as u, fits.open(sources['cl']) as c, fits.open(psp) as g:
        ref=time_reference(u)
        if time_reference(c)!=ref:raise ValueError('uf/cl time reference mismatch')
        for h in (u,c):
            if h['EVENTS'].header.get('OBS_ID',h[0].header.get('OBS_ID'))!=args.obsid:
                raise ValueError('FITS ObsID mismatch')
            if h['EVENTS'].header.get('INSTRUME',h[0].header.get('INSTRUME'))!='RESOLVE':
                raise ValueError('FITS instrument mismatch')
        clgti=merged(intervals(c['GTI']))
        good=merged(intervals(g['GTI']))
        overlap=intersection(clgti,good)
        exposure=duration(clgti)
        if exposure<=0:raise ValueError('Empty cl GTI')
        # rslbratios GTI may omit MJDREF/TIMESYS. Provenance links it to uf.
        for key in ('TIMEZERO','TIMEUNIT','TIMESYS'):
            if key in g['GTI'].header and g['GTI'].header[key] != {'TIMEZERO':0,'TIMEUNIT':'s','TIMESYS':ref['timesys']}[key]:
                raise ValueError('PSP time reference mismatch')
        psp_info={'policy':'evaluate_only', 'applied':False,
                  'psp_gti_sha256':psp_hash,'time_reference':ref,
                  'time_reference_source':'verified diagnostic uf input; PSP START/STOP use source TIME coordinates',
                  'threshold_cts_per_s_per_quadrant':float(defaults['psplim'])*float(defaults['pspthresh']),
                  'cl_gti_seconds':exposure,'cl_header_exposure_seconds':float(c['EVENTS'].header['EXPOSURE']),
                  'intersection_seconds':duration(overlap),'would_remove_seconds':exposure-duration(overlap),
                  'would_remove_percent':100*(1-duration(overlap)/exposure),
                  'cl_intervals':len(clgti),'intersection_intervals':len(overlap),
                  'notes':['This is GTI duration, not a new deadtime-corrected exposure.',
                           'Short partially exposed PSP bins may cause false positives. Review before applying.']}
        data=c['EVENTS'].data.copy()
        selections=masks(data)
    comparison={'input':counts(data,np.ones(len(data),dtype=bool))}
    comparison.update({name:counts(data,mask) for name,mask in selections.items()})
    print('Input:',sources['cl'])
    print('PSP comparison only:',yaml.safe_dump(psp_info,sort_keys=False))
    for name,expr in RECIPES.items():print(name,comparison[name]['events'],'events;',expr)
    if not args.execute:
        print('Preflight passed; no output written. Use --execute.');return 0
    tag=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_')+uuid.uuid4().hex[:8]
    dest=args.destination.resolve() if args.destination else run/'02_screen/selections'/tag
    if root not in dest.parents: raise ValueError('Destination escapes project')
    dest.mkdir(parents=True,exist_ok=False)
    for d in ('output','logs','pfiles','work'):(dest/d).mkdir()
    env=os.environ.copy()
    env.update(HEADASNOQUERY='1',HEADASPROMPT='/dev/null',PFILES=str(dest/'pfiles')+';'+':'.join(str(p) for p in system))
    for name,par in pars.items():shutil.copy2(par,dest/'pfiles'/par.name)
    (dest/'work/input.evt').symlink_to(os.path.relpath(sources['cl'],dest/'work'))
    state={'schema_version':1,'obsid':args.obsid,'source_run_id':args.run_id,'diagnostic_id':args.diagnostic_id,
           'status':'running','started_at':now(),'science_validation':'pending', 'psp_gti_applied':False,
           'psp_comparison':psp_info,
           'input':str(sources['cl'].relative_to(root)), 'input_sha256':expected['cl']['sha256'],
           'module_sha256':digest(Path(__file__)),'commands':[],'products':{}}
    save(dest/'step.yaml',state)
    save(dest/'psp_comparison.yaml',psp_info)
    save(dest/'comparison.yaml',comparison)
    save(dest/'config.yaml',{'references':['ABC Guide v2.0 (2026-06-12), 6.4.1, 6.4.2, 6.4.4',
          'QSG v3.2 (2025-12-04), section 7'], 'recipes':RECIPES,
          'excluded_pixels':[12,27], 'selected_pixels':[i for i in range(36) if i not in (12,27)],
          'science_grade':'Hp (ITYPE=0)', 'psp_policy':'evaluate_only',
          'pi_channel_keV':0.0005,'HEADAS':env.get('HEADAS'),'CALDB':env.get('CALDB'),
          'note':'PI>=600 applies to ALL grades, including Ls, per ABC expression. Unlike rslbratios standard Ls branch.',
          'response_requirement':'Use the same pixel list and Hp grade for subsequent spectrum and response generation.'})
    def command(cmd,label):
        state['commands'].append(cmd);save(dest/'step.yaml',state)
        with (dest/'logs'/f'{label}.stdout.log').open('w') as out,(dest/'logs'/f'{label}.stderr.log').open('w') as err:
            result=subprocess.run(cmd,cwd=dest/'work',env=env,stdout=out,stderr=err)
        if result.returncode:raise RuntimeError(f'{label} exited {result.returncode}; see logs')
    try:
        for name,expr in RECIPES.items():
            print('Selecting:',name,flush=True)
            output=dest/'output'/f'{name}.evt'
            command([tools['ftselect'],'infile=input.evt[EVENTS]',f'outfile=../output/{name}.evt',
                     f'expression={expr}','copyall=yes','clobber=no','history=yes','chatter=2'],name)
            command([tools['ftchecksum'],f'infile=../output/{name}.evt','update=yes'],name+'_checksum')
            verify_par=dest/'pfiles/ftverify.par'
            with verify_par.open() as f: verify_rows=list(csv.reader(f,skipinitialspace=True))
            for row in verify_rows:
                if len(row)>=4 and row[0].strip()=='numerrs': row[3]='-1'
            with verify_par.open('w',newline='') as f: csv.writer(f,lineterminator='\n').writerows(verify_rows)
            command([tools['ftverify'],f'infile=../output/{name}.evt','outfile=STDOUT','prstat=yes'],name+'_verify')
            learned=par_values(dest/'pfiles/ftverify.par')
            if int(learned.get('numerrs','-1'))!=0:raise RuntimeError(f'ftverify failed: {name}')
            with fits.open(output) as o,fits.open(sources['cl']) as source:
                o.verify('exception')
                actual=o['EVENTS'].data; wanted=data[selections[name]]
                if actual.names!=data.names:raise ValueError('Output event schema mismatch')
                for col in data.names:np.testing.assert_equal(actual[col],wanted[col],err_msg=f'{name}/{col}')
                if len(o)!=len(source):raise ValueError('HDU count changed')
                for orig,copy in zip(source,o):
                    if orig.name!=copy.name:raise ValueError('HDU order changed')
                    for key in ('EXPOSURE','ONTIME','LIVETIME','TSTART','TSTOP'):
                        if orig.header.get(key)!=copy.header.get(key):raise ValueError(f'{key} changed')
                    if orig.name!='EVENTS' and orig.data is not None:
                        np.testing.assert_equal(orig.data,copy.data)
                if duration(intervals(o['GTI']))!=exposure:raise ValueError('GTI changed')
            state['products'][name]={'path':f'output/{name}.evt','sha256':digest(output),**comparison[name]}
            save(dest/'step.yaml',state)
        if args.flat:
            from .pipeline_plots import screening_plots
            screening_plots(dest, data, selections, clgti, good, overlap)
        state['status']='complete'
    except BaseException as exc:
        state.update(status='interrupted' if isinstance(exc,KeyboardInterrupt) else 'failed',error=str(exc))
        raise
    finally:
        try:
            unchanged=all(digest(sources[k])==expected[k]['sha256'] for k in sources) and digest(psp)==psp_hash
            state['input_hashes_unchanged']=unchanged
            if not unchanged:state.update(status='failed',error='Input checksum changed')
        except Exception as exc:state.update(status='failed',error=str(exc))
        state['finished_at']=now();save(dest/'step.yaml',state);report(dest,state,comparison)
        print('Status:',state['status']);print('HTML:',dest/'index.html')
    return 0 if state['status']=='complete' else 1


if __name__=='__main__':raise SystemExit(main())
