"""Read-only Resolve uf/cl diagnostics; execute as a HOPPY mission module."""
import argparse
import csv
import hashlib
import html
import os
from pathlib import Path
import re
import shutil
import subprocess
from datetime import datetime, timezone
import uuid
import yaml
from astropy.io import fits


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True))
    tmp.replace(path)


def summary(path, obsid):
    with fits.open(path, memmap=True) as hdus:
        events = hdus['EVENTS']
        result = {'file': path.name, 'sha256': digest(path), 'events': len(events.data),
                  'header': {}, 'gti_extensions': []}
        for key in ('OBS_ID', 'INSTRUME', 'DATAMODE', 'EXPOSURE', 'ONTIME', 'LIVETIME', 'TSTART', 'TSTOP'):
            result['header'][key] = events.header.get(key, hdus[0].header.get(key))
        if str(result['header']['OBS_ID']) != obsid or result['header']['INSTRUME'] != 'RESOLVE':
            raise ValueError(f'Unexpected observation/instrument: {path}')
        # Each GTI extension is reported separately; never sum different pixel GTIs.
        for hdu in hdus:
            if hasattr(hdu, 'columns') and {'START', 'STOP'} <= set(hdu.columns.names):
                result['gti_extensions'].append({'name': hdu.name, 'intervals': len(hdu.data),
                    'summed_interval_seconds': float((hdu.data['STOP'] - hdu.data['START']).sum())})
        for col in ('PIXEL', 'ITYPE'):
            if col not in events.columns.names:
                raise ValueError(f'Missing {col}: {path}')
            import numpy as np
            vals, counts = np.unique(events.data[col], return_counts=True)
            result[col.lower() + '_counts'] = {int(v): int(c) for v, c in zip(vals, counts)}
        return result


def report(dest, state):
    rows = ''.join('<tr><td>' + html.escape(str(k)) + '</td><td>' + html.escape(str(v)) + '</td></tr>'
                   for k, v in state.items() if k not in ('commands','science_validation'))
    links = []
    for p in sorted(dest.rglob('*')):
        if p.is_file() and p.name != 'index.html':
            rel = p.relative_to(dest).as_posix()
            links.append(f'<li><a href="{html.escape(rel, quote=True)}">{html.escape(rel)}</a></li>')
    tables = ''
    if (dest / 'inputs.yaml').exists():
        data = yaml.safe_load((dest / 'inputs.yaml').read_text())
        for kind, item in data.items():
            tables += f'<h2>{html.escape(kind)} input summary</h2><p>Events: {item["events"]}</p>'
            for label, values in [('Header', item['header']), ('Pixel counts', item['pixel_counts']), ('ITYPE counts (raw)', item['itype_counts'])]:
                tables += '<h3>' + label + '</h3><table>'
                tables += ''.join('<tr><td>' + html.escape(str(k)) + '</td><td>' + html.escape(str(v)) + '</td></tr>' for k, v in values.items())
                tables += '</table>'
    images = ''.join(f'<h3>{html.escape(p.relative_to(dest).as_posix())}</h3><img style="max-width:100%" src="{html.escape(p.relative_to(dest).as_posix(), quote=True)}">'
                     for p in sorted(dest.rglob('*.gif')))
    (dest / 'index.html').write_text('<!doctype html><meta charset="utf-8"><title>Resolve diagnostics</title>'
        '<style>body{font-family:sans-serif;max-width:1100px;margin:2em auto}td{padding:.4em;border:1px solid #ddd;overflow-wrap:anywhere}table{border-collapse:collapse}</style>'
        '<h1>02_screen / diagnostics</h1><p>Diagnostic products only. No additional selection applied to the input event files.</p>'
        '<table>' + rows + '</table><h2>Products and records</h2><ul>' + ''.join(links) + '</ul>' + tables + images)


def validate_products(work, kind):
    # HOPPY_DIAGNOSTIC_OUTPUT_CHECK_V2: subprocess exit zero alone is insufficient.
    logs = '\n'.join((work / name).read_text(errors='replace')
                     for name in ('stdout.log', 'stderr.log'))
    if re.search(r'Error Status Returned\s*:\s*[1-9]|FITSIO Error Stack|Unable to open infile|failed to find or open', logs, re.I):
        raise RuntimeError(f'Internal FITS error in {kind}; see {work}')
    if any('%PGPLOT' in line and re.search(r'invalid|ambiguous|unrecognized', line, re.I)
           for line in logs.splitlines()):
        raise RuntimeError(f'Plotting error in {kind}; see {work}')
    products = list(work.glob('*.fits'))
    if not products:
        raise RuntimeError(f'No FITS products: {work}')
    for file in products:
        with fits.open(file) as hdus:
            hdus.verify('exception')
    for grade in ('Hp', 'Mp', 'Ms', 'Lp', 'Ls'):
        found = list(work.glob(f'*{grade}Frac.gif'))
        if not found or any(f.stat().st_size <= 6 or f.read_bytes()[:6] not in (b'GIF87a', b'GIF89a') for f in found):
            raise RuntimeError(f'Missing/invalid {grade}Frac.gif: {work}')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root', type=Path, required=True)
    p.add_argument('--run-id', required=True)
    p.add_argument('--obsid', required=True)
    p.add_argument('--destination', type=Path)
    p.add_argument('--flat', action='store_true')
    p.add_argument('--lcbin', type=float, default=128.0)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--execute', action='store_true')
    group.add_argument('--dry-run', action='store_true')
    args = p.parse_args(argv)
    import math
    if not math.isfinite(args.lcbin) or args.lcbin <= 0:
        p.error('--lcbin must be finite and positive')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', args.run_id):
        p.error('Invalid run ID')
    if not re.fullmatch(r'[0-9]{9}', args.obsid):
        p.error('ObsID must contain nine digits')
    root = args.project_root.expanduser().resolve()
    run = root / 'process/xrism' / args.obsid / 'resolve/runs' / args.run_id
    if root not in run.resolve().parents:
        raise ValueError('Run path escapes project')
    if args.flat: run = root / 'process/xrism' / args.obsid / 'resolve'
    before = run / args.run_id if args.flat else run / '01_reprocess'
    record = yaml.safe_load((before / 'step.yaml').read_text())
    if record.get('status') != 'complete' or record.get('returncode') != 0:
        raise ValueError('01_reprocess must be complete with returncode 0')
    if str(record.get('obsid')) != args.obsid:
        raise ValueError('Reprocess record ObsID mismatch')
    inputs = {kind: before / 'output' / f'xa{args.obsid}rsl_p0px1000_{kind}.evt' for kind in ('uf', 'cl')}
    for kind, file in inputs.items():
        if not file.is_file():
            inputs[kind] = Path(str(file) + '.gz')
        if not inputs[kind].is_file():
            raise FileNotFoundError(file)
    exe = shutil.which('rslbratios')
    if not exe:
        raise ValueError('rslbratios not found; activate HEASoft (hea) first')
    headas = Path(os.environ.get('HEADAS', '/nonexistent'))
    system_dirs = [str(headas / 'syspfiles')]
    system_dirs += os.environ.get('PFILES', '').partition(';')[2].split(':')
    system_dirs = list(dict.fromkeys(d for d in system_dirs if d and Path(d).is_dir()))
    par = next((Path(d) / 'rslbratios.par' for d in system_dirs if (Path(d) / 'rslbratios.par').is_file()), None)
    if par is None:
        raise FileNotFoundError('System rslbratios.par not found')
    with par.open() as f:
        defaults = {row[0].strip(): row[3].strip() for row in csv.reader(f, skipinitialspace=True)
                    if len(row) >= 4 and row[0].strip() and not row[0].lstrip().startswith('#')}
    required = {'infile', 'filetype', 'outroot', 'lcurve', 'lcbin', 'clobber'}
    if not required <= defaults.keys():
        raise ValueError(f'Installed rslbratios lacks parameters: {required - defaults.keys()}')
    print('Source run:', run)
    print('Tool:', exe)
    print('Inputs:', *inputs.values(), sep='\n  ')
    print('Light-curve bin:', args.lcbin, 's')
    print('Additional screening: none; rslbratios default diagnostic recipes recorded from system .par')
    if not args.execute:
        print('Preflight passed; no output created. Use --execute.')
        return 0
    tag = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid.uuid4().hex[:8]
    dest = args.destination.resolve() if args.destination else run / '02_screen' / 'diagnostics' / tag
    if root not in dest.parents: raise ValueError('Destination escapes project')
    dest.mkdir(parents=True, exist_ok=False)
    if args.flat:
        for name in ('output', 'logs', 'work', 'pfiles'): (dest/name).mkdir()
    state = {'schema_version': 1, 'status': 'running', 'started_at': now(),
             'source_run_id': args.run_id, 'obsid': args.obsid, 'stage': 'diagnostics_only',
             'science_validation': 'pending', 'additional_selection_applied': False,
             'module_sha256': digest(Path(__file__)), 'tool': exe, 'commands': []}
    save(dest / 'step.yaml', state)
    print('Diagnostics:', dest, flush=True)
    env = os.environ.copy()
    env.update(HEADASNOQUERY='1', HEADASPROMPT='/dev/null')
    hashes = {}
    try:
        summaries = {}
        for kind, file in inputs.items():
            summaries[kind] = summary(file, args.obsid)
            hashes[kind] = summaries[kind]['sha256']
        save(dest / 'inputs.yaml', summaries)
        save(dest / 'config.yaml', {'lcbin_seconds': args.lcbin, 'system_parameter_defaults': defaults,
             'system_pfiles': system_dirs, 'HEADAS': str(headas),
             'CALDB': env.get('CALDB'), 'CALDBCONFIG': env.get('CALDBCONFIG'),
             'notes': ['No energy, pixel or grade filter applied by this wrapper.',
                       'rslbratios default diagnostic pixel exclusions and screening previews are retained; see system_parameter_defaults.',
                       'Raw grade fractions are descriptive, not calibrated branching ratios.',
                       'Gain quality is not evaluated by this module.']})
        for kind, file in inputs.items():
            work = dest / 'output' / kind if args.flat else dest / kind
            work.mkdir()
            pf = work / 'pfiles'
            pf.mkdir()
            shutil.copy2(par, pf / par.name)
            env['PFILES'] = str(pf) + ';' + ':'.join(system_dirs)
            command = [exe, f'infile={file}', f'filetype={kind}', f'outroot={kind}',
                       'lcurve=yes', f'lcbin={args.lcbin}', 'clobber=no']
            state['commands'].append(command)
            save(dest / 'step.yaml', state)
            print('Running rslbratios:', kind, flush=True)
            with (work / 'stdout.log').open('w') as out, (work / 'stderr.log').open('w') as err:
                result = subprocess.run(command, cwd=work, env=env, stdout=out, stderr=err)
            save(work / 'execution.yaml', {'command': command, 'returncode': result.returncode})
            if result.returncode:
                raise RuntimeError(f'rslbratios {kind} exited {result.returncode}; see {work}')
            validate_products(work, kind)
        state['status'] = 'complete'
    except BaseException as exc:
        state.update(status='interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed', error=str(exc))
        raise
    finally:
        try:
            unchanged = all(digest(inputs[k]) == v for k, v in hashes.items()) if hashes else None
            state['input_hashes_unchanged'] = unchanged
            if unchanged is False:
                state.update(status='failed', error='Input event checksum changed during diagnostics')
        except Exception as exc:
            state.update(status='failed', error=f'Input integrity check failed: {exc}')
        state['finished_at'] = now()
        save(dest / 'step.yaml', state)
        report(dest, state)
        print('Status:', state['status'])
        print('HTML:', dest / 'index.html')
    return 0 if state['status'] == 'complete' else 1


if __name__ == '__main__':
    raise SystemExit(main())
