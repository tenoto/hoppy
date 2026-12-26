"""Recorded Resolve recalibration and standard screening via installed HEASoft."""
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
import csv
import fcntl
import html
import os
import re
import shlex
import shutil
import subprocess
import uuid
import yaml

from hoppy import __version__
from hoppy.config.project import observation_archive, observation_record
from hoppy.execution.records import now, write_yaml
from hoppy.execution.commands import run_command
from hoppy.missions.xrism.archive import obs_prefix, sha256

# QSG 3.2 section 4; exit_stage=2 follows ABC section 5.5.
DEFAULTS = dict(create_ehkmkf='no', calc_pointing='yes', calc_optaxis='yes',
                calc_gtilost='no', calc_adrgti='no', calc_mxsgti='no',
                rsl_gainfile='CALDB', calmethod='FE55', linetocorrect='MnKa',
                seed=650504, numevent=1000, minevent=200, extraspread=40, spangti='no')
FIXED = dict(entry_stage=1, exit_stage=2, instrument='RESOLVE', stemoutputs='DEFAULT',
             verify_input='yes', clobber='no', history='yes', cleanup='yes', chatter=2)


def par_values(path):
    result = {}
    with open(path, newline='') as stream:
        for row in csv.reader(line for line in stream if line.strip() and not line.lstrip().startswith('#')):
            if len(row) >= 4:
                result[row[0].strip()] = row[3]
    if not result:
        raise ValueError(f'Empty parameter file: {path}')
    return result


def load_settings(path):
    values = yaml.safe_load(Path(path).read_text())
    if not isinstance(values, dict) or values.get('schema_version') != 1:
        raise ValueError('Reprocess settings require schema_version: 1')
    overrides = values.get('parameters', {})
    if not isinstance(overrides, dict):
        raise ValueError('parameters must be a mapping')
    if set(overrides) - set(DEFAULTS):
        raise ValueError(f'Unsupported parameter overrides: {set(overrides) - set(DEFAULTS)}')
    result = {**DEFAULTS, **overrides}
    if any(not isinstance(v, (str, int, float, bool)) for v in result.values()):
        raise ValueError('Parameters must be scalar values')
    if str(result['rsl_gainfile']).upper() != 'CALDB':
        raise ValueError('This prototype requires rsl_gainfile=CALDB')
    if str(result['calmethod']).upper() != 'FE55':
        raise ValueError('This prototype supports FE55 only')
    return result


def text_value(value):
    if isinstance(value, bool):
        return 'yes' if value else 'no'
    return str(value)


def environment():
    env = os.environ.copy()
    for key in ('HEADAS', 'CALDB', 'CALDBCONFIG', 'CALDBALIAS'):
        if not env.get(key) or not Path(env[key]).exists():
            raise RuntimeError(f'{key} is missing or not a local path; initialize HEASoft/CALDB with hea')
    tools = {}
    for name in ('xapipeline', 'ftversion', 'xrismversion', 'ftverify'):
        tools[name] = shutil.which(name)
        if not tools[name]:
            raise RuntimeError(f'{name} not found; initialize HEASoft with hea')
    headas = Path(env['HEADAS']).resolve()
    # Only installed system defaults; never import the user's learned parameters.
    system = [p for p in (headas/'syspfiles', headas.parent/'syspfiles') if p.is_dir()]
    if ';' in env.get('PFILES', ''):
        system.extend(Path(p).resolve() for p in env['PFILES'].split(';', 1)[1].split(':') if p)
    system = list(dict.fromkeys(p.resolve() for p in system if p.is_dir()))
    par = next((p/'xapipeline.par' for p in system if (p/'xapipeline.par').is_file()), None)
    if par is None:
        raise RuntimeError('Installed xapipeline.par not found in system PFILES')
    versions = {}
    for name in ('ftversion', 'xrismversion'):
        completed = subprocess.run([tools[name]], capture_output=True, text=True, timeout=30, env=env)
        if completed.returncode:
            raise RuntimeError(f'{name} failed: {completed.stderr}')
        versions[name] = (completed.stdout + completed.stderr).strip()
    caldb = Path(env['CALDB']).resolve()
    indices = sorted((caldb/'data/xrism').rglob('caldb.indx'))
    if not indices:
        raise RuntimeError('No XRISM caldb.indx found under CALDB/data/xrism')
    info = dict(hoppy_version=__version__, software=versions, executables=tools,
                environment={k: env[k] for k in ('HEADAS','CALDB','CALDBCONFIG','CALDBALIAS')},
                system_pfiles=[str(p) for p in system],
                caldb_indices=[dict(path=str(p.relative_to(caldb)), sha256=sha256(p)) for p in indices],
                caldb_config_sha256=sha256(env['CALDBCONFIG']),
                caldb_alias_sha256=sha256(env['CALDBALIAS']))
    return env, info, par, system


@contextmanager
def input_lock(metadata):
    # Same project-local lock as the downloader. The archive stays untouched.
    with open(metadata/'download.lock', 'r') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError('Download is still running; wait for completion')
        yield


def verify_archive(source, obsid, manifest_path):
    manifest_path = Path(manifest_path)
    manifest = yaml.safe_load(manifest_path.read_text())
    if not isinstance(manifest, dict) or manifest.get('status') != 'complete' or str(manifest.get('obsid')) != obsid:
        raise RuntimeError('A completed HOPPY download manifest for this ObsID is required')
    rows = manifest.get('files', [])
    if not rows:
        raise RuntimeError('Download manifest is empty')
    names = set()
    for row in rows:
        name = row['path']
        path = source/name
        if path.is_symlink() or source not in path.resolve().parents or name in names:
            raise RuntimeError(f'Unsafe or duplicate input: {name}')
        names.add(name)
        if row.get('status') != 'complete' or not path.is_file() or path.stat().st_size != row['size']:
            raise RuntimeError(f'Incomplete input: {name}')
        if sha256(path) != row['sha256']:
            raise RuntimeError(f'Input checksum mismatch: {name}')
    # Files placed manually inside the input tree could otherwise affect file discovery.
    actual = {str(p.relative_to(source)) for p in source.rglob('*') if p.is_file() and '.hoppy' not in p.relative_to(source).parts}
    if actual != names:
        raise RuntimeError('Archive contains untracked/missing files; keep the downloaded tree pristine')
    uf = sorted((source/'resolve/event_uf').glob('*_uf.evt*'))
    if not uf or not (source/'auxil').is_dir():
        raise RuntimeError('Missing Resolve unfiltered events or auxil directory')
    if not any('px5000' in p.name for p in uf):
        raise RuntimeError('No FE55 filter-wheel event file found; review gain calibration before proceeding')
    return dict(files=len(rows), bytes=sum(r['size'] for r in rows), checksums='verified',
                manifest_sha256=sha256(manifest_path))


def fits_summary(folder, project):
    from astropy.io import fits
    keys = ('OBS_ID','INSTRUME','DATAMODE','EXPOSURE','ONTIME','LIVETIME','TSTART','TSTOP',
            'DATE-OBS','DATE-END','GATEVALV','FILTER','PROCVER','SOFTVER','CALDBVER','RA_NOM','DEC_NOM','PA_NOM')
    records = []
    for path in sorted(folder.rglob('*.evt*')):
        if not (path.name.endswith('.evt') or path.name.endswith('.evt.gz')):
            continue
        with fits.open(path, memmap=False) as hdus:
            hdus.verify('exception')
            if 'EVENTS' not in hdus:
                raise RuntimeError(f'No EVENTS extension: {path}')
            evt = hdus['EVENTS']
            checksums = []
            unverified_checksums = []
            for hdu_index, h in enumerate(hdus):
                for key, check in (('CHECKSUM', h.verify_checksum), ('DATASUM', h.verify_datasum)):
                    if key not in h.header:
                        unverified_checksums.append(dict(hdu_index=hdu_index, extension=h.name,
                                                         keyword=key, reason='missing'))
                        continue
                    value = h.header[key]
                    # HOPPY_DATASUM_NA_FIX: NA is unavailable, never a successful check.
                    if key == 'DATASUM' and str(value).strip().upper() == 'NA':
                        unverified_checksums.append(dict(hdu_index=hdu_index, extension=h.name,
                                                         keyword=key, value=str(value),
                                                         reason='placeholder_NA'))
                        continue
                    try:
                        valid = check()
                    except (ValueError, TypeError) as exc:
                        raise RuntimeError(f'Cannot verify {key}={value!r}: {path} [{h.name}]') from exc
                    if valid != 1:
                        raise RuntimeError(f'Invalid {key}: {path} [{h.name}]')
                    checksums.append(f'{h.name}:{key}')
            gti = []
            for h in hdus:
                columns = set(h.columns.names or []) if isinstance(h, fits.BinTableHDU) else set()
                if 'GTI' in h.name.upper() and {'START','STOP'} <= columns:
                    start, stop = h.data['START'], h.data['STOP']
                    if (stop < start).any(): raise RuntimeError(f'Negative GTI in {path}')
                    gti.append(dict(extension=h.name, intervals=len(start),
                                    summed_duration_s=float((stop-start).sum())))
            records.append(dict(path=record_path(path, project), events=int(evt.header['NAXIS2']),
                                keywords={k: evt.header.get(k, hdus[0].header.get(k)) for k in keys},
                                gti=gti, verified_checksum_cards=checksums,
                                unverified_checksum_cards=unverified_checksums,
                                bytes=path.stat().st_size, sha256=sha256(path)))
    return dict(files=records, note='GTI sums are per extension; do not sum exposure across overlapping files/pixels.')


def record_path(path, project):
    """Keep project inputs relative and external archives explicitly absolute."""
    path = Path(path).resolve()
    try:
        return str(path.relative_to(project))
    except ValueError:
        return str(path)


def compare(before, after):
    def key(row): return Path(row['path']).name.removesuffix('.gz')
    old = {key(r): r for r in before['files']}
    result = []
    for r in after['files']:
        b = old.get(key(r))
        result.append(dict(file=key(r), events_before=b['events'] if b else None,
                           events_after=r['events'],
                           event_difference=r['events']-b['events'] if b else None,
                           exposure_before=b['keywords'].get('EXPOSURE') if b else None,
                           exposure_after=r['keywords'].get('EXPOSURE')))
    return result




def calibration_evidence(step, env):
    """Record discoverable CALDB paths, with explicit completeness limits."""
    from astropy.io import fits
    evidence = []
    for path in sorted((step/'logs').glob('*')):
        if path.is_file():
            evidence.extend((str(path.relative_to(step)), line) for line in path.read_text(errors='replace').splitlines()
                            if re.search(r'caldb|\.fits|\.rmf', line, re.I))
    for path in (step/'output').glob('*.evt*'):
        with fits.open(path, memmap=False) as hdus:
            for h in hdus:
                for line in h.header.get('HISTORY', []):
                    if re.search(r'caldb|\.fits|\.rmf', line, re.I):
                        evidence.append((str(path.relative_to(step)), str(line)))
    root = Path(env['CALDB']).resolve()
    found = {}
    for origin, line in evidence:
        for token in re.findall(r'(?:\$CALDB|/)[^\s\[\]"\'<>;,()]+', line):
            path = Path(token.replace('$CALDB', str(root)).rstrip('.:'))
            if path.is_file() and root in path.resolve().parents:
                relative = str(path.resolve().relative_to(root))
                if relative not in found:
                    found[relative] = dict(sha256=sha256(path), evidence=origin)
    return dict(completeness='best_effort',
                note='Paths recovered from logs/HISTORY; not a guaranteed complete CALDB dependency list. Preserve CALDB snapshot for exact reproduction.',
                resolved_files=found, evidence=[dict(source=o, text=t) for o,t in evidence])


def report(step, state):
    rows = ''.join(f'<tr><th>{html.escape(str(k))}</th><td>{html.escape(str(v))}</td></tr>'
                   for k,v in state.items() if k!='science_validation')
    links = ''.join(f'<li><a href="{n}">{n}</a></li>' for n in
                    ('step.yaml','parameters.yaml','environment.yaml','before.yaml','after.yaml',
                     'calibration.yaml','command.sh','logs/stdout.log','logs/stderr.log','logs/xapipeline.log')
                   if (step/n).exists())
    (step/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>HOPPY reprocess</title>'
                                  '<h1>01_reprocess</h1><table border="1">'+rows+'</table><ul>'+links+'</ul>')


def reprocess(project_root, obsid, settings=None, execute=False, run_id=None, destination=None):
    obs_prefix(obsid)
    project = Path(project_root).expanduser().resolve()
    source = observation_archive(project, obsid)
    metadata = observation_record(project, obsid)
    manifest = metadata/'download.yaml'
    settings = Path(settings) if settings else project/'reprocess.yaml'
    parameters = {**load_settings(settings), **FIXED}
    run_id = run_id or datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_') + uuid.uuid4().hex[:8]
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}', run_id):
        raise ValueError('Invalid run ID')
    run = Path(destination).resolve() if destination else project/'process/xrism'/obsid/'resolve'/'runs'/run_id
    if project/'process' not in run.resolve().parents:
        raise ValueError('Run escapes the process directory')
    step = run if destination else run/'01_reprocess'
    if run.exists(): raise FileExistsError(f'Run already exists: {run}; use a new run ID')
    with input_lock(metadata):
        print('Checking archive checksums and HEASoft/CALDB...', flush=True)
        archive_check = verify_archive(source, obsid, manifest)
        env, info, par, system = environment()
        parameters.update(indir=str(source), outdir=str(step/'output'), steminputs=f'xa{obsid}',
                          logfile=str(step/'logs/xapipeline.log'))
        defaults = par_values(par)
        missing = set(parameters) - set(defaults)
        if missing: raise RuntimeError(f'Installed xapipeline does not support parameters: {sorted(missing)}')
        command = [info['executables']['xapipeline']] + [f'{k}={text_value(v)}' for k,v in parameters.items()]
        print('Input: ', source)
        print('Output:', step/'output')
        print(shlex.join(command), flush=True)
        if not execute:
            print('Preflight passed; no run created. Use --execute to run.')
            return dict(status='planned', output=str(step/'output'))
        if shutil.disk_usage(project).free < 3*archive_check['bytes'] + 1024**3:
            raise RuntimeError('Free disk space below conservative estimate: 3 x compressed archive + 1 GiB')
        run.mkdir(parents=True, exist_ok=False)
        for name in ('logs','pfiles','work'): (step/name).mkdir(parents=True)
        env['PFILES'] = str(step/'pfiles') + ';' + ':'.join(str(p) for p in system)
        env['HEADASNOQUERY'] = '1'
        env['HEADASPROMPT'] = '/dev/null'
        shutil.copy2(par, step/'pfiles/xapipeline.par')
        shutil.copy2(par, step/'xapipeline.defaults.par')
        info['execution_pfiles'] = env['PFILES']
        state = dict(schema_version=1, mission='xrism', instrument='RESOLVE', obsid=obsid,
                     run_id=run_id, status='running', started_at=now(),
                     input=record_path(source, project), output=str((step/'output').relative_to(project)))
        write_yaml(run/'config.yaml', dict(schema_version=1, obsid=obsid, parameters=parameters))
        write_yaml(step/'environment.yaml', info)
        write_yaml(step/'parameters.yaml', dict(explicit=parameters, installed_defaults=defaults,
                   effective_before={**defaults, **{k:text_value(v) for k,v in parameters.items()}}))
        # Absolute paths reflect the actual execution; YAML input/output references above are portable.
        script = ('#!/usr/bin/env bash\nset -euo pipefail\n' +
                  'export PFILES='+shlex.quote(env['PFILES'])+'\nexport HEADASNOQUERY=1\nexport HEADASPROMPT=/dev/null\n'+
                  'cd '+shlex.quote(str(step/'work'))+'\n'+shlex.join(command)+'\n')
        (step/'command.sh').write_text(script)
        write_yaml(step/'step.yaml', state); write_yaml(run/'run.yaml', state)
        try:
            before = fits_summary(source/'resolve', project)
            before['archive_integrity'] = archive_check
            write_yaml(step/'before.yaml', before)
            print(f'Running xapipeline. Logs: {step / "logs"}', flush=True)
            code = run_command(command, step/'work', env, step/'logs/stdout.log', step/'logs/stderr.log')
            state['returncode'] = code
            if code != 0: raise RuntimeError(f'xapipeline exited with {code}; see logs')
            learned = par_values(step/'pfiles/xapipeline.par')
            write_yaml(step/'parameters_after.yaml', learned)
            if int(learned.get('numerrs', '0')) != 0:
                raise RuntimeError('xapipeline reported nonzero numerrs')
            uf = list((step/'output').glob('*rsl*_uf.evt*'))
            cl = list((step/'output').glob('*rsl*_cl.evt*'))
            if not uf or not cl: raise RuntimeError('Missing reprocessed Resolve uf/cl event files')
            after = fits_summary(step/'output', project)
            for row in after['files']:
                if row['keywords']['OBS_ID'] != obsid or str(row['keywords']['INSTRUME']).upper() != 'RESOLVE':
                    raise RuntimeError('Unexpected ObsID/instrument in output event file')
            after['comparison'] = compare(before, after)
            event_hashes = {r['path']: r['sha256'] for r in after['files']}
            after['outputs'] = [dict(path=str(p.relative_to(project)), bytes=p.stat().st_size,
                                     sha256=event_hashes.get(str(p.relative_to(project))) or sha256(p))
                                for p in sorted((step/'output').rglob('*')) if p.is_file()]
            write_yaml(step/'after.yaml', after)
            # Structural FITS check with the same HEASoft installation, in addition to Astropy.
            for i, row in enumerate(after['files']):
                code = run_command([info['executables']['ftverify'], f'infile={project / row["path"]}',
                                    'outfile=STDOUT', 'prstat=yes'], step/'work', env,
                                   step/f'logs/ftverify_{i}.log', step/f'logs/ftverify_{i}.stderr')
                if code: raise RuntimeError(f'ftverify failed: {row["path"]}')
                # ftverify may return zero despite FITS errors; check its learned parameter.
                fp = step/'pfiles/ftverify.par'
                if not fp.exists() or int(par_values(fp).get('numerrs', '-1')) != 0:
                    raise RuntimeError(f'ftverify did not confirm zero errors: {row["path"]}')
            after['archive_integrity_after'] = verify_archive(source, obsid, manifest)
            write_yaml(step/'after.yaml', after)
            write_yaml(step/'calibration.yaml', calibration_evidence(step, env))
            state['status'] = 'complete'
            state['science_validation'] = 'pending: review gain quality and later screening/quicklook'
        except BaseException as exc:
            state['status'] = 'interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed'
            state['error'] = str(exc) or type(exc).__name__
            raise
        finally:
            state['finished_at'] = now()
            write_yaml(step/'step.yaml', state); write_yaml(run/'run.yaml', state)
            report(step, state)
            if not destination: (run/'index.html').write_text('<!doctype html><meta charset="utf-8"><a href="01_reprocess/index.html">01_reprocess</a>')
        print(f'Complete: {step / "index.html"}', flush=True)
        return state
