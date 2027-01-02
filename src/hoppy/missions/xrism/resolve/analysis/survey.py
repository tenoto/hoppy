"""Run and summarize an explicit multi-observation Resolve Fe-line survey."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

import yaml

STAGES = ('register', '01', '02', '03', '04', '05', '05b', '06', '07', 'observed_feka', 'observed_fekb')


def read_targets(path):
    data = yaml.safe_load(Path(path).read_text())
    if not isinstance(data, dict) or data.get('schema_version') != 1 or not isinstance(data.get('targets'), list):
        raise ValueError('Expected schema_version: 1 and targets list')
    seen = set()
    for target in data['targets']:
        obsid = str(target.get('obsid', ''))
        if len(obsid) != 9 or not obsid.isascii() or not obsid.isdigit() or obsid in seen:
            raise ValueError(f'Invalid or duplicate ObsID: {obsid}')
        seen.add(obsid)
        if not isinstance(target.get('name'), str) or not target['name'].strip():
            raise ValueError(f'Missing target name: {obsid}')
    return data['targets']


def fit_config(root, target, line):
    defaults = {'ka': ([6.20, 6.60], [6.25, 6.55], 'powerlaw+zbfeklor'),
                'kb': ([7.00, 7.18], [7.00, 7.15], 'powerlaw+zbfekblor')}
    fit, plot, model = defaults[line]
    config = dict(schema_version=1, obsid=str(target['obsid']), target=target['name'], model=model,
                  fit_energy_keV=fit, plot_energy_keV=plot, background_policy='display_only')
    overrides = target.get('fit_overrides', {}).get(line, {})
    if not isinstance(overrides, dict):
        raise ValueError('fit_overrides must contain mappings')
    config.update(overrides)
    return config


def commands(root, target, stages):
    obsid = str(target['obsid'])
    for stage in stages:
        if stage == 'register':
            yield stage, [sys.executable, '-m', 'hoppy', 'xrism', 'register', '--project-root', str(root), '--obsid', obsid]
        elif stage in ('observed_feka', 'observed_fekb'):
            line = stage[-2:]
            path = root / 'configs' / 'generated' / f'{obsid}_observed_fe{line}.yaml'
            yield stage, [sys.executable, '-m', 'hoppy', 'xrism', f'fe-{line}-fit', '--project-root', str(root), '--config', str(path)]
        else:
            config = target.get('resolve_config')
            if not config:
                raise ValueError(f'{obsid}: resolve_config required for stage {stage}')
            path = (root / config).resolve()
            if root not in path.parents or not path.is_file():
                raise ValueError(f'{obsid}: missing project-local Resolve config: {path}')
            yield stage, [sys.executable, '-m', 'hoppy', 'xrism', 'resolve', '--project-root', str(root), '--config', str(path), '--step', stage]


def collect(root, targets):
    rows = []
    for target in targets:
        obsid = str(target['obsid'])
        base = root / 'analysis' / 'xrism' / obsid / 'resolve'
        for line, model in (('ka', 'zbfeklor'), ('kb', 'zbfekblor')):
            runs = sorted(set(base.glob(f'*observed_fe{line}_{model}_hp_pxwo12n27_*/step.yaml')) |
                          set(base.glob(f'fe_{line}_{model}_hp_pxwo12n27_*/step.yaml')),
                          key=lambda p: p.parent.name.rsplit('_', 1)[-1])
            row = dict(obsid=obsid, target=target['name'], energy_frame='observed',
                       line=f'Fe K{line}', status='missing', model=f'powerlaw+{model}',
                       statistic='', dof='', observation_date='', exposure_ks='',
                       redshift='', velocity='', line_norm='', result_yaml='', result_html='')
            if runs:
                step = runs[-1]
                state = yaml.safe_load(step.read_text()) or {}
                row.update(status=state.get('status', 'unknown'),
                           observation_date=state.get('metadata', {}).get('observation_date', ''),
                           exposure_ks=state.get('metadata', {}).get('exposure_ks', ''),
                           result_html=str(step.parent / 'index.html'))
                fits = sorted((step.parent / 'output').glob('*_fit_result.yaml'))
                if state.get('status') == 'complete' and fits:
                    result = yaml.safe_load(fits[0].read_text()) or {}
                    pars = {p['name']: p.get('value') for p in result.get('parameters', [])}
                    row.update(statistic=result.get('statistic', ''), dof=result.get('dof', ''),
                               redshift=pars.get('Redshift', ''), velocity=pars.get('Velocity', ''),
                               line_norm=result.get('parameters', [{}])[-1].get('value', ''),
                               result_yaml=str(fits[0]))
            rows.append(row)
    return rows


def export(root, targets):
    out = root / 'analysis' / 'survey'
    out.mkdir(parents=True, exist_ok=True)
    rows = collect(root, targets)
    (out / 'fit_summary.yaml').write_text(yaml.safe_dump(dict(schema_version=1, rows=rows), allow_unicode=True, sort_keys=False))
    with (out / 'fit_summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else ['obsid'])
        writer.writeheader(); writer.writerows(rows)
    try:
        from openpyxl import Workbook
    except ImportError:
        print('Excel export skipped: install openpyxl', file=sys.stderr)
    else:
        book = Workbook(); sheet = book.active; sheet.title = 'Observed fits'
        sheet.append(list(rows[0]) if rows else ['obsid'])
        for row in rows: sheet.append(list(row.values()))
        sheet.freeze_panes = 'A2'; sheet.auto_filter.ref = sheet.dimensions
        book.save(out / 'fit_summary.xlsx')
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root', type=Path, required=True)
    parser.add_argument('--targets', type=Path, required=True)
    parser.add_argument('--stages', nargs='+', choices=STAGES, default=list(STAGES))
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args(argv)
    root = args.project_root.expanduser().resolve()
    from hoppy.config.project import project_archive
    archive = project_archive(root)
    targets = read_targets(args.targets)
    selected = [t for t in targets if t.get('enabled', False)]
    if not selected: raise ValueError('No targets enabled in targets.yaml')
    plan = [(t, stage, cmd) for t in selected for stage, cmd in commands(root, t, args.stages)]
    print(f'Archive: {archive}; targets: {len(selected)}; commands: {len(plan)}')
    for t, stage, cmd in plan: print(t['obsid'], stage, ' '.join(cmd))
    if not args.execute: return 0
    out = root / 'analysis' / 'survey'; out.mkdir(parents=True, exist_ok=True)
    run = out / ('batch_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
    run.mkdir(exist_ok=False)
    results = []; failed = set()
    for t, stage, cmd in plan:
        obsid = str(t['obsid'])
        if obsid in failed: continue
        if stage.startswith('observed_'):
            line = stage[-2:]
            cfg = root / 'configs' / 'generated' / f'{obsid}_observed_fe{line}.yaml'
            cfg.parent.mkdir(parents=True, exist_ok=True)
            cfg.write_text(yaml.safe_dump(fit_config(root, t, line), sort_keys=False))
        log = run / f'{obsid}_{stage}.log'
        with log.open('w') as stream:
            code = subprocess.run(cmd + ['--execute'], stdout=stream, stderr=subprocess.STDOUT, cwd=root).returncode
        results.append(dict(obsid=obsid, stage=stage, returncode=code, log=str(log)))
        print(obsid, stage, 'complete' if code == 0 else 'failed', flush=True)
        if code: failed.add(obsid)
    (run / 'execution.yaml').write_text(yaml.safe_dump(dict(schema_version=1, results=results), sort_keys=False))
    export(root, targets)
    print('Results:', out)
    return int(bool(failed))


if __name__ == '__main__': raise SystemExit(main())
