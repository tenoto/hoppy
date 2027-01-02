#!/usr/bin/env python3
"""Exploratory Resolve Fe K-alpha fit in analysis/, leaving process/ unchanged."""
import argparse
from datetime import datetime,timezone
import hashlib
import html
import json
import os
from pathlib import Path
import subprocess
import sys
import traceback

import numpy as np
import yaml
from astropy.io import fits



def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def inputs(root, obsid):
    from hoppy.execution import workflow as w
    obs=root/'process/xrism'/obsid/'resolve'
    wf=w.read(obs/'workflow.yaml')
    if wf.get('obsid')!=obsid:raise ValueError('ObsID does not match Resolve workflow')
    names={'04':'hp.pi','05':f'xa{obsid}_resolve_hp_core.rmf',
           '05_arf':f'xa{obsid}_resolve_hp_core.arf',
           '05_elc':f'xa{obsid}_resolve_hp_elc.rmf',
           '05_elc_arf':f'xa{obsid}_resolve_hp_elc.arf',
           '05b':f'xa{obsid}_resolve_hp_nxb.pi'}
    chosen={}
    for key,name in names.items():
        # 05b is a distinct workflow stage, not an output of step 05.
        number='05b' if key=='05b' else key[:2]
        entry=w.adopted(wf,number)
        folder=obs/entry['directory']
        state=w.read(folder/'step.yaml')
        path=folder/'output'/name
        if not path.is_file() or state.get('status')!='complete':raise FileNotFoundError(path)
        rel=path.relative_to(folder).as_posix()
        if state.get('output_hashes',{}).get(rel)!=sha(path):raise ValueError('Changed input: '+str(path))
        chosen[key]=path
    return chosen


def nxb_curve(source,nxb,rmf,plot):
    """Exposure and BACKSCAL-scaled NXB for display, never for the likelihood."""
    with fits.open(source) as s, fits.open(nxb) as b, fits.open(rmf) as r:
        src,bg,eb=s['SPECTRUM'],b['SPECTRUM'],r['EBOUNDS']
        np.testing.assert_array_equal(src.data['CHANNEL'],bg.data['CHANNEL'])
        np.testing.assert_array_equal(src.data['CHANNEL'],eb.data['CHANNEL'])
        for h in (src,bg):
            if 'BACKSCAL' in h.columns.names or 'AREASCAL' in h.columns.names:
                raise ValueError('Vector BACKSCAL/AREASCAL needs separate review')
            if float(h.header.get('AREASCAL',1))!=1:
                raise ValueError('Non-unit AREASCAL needs separate review')
        ratio=float(src.header['BACKSCAL'])/float(bg.header['BACKSCAL'])
        exposure=float(bg.header['EXPOSURE'])
        if not np.isfinite([ratio,exposure]).all() or min(ratio,exposure)<=0:
            raise ValueError('Invalid NXB scaling/exposure')
        rate=np.asarray(bg.data['RATE'],float) if 'RATE' in bg.columns.names else np.asarray(bg.data['COUNTS'],float)/exposure
        lo=np.asarray(eb.data['E_MIN'],float);hi=np.asarray(eb.data['E_MAX'],float)
        if any(str(eb.columns[k].unit).lower()!='kev' for k in ('E_MIN','E_MAX')):
            raise ValueError('EBOUNDS must be in keV')
        np.testing.assert_allclose(lo[1:],hi[:-1],atol=1e-6,rtol=1e-6)
        if not np.isfinite(rate).all() or np.any(rate<0):raise ValueError('Invalid NXB rates')
        edges=np.r_[lo[0],hi];cumulative=np.r_[0.,np.cumsum(rate*ratio)]
        x=np.asarray(plot['energy']);dx=np.asarray(plot['energy_error'])
        return ((np.interp(x+dx,edges,cumulative)-np.interp(x-dx,edges,cumulative))/(2*dx)).tolist(),ratio


def draw(out,record,meta,stem,obsid,target,plot_band):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    p=record['plot'];e=np.asarray(p['energy']);r=np.asarray(p['residual']);data=np.asarray(p['data'])
    model=data-r
    fig,(ax,bx)=plt.subplots(2,1,sharex=True,figsize=(10,7),
        gridspec_kw={'height_ratios':[3,1],'hspace':0.04})
    ax.errorbar(e,data,yerr=p['data_error'],fmt='k.',markersize=3,label='Resolve Hp data')
    ax.plot(e,model,'r-',lw=1.5,label=record['model'].replace('+',' + '))
    ax.plot(e,p['nxb_comparison'],'--',color='tab:blue',lw=1.3,label='NXB (display only)')
    ax.legend(loc='best');ax.set_ylabel('Counts s⁻¹ keV⁻¹')
    bx.errorbar(e,r,yerr=p['residual_error'],fmt='k.',markersize=3)
    bx.axhline(0,color='r',lw=1);bx.set_ylabel('Residual');bx.set_xlabel('Energy (keV)')
    ax.set_title(f"{target} | XRISM/Resolve | ObsID {obsid} |  {meta['exposure_ks']:.1f} ks\n"
                 f"{meta['observation_date']} | C-stat/dof {record['statistic']:.1f}/{record['dof']}")
    bx.set_xlim(*plot_band)
    fig.subplots_adjust(left=.12,right=.97,bottom=.11,top=.88)
    for suffix in ('pdf','png'):fig.savefig(out/(stem+'_fit_spec.'+suffix),dpi=170)
    plt.close(fig)


def load_config(path, line='ka'):
    cfg=yaml.safe_load(Path(path).read_text())
    if not isinstance(cfg,dict) or cfg.get('schema_version')!=1:
        raise ValueError(f'Invalid Fe K-{line} configuration')
    obsid=str(cfg.get('obsid',''))
    if not obsid.isdigit() or len(obsid)!=9:raise ValueError('Expected nine-digit ObsID')
    for key in ('fit_energy_keV','plot_energy_keV'):
        band=cfg.get(key)
        if not isinstance(band,list) or len(band)!=2 or not 0<float(band[0])<float(band[1]):
            raise ValueError(f'Invalid {key}')
    expected={'ka':'powerlaw+zbfeklor','kb':'powerlaw+zbfekblor'}[line]
    if cfg.get('model')!=expected:raise ValueError(f'Expected {expected} model')
    if cfg.get('background_policy')!='display_only':
        raise ValueError('Only display_only NXB is implemented; background is not fitted')
    return cfg


def main(argv=None, *, line='ka'):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root',type=Path,required=True)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--xspec-python',type=Path,default=os.environ.get('HOPPY_XSPEC_PYTHON'))
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--execute',action='store_true')
    mode.add_argument('--dry-run',action='store_true')
    args=parser.parse_args(argv)
    cfg=load_config(args.config,line)
    obsid=cfg['obsid'];model_suffix=cfg['model'].split('+',1)[1]
    stem=f'xa{obsid}rsl_hp_pxwo12n27_fe{line}_'+model_suffix
    fit_band=tuple(map(float,cfg['fit_energy_keV']))
    plot_band=tuple(map(float,cfg['plot_energy_keV']))
    root=args.project_root.expanduser().resolve()
    from hoppy.config.project import project_archive
    project_archive(root)
    selected=inputs(root,obsid)
    if args.xspec_python is None:raise ValueError('Set HOPPY_XSPEC_PYTHON to HEASoft Python with PyXspec')
    probe=subprocess.run([str(args.xspec_python),'-c','import xspec; print(xspec.Xset.version)'],
                         capture_output=True,text=True,timeout=60)
    if probe.returncode:raise RuntimeError('PyXspec probe failed: '+probe.stderr[-2000:])
    from hoppy.execution import workflow as w
    meta=w.observation_metadata(root,obsid,'RESOLVE')
    with fits.open(selected['04']) as hd:
        meta['exposure_ks']=float(hd['SPECTRUM'].header['EXPOSURE'])/1000
    if not args.execute:
        print(f'Fe K-{line} preflight passed: {obsid}, {cfg.get("target",obsid)}')
        print('Inputs:',*(str(p) for p in selected.values()),sep='\n  ')
        print('NXB: display only; fit uses the gross source spectrum')
        return 0
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    base=root/'analysis/xrism'/obsid/'resolve'
    number = '01' if line == 'ka' else '02'
    dest=base/(f'{number}_observed_fe{line}_{model_suffix}_hp_pxwo12n27_'+stamp)
    dest.mkdir(parents=True,exist_ok=False)
    out=dest/'output';out.mkdir();logs=dest/'logs';logs.mkdir()
    state={'status':'running','started_at':datetime.now(timezone.utc).isoformat(),
           'obsid':obsid,'target':cfg.get('target',obsid),'model':cfg['model'],
           'fit_energy_keV':list(fit_band),'plot_energy_keV':list(plot_band),
           'event_filter':'Resolve 06_pixels_hp (PI>=600, rise, proximity, pixels except 12/27, ITYPE==0)',
           'background_policy':'NXB displayed only; not subtracted or attached to XSPEC',
           'metadata':meta,
           'inputs':{k:{'path':str(v),'sha256':sha(v)} for k,v in selected.items()},
           'xspec_python':str(args.xspec_python),'xspec_version_probe':probe.stdout.strip()}
    w.save(dest/'config.yaml',dict(cfg,metadata=meta,inputs=state['inputs'],xspec_python=str(args.xspec_python)))
    links={f'{stem}_src.pi':'04',f'{stem}_core.rmf':'05',f'{stem}_core.arf':'05_arf',
           f'{stem}_elc.rmf':'05_elc',f'{stem}_elc.arf':'05_elc_arf',f'{stem}_nxb.pi':'05b'}
    try:
        for name,key in links.items():(out/name).symlink_to(selected[key])
        (dest/'worker_config.json').write_text(json.dumps({'energy_keV':list(fit_band),'stem':stem,
                                                          'model':cfg['model']}))
        cmd=[str(args.xspec_python),'-m','hoppy.missions.xrism.resolve.analysis.fe_ka_worker','../worker_config.json']
        state['command']=cmd
        env=os.environ.copy()
        package_root=str(Path(__file__).resolve().parents[5])
        env['PYTHONPATH']=package_root+os.pathsep+env.get('PYTHONPATH','')
        with (logs/'stdout.log').open('w') as stdout,(logs/'stderr.log').open('w') as stderr:
            code=subprocess.run(cmd,cwd=out,stdout=stdout,stderr=stderr,env=env).returncode
        if code:raise RuntimeError(f'PyXspec exited {code}; see {logs}')
        result=json.loads((out/(stem+'_fit_result.json')).read_text())
        bg,ratio=nxb_curve(selected['04'],selected['05b'],selected['05'],result['plot'])
        result['plot']['nxb_comparison']=bg
        result.update(plot_energy_keV=list(plot_band),nxb_backscal_ratio=ratio)
        (out/(stem+'_fit_result.json')).write_text(json.dumps(result,indent=2,allow_nan=False))
        draw(out,result,meta,stem,obsid,state['target'],plot_band)
        w.save(out/(stem+'_fit_result.yaml'),{k:v for k,v in result.items() if k!='plot'})
        state.update(status='complete',statistic=result['statistic'],dof=result['dof'])
    except BaseException as exc:
        state.update(status='failed',error=str(exc))
        (logs/'wrapper_error.log').write_text(traceback.format_exc())
        raise
    finally:
        state['finished_at']=datetime.now(timezone.utc).isoformat()
        w.save(dest/'step.yaml',state)
        items=''.join(f'<li><a href="output/{html.escape(p.name)}">{html.escape(p.name)}</a></li>'
                      for p in sorted(out.iterdir()) if p.is_file() and not p.is_symlink())
        (dest/'index.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
             f'<title>{html.escape(state["target"])} Fe K-{line}</title><h1>{html.escape(state["target"])}: Fe K-{line} fit</h1>'
             f'<p>ObsID {obsid} | {html.escape(meta["observation_date"])} | {meta["exposure_ks"]:.1f} ks | '
             f'{html.escape(state["status"])}</p><p>XSPEC {html.escape(cfg["model"])}; velocity sigma and redshift free. '
             'Gross Hp spectrum fitted using C-stat; NXB comparison only. Core and ELC responses tied.</p>'
             f'<img style="max-width:100%" src="output/{stem}_fit_spec.png"><ul>'+items+'</ul></html>')
        _render_analysis_index(base,obsid)
    print('Fit result:',dest/'index.html',flush=True)
    return 0


def _render_analysis_index(base,obsid):
    rows=[]
    for step in sorted(set(base.glob('*observed_fe??_zbfek*lor_hp_pxwo12n27_*/step.yaml')) |
                       set(base.glob('fe_k?_zbfek*lor_hp_pxwo12n27_*/step.yaml'))):
        state=yaml.safe_load(step.read_text()) or {}
        rows.append(f'<tr><td><a href="{html.escape(step.parent.name)}/index.html">{html.escape(step.parent.name)}</a></td>'
                    f'<td>{html.escape(state.get("status","unknown"))}</td><td>{html.escape(str(state.get("statistic","")))}</td>'
                    f'<td>{html.escape(str(state.get("dof","")))}</td></tr>')
    base.joinpath('index.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8">'
        f'<title>XRISM/Resolve {obsid} analyses</title><h1>XRISM/Resolve {obsid} analyses</h1>'
        '<table><tr><th>Analysis</th><th>Status</th><th>C-stat</th><th>dof</th></tr>'+''.join(rows)+'</table></html>')


if __name__=='__main__':raise SystemExit(main())
