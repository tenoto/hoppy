"""Fit one Hp PHA with two tied source response components."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from . import science_products as sp
from .fit_products import prefix, ghostscript, metadata, convert_plot, qdp_executable, background_curve, render_qdp
from astropy.io import fits
import yaml


def probe(cfg):
    ghostscript();qdp_executable()
    python=os.environ.get('HOPPY_XSPEC_PYTHON') or cfg.get('python') or shutil.which('python')
    if not python:raise RuntimeError('Set HOPPY_XSPEC_PYTHON to a Python with PyXspec')
    result=subprocess.run([python,'-c','import xspec; print(xspec.Xset.version)'],capture_output=True,text=True,timeout=60)
    if result.returncode:raise RuntimeError('PyXspec unavailable. Set HOPPY_XSPEC_PYTHON to HEASoft Python.\n'+result.stderr[-2000:])
    print('PyXspec:',result.stdout.strip())
    return python


def run_fit(dest,response,cfg,python):
    old_stem=f"xa{cfg['obsid']}_resolve_hp"
    stem=prefix(cfg['obsid'])
    names={'hp.pi': stem+'_source.pi'}
    names.update({old_stem+'_'+part+ext:stem+'_'+part+ext
                  for part in ('core','elc') for ext in ('.rmf','.arf')})
    inputs=[response/'output'/name for name in names]
    # Metadata date fallback is the adopted reprocessed event file, never today's date.
    wf=yaml.safe_load((response.parent/'workflow.yaml').read_text())
    rep=response.parent/wf['adopted']['01']['directory']/'output'
    events=list(rep.glob(f"xa{cfg['obsid']}rsl_p0px1000_cl.evt*"))
    if len(events)!=1:raise ValueError('Expected one reprocessed Hp science event file for metadata')
    meta=metadata(inputs[0],cfg['obsid'],cfg['target'],events[0])
    inputs.append(events[0])
    nxb=response.parent/wf['adopted']['05b']['directory']/'output'/f"xa{cfg['obsid']}_resolve_hp_nxb.pi"
    if not nxb.is_file():raise FileNotFoundError(nxb)
    inputs.append(nxb)
    gs=ghostscript();qdp_executable()
    st=sp.Step(dest,{},[],cfg,inputs);error=None
    try:
        for old,new in names.items():
            p=response/'output'/old
            if old=='hp.pi':
                shutil.copy2(p,dest/'output'/new)
                # A split response requires the XCM; do not imply a single RMF is sufficient.
                with fits.open(dest/'output'/new,mode='update') as hdus:
                    hdus['SPECTRUM'].header.update(RESPFILE='NONE',ANCRFILE='NONE',BACKFILE='NONE')
                    hdus['SPECTRUM'].header.add_history('Load BOTH core and ELC via the accompanying XCM; NXB not applied.')
                    for hdu in hdus:hdu.add_checksum()
            else:
                (dest/'output'/new).symlink_to(os.path.relpath(p,dest/'output'))
        shutil.copy2(nxb,dest/'output'/f'{stem}_nxb.pi')
        settings=json.loads(json.dumps(cfg['fit']))
        settings['plot_sigma']=cfg['fit'].get('qdp_plot_sigma',10.0)
        settings['plot_max_bins']=cfg['fit'].get('qdp_plot_max_bins',200)
        settings.update(response_stem=stem,product_prefix=stem,pha_name=names['hp.pi'],metadata=meta)
        (dest/'config.json').write_text(json.dumps(settings,indent=2))
        worker=Path(__file__).with_name('xspec_worker.py')
        shutil.copy2(worker,dest/'work/xspec_worker.py')
        shutil.copy2(Path(__file__).with_name('fit_products.py'),dest/'work/fit_products.py')
        cmd=[python,str(dest/'work/xspec_worker.py'),'../config.json']
        st.state['commands']=[cmd]
        st.state['code_sha256']={p.name:sp.sha(p) for p in (worker,Path(__file__),Path(__file__).with_name('fit_products.py'))}
        sp.save(dest/'step.yaml',st.state)
        env=st.env
        with (dest/'logs/stdout.log').open('w') as out,(dest/'logs/stderr.log').open('w') as err:
            result=subprocess.run(cmd,cwd=dest/'output',env=env,stdout=out,stderr=err)
        if result.returncode:raise RuntimeError('PyXspec/native PLT failed; see 07 logs')
        record=json.loads((dest/'output'/f'{stem}_fit_result.json').read_text());plot=record.pop('plot')
        if record['status']!='complete':raise RuntimeError('Fit worker incomplete')
        bg,nxb_record=background_curve(dest/'output'/names['hp.pi'],dest/'output'/f'{stem}_nxb.pi',dest/'output'/f'{stem}_core.rmf',plot)
        record['nxb_display']=nxb_record
        record['display_rebin']={'sigma':settings['plot_sigma'],'max_channels':settings['plot_max_bins'],'fit_binning_changed':False}
        record['total_model_display']='data minus absolute residual: total folded core + ELC prediction'
        # Add the comparison and display metadata to both persistent result forms.
        full_record={**record,'plot':plot,'nxb_plot':bg.tolist()}
        (dest/'output'/f'{stem}_fit_result.json').write_text(json.dumps(full_record,indent=2,allow_nan=False))
        sp.save(dest/'output'/f'{stem}_fit_result.yaml',record)
        st.state['commands'].append(render_qdp(dest/'output',stem,record,plot,bg))
        st.state['commands'].extend(convert_plot(dest/'output',stem,gs))
        # Xset.save can emit absolute paths: normalize only this output directory.
        xcm=dest/'output'/f'{stem}_best_fit.xcm'
        xcm.write_text(xcm.read_text().replace(str(dest/'output')+'/', ''))
        (dest/'output'/f'{stem}_README.txt').write_text(
            'Run XSPEC in this directory and @'+xcm.name+'\n'
            'One PHA with TWO responses; keep all core/ELC model parameters tied.\n'
            'RMF/ARF are relative symlinks. When moving files, copy with symlinks dereferenced.\n'
            'C-stat is minimized. chi2/dof is diagnostic only, possibly invalid for sparse bins.\n'
            'Exposure is the PHA EXPOSURE keyword, not inferred from GTI duration.\n'
            'Observation dates and TIMESYS are from FITS headers. NXB is not applied.\n'
            'PDF and PNG are conversions of the native XSPEC/PLT PostScript.\n'
            'QDP/PCO use XSPEC display arrays plus the separately normalized NXB.\n'
            'Run qdp '+stem+'_fit_plot.qdp to view the styled plot.\n'
            'Total model is red solid; NXB is blue dotted; residual zero is red solid.\n'
            'Residual is data minus total model, in counts/s/keV.\n')
        if record['convergence']['status']=='not_stable':raise RuntimeError('Fit not stable; outputs retained for review, not adopted')
    except BaseException as exc:error=exc;raise
    finally:st.finish(error)
    return dest
