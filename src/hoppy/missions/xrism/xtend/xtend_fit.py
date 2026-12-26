"""Xtend step 07: reproducible XSPEC W-stat fit and native QDP/PLT plots."""
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

from astropy.io import fits

from . import xtend_fit_plot as fp
from . import xtend_response as xr

DEFAULT={'model':'tbabs*powerlaw','energy_keV':[1.,12.],
         'abundance':'wilm','cross_section':'vern',
         'parameters':{'1':{'values':[.018,.001,0.,0.,1.,10.],'frozen':True},
                       '2':{'values':[1.7,.01,-3.,-2.,9.,10.],'frozen':False},
                       '3':{'values':[.01,.0001,1e-10,1e-8,100.,100000.],'frozen':False}},
         'iterations':30,'stability_delta_stat':.01,'errors':False,
         'error_delta_stat':1.,'plot_sigma':10.,'plot_max_bins':200}


def settings(cfg):
    given=cfg.get('fit',{})
    if not isinstance(given,dict):raise ValueError('fit must be a mapping')
    allowed=set(DEFAULT)
    if set(given)-allowed:raise ValueError(f'Unknown fit settings: {set(given)-allowed}')
    s={**DEFAULT,**given}
    if not isinstance(s['model'],str) or not re.fullmatch(r'[A-Za-z0-9_+*() ]{1,100}',s['model']):
        raise ValueError('Invalid XSPEC model expression')
    band=s['energy_keV']
    if not isinstance(band,list) or len(band)!=2 or not all(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v) for v in band) or not .3<=band[0]<band[1]<=17.5:
        raise ValueError('Energy band must be within calibrated 0.3–17.5 keV')
    for key in ('iterations','plot_max_bins'):
        if type(s[key]) is not int or not 1<=s[key]<=200:raise ValueError(f'Invalid {key}')
    for key in ('plot_sigma','stability_delta_stat','error_delta_stat'):
        v=s[key]
        if isinstance(v,bool) or not isinstance(v,(float,int)) or not math.isfinite(v) or v<=0:raise ValueError(f'Invalid {key}')
    if type(s['errors']) is not bool:raise ValueError('errors must be true/false')
    for k in ('abundance','cross_section'):
        if not isinstance(s[k],str) or not re.fullmatch(r'[a-z0-9]{1,16}',s[k]):raise ValueError(f'Invalid {k}')
    p=s['parameters']
    if not isinstance(p,dict) or not p:raise ValueError('fit.parameters must be a mapping')
    for key,item in p.items():
        if not str(key).isdigit() or not isinstance(item,dict) or set(item)!={'values','frozen'} or type(item['frozen']) is not bool:
            raise ValueError('Invalid model parameter entry')
        v=item['values']
        if not isinstance(v,list) or len(v)!=6 or any(isinstance(n,bool) or not isinstance(n,(float,int)) or not math.isfinite(n) for n in v):
            raise ValueError('Each parameter needs six finite XSPEC values')
    return s


def python_with_xspec(cfg):
    python=os.environ.get('HOPPY_XSPEC_PYTHON') or cfg.get('xspec_python') or shutil.which('python')
    if not python:raise RuntimeError('Set HOPPY_XSPEC_PYTHON to the HEASoft Python with PyXspec')
    r=subprocess.run([python,'-c','import xspec; print(xspec.Xset.version)'],capture_output=True,text=True,timeout=60)
    if r.returncode:raise RuntimeError('PyXspec unavailable. Set HOPPY_XSPEC_PYTHON to HEASoft Python. '+r.stderr[-300:])
    print('PyXspec:',r.stdout.strip(),flush=True)
    return python


def plan(root,obs,wf,cfg):
    from . import xtend_pipeline as xp
    ql=xp.dependency(obs,wf,'06')
    qresult=xp.w.read(ql/'results.yaml')
    if qresult.get('science_validation')!='manual_review_pending' or not qresult.get('manual_review_required'):
        raise ValueError('Step 06 prefit QC is missing its review record')
    if qresult.get('fit_band_keV')!=settings(cfg)['energy_keV']:
        raise ValueError('Fit energy band changed since step 06; rerun 35')
    response=xp.dependency(obs,wf,'05');rec=xp.w.read(response/'results.yaml')
    products=rec.get('products',{})
    needed=('source_spectrum','background_spectrum','rmf','arf')
    if any(k not in products for k in needed):raise ValueError('Step 05 lacks a linked PI/RMF/ARF product')
    paths={k:xp.inside(response/'output'/products[k]['file'],response) for k in needed}
    for k,p in paths.items():
        if not p.is_file() or xp.sha(p)!=products[k]['sha256']:
            raise ValueError(f'Step-05 {k} file has changed')
    source=paths['source_spectrum'];bg=paths['background_spectrum']
    with fits.open(source) as hd, fits.open(bg) as bd:
        sh=hd['SPECTRUM'].header;bh=bd['SPECTRUM'].header
        for key,path in (('BACKFILE',bg),('RESPFILE',paths['rmf']),('ANCRFILE',paths['arf'])):
            if sh.get(key)!=path.name:raise ValueError(f'Unexpected source {key}')
        if 'RATE' in hd['SPECTRUM'].columns.names or 'RATE' in bd['SPECTRUM'].columns.names:
            raise ValueError('Expected Poisson count spectra, not rate-only FITS')
        if not {'COUNTS','CHANNEL'}<=set(hd['SPECTRUM'].columns.names) or not {'COUNTS','CHANNEL'}<=set(bd['SPECTRUM'].columns.names):
            raise ValueError('COUNT/CHANNEL columns missing')
        if len(hd['SPECTRUM'].data)!=len(bd['SPECTRUM'].data) or (hd['SPECTRUM'].data['CHANNEL']!=bd['SPECTRUM'].data['CHANNEL']).any():
            raise ValueError('Source/background channels differ')
        for spec in (hd['SPECTRUM'],bd['SPECTRUM']):
            h=spec.header
            if 'BACKSCAL' in spec.columns.names or 'AREASCAL' in spec.columns.names:
                raise ValueError('Vector scaling unsupported')
            if float(h.get('AREASCAL',1.))!=1.:raise ValueError('Nonunit AREASCAL needs explicit validation')
            if float(h.get('BACKSCAL',0))<=0 or float(h.get('EXPOSURE',0))<=0:
                raise ValueError('Invalid BACKSCAL or EXPOSURE')
        xr._verify_rmf(paths['rmf'],len(hd['SPECTRUM'].data))
    xr._verify_arf(paths['arf'],paths['rmf'])
    event=xp.inside(Path(rec['inputs']['event']['file']),root)
    if not event.is_file() or xp.sha(event)!=rec['inputs']['event']['sha256']:
        raise ValueError('Source event used by step 05 has changed')
    meta=fp.metadata(source,cfg['obsid'],cfg['target'],event)
    s=settings(cfg);gs=fp.ghostscript();qdp=fp.qdp_executable();py=python_with_xspec(cfg)
    stem=source.name.removesuffix('_spec.pi')
    if not re.fullmatch(r'xa'+re.escape(cfg['obsid'])+r'xtd_p\d+_src',stem):
        raise ValueError('Unexpected step-05 spectrum basename')
    return locals()


def fit(root,obs,wf,dest,cfg,execute,result):
    from . import xtend_pipeline as xp
    from ..resolve import reprocess as rp
    p=plan(root,obs,wf,cfg);prefix=p['stem'];paths=p['paths']
    result.update(inputs={k:{'file':str(v),'sha256':xp.sha(v)} for k,v in paths.items()},
                  model=p['s']['model'],energy_keV=p['s']['energy_keV'],
                  statistic='W-stat (XSPEC cstat with measured Poisson background)',
                  science_validation='pending: inspect response, background, pile-up and residual structure',
                  metadata=p['meta'],products={})
    if not execute:
        print('Fit source:',paths['source_spectrum'])
        print('Background:',paths['background_spectrum'])
        print('RMF/ARF:',paths['rmf'],paths['arf'])
        print('Model:',p['s']['model'],'band:',p['s']['energy_keV'],'W-stat; native QDP/PLT')
        return
    out=dest/'output';work=dest/'work'
    for k,source in paths.items():
        target=out/source.name
        shutil.copy2(source,target)
        result['products'][k]={'file':target.name,'sha256':xp.sha(target)}
    settings_json=dict(p['s'],pha_name=paths['source_spectrum'].name,
                       background_name=paths['background_spectrum'].name,
                       rmf_name=paths['rmf'].name,arf_name=paths['arf'].name,
                       product_prefix=prefix,metadata=p['meta'])
    (work/'fit_config.json').write_text(json.dumps(settings_json,indent=2))
    worker=Path(__file__).with_name('xtend_fit_worker.py')
    shutil.copy2(worker,work/'xtend_fit_worker.py')
    _,info,_,_=rp.environment()
    xp.command(dest,'pyxspec',[p['py'],str(work/'xtend_fit_worker.py'),str(work/'fit_config.json')],
               xp.env_for(dest,info),result,cwd=out,timeout=21600)
    file=out/(prefix+'_fit_result.json')
    if not file.is_file():raise RuntimeError('PyXspec did not produce fit result')
    record=json.loads(file.read_text());arrays=record.pop('plot')
    if record.get('status')!='complete':raise RuntimeError('Fit result incomplete')
    record['display_rebin']={'sigma':p['s']['plot_sigma'],'max_channels':p['s']['plot_max_bins'],
                             'fit_binning_changed':False}
    record['total_model_display']='XSPEC data minus absolute residual (folded model)'
    file.write_text(json.dumps({**record,'plot':arrays},indent=2,allow_nan=False))
    xp.w.save(out/(prefix+'_fit_result.yaml'),record)
    result['fit_result']={'file':prefix+'_fit_result.yaml','statistic':record['statistic'],
                          'dof':record['dof'],'convergence':record['convergence']}
    bg=arrays['background']
    result['commands'].append({'name':'qdp','argv':fp.render_qdp(out,prefix,record,arrays,bg),'cwd':str(out)})
    result['commands'].extend({'name':'ghostscript','argv':cmd,'cwd':str(out)} for cmd in fp.convert_plot(out,prefix,p['gs']))
    xcm=out/(prefix+'_best_fit.xcm')
    if not xcm.is_file():raise RuntimeError('Missing XSPEC session')
    xcm.write_text(xcm.read_text().replace(str(out)+'/', ''))
    (out/(prefix+'_README.txt')).write_text(
        f'Run xspec inside this directory, then @{xcm.name}\n'
        'The linked PHA has a measured local background; XSPEC cstat minimizes W-stat.\n'
        'The blue background curve is the XSPEC background plotting vector.\n'
        'chi2/dof is diagnostic and may be unreliable in sparse channels.\n'
        'QDP/PCO plot data, source model, local background and absolute residuals.\n'
        'Source, background, RMF and ARF are copied for transport.\n'
        'No physical source/response or pile-up validation is implied by convergence.\n')
    result['products'].update({k:{'file':v.name,'sha256':xp.sha(v)} for k,v in
        [('fit_session',xcm),('fit_plot_pdf',out/(prefix+'_spec.pdf')),
         ('fit_plot_png',out/(prefix+'_spec.png'))]})
    if record['convergence']['status']=='not_stable':
        raise RuntimeError('Fit not stable after 30 attempts; outputs retained for review')
