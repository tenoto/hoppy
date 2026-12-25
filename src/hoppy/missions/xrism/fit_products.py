"""Naming and native XSPEC/PLT plotting; no matplotlib rendering."""
import math
import os
from pathlib import Path
import re
import shutil
import subprocess


def prefix(obsid):
    if not re.fullmatch(r'[0-9]{9}', str(obsid)):
        raise ValueError('ObsID must be a nine-digit string')
    return f'xa{obsid}rsl_hp_pxwo12n27'


def ghostscript():
    for candidate in (os.environ.get('HOPPY_GS'), shutil.which('gs'),
                      '/opt/homebrew/bin/gs', '/usr/local/bin/gs'):
        if candidate and Path(candidate).is_file() and os.access(candidate, os.X_OK):
            return str(Path(candidate).resolve())
    raise RuntimeError('Ghostscript is required for native QDP PDF/PNG export. Install with: brew install ghostscript; or set HOPPY_GS.')


def metadata(pha, obsid, target, fallback=None):
    from astropy.io import fits
    def header(path, ext):
        with fits.open(path) as hdus:
            hdr = hdus[0].header.copy()
            hdr.update(hdus[ext].header)
            return hdr
    h = header(pha, 'SPECTRUM')
    exposure = float(h['EXPOSURE'])
    if not math.isfinite(exposure) or exposure <= 0:
        raise ValueError('PHA EXPOSURE must be finite and positive')
    other = header(fallback, 'EVENTS') if fallback is not None else {}
    sources = {}
    def get(key):
        for label, hdr in ((str(pha), h), (str(fallback), other)):
            if key in hdr and str(hdr[key]).strip():
                sources[key] = label
                return str(hdr[key]).strip()
        raise ValueError(f'Missing observation metadata: {key}')
    if get('OBS_ID') != obsid:
        raise ValueError('PHA/event ObsID mismatch')
    telescope, instrument = get('TELESCOP'), get('INSTRUME')
    if telescope.upper() != 'XRISM' or instrument.upper() != 'RESOLVE':
        raise ValueError('Expected XRISM/Resolve spectrum')
    return dict(obsid=obsid, target=target, instrument='XRISM/Resolve',
                exposure_seconds=exposure, exposure_source=str(pha),
                date_obs=get('DATE-OBS'), date_end=get('DATE-END'),
                timesys=get('TIMESYS'), header_sources=sources)


def safe_label(value):
    # FITS/model text must not become an extra PLT command or PGPLOT escape.
    return re.sub(r'[^A-Za-z0-9 .,:;_+*/=()<>!?%\-]', ' ', str(value))


def convert_plot(folder, stem, gs):
    commands=[]
    for device, suffix in (('pdfwrite', '.pdf'), ('png16m', '.png')):
        output = stem + '_spec' + suffix
        cmd = [gs, '-dSAFER', '-dBATCH', '-dNOPAUSE', '-sDEVICE='+device,
               '-dAutoRotatePages=/None', '-r180', '-sOutputFile='+output,
               stem+'_spec.ps']
        commands.append(cmd)
        result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True)
        (folder.parent/'logs'/('convert'+suffix+'.log')).write_text(result.stdout+'\n'+result.stderr)
        if result.returncode:
            raise RuntimeError('Ghostscript failed; see convert'+suffix+'.log')
        magic = b'%PDF' if suffix == '.pdf' else b'\x89PNG\r\n\x1a\n'
        if not (folder/output).read_bytes().startswith(magic):
            raise RuntimeError('Invalid converted plot: '+output)
    return commands


def qdp_executable():
    candidate=shutil.which('qdp')
    if not candidate:raise RuntimeError('qdp is required; initialize HEASoft with hea.')
    return candidate


def integrate_rates(edges, rates, low, high):
    """Integrate channel rates into display bins, preserving counts/sec."""
    import numpy as np
    edges,rates,low,high=map(lambda x:np.asarray(x,dtype=float),(edges,rates,low,high))
    if len(edges)!=len(rates)+1 or np.any(np.diff(edges)<=0):raise ValueError('Invalid channel boundaries')
    if np.any(high<=low) or np.any(low<edges[0]-1e-6) or np.any(high>edges[-1]+1e-6):raise ValueError('Plot bin outside response range')
    if not all(np.isfinite(a).all() for a in (edges,rates,low,high)) or np.any(rates<0):raise ValueError('Invalid NXB rate')
    cumulative=np.r_[0.,np.cumsum(rates)]
    return (np.interp(high,edges,cumulative)-np.interp(low,edges,cumulative))/(high-low)


def background_curve(pha,nxb,rmf,plot):
    """NXB comparison only: do not attach a background to the XSPEC fit."""
    import numpy as np
    from astropy.io import fits
    with fits.open(pha) as src,fits.open(nxb) as bg,fits.open(rmf) as response:
        s,b=src['SPECTRUM'],bg['SPECTRUM'];eb=response['EBOUNDS']
        np.testing.assert_array_equal(s.data['CHANNEL'],b.data['CHANNEL'])
        np.testing.assert_array_equal(s.data['CHANNEL'],eb.data['CHANNEL'])
        # Scalar scaling only; fail rather than silently mis-normalize a vector.
        for spec in (s,b):
            if 'BACKSCAL' in spec.columns.names or 'AREASCAL' in spec.columns.names:
                raise ValueError('Vector BACKSCAL/AREASCAL is not supported for NXB display')
            if float(spec.header.get('AREASCAL',1))!=1:
                raise ValueError('Non-unit AREASCAL requires explicit NXB display review')
        scales=[float(spec.header['BACKSCAL']) for spec in (s,b)]
        if not all(math.isfinite(v) and v>0 for v in scales):raise ValueError('Invalid BACKSCAL')
        scale=scales[0]/scales[1]
        exposure=float(b.header['EXPOSURE'])
        if not math.isfinite(exposure) or exposure<=0:raise ValueError('Invalid NXB EXPOSURE')
        rate=np.asarray(b.data['RATE'],float) if 'RATE' in b.columns.names else np.asarray(b.data['COUNTS'],float)/exposure
        e0=np.asarray(eb.data['E_MIN'],float);e1=np.asarray(eb.data['E_MAX'],float)
        np.testing.assert_allclose(e0[1:],e1[:-1],rtol=1e-6,atol=1e-6)
        if any(str(eb.columns[k].unit).lower()!='kev' for k in ('E_MIN','E_MAX')):
            raise ValueError('EBOUNDS units must be keV')
        x=np.asarray(plot['energy']);dx=np.asarray(plot['energy_error'])
        rates=integrate_rates(np.r_[e0[0],e1],rate*scale,x-dx,x+dx)
    return rates,dict(file=str(nxb),exposure_seconds=exposure,source_to_nxb_backscal_ratio=scale,
                      use='display comparison only; no subtraction and not fitted',
                      rebin='integrated over XSPEC display-bin energy bounds')


def plot_commands(meta,model,statistic,dof,chi,xlim,ylim,reslim):
    # Independent QDP session: fixed vector IDs, no inherited XSPEC annotations.
    title=safe_label(f"{meta['target']}  {meta['instrument']}  ObsID {meta['obsid']}  Exposure {meta['exposure_seconds']/1000:.1f} ks")
    if meta['target']=='3C273':title=title.replace('3C273','3C 273',1)
    dates=safe_label(f"{meta['date_obs'][:19]} -- {meta['date_end'][:19]} ({meta['timesys']})")
    cmds=['device /null','csize 1.25','font roman','time off','label file',
          'xaxis 1','color off 1..6','line off 1..6','marker off 1..6',
          'window 1','location 0 0.32 1 0.86','viewport 0.14 0 0.95 1',
          'yplot on 2 3 4','color 1 on 2','color 2 on 3','color 4 on 4',
          'error on 2','error off 3 4','line on 3 4','lstyle 1 on 3','lstyle 4 on 4',
          'lwidth 2 on 3 4','marker 1 on 2','log x on','log y on',
          f'rescale x {xlim[0]} {xlim[1]}',f'rescale y {ylim[0]} {ylim[1]}',
          'label nx off','label x','label y Counts s\\u-1\\d keV\\u-1\\d','label pos y 1.6',
          'label top','label ot',
          f'label 20 vpos 0.55 0.970 justify center csize 1.20 "{title}"',
          # Legends: explicit color, line disabled (no inherited green leader).
          'label 21 vpos 0.18 0.510 justify left csize 0.85 color 1 "Data (Hp)"',
          'label 22 vpos 0.18 0.476 justify left csize 0.85 color 2 "Model: '+safe_label(model)+' (total)"',
          'label 23 vpos 0.18 0.442 justify left csize 0.85 color 4 "Background: NXB (dotted; not fitted)"',
          f'label 24 vpos 0.18 0.408 justify left csize 0.85 color 1 "C-stat/dof = {statistic:.2f}/{dof}"',
          f'label 25 vpos 0.18 0.374 justify left csize 0.85 color 1 "chi2/dof = {chi:.2f}/{dof} (diagnostic)"',
          'window 2','location 0 0.12 1 0.32','viewport 0.14 0 0.95 1',
          'yplot on 5 6','color 1 on 5','color 2 on 6','line off 5','line on 6',
          'error on 5','error off 6','marker 1 on 5','lstyle 1 on 6','lwidth 2 on 6',
          'log x on','log y off',f'rescale x {xlim[0]} {xlim[1]}',
          f'rescale y {reslim[0]} {reslim[1]}',
          'label x Energy (keV)','label y Residual',
          'label pos y 1.6','window all',
          'label top','label ot',
          f'label 27 vpos 0.55 0.915 justify center csize 0.80 color 1 "{dates}"',
          'label 26 vpos 0.18 0.292 justify left csize 0.7 color 1 '+
          '"Data - model (counts s\\u-1\\d keV\\u-1\\d)"']
    return cmds


def render_qdp(folder,stem,record,plot,nxb):
    import numpy as np
    # Absolute residuals have rate-density units; their difference from data is
    # the folded TOTAL prediction, even when Plot.model returns one source.
    total=np.asarray(plot['data'])-np.asarray(plot['residual'])
    if np.any(total<=0) or not np.isfinite(total).all():raise ValueError('Invalid total model for logarithmic plot')
    x=np.asarray(plot['energy']);dx=np.asarray(plot['energy_error'])
    data=np.asarray(plot['data']);err=np.asarray(plot['data_error'])
    res=np.asarray(plot['residual']);re=np.asarray(plot['residual_error'])
    bg=np.asarray(nxb)
    if not (len(bg)==len(x) and all(np.isfinite(v).all() for v in (x,dx,data,err,res,re,bg))):raise ValueError('Invalid plotting arrays')
    positive=np.r_[data[data>0],total,bg[bg>0]]
    ymin=float(positive.min())/2;ymax=float(np.max(data+err))*1.6
    rlo=float(np.min(res-re));rhi=float(np.max(res+re));pad=max(rhi-rlo,1e-6)*.12
    commands=plot_commands(record['metadata'],record['model'],record['statistic'],record['dof'],record['test_statistic']['value'],
                           (float((x-dx).min()),float((x+dx).max())),(ymin,ymax),(min(rlo,0)-pad,max(rhi,0)+pad))
    pco=folder/(stem+'_fit_plot.pco');pco.write_text('\n'.join(commands)+'\n')
    # Vectors: 1=x +/- dx; 2=data +/- err; 3=total; 4=NXB;
    # 5=absolute residual +/- err; 6=zero reference. No green/source curve.
    values=np.column_stack([x,dx,data,err,total,bg,res,re,np.zeros_like(x)])
    qdp=folder/(stem+'_fit_plot.qdp')
    with qdp.open('w') as out:
        out.write('READ SERR 1 2 5\n@'+pco.name+'\n')
        out.write('! Energy dE Data dData TotalModel NXB Residual dResidual Zero\n')
        for row in values:
            out.write(' '.join('NO' if i==5 and v<=0 else f'{v:.10g}' for i,v in enumerate(row))+'\n')
    np.savetxt(folder/(stem+'_fit_plot.csv'),values,delimiter=',',
               header='energy_keV,energy_error,data,data_error,total_model,nxb,residual,residual_error,zero')
    exe=qdp_executable()
    cmd=[exe,qdp.name]
    # The device is /null during initial plot; produce exactly one hardcopy.
    script='hardcopy '+stem+'_spec.ps/cps\nquit\n'
    completed=subprocess.run(cmd,cwd=folder,input=script,capture_output=True,text=True,timeout=120)
    log=completed.stdout+'\n'+completed.stderr
    (folder.parent/'logs/qdp.log').write_text(log)
    ps=folder/(stem+'_spec.ps')
    if completed.returncode or not ps.is_file() or not ps.read_bytes().startswith(b'%!PS'):
        raise RuntimeError('QDP render failed; see logs/qdp.log')
    if re_search_plot_error(log):raise RuntimeError('PLT reported a plotting error; see logs/qdp.log')
    return cmd


def re_search_plot_error(log):
    return re.search(r'%PGPLOT.*(?:error|invalid|unrecognized)|unrecognized command|unknown command|invalid command',log,re.I) is not None
