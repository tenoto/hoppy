"""Four review figures; no automatic scientific acceptance."""
from pathlib import Path
import numpy as np
from astropy.io import fits
from .screen_events import merged, duration
from .science_products import save, sha


def pyplot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def finish(fig,out,name):
    fig.tight_layout()
    for suffix in ('png','pdf'): fig.savefig(out/f'{name}.{suffix}',dpi=150)
    pyplot().close(fig)


def screening_plots(dest,data,selections,clgti,good,overlap):
    plt=pyplot();out=dest/'output'
    samples={'input_cl':np.ones(len(data),bool),**selections}
    labels=list(samples);sizes=[int(m.sum()) for m in samples.values()]
    edges=np.arange(0,30.0001,.05);exposure=duration(clgti)
    fig,ax=plt.subplots(figsize=(11,5))
    for label,mask in samples.items():
        n,_=np.histogram(data['PI'][mask]*.0005,edges)
        ax.step((edges[1:]+edges[:-1])/2,np.where(n>0,n/exposure/.05,np.nan),where='mid',label=label)
    ax.set(xlabel='PI energy (keV)',ylabel='Counts / GTI second / keV',yscale='log',xlim=(.3,12),title='Selection spectra (50 eV display bins; no background correction)')
    ax.legend(fontsize=8);finish(fig,out,'selection_spectra')
    fig,axes=plt.subplots(1,2,figsize=(12,5),sharey=True)
    retained=[100*n/sizes[0] if sizes[0] else 0 for n in sizes]
    for ax,vals,xlabel in zip(axes,[sizes,retained],['Events','Retained / input cl (%)']):
        ax.barh(labels,vals);ax.set_xlabel(xlabel)
    axes[0].invert_yaxis();fig.suptitle('02_rise and 03_proximity are parallel branches from 01_pi')
    finish(fig,out,'event_retention')
    origin=clgti[0][0];fig,ax=plt.subplots(figsize=(12,4))
    rows={'Input cl':clgti,'PSP good candidate (not applied)':good,'cl ∩ PSP (not applied)':overlap,'Final (unchanged)':clgti}
    for i,(label,gti) in enumerate(rows.items()):
        ax.broken_barh([((a-origin)/1000,(b-a)/1000) for a,b in merged(gti)],(i-.3,.6))
    ax.set(yticks=range(4),yticklabels=list(rows),xlabel='Time from cl GTI start (ks)',title='GTI comparison — PSP evaluate_only; final GTI equals input')
    finish(fig,out,'gti_comparison')
    save(out/'plot_data.yaml',{'counts':dict(zip(labels,sizes)),'retained_percent':dict(zip(labels,retained)),
        'parents':{'01_pi':'input_cl','02_rise':'01_pi','03_proximity':'01_pi','04_rise_proximity':['02_rise','03_proximity'],
                   '05_pixels_allgrades':'04_rise_proximity','06_pixels_hp':'05_pixels_allgrades'},
        'GTI':rows,'time_origin_seconds':float(origin),'final_GTI_changed':False})


def gain_plots(source,out,header):
    """COR_FIT is dimensionless, not a line centroid offset in eV.

    TIME +/- TELAPSE/2 is only an approximate sampling span: TIME may be
    an event mean, not the exact midpoint. Never infer gain validity from it.
    """
    plt=pyplot();records=[]
    origin=float(header.get('TSTART',0));stop=float(header.get('TSTOP',origin))
    for number,path in enumerate(sorted(source.glob('*.ghf*'))):
        with fits.open(path) as h:
            if 'DRIFT_ENERGY' not in h:
                records.append({'file':path.name,'status':'unsupported_no_DRIFT_ENERGY'});continue
            hd=h['DRIFT_ENERGY'];names=set(hd.columns.names)
            if not {'TIME','PIXEL','COR_FIT'}<=names:
                records.append({'file':path.name,'status':'unsupported_columns','columns':sorted(names)});continue
            # Compare time references before plotting against event observation boundaries.
            ref=dict(h[0].header);ref.update(dict(hd.header))
            def mjd(v): return v.get('MJDREF',float(v.get('MJDREFI',0))+float(v.get('MJDREFF',0)))
            compatible=(ref.get('TIMESYS')==header.get('TIMESYS') and ref.get('TIMEUNIT')=='s'
                        and float(ref.get('TIMEZERO',0))==0 and abs(mjd(ref)-mjd(header))<1e-10)
            if not compatible:
                records.append({'file':path.name,'status':'time_reference_mismatch_or_missing'});continue
            d=hd.data;fig,axes=plt.subplots(6,6,figsize=(15,12),sharex=True)
            detail={}
            for pix,ax in enumerate(axes.flat):
                rows=d[d['PIXEL']==pix];t=np.asarray(rows['TIME'],float);v=np.asarray(rows['COR_FIT'],float)
                valid=np.isfinite(t)&np.isfinite(v)&(v>0)
                # FITS TNULL sentinel values may be finite; also exclude those.
                for key,arr in [('COR_FIT',v),('TIME',t)]:
                    null=hd.header.get('TNULL'+str(hd.columns.names.index(key)+1))
                    if null is not None:valid &= arr!=null
                order=np.argsort(t[valid]);ax.plot((t[valid][order]-origin)/1000,v[valid][order],'.',ms=3)
                if 'TELAPSE' in names:
                    span=np.asarray(rows['TELAPSE'],float)
                    for x,w,ok in zip(t,span,valid):
                        if ok and np.isfinite(w) and w>=0:
                            ax.axvspan((x-w/2-origin)/1000,(x+w/2-origin)/1000,color='C0',alpha=.12)
                ax.set_title(f'Pixel {pix} ({int(valid.sum())}/{len(rows)})',fontsize=8)
                ax.tick_params(labelsize=6);ax.grid(alpha=.2)
                if stop>origin:ax.set_xlim(0,(stop-origin)/1000)
                if not valid.any():ax.text(.5,.5,'No valid samples',transform=ax.transAxes,ha='center',fontsize=7)
                bad=np.isfinite(t)&~valid
                if bad.any():ax.plot((t[bad]-origin)/1000,np.full(bad.sum(),.08),'rx',transform=ax.get_xaxis_transform(),ms=3)
                detail[pix]={'rows':len(rows),'valid':int(valid.sum()),'invalid':int((~valid).sum()),
                    'time_seconds':t[valid].tolist(),'cor_fit':v[valid].tolist()}
            fig.supxlabel('Time from event TSTART (ks)');fig.supylabel('COR_FIT (dimensionless)')
            fig.suptitle(path.name+'\nDots: fitted gain correction; shaded: approximate calibration spans; unshaded ≠ invalid gain',fontsize=10)
            finish(fig,out,f'gain_time_{number+1:02d}')
            records.append({'file':path.name,'sha256':sha(path),'status':'plotted','pixels':detail})
    result={'status':'pending_review' if any(r.get('status')=='plotted' for r in records) else 'unavailable',
       'definition':'COR_FIT dimensionless; not residual eV or independent energy-scale validation',
       'sampling':'Shading uses TIME +/- TELAPSE/2; approximate only. Unsampled spans do not imply invalid gain.',
       'files':records}
    save(out/'gain_time.yaml',result);return result


def pixel_rate_maps(out,ctx):
    """Rates by PIXEL ID; grid order is numeric, not detector geometry."""
    plt=pyplot()
    exposure=duration(ctx['gti'])
    if not np.isfinite(exposure) or exposure<=0:raise ValueError('Invalid selected GTI duration')
    values={}
    fig,axes=plt.subplots(1,2,figsize=(13,6),constrained_layout=True)
    for ax,(label,key) in zip(axes,(('All grades','all_data'),('Hp','hp_data'))):
        counts=np.bincount(np.asarray(ctx[key]['PIXEL'],dtype=int),minlength=36)[:36]
        rates=counts/exposure
        values[key]={'counts':counts.tolist(),'rates_cts_s':rates.tolist()}
        image=ax.imshow(rates.reshape(6,6),origin='upper',cmap='viridis')
        for pixel,rate in enumerate(rates):
            y,x=divmod(pixel,6)
            ax.text(x,y,f'{pixel}\n{rate:.2f}',ha='center',va='center',fontsize=7,
                    color='white' if rate < (np.nanmax(rates)+np.nanmin(rates))/2 else 'black')
        ax.set(title=label,xlabel='PIXEL ID modulo 6',ylabel='PIXEL ID // 6',xticks=range(6),yticks=range(6))
        fig.colorbar(image,ax=ax,label='Selected events / GTI second (count/s)')
    fig.suptitle('Resolve rates by PIXEL ID (numeric grid; not physical detector layout)')
    for ext in ('png','pdf'):fig.savefig(out/f'pixel_rate_map.{ext}',dpi=160)
    plt.close(fig)
    save(out/'pixel_rate_map.yaml',{'gti_seconds':float(exposure),'pixel_order':'row-major PIXEL ID 0..35, not physical detector geometry',**values})
    return {'gti_seconds':float(exposure),'max_all_cts_s':float(max(values['all_data']['rates_cts_s'])),
            'max_hp_cts_s':float(max(values['hp_data']['rates_cts_s']))}
