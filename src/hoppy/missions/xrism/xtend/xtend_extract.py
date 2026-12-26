"""Xtend step 04: reviewed DET regions -> separate source/background LC and PHA.

No extraction is attempted until chip/window rectangles and a candidate choice are
explicitly reviewed. Rectangles are supplied by an observer, never inferred from
zero-count pixels or event-coordinate extrema.
"""
import math
from pathlib import Path
import re
import shutil

import numpy as np
from astropy.io import fits
from . import xtend_regions as dr
from . import xtend_auto_bounds as ab


def rectangle(value, name):
    if (not isinstance(value, (list, tuple)) or len(value) != 4 or
            any(isinstance(v, bool) or not isinstance(v, (float, int)) or not math.isfinite(v) for v in value) or
            value[0] >= value[1] or value[2] >= value[3]):
        raise ValueError(f'{name} requires reviewed DET [xmin,xmax,ymin,ymax]')
    return [float(v) for v in value]


def polygons_overlap(a, b):
    # Both selected polygons are convex; any positive rectangle intersection
    # is sufficient for rejecting source/background overlap conservatively.
    ax = [p[0] for p in a]; ay = [p[1] for p in a]
    bx = [p[0] for p in b]; by = [p[1] for p in b]
    return (min(max(ax), max(bx)) - max(min(ax), min(bx)) > 1e-6 and
            min(max(ay), max(by)) - max(min(ay), min(by)) > 1e-6)


def region_text(polygon):
    return ('# DS9 region; XSELECT set image det; REVIEWED extraction geometry\n'
            'physical\npolygon(' + ','.join(f'{float(v):.8f}' for p in polygon for v in p) + ')\n')


def _stem(event):
    name = event.removesuffix('.gz').removesuffix('_cl.evt')
    if not re.fullmatch(r'xa\d{9}xtd_p\d+', name):
        raise ValueError('Expected one pointing Xtend cleaned event basename')
    return name


def ccd_counts(event, selected):
    from matplotlib.path import Path as PolygonPath
    with fits.open(event, memmap=True) as hd:
        data=hd['EVENTS'].data
        if not {'DETX','DETY','CCD_ID'} <= set(data.names):
            raise ValueError('Missing DETX/DETY/CCD_ID for CCD consistency check')
        xy=np.column_stack((data['DETX'],data['DETY']))
        chip=np.asarray(data['CCD_ID'])
        counts={}
        for kind,r in selected.items():
            within=PolygonPath(r['polygon_det']).contains_points(xy)
            ids,nums=np.unique(chip[within],return_counts=True)
            counts[kind]={int(i):int(n) for i,n in zip(ids,nums)}
        return counts


def plan(root, obs, wf, cfg):
    # Local import avoids circular dependency with the pipeline dispatcher.
    from . import xtend_pipeline as xp
    e = cfg.get('extraction')
    if not isinstance(e, dict):
        raise ValueError('Configure extraction in xtend_3c273_extract_v12.yaml')
    auto=e.get('region_policy')=='auto_badimg'
    if not auto and e.get('approved_for_extraction') is not True:
        raise ValueError('Manual step 04 requires reviewed bounds and approved_for_extraction: true')
    if not auto and (not isinstance(e.get('reviewer'), str) or not e['reviewer'].strip()):
        raise ValueError('Record the region reviewer')
    if not auto and (not isinstance(e.get('review_note'), str) or not e['review_note'].strip()):
        raise ValueError('Record why these regions are suitable')
    event_name = e.get('event_file')
    if not isinstance(event_name, str) or Path(event_name).name != event_name:
        raise ValueError('event_file must be an exact event basename')
    stem = _stem(event_name)
    rep = xp.dependency(obs, wf, '01')
    region_step = xp.dependency(obs, wf, '03')
    event = xp.inside(rep/'output'/event_name, rep)
    if not event.is_file(): raise FileNotFoundError(event)
    input_info = xp.event_info(event, cfg['obsid'])
    results = xp.w.read(region_step/'results.yaml')
    match = [r for r in results['images'] if Path(r['input']).name == event_name and r.get('regions')]
    if len(match) != 1 or match[0]['input_sha256'] != input_info['sha256']:
        raise ValueError('Adopted 32 has no matching regions for this exact event hash')
    proposal = match[0]
    if proposal['mode'] not in ('window','full'):
        raise ValueError('Unknown Xtend mode')
    source_name = e.get('source_candidate')
    bg_name = e.get('background_candidate')
    if source_name != 'src_candidate' or not isinstance(bg_name, str) or not bg_name.startswith('bgd_candidate_'):
        raise ValueError('Select source and one background candidate by name')
    rows = {r['name']:r for r in proposal['regions']}
    if source_name not in rows or bg_name not in rows:
        raise ValueError('Selected candidate missing from adopted step 03')
    badimg_details=None
    automatic_bounds={}
    if auto:
        badimg=ab.find_badimg(root,rep,cfg['obsid'],stem)
        valid,mapping,info=ab.load(badimg,event)
        automatic_bounds={kind:ab.bounds_for(valid,mapping,rows[name]) for kind,name in
                          [('src',source_name),('bgd',bg_name)]}
        badimg_details={'file':str(badimg),'sha256':xp.sha(badimg),**info}
    exclusions = [rectangle(b,'excluded_det_rectangles') for b in e.get('excluded_det_rectangles', [])]
    # Step 03's veto must continue to apply, even if the step 04 config omits it.
    for b in proposal.get('excluded_det_rectangles', []):
        b = rectangle(b,'step 03 exclusion')
        if b not in exclusions: exclusions.append(b)
    selected = {}
    for kind, row, key in [('src', rows[source_name], 'source_bounds_det'),
                           ('bgd', rows[bg_name], 'background_bounds_det')]:
        bounds = rectangle(automatic_bounds[kind] if auto else e.get(key), key)
        initial = row['polygon']
        polygon = dr.clip_polygon(initial, bounds)
        area = dr.polygon_area(polygon)
        if area <= 0: raise ValueError(f'{kind} has no area inside reviewed bounds')
        if any(dr.polygon_area(dr.clip_polygon(polygon, bad)) > 1e-6 for bad in exclusions):
            raise ValueError(f'{kind} overlaps an excluded DET rectangle')
        selected[kind] = {'candidate':row['name'], 'bounds_det':bounds,
                          'polygon_det':[[float(v) for v in p] for p in polygon],
                          'area_det_pixel2':area,
                          'fraction_of_candidate':area/dr.polygon_area(initial)}
        minimum=.30 if kind=='src' else .60
        if auto and selected[kind]['fraction_of_candidate']<minimum:
            raise ValueError(f'{kind} has too little active footprint; inspect this observation')
    if polygons_overlap(selected['src']['polygon_det'], selected['bgd']['polygon_det']):
        raise ValueError('Source/background DET bounding boxes overlap; inspect the regions')
    count_by_ccd=ccd_counts(event,selected)
    if not count_by_ccd['src'] or not count_by_ccd['bgd']:
        raise ValueError('No events in source or background; inspect DET regions')
    if set(count_by_ccd['src']) != set(count_by_ccd['bgd']) and e.get('allow_different_ccd') is not True:
        raise ValueError('Source/background CCD_ID differ; review and explicitly set allow_different_ccd: true if intentional')
    pi = e.get('lc_pi')
    if not isinstance(pi,list) or len(pi)!=2 or any(type(v) is not int for v in pi) or not 0<=pi[0]<pi[1]<=4095:
        raise ValueError('lc_pi requires two increasing PI integers')
    binsize = e.get('lc_bin_seconds')
    if isinstance(binsize,bool) or not isinstance(binsize,(float,int)) or not math.isfinite(binsize) or binsize<=0:
        raise ValueError('lc_bin_seconds must be positive')
    lc_exposure = e.get('lc_min_exposure_fraction', 0.0)
    if (isinstance(lc_exposure,bool) or not isinstance(lc_exposure,(float,int)) or
            not math.isfinite(lc_exposure) or not 0.0<=lc_exposure<=1.0):
        raise ValueError('lc_min_exposure_fraction must be between 0 and 1')
    return {'event':event,'event_sha256':input_info['sha256'], 'event_info':input_info,
            'step03':region_step.name,'step03_results_sha256':xp.sha(region_step/'results.yaml'),
            'stem':stem,'regions':selected,'excluded_det_rectangles':exclusions,
            'lc_pi':list(pi),'lc_bin_seconds':float(binsize),
            'lc_min_exposure_fraction':float(lc_exposure),'reviewer':None if auto else e['reviewer'],
            'review_note':'Automatic structural geometry from .bimg; source-free and science review pending' if auto else e['review_note'],
            'region_policy':'auto_badimg' if auto else 'manual_reviewed',
            'badimg':badimg_details,'science_approved':not auto,
            'ccd_counts':count_by_ccd,
            'planned_area_ratio_src_over_bgd':selected['src']['area_det_pixel2']/selected['bgd']['area_det_pixel2']}


def xselect_script(local_event, region, curve, spectrum, pi, binsize, min_exposure_fraction=0.0):
    for name in (local_event, region, curve, spectrum):
        if not re.fullmatch(r'[A-Za-z0-9_.-]+',name):raise ValueError('Unsafe XSELECT basename')
    if (isinstance(min_exposure_fraction,bool) or not isinstance(min_exposure_fraction,(int,float)) or
            not math.isfinite(min_exposure_fraction) or not 0<=min_exposure_fraction<=1):
        raise ValueError('Invalid light-curve exposure fraction')
    return '\n'.join(['hoppy','read events','.',local_event,'set image det',
                      f'set binsize {binsize:g}',f'filter pha_cutoff {pi[0]} {pi[1]}',
                      f'filter region {region}',f'extract "image curve" exposure={min_exposure_fraction:g}',
                      f'save curve {curve}',
                      'clear pha_cutoff','extract "image spectrum"',f'save spec {spectrum}',
                      'exit','no',''])


def product_info(path, kind):
    with fits.open(path, memmap=False) as hd:
        hd.verify('exception')
        h = hd[1].header
        if kind == 'spec':
            data = hd['SPECTRUM'].data
            if data is None or len(data)==0 or 'COUNTS' not in data.names:
                raise ValueError(f'Invalid spectrum: {path}')
            counts = np.asarray(data['COUNTS'], dtype=float)
            backscal = float(h.get('BACKSCAL',float('nan')))
            if not math.isfinite(backscal) or backscal<=0:raise ValueError(f'Invalid BACKSCAL: {path}')
            value = {'counts':float(np.sum(counts)),'backscal':backscal}
        else:
            data = hd[1].data
            if data is None or not {'TIME','RATE'} <= set(data.names):
                raise ValueError(f'Invalid light curve: {path}')
            if len(data)==0:
                raise ValueError(f'No light curve bins survive the GTI exposure threshold: {path}')
            counts = np.asarray(data['RATE'],dtype=float)
            value = {'bins':int(len(data)),'timedel':float(h['TIMEDEL']) if 'TIMEDEL' in h else None}
            if 'FRACEXP' in data.names:
                fracexp=np.asarray(data['FRACEXP'],dtype=float)
                if not np.all(np.isfinite(fracexp)) or np.any(fracexp<=0) or np.any(fracexp>1+1e-5):
                    raise ValueError(f'Invalid fractional exposure: {path}')
                value.update(fracexp_min=float(np.min(fracexp)),
                             fracexp_median=float(np.median(fracexp)),
                             bins_below_half_exposure=int(np.count_nonzero(fracexp<0.5)))
        if not np.all(np.isfinite(counts)) or (kind=='spec' and np.any(counts<0)):
            raise ValueError(f'Invalid values: {path}')
        exposure = float(h.get('EXPOSURE',hd[0].header.get('EXPOSURE',float('nan'))))
        if not math.isfinite(exposure) or exposure<=0:raise ValueError(f'Invalid exposure: {path}')
        return {'file':path.name,'sha256':None,'exposure_seconds':exposure,**value}


def plot_lightcurves(source, background, output_stem, ratio, obsid, target,
                     date_obs, lc_pi, bin_seconds, exposure_seconds):
    """Plot matched XSELECT rates; background scaling is visual inspection only."""
    from matplotlib import pyplot as plt

    series=[]
    for path in (source,background):
        with fits.open(path, memmap=False) as hd:
            hd.verify('exception')
            data=hd['RATE'].data
            if data is None or len(data)==0 or not {'TIME','RATE','ERROR','FRACEXP'} <= set(data.names):
                raise ValueError(f'Cannot plot light curve without TIME/RATE/ERROR/FRACEXP: {path}')
            row={key:np.asarray(data[key],dtype=float).copy()
                 for key in ('TIME','RATE','ERROR','FRACEXP')}
            if (not all(np.isfinite(v).all() for v in row.values()) or
                    np.any(row['ERROR']<0) or np.any(row['FRACEXP']<=0) or
                    np.any(row['FRACEXP']>1+1e-5)):
                raise ValueError(f'Invalid light curve values: {path}')
            series.append(row)
    src,bgd=series
    if (len(src['TIME'])!=len(bgd['TIME']) or
            not np.allclose(src['TIME'],bgd['TIME'],rtol=0,atol=1e-5) or
            not np.allclose(src['FRACEXP'],bgd['FRACEXP'],rtol=0,atol=1e-5)):
        raise ValueError('Source/background light curve bins or fractional exposures differ')
    if not math.isfinite(ratio) or ratio<=0:raise ValueError('Invalid BACKSCAL ratio')
    x=(src['TIME']-src['TIME'][0])/1000.0
    net=src['RATE']-ratio*bgd['RATE']
    net_error=np.hypot(src['ERROR'],ratio*bgd['ERROR'])
    low=src['FRACEXP']<0.5
    fig,(ax,ab,af)=plt.subplots(3,1,sharex=True,figsize=(11,8.5),
                                gridspec_kw={'height_ratios':[2.5,1.5,1], 'hspace':0.08})
    try:
        fig.suptitle(f'{target}  |  ObsID {obsid}  |  XRISM/Xtend',fontsize=16,y=0.98)
        ax.set_title(f'DATE-OBS {date_obs[:19]}  ·  exposure {exposure_seconds/1000:.1f} ks  ·  '
                     f'PI {lc_pi[0]}–{lc_pi[1]}  ·  bin {bin_seconds:g} s',fontsize=10,pad=7)
        ax.errorbar(x,src['RATE'],yerr=src['ERROR'],fmt='.',ms=2,linewidth=.4,
                    elinewidth=.35,color='0.42',alpha=.55,label='Source')
        # Do not draw a continuous line across gaps outside the event GTIs.
        ax.scatter(x,net,s=5,color='#c04b30',alpha=.85,
                   label='Source − scaled background (preview)')
        ax.set_ylabel('Source / net rate [count s$^{-1}$]')
        ax.legend(loc='best',fontsize=9,framealpha=.9)
        ab.errorbar(x,ratio*bgd['RATE'],yerr=ratio*bgd['ERROR'],fmt='.',
                    ms=2,elinewidth=.35,color='#236da7',alpha=.7,
                    label=f'Background × BACKSCAL ratio ({ratio:.3f})')
        ab.set_ylabel('Scaled background [count s$^{-1}$]')
        ab.legend(loc='upper right',fontsize=9,framealpha=.9)
        af.plot(x,src['FRACEXP'],'.',ms=3,color='#25866f',label='Fractional exposure')
        if low.any():af.plot(x[low],src['FRACEXP'][low],'.',ms=4,color='#ca7429',
                             label=f'Below 50% ({np.count_nonzero(low)} bins)')
        af.axhline(0.5,color='0.5',ls='--',lw=.8)
        af.set_ylim(-.05,1.08)
        af.set_ylabel('FRACEXP')
        af.set_xlabel('Time since first light-curve bin [ks]')
        af.legend(loc='lower right',fontsize=8,framealpha=.9)
        for axis in (ax,ab,af):axis.grid(alpha=.2)
        fig.text(.5,.012,'Quicklook only: background region and response require science review',
                 ha='center',fontsize=9,color='#805323')
        fig.subplots_adjust(left=.13,right=.975,top=.89,bottom=.115)
        pdf=output_stem.with_suffix('.pdf');png=output_stem.with_suffix('.png')
        fig.savefig(pdf);fig.savefig(png,dpi=170)
    finally:
        plt.close(fig)
    return {'pdf':pdf.name,'png':png.name,'background_scale':float(ratio),
            'bins':int(len(x)),'bins_below_half_exposure':int(np.count_nonzero(low)),
            'background_subtraction':'visual preview only; spectra are unmodified'}


def extract(root, obs, wf, dest, cfg, execute, result):
    from ..resolve import reprocess as rp
    from . import xtend_pipeline as xp
    p=plan(root,obs,wf,cfg)
    exe=shutil.which('xselect')
    if not exe:raise RuntimeError('xselect not found; initialize HEASoft with hea')
    _,envinfo,_,_=rp.environment()
    result.update(event=str(p['event']),event_sha256=p['event_sha256'],event_info=p['event_info'],
                  step03=p['step03'],step03_results_sha256=p['step03_results_sha256'],
                  regions=p['regions'],excluded_det_rectangles=p['excluded_det_rectangles'],
                  reviewer=p['reviewer'],review_note=p['review_note'],
                  region_policy=p['region_policy'],badimg=p['badimg'],science_approved=p['science_approved'],
                  ccd_counts=p['ccd_counts'],
                  lc_pi=p['lc_pi'],lc_bin_seconds=p['lc_bin_seconds'],
                  lc_min_exposure_fraction=p['lc_min_exposure_fraction'],
                  planned_area_ratio_src_over_bgd=p['planned_area_ratio_src_over_bgd'],
                  spectrum_pi_selection='all available PI; LC uses lc_pi',
                  coordinate_system='DET physical for both regions',
                  science_validation='pending: inspect source-free background, WMAP, BACKSCAL, CCD and spectra',
                  products={})
    for kind in ('src','bgd'):
        tag=f"{p['stem']}_{kind}"
        local_event='input.evt.gz' if p['event'].suffix=='.gz' else 'input.evt'
        reg=f'{tag}_det.reg';lc=f'{tag}_b{p["lc_bin_seconds"]:g}.lc';spec=f'{tag}.pi'
        script=xselect_script(local_event,reg,lc,spec,p['lc_pi'],p['lc_bin_seconds'],
                              p['lc_min_exposure_fraction'])
        print(f'Planned {kind}: {p["regions"][kind]["candidate"]} -> {lc}, {spec}',flush=True)
        if not execute:continue
        work=dest/'work'/kind;work.mkdir()
        (work/local_event).symlink_to(p['event'])
        (work/reg).write_text(region_text(p['regions'][kind]['polygon_det']))
        (work/'extract.xco').write_text(script)
        xp.command(dest,f'xselect_{kind}',[exe],xp.env_for(dest,envinfo),result,cwd=work,stdin=script,timeout=3600)
        row={}
        for file,typ in ((lc,'lc'),(spec,'spec')):
            path=work/file
            if not path.is_file():raise ValueError(f'XSELECT did not write {path}')
            details=product_info(path,typ);details['sha256']=xp.sha(path);row[typ]=details
            shutil.move(str(path),dest/'output'/file)
        shutil.copy2(work/reg,dest/'output'/reg)
        result['products'][kind]=row
        xp.w.save(dest/'results.yaml',result)
    if execute:
        if p['badimg']:
            count_path=dest/'output'/f'{p["stem"]}_det_counts.img'
            dr.write_det_image(p['event'],count_path,p['lc_pi'],cfg['image_bin'])
            result['det_count_image']={'file':count_path.name,'sha256':xp.sha(count_path),
                                       'input_sha256':p['event_sha256'],
                                       'pi':p['lc_pi'],'image_bin':cfg['image_bin']}
            overlay=dest/'output'/f'{p["stem"]}_region_review'
            ab.plot_review(p['badimg']['file'],p['event'],p['regions'],count_path,overlay,p['lc_pi'])
            result['region_review']={'pdf':overlay.with_suffix('.pdf').name,
                                     'png':overlay.with_suffix('.png').name,
                                     'background':'DET events over xtdflagpix structural mask',
                                     'count_image':count_path.name}
        a=result['products']['src']['spec'];b=result['products']['bgd']['spec']
        ratio=a['backscal']/b['backscal']
        result['backscal_ratio_src_over_bgd']=ratio
        result['area_ratio_discrepancy_fraction']=abs(ratio/p['planned_area_ratio_src_over_bgd']-1)
        if result['area_ratio_discrepancy_fraction']>0.2:
            result['science_validation']='review_required: BACKSCAL ratio differs >20% from DET polygon area ratio'
        src_lc=dest/'output'/result['products']['src']['lc']['file']
        bgd_lc=dest/'output'/result['products']['bgd']['lc']['file']
        result['lightcurve_plot']=plot_lightcurves(
            src_lc,bgd_lc,dest/'output'/f'{p["stem"]}_lc_b{p["lc_bin_seconds"]:g}',
            ratio,cfg['obsid'],cfg['target'],p['event_info']['keywords'].get('DATE-OBS','unknown'),
            p['lc_pi'],p['lc_bin_seconds'],a['exposure_seconds'])
        (dest/'output/REVIEW.txt').write_text(
            'Review both DET region files on a DET image, the XSELECT logs, WMAPs, CCD IDs,\n'
            'event GTIs and exposure maps before adopting these products for science.\n'
            'BACKSCAL is taken from the two XSELECT spectra; no background subtraction or\n'
            'response generation was performed. The plotted net rate is a quicklook only.\n'
            'Step 05 should use the same source DET region.\n')
