"""DET region proposals, not automatic science-region approval.

Sky-to-DET seed uses matched event coordinates around a configured ICRS target;
it is an observation-averaged estimate, not an attitude transform. Counts never
serve as an active-window mask. Bounds, when provided, must be verified DET bounds.
"""
from pathlib import Path
import math
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

REFERENCES = {
 'abc': 'https://heasarc.gsfc.nasa.gov/docs/xrism/analysis/abc_guide/Xtend_Data_Analysis.html',
 'qsg': 'https://heasarc.gsfc.nasa.gov/docs/xrism/analysis/quickstart/xrism_quick_start_guide_v3p1_250829b.pdf',
 '3c273': 'https://arxiv.org/html/2503.20180v1#S4.SS3',
 'ngc3783': 'https://doi.org/10.1051/0004-6361/202556000',
}


def options(cfg):
    r = dict(cfg.get('region', {}))
    defaults = dict(pixel_scale_arcsec=1.768, mode='auto', shape='auto',
                    full_radius_arcmin=2.5, window_radius_arcmin=2.,
                    window_width_arcmin=2., window_length_arcmin=5.,
                    search_radius_arcmin=1., smooth_sigma_arcsec=12.,
                    background_radius_arcmin=2., background_offset_arcmin=6.,
                    center_exclusion_arcsec=0., refine_peak=True)
    for k,v in defaults.items(): r.setdefault(k,v)
    for k in defaults:
        if k in ('mode','shape','refine_peak'): continue
        if isinstance(r[k],bool) or not math.isfinite(r[k]) or r[k] < 0 or (r[k] == 0 and k!='center_exclusion_arcsec'):
            raise ValueError('Invalid region setting: '+k)
    if r['mode'] not in ('auto','full','window'): raise ValueError('region.mode: auto/full/window')
    if r['shape'] not in ('auto','circle','box'): raise ValueError('region.shape: auto/circle/box')
    if not isinstance(r['refine_peak'],bool): raise ValueError('refine_peak must be boolean')
    if r['center_exclusion_arcsec'] >= 60*min(r['full_radius_arcmin'],r['window_radius_arcmin']):
        raise ValueError('Core exclusion exceeds source radius')
    if r['background_offset_arcmin'] <= r['background_radius_arcmin']+max(r['full_radius_arcmin'],r['window_radius_arcmin'],r['window_length_arcmin']/2):
        raise ValueError('Background offset too small')
    for name,b in r.get('bounds_by_file',{}).items():
        if not isinstance(name,str) or len(b)!=4 or not np.all(np.isfinite(b)) or b[0]>=b[1] or b[2]>=b[3]:
            raise ValueError('bounds_by_file requires [xmin,xmax,ymin,ymax]')
    for name,rectangles in r.get('excluded_det_rectangles_by_file',{}).items():
        if not isinstance(name,str) or not isinstance(rectangles,list):
            raise ValueError('excluded_det_rectangles_by_file requires a list per event basename')
        for b in rectangles:
            if not isinstance(b,(list,tuple)) or len(b)!=4 or not np.all(np.isfinite(b)) or b[0]>=b[1] or b[2]>=b[3]:
                raise ValueError('Excluded DET rectangle requires [xmin,xmax,ymin,ymax]')
    return r


def mode_for(meta, settings):
    if settings['mode']!='auto': return settings['mode'], 'config override'
    value=str(meta.get('keywords',{}).get('DATAMODE','')).upper()
    if 'WINDOW2' in value: return 'window','DATAMODE='+value
    if 'WINDOW1' in value: return 'full','DATAMODE='+value
    raise ValueError('Unrecognized DATAMODE. Inspect event header and set region.mode explicitly: '+value)


def det_arrays(event):
    with fits.open(event,memmap=False) as hd:
        ev=hd['EVENTS']; required={'X','Y','DETX','DETY','PI'}
        if not required <= set(ev.columns.names): raise ValueError('Missing DET/SKY/PI columns: '+str(event))
        data={k:np.asarray(ev.data[k],dtype=float).copy() for k in required}
    return data


def write_det_image(event, output, pi, image_bin):
    d=det_arrays(event)
    keep=np.ones(len(d['PI']),dtype=bool)
    for a in d.values(): keep &= np.isfinite(a)
    keep &= (d['PI']>=pi[0]) & (d['PI']<=pi[1])
    if not keep.any(): raise ValueError('No finite events in DET image energy band')
    # Histogram extent is a display extent, explicitly NOT a valid-window mask.
    x,y=d['DETX'][keep],d['DETY'][keep]
    xe=np.arange(math.floor(x.min())-.5,math.ceil(x.max())+image_bin+.5,image_bin)
    ye=np.arange(math.floor(y.min())-.5,math.ceil(y.max())+image_bin+.5,image_bin)
    if (len(xe)-1)*(len(ye)-1)>16_000_000: raise ValueError('Unexpected DET extent')
    a=np.histogram2d(y,x,bins=(ye,xe))[0]
    h=fits.Header();h['CTYPE1']='DETX';h['CTYPE2']='DETY'
    h['CRPIX1']=h['CRPIX2']=1.;h['CRVAL1']=(xe[0]+xe[1])/2;h['CRVAL2']=(ye[0]+ye[1])/2
    h['CDELT1']=h['CDELT2']=image_bin;h['BUNIT']='count';h['MASKINFO']='DISPLAY ONLY; not active-window mask'
    h['LTM1_1']=h['LTM2_2']=1./image_bin
    h['LTV1']=1.-h['CRVAL1']/image_bin;h['LTV2']=1.-h['CRVAL2']/image_bin
    fits.PrimaryHDU(a.astype('float32'),h).writeto(output)


def seed_and_peak(event, sky_image, cfg, settings):
    d=det_arrays(event)
    with fits.open(sky_image) as hd:
        h=next(x.header for x in hd if x.data is not None and x.data.ndim==2)
        wc=WCS(h).celestial
        p=np.asarray(wc.all_world2pix([[cfg['source']['ra_deg'],cfg['source']['dec_deg']]],1)[0])
        # XSELECT image pixels -> event physical SKY coordinates.
        if cfg['image_bin']!=1 and not {'LTM1_1','LTM2_2','LTV1','LTV2'} <= set(h):
            raise ValueError('Binned SKY image lacks physical-coordinate transform (LTM/LTV); cannot locate target safely')
        m=np.array([[h.get('LTM1_1',1.),h.get('LTM1_2',0.)],[h.get('LTM2_1',0.),h.get('LTM2_2',1.)]])
        expected=np.linalg.solve(m,p-np.array([h.get('LTV1',0.),h.get('LTV2',0.)]))
    radius=settings['search_radius_arcmin']*60/settings['pixel_scale_arcsec']
    keep=np.ones(len(d['PI']),dtype=bool)
    for a in d.values(): keep &= np.isfinite(a)
    keep &= (d['PI']>=cfg['image_pi'][0]) & (d['PI']<=cfg['image_pi'][1])
    near=keep & (np.hypot(d['X']-expected[0],d['Y']-expected[1])<=radius)
    if near.sum()<10: return None,{'status':'insufficient_local_events','local_events':int(near.sum())}
    # Locally SKY and DET have opposite handedness/roll as captured by the data.
    # Fit an affine transformation and reject rank-deficient mappings.
    a=np.column_stack((d['X'][near]-expected[0],d['Y'][near]-expected[1],np.ones(near.sum())))
    b=np.column_stack((d['DETX'][near],d['DETY'][near]))
    coef,_,rank,_=np.linalg.lstsq(a,b,rcond=None)
    if rank<3: return None,{'status':'degenerate_local_mapping'}
    seed=coef[2];scatter=float(np.sqrt(np.mean(np.sum((a@coef-b)**2,axis=1))))
    center=seed.copy(); method='local event affine SKY-to-DET seed'
    if settings['refine_peak']:
        from scipy.ndimage import gaussian_filter
        grid=2.
        xe=np.arange(seed[0]-radius,seed[0]+radius+grid,grid)
        ye=np.arange(seed[1]-radius,seed[1]+radius+grid,grid)
        hist=np.histogram2d(d['DETY'][keep],d['DETX'][keep],bins=(ye,xe))[0]
        smooth=gaussian_filter(hist,settings['smooth_sigma_arcsec']/settings['pixel_scale_arcsec']/grid)
        xx,yy=np.meshgrid((xe[:-1]+xe[1:])/2,(ye[:-1]+ye[1:])/2)
        smooth[np.hypot(xx-seed[0],yy-seed[1])>radius]=-np.inf
        iy,ix=np.unravel_index(np.argmax(smooth),smooth.shape)
        center=np.array([xx[iy,ix],yy[iy,ix]]);method+=' + smoothed local maximum'
    return center,dict(status='candidate',method=method,expected_sky_xy=expected.tolist(),seed_det=seed.tolist(),
        center_det=center.tolist(),local_events=int(near.sum()),mapping_rms_pixel=scatter,
        shift_arcsec=float(np.linalg.norm(center-seed)*settings['pixel_scale_arcsec']),
        warning='Observation-averaged mapping; inspect attitude smear, nearby sources and piled-up core.')


def clip_polygon(poly,bounds):
    """Clip convex candidate geometry against verified DET rectangle."""
    out=[list(p) for p in poly]
    for axis,value,sign in [(0,bounds[0],1),(0,bounds[1],-1),(1,bounds[2],1),(1,bounds[3],-1)]:
        inp=out;out=[]
        if not inp:break
        for a,b in zip(inp,inp[1:]+inp[:1]):
            ai=sign*(a[axis]-value)>=0;bi=sign*(b[axis]-value)>=0
            if ai:out.append(a)
            if ai != bi:
                t=(value-a[axis])/(b[axis]-a[axis]);out.append([a[j]+t*(b[j]-a[j]) for j in (0,1)])
    return out


def geometry(center,shape,radius,width,length):
    x,y=center
    if shape=='circle':
        t=np.linspace(0,2*np.pi,361)[:-1];return np.column_stack((x+radius*np.cos(t),y+radius*np.sin(t))).tolist()
    return [[x-width/2,y-length/2],[x+width/2,y-length/2],[x+width/2,y+length/2],[x-width/2,y+length/2]]


def polygon_area(poly):
    if len(poly)<3:return 0.
    xy=np.asarray(poly,dtype=float)
    return abs(float(np.dot(xy[:,0],np.roll(xy[:,1],-1))-np.dot(xy[:,1],np.roll(xy[:,0],-1))))/2.


def propose(center,mode,s,bounds=None,excluded=()):
    scale=60/s['pixel_scale_arcsec'];shape=s['shape']
    if shape=='auto':shape='circle' if mode=='full' else 'box'
    radius=s['full_radius_arcmin'] if mode=='full' else s['window_radius_arcmin']
    def item(name,c,sh,r,width,length,color):
        poly=geometry(c,sh,r*scale,width*scale,length*scale)
        clipped=clip_polygon(poly,bounds) if bounds else poly
        if len(clipped)<3:return None
        return dict(name=name,center_det=list(map(float,c)),shape=sh,radius_pixel=r*scale,
                    width_pixel=width*scale,length_pixel=length*scale,polygon=[[float(v) for v in point] for point in clipped],
                    clipped=bool(bounds),boundary_verified=bool(bounds),color=color,
                    radius_arcmin=r,width_arcmin=width,length_arcmin=length)
    src=item('src_candidate',center,shape,radius,s['window_width_arcmin'],s['window_length_arcmin'],'lime')
    if src is None:raise ValueError('Source does not intersect specified bounds')
    src['exclude_radius_pixel']=s['center_exclusion_arcsec']/s['pixel_scale_arcsec']
    rows=[src]
    # The observed window may be narrow in DETX and long in DETY; check each file.
    # Deterministic proposals require per-observation review and verified bounds.
    directions=[('below',0,-1),('above',0,1)] if mode=='window' else [('left',-1,0),('right',1,0),('below',0,-1),('above',0,1)]
    for name,dx,dy in directions:
        c=np.array(center)+np.array([dx,dy])*s['background_offset_arcmin']*scale
        row=item('bgd_candidate_'+name,c,'box' if mode=='window' else 'circle',s['background_radius_arcmin'],s['window_width_arcmin'],s['window_length_arcmin'],'cyan')
        if row and not any(polygon_area(clip_polygon(row['polygon'],b))>1e-6 for b in excluded):
            rows.append(row)
    if len(rows)==1 and excluded:
        raise ValueError('No background candidate avoids the excluded DET zones and specified bounds')
    return rows


def ds9_text(r):
    # DET values are PHYSICAL coordinates only when loaded on a DET image.
    prefix='# Region file format: DS9 version 4.1\n# DET coordinates: load with DET image, never SKY image\n# CANDIDATE ONLY; not approved for extraction\nphysical\n'
    x,y=r['center_det']
    if r['clipped']:
        line='polygon('+','.join(f'{v:.6f}' for p in r['polygon'] for v in p)+')'
    elif r['shape']=='circle':line=f'circle({x:.6f},{y:.6f},{r["radius_pixel"]:.6f})'
    else:line=f'box({x:.6f},{y:.6f},{r["width_pixel"]:.6f},{r["length_pixel"]:.6f},0)'
    text=prefix+line+' # color='+r['color']+' text={'+r['name']+'}\n'
    if r.get('exclude_radius_pixel',0)>0:text+=f'-circle({x:.6f},{y:.6f},{r["exclude_radius_pixel"]:.6f})\n'
    return text


def plot_det(image,output,title,rows=(),bounds=None,excluded=()):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    with fits.open(image) as hd:a=hd[0].data;h=hd[0].header
    dx=h['CDELT1'];dy=h['CDELT2'];x=h['CRVAL1']-dx/2;y=h['CRVAL2']-dy/2
    extent=[x,x+dx*a.shape[1],y,y+dy*a.shape[0]]
    fig,ax=plt.subplots(figsize=(10,7));im=ax.imshow(np.ma.masked_less_equal(a,0),origin='lower',extent=extent,cmap='magma',norm=LogNorm(1,max(2,float(a.max()))))
    fig.colorbar(im,ax=ax,label='Counts / image pixel')
    for r in rows:
        p=np.array(r['polygon']+[r['polygon'][0]]);ax.plot(p[:,0],p[:,1],color=r['color'],lw=1.2,label=r['name'])
        if r.get('exclude_radius_pixel',0):ax.add_patch(plt.Circle(r['center_det'],r['exclude_radius_pixel'],fill=False,color='red',ls='--'))
    if bounds:
        from matplotlib.patches import Rectangle
        ax.add_patch(Rectangle((bounds[0],bounds[2]),bounds[1]-bounds[0],bounds[3]-bounds[2],fill=False,edgecolor='white',ls='--',label='Verified bounds'))
    if excluded:
        from matplotlib.patches import Rectangle
        for i,b in enumerate(excluded):
            ax.add_patch(Rectangle((b[0],b[2]),b[1]-b[0],b[3]-b[2],
                                   facecolor='gray',alpha=.30,edgecolor='white',ls=':',
                                   label='Excluded DET zone (review)' if i==0 else None))
    if rows:ax.legend(fontsize=7,loc='upper right')
    ax.set_xlim(extent[:2]);ax.set_ylim(extent[2:]);ax.set_xlabel('DETX [pixel]');ax.set_ylabel('DETY [pixel]');ax.set_title(title,fontsize=10)
    for ext in ('.png','.pdf'):fig.savefig(Path(output).with_suffix(ext),bbox_inches='tight',dpi=140)
    plt.close(fig)
