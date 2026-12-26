"""Conservative DET rectangles from Xtend xtdflagpix bad-pixel images.

Only -1/NULL defines the CCD/window/area-discrimination footprint here.
0/1/2 are structural detector pixels; pixel-scale loss/calibration is handled
later by the bad-pixel image and exposure map, not by the region rectangle.
"""
from pathlib import Path
import math
import numpy as np
from astropy.io import fits


def find_badimg(root, rep, obsid, stem):
    name=stem+'.bimg'
    from hoppy.config.project import observation_archive
    locations=(rep/'output',observation_archive(root,obsid)/'xtend/event_uf')
    for directory in locations:
        found=sorted(p for p in directory.rglob(name+'*') if p.is_file() and p.name in (name,name+'.gz')) if directory.is_dir() else []
        if len(found)>1:raise ValueError(f'Ambiguous bad-pixel image {name}: {found}')
        if found:return found[0]
    raise FileNotFoundError(f'No matching reprocessed/archive .bimg for {stem}; cannot infer window boundaries')


def mapping(h,shape,event):
    axes=[]
    for k,expect in ((1,'DETX'),(2,'DETY')):
        ctype=str(h.get(f'CTYPE{k}','')).upper().strip()
        keys={f'CRPIX{k}',f'CRVAL{k}',f'CDELT{k}'}
        if ctype == expect and keys <= set(h):
            crpix,crval,cdelt=(float(h[x]) for x in (f'CRPIX{k}',f'CRVAL{k}',f'CDELT{k}'))
            if not np.isfinite([crpix,crval,cdelt]).all() or abs(cdelt)!=1:
                raise ValueError('Unexpected DET .bimg pixel scale')
            axes.append((lambda d,cp=crpix,cv=crval,cd=cdelt:(d-cv)/cd+cp-1,
                         lambda i,cp=crpix,cv=crval,cd=cdelt:cv+(i+1-cp)*cd))
        elif {f'LTM{k}_{k}',f'LTV{k}'} <= set(h) and ctype in ('',expect):
            ltm,ltv=float(h[f'LTM{k}_{k}']),float(h[f'LTV{k}'])
            if not np.isfinite([ltm,ltv]).all() or abs(ltm)!=1:
                raise ValueError('Unexpected DET .bimg LTM/LTV mapping')
            axes.append((lambda d,m=ltm,v=ltv:m*d+v-1,
                         lambda i,m=ltm,v=ltv:(i+1-v)/m))
        elif shape==(1810,1810) and ctype in ('',expect):
            # The native 1810^2 DET grid is usable only when the event column
            # limits confirm 1-based DET coordinates. Event-mask agreement is
            # checked separately, so this cannot silently accept SKY images.
            with fits.open(event,memmap=True) as hd:
                eh=hd['EVENTS'].header;names=hd['EVENTS'].columns.names
                idx=names.index(expect)+1
                lo,hi=eh.get(f'TLMIN{idx}'),eh.get(f'TLMAX{idx}')
            if lo!=1 or hi!=1810:
                raise ValueError('Bad image lacks explicit DET WCS; 1:1810 event limits not verified')
            axes.append((lambda d:d-1,lambda i:i+1))
        else:
            raise ValueError(f'Cannot verify {expect} mapping of .bimg; provide FITS header for review')
    return axes


def load(badimg,event):
    with fits.open(badimg,memmap=False) as hd:
        a=np.asarray(hd[0].data)
        h=hd[0].header.copy()
    if a.ndim!=2 or not a.size or a.size>10_000_000:
        raise ValueError('Unexpected .bimg dimensions')
    values=np.unique(a[np.isfinite(a)])
    if not np.isin(values,[-1,0,1,2]).all():
        raise ValueError('Unexpected .bimg flag values; inspect xtdflagpix version')
    valid=np.isfinite(a)&(a>=0)
    maps=mapping(h,a.shape,event)
    # Verify the map against actual cleaned events; these are a cross-check,
    # not a way to infer detector boundaries or fill missing pixels.
    with fits.open(event,memmap=True) as hd:
        data=hd['EVENTS'].data
        step=max(1,len(data)//20_000)
        dx=np.asarray(data['DETX'][::step],dtype=float)
        dy=np.asarray(data['DETY'][::step],dtype=float)
    good=np.isfinite(dx)&np.isfinite(dy)
    if not good.any():raise ValueError('No finite event DET coordinates for .bimg check')
    ix=np.rint(maps[0][0](dx[good])).astype(int)
    iy=np.rint(maps[1][0](dy[good])).astype(int)
    inside=(ix>=0)&(ix<a.shape[1])&(iy>=0)&(iy<a.shape[0])
    consistent=np.zeros(len(ix),dtype=bool)
    consistent[inside]=valid[iy[inside],ix[inside]]
    fraction=float(consistent.mean())
    if fraction<0.95:
        raise ValueError(f'.bimg DET mapping disagrees with cleaned events ({fraction:.1%} in footprint)')
    return valid,maps,{'shape':list(a.shape),'flag_values':[int(v) for v in values],
                       'event_footprint_agreement':fraction}


def bounds_for(valid,maps,region,margin_pixels=2):
    center=region['center_det']
    ix=int(round(maps[0][0](center[0])));iy=int(round(maps[1][0](center[1])))
    ny,nx=valid.shape
    if not (margin_pixels<=ix<nx-margin_pixels and margin_pixels<=iy<ny-margin_pixels and valid[iy,ix]):
        raise ValueError('Candidate center not inside active .bimg area')
    # Find the contiguous window/CCD vertical segment at this candidate x.
    bottom=iy
    while bottom>0 and valid[bottom-1,ix]:bottom-=1
    top=iy
    while top<ny-1 and valid[top+1,ix]:top+=1
    poly=np.asarray(region['polygon'],dtype=float)
    yl=min(float(maps[1][0](p[1])) for p in poly)
    yh=max(float(maps[1][0](p[1])) for p in poly)
    if yl>yh:yl,yh=yh,yl
    lo=max(bottom+margin_pixels,math.ceil(yl))
    hi=min(top-margin_pixels,math.floor(yh))
    if lo>=hi:raise ValueError('Candidate has no vertical active window area')
    # An inscribed x interval must stay inside the mask on EVERY row across
    # this y span. This prevents crossing angled edges or window gaps.
    left=0;right=nx-1
    for y in range(lo,hi+1):
        if not valid[y,ix]:raise ValueError('Candidate crosses CCD/window gap')
        l=ix
        while l>0 and valid[y,l-1]:l-=1
        r=ix
        while r<nx-1 and valid[y,r+1]:r+=1
        left=max(left,l);right=min(right,r)
    left+=margin_pixels;right-=margin_pixels
    if left>=right:raise ValueError('No inscribed detector-width interval')
    xl=min(float(maps[0][0](p[0])) for p in poly)
    xh=max(float(maps[0][0](p[0])) for p in poly)
    left=max(left,math.ceil(xl));right=min(right,math.floor(xh))
    if left>=right:raise ValueError('Candidate misses active detector width')
    x0,x1=sorted((float(maps[0][1](left)),float(maps[0][1](right))))
    y0,y1=sorted((float(maps[1][1](lo)),float(maps[1][1](hi))))
    return [x0,x1,y0,y1]


def plot_review(badimg,event,regions,count_image,output,pi):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, LogNorm
    valid,maps,_=load(badimg,event)
    with fits.open(count_image,memmap=False) as hd:
        hd.verify('exception')
        counts=np.asarray(hd[0].data,dtype=float)
        h=hd[0].header
    if (counts.ndim!=2 or not counts.size or not np.isfinite(counts).all() or
            np.any(counts<0) or counts.max()<=0 or
            str(h.get('CTYPE1','')).strip()!='DETX' or str(h.get('CTYPE2','')).strip()!='DETY' or
            not all(k in h for k in ('CRVAL1','CRVAL2','CDELT1','CDELT2')) or
            float(h['CDELT1'])<=0 or float(h['CDELT2'])<=0):
        raise ValueError('Expected a nonempty DETX/DETY event-count image')
    ny,nx=valid.shape
    x0,x1=(float(maps[0][1](v)) for v in (-.5,nx-.5))
    y0,y1=(float(maps[1][1](v)) for v in (-.5,ny-.5))
    dx,dy=float(h['CDELT1']),float(h['CDELT2'])
    cx0,cy0=float(h['CRVAL1'])-dx/2,float(h['CRVAL2'])-dy/2
    count_extent=[cx0,cx0+dx*counts.shape[1],cy0,cy0+dy*counts.shape[0]]
    fig,ax=plt.subplots(figsize=(7,9))
    try:
        ax.imshow(valid,origin='lower',extent=[x0,x1,y0,y1],interpolation='nearest',
                  cmap=ListedColormap(['#e5e7eb','#172554']),vmin=0,vmax=1)
        cmap=plt.colormaps['magma'].with_extremes(bad=(0,0,0,0))
        im=ax.imshow(np.ma.masked_less_equal(counts,0),origin='lower',extent=count_extent,
                     interpolation='nearest',cmap=cmap,
                     norm=LogNorm(vmin=1,vmax=max(2,float(counts.max()))))
        fig.colorbar(im,ax=ax,label='Events / DET image pixel')
        allx=[];ally=[]
        for kind,color in (('src','#22d3ee'),('bgd','#a3e635')):
            poly=np.asarray(regions[kind]['polygon_det'],dtype=float)
            allx.extend(poly[:,0]);ally.extend(poly[:,1])
            closed=np.vstack((poly,poly[0]));ax.plot(closed[:,0],closed[:,1],color=color,lw=2,label=kind)
        ax.set_xlim(min(allx)-35,max(allx)+35);ax.set_ylim(min(ally)-45,max(ally)+45)
        ax.set_xlabel('DETX [pixel]');ax.set_ylabel('DETY [pixel]')
        ax.set_title(f'Step 04 DET counts (PI {pi[0]}–{pi[1]}) over xtdflagpix footprint\n'
                     'Exploratory; inspect source-free background',fontsize=10)
        ax.legend(loc='upper right')
        for ext in ('.png','.pdf'):
            fig.savefig(Path(output).with_suffix(ext),bbox_inches='tight',dpi=150)
    finally:
        plt.close(fig)
