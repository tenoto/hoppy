"""Prepare the pinned NASA v3 night-Earth database and extract a matched Hp PHA."""
import gzip
from html.parser import HTMLParser
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urljoin,urlparse
from urllib.request import urlopen
import numpy as np
from astropy.io import fits
from . import science_products as sp
from .screen_events import RECIPES

PAGE='https://heasarc.gsfc.nasa.gov/docs/xrism/analysis/nxb/resolve_nxb_db.html'

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.urls={}
    def handle_starttag(self,tag,attrs):
        href=dict(attrs).get('href','')
        if tag=='a' and href.endswith('.gz'):
            self.urls[Path(urlparse(href).path).name]=urljoin(PAGE,href)

def check_database(path,column):
    with fits.open(path) as hdus:
        if not any(column in getattr(hdu.data,'names',[]) for hdu in hdus if isinstance(hdu,fits.BinTableHDU)):
            raise ValueError(f'{path}: missing {column}')
        hdus.verify('exception')

def database(root):
    from hoppy.config.project import project_archive
    cache=project_archive(root)/'xrism/nxb/v3'
    cache.mkdir(parents=True,exist_ok=True)
    import fcntl
    with (cache/'.download.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _database_locked(cache)


def _database_locked(cache):
    links=Links()
    paths=[]
    for ext,column in [('evt','PI'),('ehk','CORTIME')]:
        path=cache/f'xrism_nxbdb_v3_rsl.{ext}'
        if not path.exists():
            if not links.urls:
                with urlopen(PAGE,timeout=60) as resp: links.feed(resp.read().decode())
            url=links.urls[path.name+'.gz']
            with TemporaryDirectory(dir=cache) as td:
                packed=Path(td)/'download.gz'
                subprocess.run(['curl','-fL','--retry','3','-o',str(packed),url],check=True)
                raw=Path(td)/path.name
                with gzip.open(packed,'rb') as src,raw.open('wb') as dst: shutil.copyfileobj(src,dst)
                check_database(raw,column)
                os.replace(raw,path)
        check_database(path,column)
        paths.append(path)
    return paths

def extract(root,dest,ctx,cfg,pha,execute):
    tools,dirs=sp.toolchain(['rslnxbgen','ftverify'])
    if not execute:return
    evt,ehk=database(root)
    st=sp.Step(dest,tools,dirs,cfg,[ctx['hp'],ctx['ehk'],evt,ehk,pha])
    err=None
    try:
        for name,path in [('src.evt',ctx['hp']),('src.ehk',ctx['ehk']),('db.evt',evt),('db.ehk',ehk)]:st.link(name,path)
        name=f"xa{cfg['obsid']}_resolve_hp_nxb.pi"
        pars=dict(infile='src.evt',ehkfile='src.ehk',regfile='NONE',pixels='-',innxbfile='db.evt',innxbehk='db.ehk',
                  outpifile='../output/'+name,expr=RECIPES['06_pixels_hp'],timefirst='-1700',timelast='+1700',
                  sortcol='CORTIME',sortbin='0,4,5,6,7,8,9,10,11,12,13,99',clobber='no')
        if 'database' in tools['rslnxbgen']['defaults']:pars.update(database='LOCAL',db_location='./')
        st.call('rslnxbgen',pars,'resolve_nxb')
        out=dest/'output'/name
        with fits.open(pha) as src,fits.open(out,mode='update') as h:
            s=h['SPECTRUM'];ref=src['SPECTRUM']
            np.testing.assert_array_equal(s.data['CHANNEL'],ref.data['CHANNEL'])
            values=s.data['RATE'] if 'RATE' in s.columns.names else s.data['COUNTS']
            if not np.isfinite(values).all() or np.any(values<0) or not np.any(values>0) or not s.header['EXPOSURE']>0:
                raise ValueError('Invalid/empty NXB spectrum')
            scale=float(ref.header.get('BACKSCAL',1.0))
            if not scale>0:raise ValueError('Invalid source BACKSCAL')
            s.header['BACKSCAL']=scale
            s.header.add_history('BACKSCAL matched to source: identical pixel selection.')
            for hd in h:hd.add_checksum()
        st.verify(out)
        st.state.update(nxb_database='v3',source_page=PAGE,background_use='standalone comparison; source fit remains gross')
    except BaseException as exc:err=exc;raise
    finally:st.finish(err)
