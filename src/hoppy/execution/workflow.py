"""Portable workflow records and static tables, independent of HEASoft."""
from contextlib import contextmanager
from datetime import datetime,timezone
from pathlib import Path
import fcntl
import html
import os
import re
import yaml

STEPS={'01':'reprocess','02':'diagnostics','03':'screen','04':'extract','05':'response','05b':'nxb','06':'qlcheck','07':'fit'}
DEPS={'01':[], '02':['01'], '03':['01','02'], '04':['03'], '05':['01','03','04'], '05b':['01','03','04'],'06':['01','03'], '07':['04','05','05b','06']}
COLORS={'complete':'#166534','running':'#1D4ED8','failed':'#B91C1C','interrupted':'#B91C1C','not_run':'#6B7280','pending':'#92400E','stale':'#92400E'}
LABELS={'complete':'Complete','running':'Running','failed':'Failed','interrupted':'Interrupted','not_run':'Not run','pending':'Pending','stale':'Stale input'}

def now(): return datetime.now(timezone.utc).isoformat()
def read(path): return yaml.safe_load(Path(path).read_text()) or {}
def save(path,value):
    path=Path(path);tmp=path.with_suffix('.tmp');tmp.write_text(yaml.safe_dump(value,sort_keys=False,allow_unicode=True));tmp.replace(path)
def fresh(obsid,target,instrument='RESOLVE'):
    if instrument not in ('RESOLVE','XTEND'): raise ValueError('Unsupported instrument')
    return {'schema_version':3,'obsid':obsid,'target':target,'mission':'xrism','instrument':instrument,'adopted':{},'attempts':[]}

def allocate(obs,number,stamp=None):
    base=f'{number}_{STEPS[number]}_'+(stamp or datetime.now(timezone.utc).strftime('%y%m%d%H%M'))
    path=obs/base;n=2
    while path.exists():path=obs/f'{base}_{n:02d}';n+=1
    return path

@contextmanager
def lock(project):
    # Project-wide lock also prevents concurrent index writers and reset races.
    with (project/'.hoppy-pipeline.lock').open('a') as f:
        try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('Another HOPPY workflow is active in this project')
        try:yield
        finally:fcntl.flock(f,fcntl.LOCK_UN)

def adopted(wf,number):
    entry=wf['adopted'].get(number)
    if not entry: raise ValueError(f'{number} must complete first')
    for dep,name in entry['dependencies'].items():
        if wf['adopted'].get(dep,{}).get('directory')!=name:
            raise ValueError(f'{number} is stale: {dep} has changed; repeat {number}')
        adopted(wf,dep)
    return entry

def esc(value):return html.escape(str(value),quote=True)
def status(value,href=None):
    label=f'<span style="color:{COLORS.get(value,COLORS["pending"])}">{esc(LABELS.get(value,value))}</span>'
    return f'<a href="{esc(href)}">{label}</a>' if href else label

def link(page,path,label=None):
    return '<a href="'+esc(os.path.relpath(path,page.parent))+'">'+esc(label or path.name)+'</a>'

def observation_metadata(project,obsid,instrument):
    """Read FITS header only; observation products are never opened for update."""
    from astropy.io import fits
    from hoppy.config.project import observation_archive
    if not (Path(project)/'user_config.yaml').is_file():
        return {'observation_date':'Unknown','exposure_ks':None,'observed_target':'Unknown'}
    source=observation_archive(project,obsid)
    folder='resolve' if instrument.upper()=='RESOLVE' else 'xtend'
    candidates=sorted((source/folder/'event_cl').glob('*.evt*'))+sorted((source/folder/'event_uf').glob('*.evt*'))
    for file in candidates:
        try:
            with fits.open(file,memmap=False) as hd:
                header=hd[0].header.copy()
                for h in hd[1:]:
                    if h.name=='EVENTS':header.update(h.header);break
                if str(header.get('OBS_ID','')).strip()!=obsid:continue
                exposure=header.get('EXPOSURE')
                return {'observation_date':str(header.get('DATE-OBS','Unknown')),
                        'exposure_ks':round(float(exposure)/1000,1) if exposure is not None else None,
                        'observed_target':str(header.get('OBJECT','Unknown')).strip()}
        except (OSError,ValueError,KeyError):continue
    return {'observation_date':'Unknown','exposure_ks':None,'observed_target':'Unknown'}

def observation_line(meta):
    exp=meta.get('exposure_ks');exposure=f'{exp:.1f} ks' if isinstance(exp,(int,float)) else 'Unknown'
    return '<p>Target: '+esc(meta.get('observed_target',meta.get('target','Unknown')))+\
        ' | Observation date: '+esc(meta.get('observation_date','Unknown'))+' | Exposure: '+esc(exposure)+'</p>'

def page(path,title,body):
    text='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>'+esc(title)+'</title>'
    text+='<style>body{font:15px/1.6 system-ui,sans-serif;margin:2em auto;padding:0 1em;max-width:1400px;color:#17202a}table{border-collapse:collapse;width:100%;margin:1em 0}td,th{border:1px solid #ddd;padding:.5em;text-align:left;vertical-align:top}th{background:#f5f7f9}a{text-decoration:underline;color:#1d4ed8}img{max-width:100%;max-height:560px}pre{white-space:pre-wrap;overflow-wrap:anywhere}small{color:#555}</style>'
    text+='<h1>'+esc(title)+'</h1>'+body+'</html>'
    tmp=path.with_suffix('.html.tmp');tmp.write_text(text);tmp.replace(path)

def table(headers,rows):
    return '<table><tr>'+''.join('<th>'+esc(h)+'</th>' for h in headers)+'</tr>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</table>'

def step_page(path,state):
    p=path/'index.html';files=[f for f in sorted(path.rglob('*')) if f.is_file() and not f.is_symlink() and f.name!='index.html' and f.suffix!='.tmp']
    rows=[[esc(k),esc(v)] for k,v in state.items() if k not in ('products','commands','inputs','science_validation')]
    body=link(p,path.parent/'index.html','Observation overview')+' | '+status(state.get('status','pending'))
    body+=observation_line(state)+table(['Field','Value'],rows)
    body+='<h2>Figures</h2>'+''.join('<p>'+link(p,f)+'</p><img loading="lazy" src="'+esc(os.path.relpath(f,p.parent))+'" alt="'+esc(f.stem)+'">' for f in files if f.suffix.lower() in ('.png','.gif'))
    body+='<h2>Records and products</h2>'+table(['File','Bytes'],[[link(p,f),f.stat().st_size] for f in files]);page(p,path.name,body)

XTEND_STEPS={'01':'reprocess','02':'image','03':'region','04':'extract','05':'response','06':'qlcheck','07':'fit'}
# The original flat workflow is kept read-only.  New histories have separate
# namespaces and can therefore number both instruments from 01.
DISPLAY_STEPS=STEPS


def _instrument_page(project, obs, instrument, steps):
    wf=read(obs/'workflow.yaml')
    p=obs/'index.html';rows=[];statuses=[]
    for number,name in steps.items():
        attempts=[a for a in wf.get('attempts',[]) if a['step']==number]
        latest=attempts[-1] if attempts else None
        entry=wf.get('adopted',{}).get(number)
        valid=True
        if entry:
            try:adopted(wf,number)
            except ValueError:valid=False
        selected=(status('complete' if valid else 'stale',entry['directory']+'/index.html')+' '+esc(entry['directory'])) if entry else status('not_run')
        recent=status(latest['status'],latest['directory']+'/index.html') if latest else status('not_run')
        deps=entry.get('dependencies',{}) if entry else (latest or {}).get('dependencies',{})
        rows.append([esc(number+'_'+name),selected,recent,'<br>'.join(link(p,obs/v/'index.html',k+': '+v) for k,v in deps.items())])
        statuses.append(recent)
    body=link(p,obs.parent/'index.html','ObsID overview')+' | '+link(p,project/'process/index.html','All observations')+' | '+link(p,obs/'workflow.yaml')
    body+='<p>'+esc(wf['target'])+' / XRISM '+esc(instrument)+' / '+esc(wf['obsid'])+' | Times: UTC</p>'
    body+=observation_line(observation_metadata(project,wf['obsid'],instrument))
    body+=table(['Step','Adopted result','Latest attempt','Input steps'],rows)
    body+='<h2>Execution history</h2>'+table(['Step','Directory','Status','Start UTC','End UTC','Error'],[
        [a['step'],link(p,obs/a['directory']/'index.html',a['directory']),status(a['status']),esc(a.get('started_at','')),esc(a.get('finished_at','')),esc(a.get('error',''))]
        for a in reversed(wf.get('attempts',[]))])
    body+='<h2>Adopted figures</h2>'
    for entry in wf.get('adopted',{}).values():
        for f in sorted((obs/entry['directory']/'output').glob('*.png')):
            body+='<p>'+link(p,f)+'</p><img loading="lazy" src="'+esc(os.path.relpath(f,obs))+'" alt="'+esc(f.stem)+'">'
    page(p,wf['target']+' / '+wf['obsid']+' / '+instrument,body)
    return wf,statuses


def render(project):
    project=Path(project);process=project/'process';process.mkdir(exist_ok=True)
    rows=[]
    for obs in sorted((process/'xrism').glob('*')):
        if not obs.is_dir() or obs.is_symlink():continue
        overview=[]
        for instrument,folder,steps in [('RESOLVE','resolve',STEPS),('XTEND','xtend',XTEND_STEPS)]:
            branch=obs/folder
            if not (branch/'workflow.yaml').is_file():continue
            wf,statuses=_instrument_page(project,branch,instrument,steps)
            meta=observation_metadata(project,wf['obsid'],instrument)
            overview.append([esc(instrument),link(obs/'index.html',branch/'index.html','Steps and history'),esc(meta['observation_date']),esc(meta['exposure_ks'])])
            rows.append(['xrism',esc(wf['target']),esc(obs.name),esc(instrument),esc(meta['observation_date']),esc(meta['exposure_ks']),link(process/'index.html',branch/'index.html','Steps and history'),statuses[-1] if statuses else status('not_run')])
        if overview:
            page(obs/'index.html','XRISM '+obs.name,link(obs/'index.html',process/'index.html','All observations')+
                 table(['Instrument','Results','Observation date','Exposure (ks)'],overview))
        elif (obs/'workflow.yaml').exists():
            legacy=read(obs/'workflow.yaml')
            rows.append(['xrism',esc(legacy.get('target','—')),esc(obs.name),'Legacy','Unknown','Unknown',link(process/'index.html',obs/'index.html','Existing results'),status('pending')])
    page(process/'index.html','HOPPY process overview',
         '<p>Resolve and Xtend have independent step histories, each starting at 01.</p>'+
         table(['Mission','Target','ObsID','Instrument','Observation date','Exposure (ks)','Steps and history','Latest step'],rows))
