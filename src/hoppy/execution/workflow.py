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
LABELS={'complete':'完了','running':'実行中','failed':'失敗','interrupted':'中断','not_run':'未実行','pending':'要確認','stale':'入力更新あり'}

def now(): return datetime.now(timezone.utc).isoformat()
def read(path): return yaml.safe_load(Path(path).read_text()) or {}
def save(path,value):
    path=Path(path);tmp=path.with_suffix('.tmp');tmp.write_text(yaml.safe_dump(value,sort_keys=False,allow_unicode=True));tmp.replace(path)
def fresh(obsid,target): return {'schema_version':2,'obsid':obsid,'target':target,'mission':'xrism','instrument':'RESOLVE','adopted':{},'attempts':[]}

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

def page(path,title,body):
    text='<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>'+esc(title)+'</title>'
    text+='<style>body{font:15px/1.6 system-ui,sans-serif;margin:2em auto;padding:0 1em;max-width:1400px;color:#17202a}table{border-collapse:collapse;width:100%;margin:1em 0}td,th{border:1px solid #ddd;padding:.5em;text-align:left;vertical-align:top}th{background:#f5f7f9}a{text-decoration:underline;color:#1d4ed8}img{max-width:100%;max-height:560px}pre{white-space:pre-wrap;overflow-wrap:anywhere}small{color:#555}</style>'
    text+='<h1>'+esc(title)+'</h1>'+body+'</html>'
    tmp=path.with_suffix('.html.tmp');tmp.write_text(text);tmp.replace(path)

def table(headers,rows):
    return '<table><tr>'+''.join('<th>'+esc(h)+'</th>' for h in headers)+'</tr>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</table>'

def step_page(path,state):
    p=path/'index.html';files=[f for f in sorted(path.rglob('*')) if f.is_file() and not f.is_symlink() and f.name!='index.html' and f.suffix!='.tmp']
    rows=[[esc(k),esc(v)] for k,v in state.items() if k not in ('products','commands','inputs')]
    body=link(p,path.parent/'index.html','ObsID 一覧')+' | '+status(state.get('status','pending'))
    body+='<p>処理の完了と科学的妥当性は別です。科学的レビュー：'+status('pending')+'</p>'+table(['項目','値'],rows)
    body+='<h2>図</h2>'+''.join('<p>'+link(p,f)+'</p><img loading="lazy" src="'+esc(os.path.relpath(f,p.parent))+'" alt="'+esc(f.stem)+'">' for f in files if f.suffix.lower() in ('.png','.gif'))
    body+='<h2>記録・結果</h2>'+table(['ファイル','bytes'],[[link(p,f),f.stat().st_size] for f in files]);page(p,path.name,body)

# Resolve and Xtend share one observation history; the Resolve execution list stays separate.
DISPLAY_STEPS = {**STEPS, **{'30':'xtd_reprocess','31':'xtd_image','32':'xtd_region','33':'xtd_extract','34':'xtd_response','35':'xtd_qlcheck','36':'xtd_fit'}}

def render(project):
    process=project/'process';process.mkdir(exist_ok=True);global_rows=[]
    for obs in sorted((process/'xrism').glob('*')):
        if not obs.is_dir():continue
        if not (obs/'workflow.yaml').exists():
            global_rows.append(['xrism','既存形式',esc(obs.name)]+['未移行']*len(DISPLAY_STEPS)+[status('pending'),'—']);continue
        wf=read(obs/'workflow.yaml');p=obs/'index.html';rows=[];global_status=[]
        for number,name in DISPLAY_STEPS.items():
            attempts=[a for a in wf['attempts'] if a['step']==number];latest=attempts[-1] if attempts else None
            adopted_entry=wf['adopted'].get(number);valid=True
            if adopted_entry:
                try:adopted(wf,number)
                except ValueError:valid=False
            selected=(status('complete' if valid else 'stale',adopted_entry['directory']+'/index.html')+' '+esc(adopted_entry['directory'])) if adopted_entry else status('not_run')
            latest_text=status(latest['status'],latest['directory']+'/index.html') if latest else status('not_run')
            deps=adopted_entry.get('dependencies',{}) if adopted_entry else (latest or {}).get('dependencies',{})
            rows.append([esc(number+'_'+name),selected,latest_text,'<br>'.join(link(p,obs/v/'index.html',k+': '+v) for k,v in deps.items()),status('pending')])
            global_status.append(status(latest['status'],os.path.relpath(obs/latest['directory']/'index.html',process)) if latest else status('not_run'))
        body=link(p,process/'index.html','全 ObsID 一覧')+' | '+link(p,obs/'workflow.yaml')
        body+='<p>'+esc(wf['target'])+' / XRISM Resolve + Xtend / '+esc(wf['obsid'])+'　時刻：UTC</p>'
        body+='<p>採用は機械検証を通過した処理結果を意味します。科学的レビューの合格を意味しません。失敗した再実行は以前の採用結果を置き換えません。</p>'
        rep=wf['adopted'].get('01')
        if rep:
            after=obs/rep['directory']/'after.yaml'
            if after.exists() or (after.parent/'results.yaml').exists():
                summary=read(after) if after.exists() else read(after.parent/'results.yaml').get('after.yaml',{})
                files=summary.get('files',[])
                item=next((r for r in files if 'p0px1000_cl.evt' in r.get('path','')),None)
                if item:
                    hdr=item.get('keywords',{})
                    body+=table(['観測情報','値'],[[esc(k),esc(hdr.get(k,'—'))] for k in ('DATE-OBS','DATE-END','EXPOSURE','GATEVALV','FILTER','SOFTVER','CALDBVER')])
        body+=table(['工程','採用結果','最新の試行','実際の入力工程','科学的レビュー'],rows)
        body+='<h2>処理履歴</h2>'+table(['工程','保存先','状態','開始 UTC','終了 UTC','エラー'],[[a['step'],link(p,obs/a['directory']/'index.html',a['directory']),status(a['status']),esc(a.get('started_at','')),esc(a.get('finished_at','')),esc(a.get('error',''))] for a in reversed(wf['attempts'])])
        body+='<h2>採用結果の図</h2>'
        for entry in wf['adopted'].values():
            for f in sorted((obs/entry['directory']/'output').glob('*.png')):
                body+='<p>'+link(p,f)+'</p><img loading="lazy" src="'+esc(os.path.relpath(f,obs))+'" alt="'+esc(f.stem)+'">'
        body+='<h2>科学的確認</h2>'+table(['項目','状態'],[[k,status('pending')] for k in ('ゲイン品質','観測固有の異常・ログの期間範囲','選別・GTI・PSP','応答と Hp 分岐比','背景・単純モデルの適用範囲')])
        page(p,wf['target']+' / '+wf['obsid'],body)
        global_rows.append(['xrism',esc(wf['target']),link(process/'index.html',p,wf['obsid'])]+global_status+[status('pending'),esc(wf.get('updated_at',''))])
    page(process/'index.html','HOPPY process 一覧','<p>工程の文字色は最新試行の状態です。ObsID ページで採用結果と履歴を確認できます。</p>'+table(['衛星','天体','ObsID']+[k+' '+v for k,v in DISPLAY_STEPS.items()]+['科学的レビュー','更新 UTC'],global_rows))
