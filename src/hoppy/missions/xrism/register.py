"""Inventory existing local XRISM files without transferring observation data."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import fcntl
import yaml
from hoppy.config.project import observation_archive, observation_record


def sha256(path):
    digest=hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def register(project_root, obsid, dry_run=False):
    source=observation_archive(project_root, obsid)
    if not source.is_dir():raise ValueError(f'Invalid observation directory: {source}')
    files=[]
    for path in sorted(source.rglob('*')):
        relative=path.relative_to(source)
        if '.hoppy' in relative.parts:continue
        if path.is_symlink():raise ValueError(f'Symlink in archive: {path}')
        if path.is_file():files.append(path)
        elif not path.is_dir():raise ValueError(f'Unsupported archive member: {path}')
    if not files or not (source/'auxil').is_dir() or not list((source/'resolve/event_uf').glob('*_uf.evt*')):
        raise ValueError('Missing auxil or Resolve unfiltered event files')
    if not any('px5000' in p.name for p in (source/'resolve/event_uf').glob('*_uf.evt*')):
        raise ValueError('Missing Fe55 filter-wheel events')
    metadata=observation_record(project_root,obsid)
    manifest=metadata/'download.yaml'
    if manifest.exists():
        raise FileExistsError(f'Existing HOPPY manifest is retained: {manifest}')
    print(f'{len(files)} files, {sum(p.stat().st_size for p in files)/1e9:.2f} GB: {source}',flush=True)
    if dry_run:return {'status':'planned','files':len(files)}
    rows=[]
    for path in files:
        rows.append({'path':path.relative_to(source).as_posix(),'size':path.stat().st_size,
                     'sha256':sha256(path),'status':'complete','action':'registered_local'})
    state={'schema_version':1,'obsid':obsid,'mission':'xrism','scope':'all' if (source/'xtend').is_dir() else 'resolve',
           'source':f'local:{source}','registered_at':datetime.now(timezone.utc).isoformat(),
           'status':'complete','files':rows}
    metadata.mkdir(parents=True,exist_ok=True)
    with (metadata/'download.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if manifest.exists():raise FileExistsError(f'Existing HOPPY manifest is retained: {manifest}')
        tmp=metadata/'download.yaml.tmp'
        tmp.write_text(yaml.safe_dump(state,sort_keys=False,allow_unicode=True));tmp.replace(manifest)
    from hoppy.missions.xrism.resolve.reprocess import verify_archive
    verify_archive(source,obsid,manifest)
    print(f'Verified: {manifest}',flush=True)
    return state


def ensure_observation(project_root, obsid, scope='all', dry_run=False):
    """Use an existing immutable observation, or acquire one into an absent path.

    Never fill a partly populated observation directory implicitly. The explicit
    download command remains available to resume a recorded interrupted transfer.
    """
    from hoppy.missions.xrism.archive import download
    source=observation_archive(project_root,obsid)
    manifest=observation_record(project_root,obsid)/'download.yaml'
    if source.exists():
        if not source.is_dir() or source.is_symlink():raise ValueError(f'Unsafe observation archive: {source}')
        if manifest.is_file():
            state=yaml.safe_load(manifest.read_text()) or {}
            if state.get('status')!='complete':
                raise ValueError(f'Interrupted archive transfer: resume explicitly with hoppy xrism download: {manifest}')
            return state
        return register(project_root,obsid,dry_run)
    return download(obsid,source.parent.parent,scope=scope,dry_run=dry_run,metadata_root=project_root)
