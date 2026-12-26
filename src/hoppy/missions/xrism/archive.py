"""Anonymous HTTPS acquisition from the NASA HEASARC public S3 archive.

No HEASoft, AWS credentials or AWS CLI required. Remote XML is only data.
"""
import hashlib
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import socket
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, quote
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
import yaml

from hoppy import __version__
from hoppy.execution.records import now, write_yaml

ENDPOINT = 'https://nasa-heasarc.s3.us-east-1.amazonaws.com'
NS = {'s': 'http://s3.amazonaws.com/doc/2006-03-01/'}


def obs_prefix(obsid):
    if not re.fullmatch(r'[0-9]{9}', obsid):
        raise ValueError('ObsID must contain exactly 9 digits')
    return f'xrism/data/obs/{obsid[0]}/{obsid}/'


def relative_key(key, prefix):
    if not key.startswith(prefix):
        raise ValueError(f'Object outside observation prefix: {key}')
    rel = key[len(prefix):]
    if not rel or '\\' in rel or any(p in ('', '.', '..') for p in rel.split('/')):
        raise ValueError(f'Unsafe object key: {key}')
    if PurePosixPath(rel).is_absolute():
        raise ValueError(f'Absolute object key: {key}')
    return rel


def request(url, timeout, headers=None):
    return urlopen(Request(url, headers={'User-Agent': f'hoppy/{__version__}', **(headers or {})}), timeout=timeout)


def inventory(obsid, scope='resolve', timeout=60, endpoint=ENDPOINT):
    prefix = obs_prefix(obsid)
    if scope not in ('resolve', 'all'):
        raise ValueError('scope must be resolve or all')
    files, token, seen_tokens, seen_keys = [], None, set(), set()
    while True:
        query = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
        if token:
            query['continuation-token'] = token
        with request(endpoint + '/?' + urlencode(query), timeout) as response:
            root = ET.fromstring(response.read())
        if root.tag != '{' + NS['s'] + '}ListBucketResult':
            raise ValueError('Unexpected archive listing response')
        for item in root.findall('s:Contents', NS):
            key = item.findtext('s:Key', namespaces=NS)
            if not key:
                raise ValueError('Missing object key')
            if key.endswith('/'):
                continue
            rel = relative_key(key, prefix)
            if key in seen_keys:
                raise ValueError('Duplicate object key')
            seen_keys.add(key)
            # Keep all shared/root files and Resolve files; exclude Xtend only.
            if scope == 'resolve' and rel.split('/')[0] == 'xtend':
                continue
            size = int(item.findtext('s:Size', namespaces=NS))
            etag = item.findtext('s:ETag', namespaces=NS)
            if size < 0 or not etag:
                raise ValueError('Invalid object metadata')
            files.append(dict(path=rel, key=key, size=size, etag=etag,
                              last_modified=item.findtext('s:LastModified', namespaces=NS)))
        if root.findtext('s:IsTruncated', namespaces=NS) != 'true':
            break
        token = root.findtext('s:NextContinuationToken', namespaces=NS)
        if not token or token in seen_tokens:
            raise ValueError('Invalid listing pagination')
        seen_tokens.add(token)
    if not files:
        raise ValueError('No public files found for this ObsID in the S3 mirror')
    return sorted(files, key=lambda row: row['path'])


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def fetch_file(row, destination, endpoint=ENDPOINT, timeout=60, retries=3):
    """Atomic completion; failed files restart from byte zero on retry."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(destination.name + '.hoppy-part')
    if partial.is_symlink():
        raise ValueError(f'Refusing symlink: {partial}')
    for attempt in range(retries):
        try:
            digest, md5, count = hashlib.sha256(), hashlib.md5(), 0
            with request(endpoint + '/' + quote(row['key'], safe='/'), timeout,
                         {'If-Match': row['etag']}) as response, open(partial, 'wb') as stream:
                if response.status != 200:
                    raise ValueError(f'Unexpected HTTP status {response.status}')
                if response.headers.get('ETag') != row['etag']:
                    raise ValueError('Object ETag changed or missing; rerun inventory')
                for block in iter(lambda: response.read(1024 * 1024), b''):
                    count += len(block)
                    if count > row['size']:
                        raise ValueError('Response exceeds listed size')
                    stream.write(block)
                    digest.update(block)
                    md5.update(block)
            if count != row['size']:
                raise ValueError('Incomplete download: size mismatch')
            tag = row['etag'].strip('"')
            if re.fullmatch('[0-9a-f]{32}', tag) and md5.hexdigest() != tag:
                raise ValueError('MD5/ETag mismatch')
            os.replace(partial, destination)
            return digest.hexdigest()
        except HTTPError as exc:
            if exc.code not in (408, 429, 500, 502, 503, 504) or attempt == retries - 1:
                raise
        except (URLError, TimeoutError, socket.timeout, ConnectionError):
            if attempt == retries - 1:
                raise
        if attempt < retries - 1:
            time.sleep(min(2 ** attempt, 4))
    raise RuntimeError('Download retries exhausted')


def download(obsid, root, scope='resolve', dry_run=False, timeout=60, retries=3,
             endpoint=ENDPOINT, emit=print, metadata_root=None):
    if retries < 1 or timeout <= 0:
        raise ValueError('retries and timeout must be positive')
    rows = inventory(obsid, scope, timeout, endpoint)
    destination = Path(root).expanduser().resolve() / 'xrism' / obsid
    total = sum(r['size'] for r in rows)
    emit(f'{obsid}: {len(rows)} files, {total / 1e9:.3f} GB; destination={destination}')
    for row in rows:
        emit(f"  {row['size']:>12}  {row['path']}")
    if dry_run:
        return dict(status='planned', files=len(rows), bytes=total, destination=str(destination))
    if metadata_root is None:
        raise ValueError('metadata_root (project directory) is required to keep records outside the archive')
    destination.mkdir(parents=True, exist_ok=True)
    meta = Path(metadata_root).expanduser().resolve() / 'records/xrism' / obsid
    meta.mkdir(parents=True,exist_ok=True)
    # Advisory OS lock is released even on interruption; macOS/Linux supported.
    import fcntl
    with open(meta / 'download.lock', 'a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError('Another download is using this observation directory')
        manifest = meta / 'download.yaml'
        old = yaml.safe_load(manifest.read_text()) if manifest.exists() else {}
        old = old or {}
        previous = {r['path']: r for r in old.get('files', [])}
        state = dict(schema_version=1, hoppy_version=__version__, obsid=obsid,
                     mission='xrism', scope=scope, source=endpoint,
                     started_at=now(), status='running', files=[])
        write_yaml(meta / 'inventory.yaml', dict(listed_at=now(), files=rows))
        write_yaml(manifest, {**state, 'files': list(previous.values())})
        try:
            required = 0
            for row in rows:
                path = destination / row['path']
                if destination.resolve() not in path.resolve().parents or path.is_symlink():
                    raise ValueError(f'Unsafe destination: {path}')
                if not path.exists():
                    required += row['size']
            if shutil.disk_usage(destination).free < required + 64 * 1024 * 1024:
                raise RuntimeError('Insufficient free space for remaining files plus 64 MiB margin')
            for i, row in enumerate(rows, 1):
                path = destination / row['path']
                prior = previous.get(row['path'], {})
                record = dict(row)
                if path.exists():
                    if not (prior.get('status') == 'complete' and prior.get('etag') == row['etag']
                            and path.stat().st_size == row['size']
                            and sha256(path) == prior.get('sha256')):
                        raise RuntimeError(f'Existing file differs or is not tracked: {path}. '
                                           'Use a new archive root; existing data are not overwritten.')
                    record.update(status='complete', sha256=prior['sha256'], action='verified_existing')
                else:
                    emit(f"[{i}/{len(rows)}] downloading {row['path']}")
                    checksum = fetch_file(row, path, endpoint, timeout, retries)
                    record.update(status='complete', sha256=checksum, action='downloaded')
                state['files'].append(record)
                # Retain remaining prior records to make interrupted restarts resumable.
                saved = dict(state)
                done = {r['path'] for r in state['files']}
                saved['files'] = state['files'] + [r for p, r in previous.items() if p not in done]
                write_yaml(manifest, saved)
            state['status'] = 'complete'
        except BaseException as exc:
            state['status'] = 'interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed'
            state['error'] = str(exc) or type(exc).__name__
            done = {r['path'] for r in state['files']}
            state['files'] += [r for p, r in previous.items() if p not in done]
            raise
        finally:
            state['finished_at'] = now()
            write_yaml(manifest, state)
        emit(f'Complete: {manifest}')
        return state
