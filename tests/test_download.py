import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import patch
from urllib.error import HTTPError
import yaml
from hoppy.missions.xrism.archive import download, inventory, obs_prefix, relative_key, fetch_file
from hoppy.config.paths import archive_root

PREFIX = 'xrism/data/obs/2/201131010/'
DATA = {'auxil/example.txt': b'auxiliary', 'resolve/event_uf/example.evt.gz': b'events',
        'xtend/event_cl/example.evt.gz': b'xtend'}

class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args): pass
    def do_GET(self):
        if self.path.startswith('/?'):
            from urllib.parse import parse_qs, urlparse
            query = parse_qs(urlparse(self.path).query)
            second = 'continuation-token' in query
            entries = list(DATA.items())[1:] if second else list(DATA.items())[:1]
            body = '<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
            for rel, payload in entries:
                body += f'<Contents><Key>{PREFIX}{rel}</Key><Size>{len(payload)}</Size><ETag>"{hashlib.md5(payload).hexdigest()}"</ETag><LastModified>2026-01-01</LastModified></Contents>'
            body += '<IsTruncated>false</IsTruncated>' if second else '<IsTruncated>true</IsTruncated><NextContinuationToken>page2</NextContinuationToken>'
            body += '</ListBucketResult>'
            self.send_response(200); self.end_headers(); self.wfile.write(body.encode())
        else:
            rel = self.path.removeprefix('/' + PREFIX)
            data = DATA[rel]
            etag = '"' + hashlib.md5(data).hexdigest() + '"'
            if self.headers.get('If-Match') != etag:
                self.send_response(412); self.end_headers(); return
            self.send_response(200); self.send_header('ETag', etag); self.end_headers(); self.wfile.write(data)

class TestDownload(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True); cls.thread.start()
        cls.endpoint = 'http://127.0.0.1:' + str(cls.server.server_port)
    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown(); cls.server.server_close(); cls.thread.join()
    def test_pagination_scope(self):
        self.assertEqual(len(inventory('201131010', endpoint=self.endpoint)), 2)
        self.assertEqual(len(inventory('201131010', 'all', endpoint=self.endpoint)), 3)
    def test_dry_run_no_writes(self):
        with tempfile.TemporaryDirectory() as tmp:
            download('201131010', tmp, dry_run=True, endpoint=self.endpoint, emit=lambda _: None)
            self.assertEqual(list(Path(tmp).iterdir()), [])
    def test_download_resume_and_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            kwargs = dict(endpoint=self.endpoint, emit=lambda _: None, metadata_root=tmp)
            first = download('201131010', tmp, **kwargs)
            self.assertEqual(first['status'], 'complete')
            self.assertFalse((Path(tmp)/'xrism/201131010/.hoppy').exists())
            with patch('hoppy.missions.xrism.archive.fetch_file', side_effect=AssertionError('must skip')):
                second = download('201131010', tmp, **kwargs)
            self.assertTrue(all(r['action'] == 'verified_existing' for r in second['files']))
            path = Path(tmp)/'xrism/201131010/auxil/example.txt'
            path.write_bytes(b'corrupted')
            with self.assertRaises(RuntimeError): download('201131010', tmp, **kwargs)
            self.assertEqual(path.read_bytes(), b'corrupted')
            state = yaml.safe_load((Path(tmp)/'records/xrism/201131010/download.yaml').read_text())
            self.assertEqual(state['status'], 'failed')
    def test_failure_then_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            original = fetch_file
            def fail(row, *args, **kwargs):
                if row['path'].startswith('resolve/'): raise RuntimeError('simulated failure')
                return original(row, *args, **kwargs)
            with patch('hoppy.missions.xrism.archive.fetch_file', side_effect=fail):
                with self.assertRaises(RuntimeError):
                    download('201131010', tmp, endpoint=self.endpoint, emit=lambda _:None,metadata_root=tmp)
            result = download('201131010', tmp, endpoint=self.endpoint, emit=lambda _:None,metadata_root=tmp)
            self.assertEqual(result['files'][0]['action'], 'verified_existing')
            self.assertEqual(result['files'][1]['action'], 'downloaded')
    def test_changed_etag_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            row = inventory('201131010', endpoint=self.endpoint)[0]
            row['etag'] = '"wrong"'
            with self.assertRaises(HTTPError): fetch_file(row, Path(tmp)/'data', self.endpoint)
            self.assertFalse((Path(tmp)/'data').exists())
    def test_wrong_size_no_final_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            row = inventory('201131010', endpoint=self.endpoint)[0]; row['size'] += 1
            with self.assertRaises(ValueError): fetch_file(row, Path(tmp)/'data', self.endpoint)
            self.assertFalse((Path(tmp)/'data').exists())
    def test_safety(self):
        for obsid in ('../123456', '123', '２０１１３１０１０'):
            with self.assertRaises(ValueError): obs_prefix(obsid)
        for key in (PREFIX+'../escape', PREFIX+'/absolute', PREFIX+'a/../../b', 'other/file'):
            with self.assertRaises(ValueError): relative_key(key, PREFIX)
    def test_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/'paths.yaml'; p.write_text('archive_root: ~/test-data\n')
            self.assertEqual(archive_root(config=p), Path('~/test-data').expanduser())
            self.assertEqual(archive_root(tmp, p), Path(tmp).resolve())
