from pathlib import Path
import hashlib
import os
import sys
import tempfile
import shutil
import unittest
from unittest.mock import patch
import yaml
from astropy.io import fits
from hoppy.missions.xrism.resolve.reprocess import reprocess, DEFAULTS, FIXED, fits_summary
from hoppy.execution.records import write_yaml
OBS = '201131010'

class ReprocessTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name); self.project = self.base/'project'; self.project.mkdir()
        write_yaml(self.project/'user_config.yaml', dict(schema_version=1, paths=dict(archive='archive',process='process',analysis='analysis')))
        write_yaml(self.project/'reprocess.yaml', dict(schema_version=1, parameters={}))
        self.source = self.project/f'archive/xrism/{OBS}'; self.source.mkdir(parents=True)
        files = []
        for rel in ('resolve/event_uf/xa201131010rsl_p0px1000_uf.evt', 'resolve/event_uf/xa201131010rsl_p0px5000_uf.evt', 'resolve/event_cl/xa201131010rsl_p0px1000_cl.evt'):
            p=self.source/rel; p.parent.mkdir(parents=True,exist_ok=True)
            e=fits.BinTableHDU.from_columns([fits.Column(name='TIME',format='D',array=[1.,2.,3.])],name='EVENTS')
            e.header.update(OBS_ID=OBS,INSTRUME='RESOLVE',EXPOSURE=10.,CALDBVER='test')
            g=fits.BinTableHDU.from_columns([fits.Column(name='START',format='D',array=[0.]),fits.Column(name='STOP',format='D',array=[10.])],name='GTI')
            fits.HDUList([fits.PrimaryHDU(),e,g]).writeto(p,checksum=True)
            files.append(dict(path=rel,status='complete',size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        (self.source/'auxil').mkdir()
        self.metadata=self.project/f'records/xrism/{OBS}';self.metadata.mkdir(parents=True)
        (self.metadata/'download.lock').touch()
        write_yaml(self.metadata/'download.yaml',dict(status='complete',obsid=OBS,files=files))
        self.headas=self.base/'headas'; (self.headas/'syspfiles').mkdir(parents=True)
        names=set(DEFAULTS)|set(FIXED)|{'indir','outdir','steminputs','logfile','numerrs'}
        (self.headas/'syspfiles/xapipeline.par').write_text(''.join(f'{n},s,h,0,,,"test"\n' for n in sorted(names)))
        caldb=self.base/'caldb'; (caldb/'data/xrism/resolve').mkdir(parents=True)
        (caldb/'data/xrism/resolve/caldb.indx').write_text('test index')
        for name in ('caldb.config','alias_config.fits'): (caldb/name).write_text('test')
        binary=self.base/'bin'; binary.mkdir(); self.pipeline=binary/'xapipeline'
        self.pipeline.write_text('#!'+sys.executable+'\n'+'''import sys,shutil
from pathlib import Path
args=dict(a.split('=',1) for a in sys.argv[1:])
source=Path(args['indir']); out=Path(args['outdir']); out.mkdir()
for p in source.glob('resolve/event_*/*.evt'): shutil.copy2(p,out/p.name)
Path(args['logfile']).write_text('Mock pipeline complete\\n')
''')
        self.pipeline.chmod(0o755)
        for name in ('ftversion','xrismversion'):
            p=binary/name; p.write_text('#!/bin/sh\necho test-version\n'); p.chmod(0o755)
        p=binary/'ftverify'; p.write_text('#!'+sys.executable+'\n'+'''import os
from pathlib import Path
p=Path(os.environ['PFILES'].split(';')[0])/'ftverify.par'
p.write_text('numerrs,i,h,0,,,"errors"\\n')
'''); p.chmod(0o755)
        env=dict(HEADAS=str(self.headas),CALDB=str(caldb),CALDBCONFIG=str(caldb/'caldb.config'),CALDBALIAS=str(caldb/'alias_config.fits'),PATH=str(binary)+os.pathsep+os.environ['PATH'],PFILES='/do/not/use;'+str(self.headas/'syspfiles'))
        pp=patch.dict(os.environ,env); pp.start(); self.addCleanup(pp.stop)

    def test_dry_run_no_writes(self):
        self.assertEqual(reprocess(self.project,OBS,run_id='test')['status'],'planned')
        self.assertFalse((self.project/'process').exists())

    def test_execute_records_and_preserves_input(self):
        self.assertEqual(reprocess(self.project,OBS,execute=True,run_id='test')['status'],'complete')
        step=self.project/f'process/xrism/{OBS}/resolve/runs/test/01_reprocess'
        for file in ('step.yaml','parameters.yaml','parameters_after.yaml','environment.yaml','before.yaml','after.yaml','calibration.yaml','index.html','command.sh'):
            self.assertTrue((step/file).is_file(),file)
        after=yaml.safe_load((step/'after.yaml').read_text())
        self.assertEqual(len(after['files']),3)
        self.assertTrue(all(r['event_difference']==0 for r in after['comparison']))
        self.assertEqual(after['archive_integrity_after']['checksums'],'verified')
        self.assertNotIn('/do/not/use',(step/'command.sh').read_text())
        with self.assertRaises(FileExistsError): reprocess(self.project,OBS,execute=True,run_id='test')

    def test_external_archive_remains_in_place(self):
        external=self.base/'external/heasarc/xrism'/OBS
        external.parent.mkdir(parents=True)
        shutil.move(self.source,external)
        cfg=yaml.safe_load((self.project/'user_config.yaml').read_text())
        cfg['archive_root']=str(external.parent.parent)
        write_yaml(self.project/'user_config.yaml',cfg)
        result=reprocess(self.project,OBS,execute=True,run_id='external')
        self.assertEqual(result['status'],'complete')
        step=self.project/f'process/xrism/{OBS}/resolve/runs/external/01_reprocess'
        record=yaml.safe_load((step/'step.yaml').read_text())
        self.assertEqual(Path(record['input']), external.resolve())
        self.assertTrue(next(external.glob('resolve/event_uf/*.evt')).is_file())
        self.assertFalse((self.project/'archive/xrism'/OBS).exists())

    def test_failure_saved(self):
        self.pipeline.write_text('#!/bin/sh\necho failed >&2\nexit 12\n')
        with self.assertRaisesRegex(RuntimeError,'exited with 12'): reprocess(self.project,OBS,execute=True,run_id='failure')
        step=self.project/f'process/xrism/{OBS}/resolve/runs/failure/01_reprocess'
        self.assertEqual(yaml.safe_load((step/'step.yaml').read_text())['status'],'failed')
        self.assertIn('failed',(step/'logs/stderr.log').read_text())
        self.assertTrue((step/'index.html').exists())

    def test_zero_exit_missing_output(self):
        self.pipeline.write_text('#!/bin/sh\nexit 0\n')
        with self.assertRaisesRegex(RuntimeError,'Missing reprocessed'): reprocess(self.project,OBS,execute=True,run_id='empty')

    def test_input_corruption(self):
        next(self.source.glob('resolve/event_uf/*.evt')).write_bytes(b'broken')
        with self.assertRaisesRegex(RuntimeError,'Incomplete input'): reprocess(self.project,OBS,execute=True)
        self.assertFalse((self.project/'process').exists())

    def test_incomplete_download(self):
        write_yaml(self.metadata/'download.yaml',dict(status='running',obsid=OBS))
        with self.assertRaisesRegex(RuntimeError,'completed HOPPY'): reprocess(self.project,OBS,execute=True)

    def test_missing_installed_parameter(self):
        p=self.headas/'syspfiles/xapipeline.par'; p.write_text(p.read_text().replace('calc_mxsgti,s,h,0,,,"test"\n',''))
        with self.assertRaisesRegex(RuntimeError,'does not support'): reprocess(self.project,OBS,execute=True)

    def test_traversal(self):
        with self.assertRaisesRegex(ValueError,'Invalid run'): reprocess(self.project,OBS,run_id='../escape')

    def test_corrupt_fits(self):
        p=next(self.source.glob('resolve/event_uf/*.evt')); b=bytearray(p.read_bytes()); b[5760]^=1; p.write_bytes(b)
        with self.assertRaisesRegex(RuntimeError,'Invalid CHECKSUM'): fits_summary(self.source,self.project)

    def test_ftverify_zero_exit_with_errors(self):
        p=self.base/'bin/ftverify'
        p.write_text(p.read_text().replace('numerrs,i,h,0','numerrs,i,h,2'))
        with self.assertRaisesRegex(RuntimeError,'ftverify did not confirm'):
            reprocess(self.project,OBS,execute=True,run_id='fits-errors')

    def test_interrupt_status(self):
        with patch('hoppy.missions.xrism.resolve.reprocess.run_command',side_effect=KeyboardInterrupt):
            with self.assertRaises(KeyboardInterrupt):
                reprocess(self.project,OBS,execute=True,run_id='interrupted')
        step=self.project/f'process/xrism/{OBS}/resolve/runs/interrupted/01_reprocess'
        self.assertEqual(yaml.safe_load((step/'step.yaml').read_text())['status'],'interrupted')

    def test_archive_lock(self):
        import fcntl
        with open(self.metadata/'download.lock','r') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            with self.assertRaisesRegex(RuntimeError,'still running'):
                reprocess(self.project,OBS,execute=True)
