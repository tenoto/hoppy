from pathlib import Path
import importlib.util
import subprocess
import tempfile
import unittest

BUNDLE = Path(__file__).resolve().parents[2]

class BundleTest(unittest.TestCase):
    def test_update_preserves_data_and_config(self):
        spec=importlib.util.spec_from_file_location('installer',BUNDLE/'install_update.py')
        if not spec.origin or not Path(spec.origin).exists(): self.skipTest('Standalone library checkout')
        module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as tmp:
            target=Path(tmp)/'test'
            files={'xrayproj/archive/data':'RAW', 'xrayproj/process/result':'RESULT',
                   'xrayproj/user_config.yaml':'CUSTOM', 'xrayproj/reprocess.yaml':'CUSTOM PARAMETERS',
                   'hoppy/.venv/keep':'ENV', 'hoppy/src/hoppy/__init__.py':'OLD'}
            for rel,data in files.items():
                p=target/rel; p.parent.mkdir(parents=True,exist_ok=True); p.write_text(data)
            module.install(BUNDLE,target)
            for rel,data in files.items():
                if rel.endswith('__init__.py'): continue
                self.assertEqual((target/rel).read_text(),data)
            backups=list((target/'hoppy/.updates').glob('*/hoppy/src/hoppy/__init__.py'))
            self.assertEqual(backups[0].read_text(),'OLD')
            self.assertTrue((target/'xrayproj/scripts/reprocess_vela_x1.sh').exists())

    def test_shell_modes_with_space_in_path(self):
        if not (BUNDLE/'xrayproj/scripts').exists(): self.skipTest('Standalone library checkout')
        with tempfile.TemporaryDirectory(prefix='hoppy space ') as tmp:
            base=Path(tmp); scripts=base/'xrayproj/scripts'; scripts.mkdir(parents=True)
            binary=base/'hoppy/.venv/bin/hoppy'; binary.parent.mkdir(parents=True)
            binary.write_text('#!/bin/sh\nprintf "%s\\n" "$@"\n'); binary.chmod(0o755)
            for task in ('download','reprocess'):
                script=scripts/f'{task}_vela_x1.sh'
                script.write_text((BUNDLE/'xrayproj/scripts'/script.name).read_text())
                for mode in ('--dry-run','--execute'):
                    r=subprocess.run(['bash',str(script),mode],capture_output=True,text=True,check=True)
                    args=r.stdout.splitlines()
                    self.assertEqual(args[:2],['xrism',task])
                    self.assertIn(str(base/'xrayproj'),args)
                    self.assertEqual('--dry-run' in args,mode=='--dry-run')
                    self.assertEqual('--execute' in args,mode=='--execute' and task=='reprocess')
