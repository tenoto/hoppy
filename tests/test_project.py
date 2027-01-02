from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
from hoppy.config.project import project_archive
from hoppy.cli.main import main

CONFIG = 'schema_version: 1\npaths: {archive: archive, process: process, analysis: analysis}\n'

class ProjectTest(unittest.TestCase):
    def test_move_and_cli_destination(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/'xrayproj'; root.mkdir()
            (root/'user_config.yaml').write_text(CONFIG)
            moved = Path(tmp)/'ssd'/'xrayproj'; moved.parent.mkdir()
            shutil.move(root, moved)
            with patch('hoppy.cli.main.download') as get:
                self.assertEqual(main(['xrism','download','--project-root',str(moved), '--obsid','201131010','--dry-run']), 0)
                self.assertEqual(get.call_args.args[1], (moved/'archive').resolve())
                self.assertTrue(get.call_args.args[3])
            self.assertFalse((moved/'archive').exists())

    def test_reject_external_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'xrayproj'; root.mkdir()
            (root/'user_config.yaml').write_text(CONFIG)
            (root/'archive').symlink_to(Path(tmp))
            with self.assertRaises(ValueError): project_archive(root)

    def test_missing_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FileNotFoundError): project_archive(tmp)
