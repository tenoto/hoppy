"""Smoke tests for the consolidated package and its public entry points."""
from hoppy import __version__
from hoppy.cli import main as cli
from hoppy.execution import workflow
from hoppy.missions.xrism.resolve import pipeline
from hoppy.missions.xrism.xtend import xtend_pipeline


def test_version_and_display():
    assert __version__ == '0.4.0a8'
    assert '05b' in workflow.STEPS
    assert workflow.XTEND_STEPS['06'] == 'qlcheck'
    assert workflow.XTEND_STEPS['07'] == 'fit'
    assert xtend_pipeline.DEPS['07'] == ['05', '06']
    assert callable(pipeline.main)


def test_cli_dispatch_to_both_workflows(monkeypatch, tmp_path):
    calls=[]
    monkeypatch.setattr(pipeline,'main',lambda argv:calls.append(('resolve',argv)) or 0)
    monkeypatch.setattr(xtend_pipeline,'main',lambda argv:calls.append(('xtend',argv)) or 0)
    for kind,step in [('resolve','05b'),('xtend','06')]:
        assert cli.main(['xrism',kind,'--project-root',str(tmp_path),
                         '--config',str(tmp_path/'config.yaml'),'--step',step,'--dry-run']) == 0
    assert [name for name,_ in calls] == ['resolve','xtend']
    assert all(argv[-1]=='--dry-run' for _,argv in calls)
