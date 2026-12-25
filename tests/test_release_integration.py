"""Smoke tests for the consolidated package and its public entry points."""
from hoppy import __version__
from hoppy.cli import main as cli
from hoppy.execution import workflow
from hoppy.missions.xrism import pipeline, xtend_pipeline


def test_version_and_display():
    assert __version__ == '0.3.0a1'
    assert '05b' in workflow.STEPS
    assert workflow.DISPLAY_STEPS['35'] == 'xtd_qlcheck'
    assert workflow.DISPLAY_STEPS['36'] == 'xtd_fit'
    assert xtend_pipeline.DEPS['36'] == ['34', '35']
    assert callable(pipeline.main)


def test_cli_dispatch_to_both_workflows(monkeypatch, tmp_path):
    calls=[]
    monkeypatch.setattr(pipeline,'main',lambda argv:calls.append(('resolve',argv)) or 0)
    monkeypatch.setattr(xtend_pipeline,'main',lambda argv:calls.append(('xtend',argv)) or 0)
    for kind,step in [('resolve','05b'),('xtend','35')]:
        assert cli.main(['xrism',kind,'--project-root',str(tmp_path),
                         '--config',str(tmp_path/'config.yaml'),'--step',step,'--dry-run']) == 0
    assert [name for name,_ in calls] == ['resolve','xtend']
    assert all(argv[-1]=='--dry-run' for _,argv in calls)
