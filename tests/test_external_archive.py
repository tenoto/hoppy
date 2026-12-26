"""External archive registration and independent instrument histories."""
from pathlib import Path
import hashlib

import pytest

from hoppy.config.project import observation_archive, project_archive
from hoppy.execution import workflow
from hoppy.missions.xrism.register import register


def project(tmp_path, monkeypatch):
    root = tmp_path / 'project'
    root.mkdir()
    home = tmp_path / 'home'
    home.mkdir()
    monkeypatch.setenv('HOME', str(home))
    workflow.save(root / 'user_config.yaml', {'schema_version': 1,
        'paths': {'archive': 'archive', 'process': 'process', 'analysis': 'analysis'}})
    return root, home


def test_user_archive_and_project_override(tmp_path, monkeypatch):
    root, home = project(tmp_path, monkeypatch)
    user = home / '.config/hoppy/config.yaml'
    user.parent.mkdir(parents=True)
    user.write_text('archive_root: ~/work/research/xray/heasarc\n')
    assert observation_archive(root, '300057020') == root / 'archive/xrism/300057020'
    assert project_archive(root) == root / 'archive'
    cfg = workflow.read(root / 'user_config.yaml')
    cfg['archive_root'] = str(tmp_path / 'separate')
    workflow.save(root / 'user_config.yaml', cfg)
    assert observation_archive(root, '300057020') == tmp_path / 'separate/xrism/300057020'
    cfg['archive_root'] = '../relative'
    workflow.save(root / 'user_config.yaml', cfg)
    with pytest.raises(ValueError, match='absolute'):
        observation_archive(root, '300057020')
    cfg.pop('archive_root')
    workflow.save(root / 'user_config.yaml', cfg)
    with pytest.raises(ValueError):
        observation_archive(root, '../unsafe')


def test_register_external_archive_and_reject_changes(tmp_path, monkeypatch):
    root, _ = project(tmp_path, monkeypatch)
    archive = tmp_path / 'heasarc'
    cfg = workflow.read(root / 'user_config.yaml')
    cfg['archive_root'] = str(archive)
    workflow.save(root / 'user_config.yaml', cfg)
    source = archive / 'xrism/300057020'
    for name in ('auxil/observation.ehk',
                 'resolve/event_uf/xa300057020rsl_p0px1000_uf.evt',
                 'resolve/event_uf/xa300057020rsl_p0px5000_uf.evt',
                 'xtend/event_uf/xa300057020xtd_uf.evt'):
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b'fixture')
    before = {p.relative_to(source): (hashlib.sha256(p.read_bytes()).hexdigest(),p.stat().st_mtime_ns)
              for p in source.rglob('*') if p.is_file()}
    assert register(root, '300057020', dry_run=True)['files'] == 4
    assert not (source / '.hoppy').exists()
    result = register(root, '300057020')
    assert result['scope'] == 'all'
    assert len(result['files']) == 4
    assert (root / 'records/xrism/300057020/download.yaml').exists()
    assert not (source / '.hoppy').exists()
    after = {p.relative_to(source): (hashlib.sha256(p.read_bytes()).hexdigest(),p.stat().st_mtime_ns)
             for p in source.rglob('*') if p.is_file()}
    assert before == after
    with pytest.raises(FileExistsError):
        register(root, '300057020')


def test_separate_workflow_pages(tmp_path, monkeypatch):
    root, _ = project(tmp_path, monkeypatch)
    obs = root / 'process/xrism/300057020'
    for instrument in ('RESOLVE', 'XTEND'):
        branch = obs / instrument.lower()
        branch.mkdir(parents=True)
        workflow.save(branch / 'workflow.yaml', workflow.fresh('300057020', 'Vela X-1', instrument))
    workflow.render(root)
    assert (obs / 'resolve/index.html').is_file()
    assert (obs / 'xtend/index.html').is_file()
    assert '01_reprocess' in (obs / 'xtend/index.html').read_text()
    assert '02_image' in (obs / 'xtend/index.html').read_text()
    assert 'resolve/index.html' in (obs / 'index.html').read_text()
    assert 'xtend/index.html' in (obs / 'index.html').read_text()
