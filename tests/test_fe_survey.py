from pathlib import Path
import tempfile

import pytest
import yaml

from hoppy.missions.xrism.resolve.analysis.survey import read_targets, fit_config, collect, commands


def test_targets_and_fit_config():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / 'targets.yaml'
        path.write_text(yaml.safe_dump({'schema_version': 1, 'targets': [
            {'obsid': '300057020', 'name': 'Vela X-1', 'enabled': True}]}))
        targets = read_targets(path)
        assert fit_config(root, targets[0], 'kb')['model'] == 'powerlaw+zbfekblor'
        assert len(list(commands(root, targets[0], ['register', 'observed_feka', 'observed_fekb']))) == 3
        path.write_text(yaml.safe_dump({'schema_version': 1, 'targets': [
            targets[0], targets[0]]}))
        with pytest.raises(ValueError, match='duplicate'):
            read_targets(path)


def test_collect_missing_and_latest():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp); target = {'obsid': '300057020', 'name': 'Vela X-1'}
        assert [r['status'] for r in collect(root, [target])] == ['missing', 'missing']
        step = root / 'analysis/xrism/300057020/resolve/01_observed_feka_zbfeklor_hp_pxwo12n27_20270102T000000Z'
        (step / 'output').mkdir(parents=True)
        (step / 'step.yaml').write_text(yaml.safe_dump({'status': 'complete', 'metadata': {'exposure_ks': 13}}))
        (step / 'output/test_fit_result.yaml').write_text(yaml.safe_dump({
            'statistic': 10, 'dof': 8, 'parameters': [{'name': 'Velocity', 'value': 183},
                                                    {'name': 'norm', 'value': 0.001}]}))
        rows = collect(root, [target])
        assert rows[0]['velocity'] == 183
        assert rows[0]['status'] == 'complete'
