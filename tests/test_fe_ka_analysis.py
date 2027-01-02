from pathlib import Path

import pytest
import yaml

from hoppy.execution import workflow as w
from hoppy.missions.xrism.resolve.analysis.fe_ka import inputs, load_config, sha


def test_fe_ka_config_requires_explicit_background_policy(tmp_path):
    path = tmp_path / 'fe_ka.yaml'
    config = {'schema_version': 1, 'obsid': '300057020', 'model': 'powerlaw+zbfeklor',
              'fit_energy_keV': [6.2, 6.6], 'plot_energy_keV': [6.25, 6.55],
              'background_policy': 'display_only'}
    path.write_text(yaml.safe_dump(config))
    assert load_config(path)['obsid'] == '300057020'
    config['background_policy'] = 'subtract'
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match='display_only'):
        load_config(path)


def test_fe_ka_inputs_use_adopted_steps_and_verify_hashes(tmp_path):
    obsid = '300057020'
    branch = tmp_path / 'process' / 'xrism' / obsid / 'resolve'
    branch.mkdir(parents=True)
    wf = w.fresh(obsid, 'Vela X-1')
    names = {'04': ['hp.pi'],
             '05': [f'xa{obsid}_resolve_hp_core.rmf', f'xa{obsid}_resolve_hp_core.arf',
                    f'xa{obsid}_resolve_hp_elc.rmf', f'xa{obsid}_resolve_hp_elc.arf'],
             '05b': [f'xa{obsid}_resolve_hp_nxb.pi']}
    for number, products in names.items():
        folder = branch / f'{number}_fixture'
        output = folder / 'output'
        output.mkdir(parents=True)
        hashes = {}
        for name in products:
            product = output / name
            product.write_bytes(b'fixture')
            hashes[f'output/{name}'] = sha(product)
        w.save(folder / 'step.yaml', {'status': 'complete', 'output_hashes': hashes})
        wf['adopted'][number] = {'directory': folder.name, 'dependencies': {}}
    w.save(branch / 'workflow.yaml', wf)
    assert len(inputs(tmp_path, obsid)) == 6
    (branch / '05b_fixture/output' / names['05b'][0]).write_bytes(b'changed')
    with pytest.raises(ValueError, match='Changed input'):
        inputs(tmp_path, obsid)
