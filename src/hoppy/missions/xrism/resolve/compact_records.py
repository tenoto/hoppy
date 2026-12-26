"""Publish three human-readable records, preserving the original record keys."""
from pathlib import Path
from hoppy.execution.workflow import read,save

def compact(step):
    config_file = step/'config.yaml'
    results_file = step/'results.yaml'
    config = read(config_file) if config_file.exists() else {}
    results = {}
    originals = []
    for path in sorted(step.rglob('*.yaml')):
        if path in (config_file, results_file, step/'step.yaml'):
            continue
        name = path.relative_to(step).as_posix()
        group = config if name in ('pipeline_config.yaml','environment.yaml','parameters.yaml') or name.endswith('.parameters.yaml') else results
        group[name] = read(path)
        originals.append(path)
    save(config_file,config)
    save(results_file,results)
    for path in originals:
        path.unlink()
