from pathlib import Path
import yaml


def project_archive(root):
    """Resolve project storage independently of the current working directory."""
    root = Path(root).expanduser().resolve()
    config = root / 'config.yaml'
    values = yaml.safe_load(config.read_text())
    if not isinstance(values, dict) or values.get('schema_version') != 1:
        raise ValueError(f'Invalid project configuration: {config}')
    paths = values.get('paths', {})
    if not isinstance(paths, dict):
        raise ValueError('paths must be a mapping')
    for name in ('archive', 'process', 'analysis'):
        if paths.get(name) != name:
            raise ValueError(f'paths.{name} must be {name!r}')
        path = (root / name).resolve()
        if root not in path.parents:
            raise ValueError(f'{name} must remain inside the project')
    return root / 'archive'
