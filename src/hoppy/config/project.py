from pathlib import Path
import os
import yaml


def _archive_setting(values, source):
    value = values.get('archive_root')
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f'{source}: archive_root must be a nonempty absolute path')
    path = Path(os.path.expandvars(value)).expanduser()
    if not path.is_absolute():
        raise ValueError(f'{source}: archive_root must be absolute or begin with ~')
    return path.resolve()


def project_archive(root):
    """Resolve project storage independently of the current working directory."""
    root = Path(root).expanduser().resolve()
    config = root / 'user_config.yaml'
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
    return _archive_setting(values, config) or root / 'archive'


def observation_record(root, obsid):
    """Project-local metadata path; never place HOPPY records in the input tree."""
    from hoppy.missions.xrism.archive import obs_prefix
    obs_prefix(obsid)
    root = Path(root).expanduser().resolve()
    project_archive(root)  # validate visible project config before locating records
    return root / 'records' / 'xrism' / obsid


def observation_archive(root, obsid):
    """The actual immutable XRISM input, possibly outside the project."""
    from hoppy.missions.xrism.archive import obs_prefix
    obs_prefix(obsid)
    archive = project_archive(root).resolve()
    source = (archive / 'xrism' / obsid).resolve()
    if archive not in source.parents:
        raise ValueError('Observation escapes the configured archive')
    return source
