from pathlib import Path
import os
import yaml


def archive_root(override=None, config=None):
    if override:
        return Path(override).expanduser().resolve()
    config = Path(config or 'user_config.yaml').expanduser()
    if config.exists():
        values = yaml.safe_load(config.read_text())
        if not isinstance(values, dict) or not isinstance(values.get('archive_root'), str):
            raise ValueError(f'{config}: archive_root must be a string')
        raw = os.path.expandvars(values['archive_root'])
        path = Path(raw).expanduser()
        if not path.is_absolute():
            raise ValueError('archive_root must be absolute (or start with ~)')
        return path.resolve()
    raise FileNotFoundError(f'Visible project configuration missing: {config}; supply --project-root or --archive-root')
