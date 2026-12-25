from datetime import datetime, timezone
from pathlib import Path
import os
import tempfile
import yaml


def now():
    return datetime.now(timezone.utc).isoformat()


def write_yaml(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix='.yaml-', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as stream:
            yaml.safe_dump(value, stream, sort_keys=False, allow_unicode=True)
        os.replace(tmp, path)
    finally:
        Path(tmp).unlink(missing_ok=True)
