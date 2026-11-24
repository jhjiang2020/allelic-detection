"""Publish completed outputs, leaving failed or concurrent attempts out of the result path."""

import os
import tempfile
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def table_output(path):
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as file:
        tmp = Path(file.name)
    try:
        with tmp.open("w") as file:
            yield file
        os.link(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


@contextmanager
def directory_output(path):
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        staging = Path(temp) / "result"
        staging.mkdir()
        yield staging
        staging.rename(path)
