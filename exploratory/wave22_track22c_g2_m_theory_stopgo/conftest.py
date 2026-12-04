"""Remove Python bytecode created in this track folder."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    here = Path(__file__).resolve().parent
    for file in here.rglob("*.pyc"):
        file.unlink()
    for cache in sorted(here.rglob("__pycache__"), key=lambda path: len(path.parts), reverse=True):
        cache.rmdir()
