"""Session teardown: remove Python bytecode created inside this audit folder."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_after_session():
    yield
    here = Path(__file__).resolve().parent
    for file in here.rglob("*.pyc"):
        file.unlink()
    for cache in sorted(here.rglob("__pycache__"), key=lambda path: len(path.parts), reverse=True):
        cache.rmdir()
