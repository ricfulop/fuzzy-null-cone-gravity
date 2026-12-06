"""Remove local bytecode from the pilot tree after tests."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    root = Path(__file__).resolve().parent
    for saved in root.rglob("*.pyc"):
        saved.unlink()
    for cache in sorted(root.rglob("__pycache__"), reverse=True):
        cache.rmdir()
