from pathlib import Path

import pytest


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode():
    yield
    folder = Path(__file__).resolve().parent
    for bytecode in folder.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(folder.rglob("__pycache__"),reverse=True):
        cache.rmdir()
