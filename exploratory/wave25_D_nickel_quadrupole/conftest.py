from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_python_bytecode():
    yield
    directory = Path(__file__).resolve().parent
    for bytecode in directory.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(directory.rglob("__pycache__"), reverse=True):
        cache.rmdir()
