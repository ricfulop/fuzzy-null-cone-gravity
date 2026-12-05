from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    directory = Path(__file__).parent
    for bytecode in directory.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(directory.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        cache.rmdir()
