from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    root = Path(__file__).parent
    for bytecode in root.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(root.rglob("__pycache__"), key=lambda path: len(path.parts), reverse=True):
        cache.rmdir()
