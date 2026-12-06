from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    root = Path(__file__).resolve().parent
    for entry in root.rglob("*.pyc"):
        entry.unlink()
    for cache in sorted(root.rglob("__pycache__"), key=lambda p: -len(p.parts)):
        cache.rmdir()
