"""Remove this track's bytecode even if Python was started without -B."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    root = Path(__file__).resolve().parent
    for path in sorted(root.rglob("__pycache__"), reverse=True):
        for bytecode in path.glob("*.pyc"):
            bytecode.unlink()
        path.rmdir()
