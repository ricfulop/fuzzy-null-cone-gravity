"""Session teardown: remove bytecode left in this folder by pytest or imports."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_from_folder():
    yield
    root = Path(__file__).resolve().parent
    for artifact in root.rglob("*.pyc"):
        artifact.unlink(missing_ok=True)
    for cache in sorted(root.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        cache.rmdir()
