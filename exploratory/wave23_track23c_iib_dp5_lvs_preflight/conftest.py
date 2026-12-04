"""Remove Python bytecode from this track after a test session."""

from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    folder = Path(__file__).resolve().parent
    for item in folder.rglob("*.pyc"):
        item.unlink()
    for directory in sorted(folder.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        directory.rmdir()
