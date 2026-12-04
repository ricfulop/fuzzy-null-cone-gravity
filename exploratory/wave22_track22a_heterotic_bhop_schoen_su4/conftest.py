"""Pytest artifact hygiene confined to this track's directory."""
from pathlib import Path

import pytest


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode_from_track():
    yield
    root = Path(__file__).resolve().parent
    for artifact in root.rglob("*.pyc"):
        artifact.unlink(missing_ok=True)
    for cache in sorted(root.rglob("__pycache__"),key=lambda p: len(p.parts),reverse=True):
        cache.rmdir()
