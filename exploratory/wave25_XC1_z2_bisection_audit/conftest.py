"""Pytest session teardown to remove local bytecode caches per Deliverable Hygiene Contract."""

from __future__ import annotations

from pathlib import Path
import pytest


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    root = Path(__file__).resolve().parent
    for pyc in sorted(root.rglob("*.pyc")):
        pyc.unlink(missing_ok=True)
    for cache_dir in sorted(root.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            for child in list(cache_dir.iterdir()):
                if child.is_file():
                    child.unlink(missing_ok=True)
            try:
                cache_dir.rmdir()
            except OSError:
                pass
