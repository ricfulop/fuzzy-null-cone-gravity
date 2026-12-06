"""Pytest session teardown to remove bytecode caches in this lane folder."""
from __future__ import annotations

from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache():
    yield
    for pyc in ROOT.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
    for d in sorted(ROOT.rglob("__pycache__"), reverse=True):
        if d.is_dir():
            try:
                d.rmdir()
            except OSError:
                pass
