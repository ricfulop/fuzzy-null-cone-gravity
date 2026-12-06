"""Pytest session hygiene fixture preventing stray __pycache__ or .pyc artifacts."""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode() -> None:
    yield
    here = Path(__file__).resolve().parent
    for cache_dir in list(here.rglob("__pycache__")):
        shutil.rmtree(cache_dir, ignore_errors=True)
    for pyc in list(here.rglob("*.pyc")):
        pyc.unlink(missing_ok=True)
