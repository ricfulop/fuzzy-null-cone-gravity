"""Pytest session cleanup keeping the audit folder free of bytecode caches."""
from __future__ import annotations

import pathlib
import shutil

import pytest

HERE = pathlib.Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _cleanup_pycache():
    yield
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        f.unlink(missing_ok=True)
