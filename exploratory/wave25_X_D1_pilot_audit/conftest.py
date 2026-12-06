"""Pytest hygiene fixture ensuring no bytecode caches survive test runs."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

AUDIT_DIR = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode_after_session():
    yield
    for pycache in AUDIT_DIR.rglob("__pycache__"):
        shutil.rmtree(pycache, ignore_errors=True)
    for pyc in AUDIT_DIR.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
