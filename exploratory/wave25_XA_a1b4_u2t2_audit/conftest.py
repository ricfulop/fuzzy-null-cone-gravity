"""Session-level __pycache__ hygiene cleanup for wave25_XA_a1b4_u2t2_audit."""
from __future__ import annotations

import pathlib
import shutil

import pytest

AUDIT_DIR = pathlib.Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _cleanup_pycache():
    yield
    for p in AUDIT_DIR.rglob("__pycache__"):
        if p.is_dir():
            shutil.rmtree(p, ignore_errors=True)
