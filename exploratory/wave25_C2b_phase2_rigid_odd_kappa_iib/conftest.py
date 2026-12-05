"""Session-level __pycache__ cleanup fixture for wave25_C2b_phase2_rigid_odd_kappa_iib."""
from __future__ import annotations

import pathlib
import shutil

import pytest

PHASE2_DIR = pathlib.Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _cleanup_pycache():
    yield
    for p in PHASE2_DIR.rglob("__pycache__"):
        if p.is_dir():
            shutil.rmtree(p, ignore_errors=True)
