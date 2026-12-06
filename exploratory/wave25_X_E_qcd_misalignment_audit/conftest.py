"""Pytest session hygiene fixture for X25-E-QCD audit."""

from __future__ import annotations

import shutil
from pathlib import Path


def pytest_sessionfinish(session, exitstatus) -> None:
    root = Path(__file__).resolve().parent
    for pycache in root.rglob("__pycache__"):
        if pycache.is_dir():
            shutil.rmtree(pycache, ignore_errors=True)
