"""Pytest configuration for Wave 25 Lane A2c (local imports + zero bytecode residue)."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache() -> None:
    yield
    for d in ROOT.rglob("__pycache__"):
        shutil.rmtree(d, ignore_errors=True)
