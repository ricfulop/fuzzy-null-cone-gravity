"""Pytest session teardown ensuring zero residual bytecode in the workspace."""
from __future__ import annotations

from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()
