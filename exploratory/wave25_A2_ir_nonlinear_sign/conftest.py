"""Pytest session fixture that cleans local __pycache__ and .pyc artifacts."""

from __future__ import annotations

from pathlib import Path
import pytest


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode() -> None:
    yield
    root = Path(__file__).resolve().parent
    for pyc in root.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
    for cache_dir in sorted(root.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            for child in cache_dir.iterdir():
                if child.is_file():
                    child.unlink(missing_ok=True)
            try:
                cache_dir.rmdir()
            except OSError:
                pass
