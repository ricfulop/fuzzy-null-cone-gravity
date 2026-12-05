"""Pytest session fixture ensuring zero leftover __pycache__ or .pyc files."""
from __future__ import annotations

from pathlib import Path
import pytest


def _clean_bytecode(root: Path) -> None:
    for pyc in root.rglob("*.pyc"):
        if pyc.is_file():
            pyc.unlink()
    for cache_dir in sorted(root.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            for child in list(cache_dir.iterdir()):
                if child.is_file():
                    child.unlink()
            try:
                cache_dir.rmdir()
            except OSError:
                pass


@pytest.fixture(scope="session", autouse=True)
def cleanup_folder_bytecode():
    root = Path(__file__).resolve().parent
    yield
    _clean_bytecode(root)
