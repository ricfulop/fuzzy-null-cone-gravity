"""Pytest session teardown: remove bytecode artifacts inside this track folder."""

from __future__ import annotations

from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


def _cleanup_pycache(root: Path) -> None:
    for pyc in root.rglob("*.pyc"):
        try:
            pyc.unlink()
        except OSError:
            pass
    for cache_dir in sorted(root.rglob("__pycache__"), reverse=True):
        try:
            cache_dir.rmdir()
        except OSError:
            pass


@pytest.fixture(scope="session", autouse=True)
def cleanup_folder_bytecode():
    yield
    _cleanup_pycache(HERE)
