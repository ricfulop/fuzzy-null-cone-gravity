"""Pytest session fixture to keep the track folder free of bytecode artifacts."""

from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink()
    for cache_dir in sorted(HERE.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            try:
                cache_dir.rmdir()
            except OSError:
                pass
