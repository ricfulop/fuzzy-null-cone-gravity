"""Session-teardown bytecode cleanup for Wave 25 X-E short-range gravity audit."""

from __future__ import annotations

from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode() -> None:
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
    for cache_dir in sorted(HERE.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            for child in cache_dir.iterdir():
                if child.is_file():
                    child.unlink(missing_ok=True)
            try:
                cache_dir.rmdir()
            except OSError:
                pass
