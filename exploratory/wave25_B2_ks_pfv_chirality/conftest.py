"""Session teardown fixture removing local .pyc and __pycache__ artifacts."""

from __future__ import annotations

from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parent


def _clean_bytecode(root: Path) -> None:
    for pyc in list(root.rglob("*.pyc")):
        pyc.unlink(missing_ok=True)
    for cache_dir in sorted(root.rglob("__pycache__"), reverse=True):
        if cache_dir.is_dir():
            for child in list(cache_dir.iterdir()):
                if child.is_file():
                    child.unlink(missing_ok=True)
            try:
                cache_dir.rmdir()
            except OSError:
                pass


@pytest.fixture(scope="session", autouse=True)
def cleanup_local_bytecode():
    yield
    _clean_bytecode(ROOT)
