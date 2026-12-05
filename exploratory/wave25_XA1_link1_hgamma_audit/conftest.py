"""Pytest session hygiene fixture for Wave 25 X-A1/A3a audit folder."""
from __future__ import annotations

from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


def _cleanup_bytecode(root: Path) -> None:
    for pyc in root.rglob("*.pyc"):
        if pyc.is_file():
            pyc.unlink()
    for cache_dir in sorted(
        root.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True
    ):
        if cache_dir.is_dir():
            for child in list(cache_dir.iterdir()):
                if child.is_file():
                    child.unlink()
            try:
                cache_dir.rmdir()
            except OSError:
                pass


@pytest.fixture(scope="session", autouse=True)
def clean_folder_bytecode():
    yield
    _cleanup_bytecode(HERE)
