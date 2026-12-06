"""Pytest session hygiene: disable bytecode writes and clean __pycache__ on exit."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True


def pytest_sessionfinish(session, exitstatus) -> None:  # noqa: ARG001
    here = Path(__file__).resolve().parent
    for cache_dir in here.rglob("__pycache__"):
        shutil.rmtree(cache_dir, ignore_errors=True)
