"""Pytest teardown hook to remove any local __pycache__ generated during test discovery."""

from __future__ import annotations

import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent


def pytest_sessionfinish(session, exitstatus) -> None:  # noqa: ARG001
    for cache_dir in (HERE / "__pycache__", HERE / ".pytest_cache"):
        if cache_dir.exists():
            shutil.rmtree(cache_dir, ignore_errors=True)
