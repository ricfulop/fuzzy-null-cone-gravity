"""Pytest configuration: clean any bytecode directories after session teardown."""

from __future__ import annotations

from pathlib import Path
import shutil
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _cleanup_pycache():
    yield
    for d in HERE.rglob("__pycache__"):
        shutil.rmtree(d, ignore_errors=True)
