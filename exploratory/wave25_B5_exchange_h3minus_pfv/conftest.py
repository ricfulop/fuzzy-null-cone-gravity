"""Pytest cleanup fixture ensuring no .pyc or __pycache__ remains."""
import shutil
from pathlib import Path
import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        try:
            f.unlink()
        except OSError:
            pass
