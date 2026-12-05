"""Pytest session teardown to ensure zero leftover bytecode in this folder."""
from pathlib import Path
import shutil

import pytest

ROOT = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache():
    yield
    for d in list(ROOT.rglob("__pycache__")):
        if d.is_dir():
            shutil.rmtree(d, ignore_errors=True)
    for f in list(ROOT.rglob("*.pyc")):
        try:
            f.unlink()
        except OSError:
            pass
