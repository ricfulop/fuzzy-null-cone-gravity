"""Session teardown: remove bytecode caches created by the test run (hygiene addendum C)."""
import shutil
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def _cleanup_bytecode():
    yield
    for p in list(HERE.rglob("__pycache__")):
        shutil.rmtree(p, ignore_errors=True)
    for p in list(HERE.rglob("*.pyc")):
        p.unlink(missing_ok=True)
