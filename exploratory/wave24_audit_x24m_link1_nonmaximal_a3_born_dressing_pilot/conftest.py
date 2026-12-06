"""Session teardown: remove this folder's Python caches."""
from pathlib import Path
import sys

import pytest

sys.dont_write_bytecode = True


@pytest.fixture(scope="session", autouse=True)
def clean_python_cache():
    yield
    root = Path(__file__).resolve().parent
    for path in sorted(root.rglob("*.pyc")):
        path.unlink()
    for path in sorted(root.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        path.rmdir()
