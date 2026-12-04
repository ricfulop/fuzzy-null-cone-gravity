import shutil
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def clear_test_bytecode():
    yield
    folder = Path(__file__).resolve().parent
    for path in folder.rglob("*.pyc"):
        path.unlink(missing_ok=True)
    for path in folder.rglob("__pycache__"):
        shutil.rmtree(path)
