import shutil
from pathlib import Path

import pytest


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_at_teardown():
    yield
    here = Path(__file__).resolve().parent
    for cache in here.rglob("__pycache__"):
        shutil.rmtree(cache)
    for bytecode in here.rglob("*.pyc"):
        bytecode.unlink()
