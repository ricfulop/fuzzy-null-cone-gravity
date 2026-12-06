import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_at_teardown():
    yield
    for path in sorted(HERE.rglob("*.pyc")):
        path.unlink()
    for folder in sorted(HERE.rglob("__pycache__"), reverse=True):
        try:
            folder.rmdir()
        except OSError:
            pass
