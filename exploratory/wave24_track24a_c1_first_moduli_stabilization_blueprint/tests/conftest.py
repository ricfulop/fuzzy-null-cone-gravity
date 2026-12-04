import os
import sys
from pathlib import Path

import pytest

FOLDER = Path(__file__).resolve().parents[1]
if str(FOLDER) not in sys.path:
    sys.path.insert(0, str(FOLDER))


def _clean_bytecode():
    for root, dirs, files in os.walk(FOLDER, topdown=False):
        for f in files:
            if f.endswith((".pyc", ".pyo")):
                os.remove(os.path.join(root, f))
        for d in dirs:
            if d == "__pycache__":
                p = os.path.join(root, d)
                if not os.listdir(p):
                    os.rmdir(p)


@pytest.fixture(scope="session", autouse=True)
def bytecode_teardown():
    yield
    _clean_bytecode()
