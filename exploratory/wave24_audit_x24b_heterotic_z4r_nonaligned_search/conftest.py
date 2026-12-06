import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True


@pytest.fixture(scope="session", autouse=True)
def _remove_bytecode():
    yield
    for root, dirs, files in os.walk(HERE):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        for d in list(dirs):
            if d == "__pycache__":
                p = os.path.join(root, d)
                if not os.listdir(p):
                    os.rmdir(p)
