"""Session teardown: remove every .pyc file and __pycache__ folder under this track folder."""
import os
import sys

import pytest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))


def _clean():
    for root, dirs, files in os.walk(HERE, topdown=False):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        if os.path.basename(root) == "__pycache__":
            try:
                os.rmdir(root)
            except OSError:
                pass


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    _clean()
