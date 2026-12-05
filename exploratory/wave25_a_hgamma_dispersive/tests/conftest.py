import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
sys.path.insert(0, HERE)


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode():
    yield
    for root, dirs, files in os.walk(HERE):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
        if "__pycache__" in dirs:
            shutil.rmtree(os.path.join(root, "__pycache__"), ignore_errors=True)
