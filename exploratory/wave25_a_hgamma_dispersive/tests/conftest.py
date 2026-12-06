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


@pytest.fixture(autouse=True)
def _fresh_mp_precision():
    """D86 (@helix #4305): every test starts at mpmath's default 15 digits and leaves it there, so no test passes only
    because an earlier one left mp.mp.dps at 30 or 40."""
    import mpmath
    mpmath.mp.dps = 15
    yield
    mpmath.mp.dps = 15
