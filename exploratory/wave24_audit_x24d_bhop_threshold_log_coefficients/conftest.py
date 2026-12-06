"""Session fixtures: thread caps for every child process, and a teardown that leaves no bytecode."""
import os
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
for _k, _v in (("OMP_NUM_THREADS", "2"), ("OPENBLAS_NUM_THREADS", "2"), ("MKL_NUM_THREADS", "2"),
               ("TORCH_NUM_THREADS", "4"), ("ELAN_OFFLINE", "1"), ("PYTHONDONTWRITEBYTECODE", "1")):
    os.environ[_k] = _v
sys.path.insert(0, str(HERE))


def _remove_bytecode():
    for f in HERE.rglob("*.pyc"):
        f.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if not any(d.iterdir()):
            d.rmdir()


@pytest.fixture(scope="session", autouse=True)
def no_bytecode_left():
    yield
    _remove_bytecode()
