"""Shared pytest setup: import path for the audit modules and a session teardown that removes
any bytecode written inside this folder."""

import os
from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def _purge_bytecode(root):
    for dirpath, dirnames, filenames in os.walk(root, topdown=False):
        for name in filenames:
            if name.endswith((".pyc", ".pyo")):
                os.remove(os.path.join(dirpath, name))
        if os.path.basename(dirpath) == "__pycache__" and not os.listdir(dirpath):
            os.rmdir(dirpath)


@pytest.fixture(scope="session", autouse=True)
def purge_bytecode_at_teardown():
    yield
    _purge_bytecode(HERE)
