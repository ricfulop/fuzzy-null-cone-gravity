"""Shared pytest setup for lane B (wave 25).

Adds this folder to sys.path so the tests can import census_stage0 directly,
and removes any bytecode or __pycache__ this folder left behind at teardown.
"""

from __future__ import annotations

import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


@pytest.fixture(scope="session", autouse=True)
def _clean_bytecode_at_teardown():
    yield
    for root, dirs, files in os.walk(HERE):
        for name in list(dirs):
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
