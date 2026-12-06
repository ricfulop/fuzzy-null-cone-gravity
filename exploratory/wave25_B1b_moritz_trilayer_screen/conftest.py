"""Pytest hygiene teardown: prevent bytecode or cache residue in the lane directory."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


def pytest_sessionfinish(session, exitstatus) -> None:
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for d in list(HERE.rglob(".pytest_cache")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        try:
            f.unlink()
        except OSError:
            pass
