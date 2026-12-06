"""Pytest configuration for Wave 25 Lane A2b (disables bytecode & cleans caches)."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def pytest_sessionfinish(session, exitstatus) -> None:  # noqa: ARG001
    for p in list(ROOT.rglob("__pycache__")):
        if p.is_dir():
            shutil.rmtree(p, ignore_errors=True)
    for f in list(ROOT.rglob("*.pyc")):
        try:
            f.unlink()
        except OSError:
            pass
