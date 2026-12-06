"""Pytest session cleanup to prevent __pycache__/.pyc drift in mirror diffs."""

from __future__ import annotations

from pathlib import Path
import shutil
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def pytest_sessionfinish(session, exitstatus):  # noqa: ARG001
    for pyc in HERE.rglob("__pycache__"):
        shutil.rmtree(pyc, ignore_errors=True)
    for pyc_file in HERE.rglob("*.pyc"):
        pyc_file.unlink(missing_ok=True)
