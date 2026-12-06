"""Pytest configuration: single-threaded numerics and no bytecode left in the deliverable."""
from __future__ import annotations

import os
import sys
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["ELAN_OFFLINE"] = "1"
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def pytest_sessionfinish(session, exitstatus):  # noqa: ARG001
    cache = HERE / "__pycache__"
    if cache.is_dir():
        for item in cache.iterdir():
            item.unlink()
        cache.rmdir()
