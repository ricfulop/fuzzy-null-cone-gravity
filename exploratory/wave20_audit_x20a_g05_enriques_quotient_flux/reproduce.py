"""Reproduce the independent algebra, Chow numbers, and compact-curve evidence."""
import json
import os
from pathlib import Path

for key, value in {"OMP_NUM_THREADS":"2", "OPENBLAS_NUM_THREADS":"2", "MKL_NUM_THREADS":"2",
                   "TORCH_NUM_THREADS":"4", "ELAN_OFFLINE":"1",
                   "PYTHONDONTWRITEBYTECODE":"1"}.items():
    os.environ[key] = value

import sys
sys.dont_write_bytecode = True

from core import bulk_and_window, diagram_and_weights, generic_fibre
from euler import pushforward
from geometry import geometry
from landscape import review_checks


def compute():
    return {"identity":generic_fibre(), "fold_and_weights":diagram_and_weights(),
            "geometry":geometry(), "euler":pushforward(), "bulk_window":bulk_and_window(),
            "literature_arithmetic":review_checks()}


if __name__ == "__main__":
    if os.getloadavg()[0]>24:
        raise SystemExit("Wait until the one-minute load is at most 24.")
    payload=compute()
    Path(__file__).with_name("results.json").write_text(
        json.dumps(payload,indent=2,sort_keys=True,allow_nan=False)+"\n")
