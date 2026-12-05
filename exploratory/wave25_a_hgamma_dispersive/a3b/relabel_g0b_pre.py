"""Derived labels for results/a3b_g0b_pre.json (D29): adds helicity sums to each stored row, no recomputation.

The stored scan labels gamma gamma -> h h like-helicity photon states all as lambda_in = 0 (@swift-vertex #1629).
This writes results/a3b_g0b_pre_labels.json with (lambda_in_out, helicity_sum_in_out) per row and the nonzero
pattern per label, pinned to the sha256 of the stored scan.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
SRC = os.path.join(HERE, "results", "a3b_g0b_pre.json")
TOL = 1e-10


def build():
    with open(SRC, "rb") as f:
        raw = f.read()
    d = strict_json.loads(raw)
    rows = []
    for r in d["rows"]:
        lam = r["lam_phys"]
        rows.append({"channel": r["channel"], "lam_phys": lam, "lambda_in_out": r["lambda_in_out"],
                     "helicity_sum_in_out": [lam[0] + lam[1], lam[2] + lam[3]],
                     "nonzero_A0_A1_A2": [r["abs_A0"] > TOL, r["abs_A1"] > TOL, r["abs_A2"] > TOL]})
    return {"source_sha256": hashlib.sha256(raw).hexdigest(), "nonzero_tol": TOL, "rows": rows}


if __name__ == "__main__":
    with open(os.path.join(HERE, "results", "a3b_g0b_pre_labels.json"), "w") as f:
        json.dump(build(), f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
