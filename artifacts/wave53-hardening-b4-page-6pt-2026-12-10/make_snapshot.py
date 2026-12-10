"""Create deterministic slim source bundle (< 2.5 MB gzip) from pinned PR #104 baseline."""
from __future__ import annotations

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ANCHOR = json.loads((HERE / "design_gate.json").read_bytes())["baseline_commit"]

DEPENDENCIES = {
    "wave51_audit_x_horizon_page_5pt_r3": (
        "cavity.py",
        "page.py",
        "design_gate.json",
        "results/page.json",
        "results/spark_cross_solver.json",
    ),
    "wave51_horizon_page_5pt_r3": (
        "klt5_disk.py",
        "klt5_kin.py",
        "klt5_sym.py",
        "klt_five.py",
        "regge5_exact.py",
    ),
}


def expected_paths() -> set[str]:
    return {f"exploratory/{lane}/{path}" for lane, files in DEPENDENCIES.items() for path in files}


def bundle(repo: Path = REPO, anchor: str = ANCHOR) -> bytes:
    paths = sorted(expected_paths())
    tar = subprocess.check_output(["git", "archive", anchor, *paths], cwd=repo)
    return gzip.compress(tar, compresslevel=9, mtime=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compressed = bundle()
    args.output.write_bytes(compressed)
    print(len(compressed), sha256(compressed).hexdigest())
