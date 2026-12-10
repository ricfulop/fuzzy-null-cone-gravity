"""Create deterministic slim source bundle (< 2.5 MB gzip) from pinned PR #109 baseline for Spark compute."""
from __future__ import annotations

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
ANCHOR = DESIGN["baseline_commit"]

DEPENDENCIES = (
    "exploratory/wave25_E_bao_cpl/data/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "exploratory/wave25_E_bao_cpl/data/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py",
    "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json",
    "exploratory/wave47_desert_complete_stability_unification_neutrinos/results.json",
    "exploratory/wave48_cosmo_dm_inflation_cc/cosmo_rge.py",
    "exploratory/wave48_cosmo_dm_inflation_cc/pillar_m2.py",
    "exploratory/wave48_cosmo_dm_inflation_cc/results/m2_spark.json",
    "exploratory/wave48_cosmo_dm_inflation_cc/results/m3_spark.json",
    "exploratory/wave49_moonshot_cc_dynamical_p3d/results/w2_ckn_regulator.json",
)


def expected_paths() -> set[str]:
    return set(DEPENDENCIES)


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
