"""Create a deterministic slim source bundle (< 2.5 MB gzip) from pinned PR #103 baseline."""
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
    "wave43_w26_1r2_uv_gate_patch": (
        "uv_eft_gate.py",
        "results/gate_bounds.json",
    ),
    "wave47_fermionscat_r2_clean_sm48_w261r2": (
        "kernels.py",
        "model.py",
    ),
    "wave48_unified_eikonal_horizon_bridge": (
        "inputs/w46_amp.py",
        "inputs/amd01_acceptance.json",
    ),
    "wave49_cinf_eikonal_3pm_bridge": (
        "cinf_kernel.py",
        "compat.py",
        "design_gate.json",
        "e1_spark.py",
        "e2_eikonal_3pm.py",
        "verdict.py",
        "results/eft.json",
        "results/e1.json",
    ),
    "wave50_audit_x_cinf_eikonal_3pm": (
        "design_gate.json",
        "spark_probe.py",
        "results/spark/species.json",
    ),
    "wave51_horizon_page_5pt_r3": (
        "trace_counting.py",
        "design_gate.json",
        "results/spark_payload.json",
    ),
    "wave51_audit_x_horizon_page_5pt_r3": (
        "cavity.py",
        "four.py",
        "design_gate.json",
    ),
    "wave51_unified_desert_cosmo_r5": (
        "model.py",
        "flow.py",
        "copositivity.py",
        "tensor_rge.py",
        "mv_oracle.py",
        "verdict.py",
        "reheating.py",
        "cosmology.py",
        "kinetic.py",
        "decay.py",
        "parameters.json",
        "design_gate.json",
        "reference/group_theory.py",
        "reference/axion_relic.py",
        "reference/inflation2f.py",
        "results/evidence.json",
        "results/spark_boxes.json",
        "results/toe_parameter_card.json",
    ),
    "wave51_audit_x_unified_desert_cosmo_r5": (
        "coupled_flow.py",
        "mv_state.py",
        "mv_betas.py",
        "gauge_sweep.py",
        "decay_audit.py",
        "kinetic_audit.py",
    ),
    "wave52_toe_unified_verifier": (
        "results/toe_parameter_card.json",
        "results/spark_replay.json",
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
