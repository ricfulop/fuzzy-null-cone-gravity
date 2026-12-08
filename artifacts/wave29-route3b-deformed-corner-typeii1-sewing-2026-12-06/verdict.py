"""Frozen verdict reducer for W29-R3B (Task 0).

Reads the design gate (thresholds and rules) and a results summary, and applies the
binary criteria fixed before any numerical sweep. The reducer contains no physics; it only
compares reported numbers with the frozen thresholds.

Usage:
    python3 verdict.py results/summary_for_verdict.json --out verdict.json
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"

ROUTE_CONSTRUCTIONS = ("A", "A_cyc", "B_q", "B_cl")
DEFECT_CONSTRUCTIONS = ("C0", "A", "A_cyc", "B_q", "B_cl")

BASELINE_EXACT = 5.0 * math.sqrt(109.0) / 7.0
VANISH_FRACTION = 0.01
GHOST_REL_TOL = 1e-10
FMATRIX_TOL = 1e-12
ALPHA_LOC_TOL = 0.02
ALPHA_FIT_TOL = 0.03
BULK_ALPHA = 0.75
BULK_ALPHA_TOL = 0.01
LOCK_DECADE_TOL = 0.05
ELASTICITY_TOL = 1e-12
MIN_DECADES = 20.0
BASELINE_TOL = 1e-12
PAPER2_BLOCK_B9 = 50.0 / 7.0
PAPER2_BLOCK_B12 = 36.0 / 7.0


def _reject_constant(token: str):
    raise ValueError(f"non-finite JSON constant {token!r} is not allowed")


def load_json(path: Path) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return json.loads(handle.read(), parse_constant=_reject_constant)


def load_gate() -> dict:
    return load_json(GATE_PATH)


def _vanishes(series, threshold: float) -> bool:
    return bool(series) and float(series[-1]) <= threshold


def classify_positivity(entry: dict) -> str:
    ok = int(entry["ghosts"]) == 0 and float(entry["lambda_min_rel_min"]) >= -GHOST_REL_TOL
    rank_ok = entry.get("rank_matches_verlinde")
    if rank_ok is False:
        ok = False
    fdev = entry.get("fmatrix_unitarity_max_dev")
    if fdev is not None and float(fdev) > FMATRIX_TOL:
        ok = False
    return "POSITIVE" if ok else "GHOSTS_OR_NONPOSITIVE"


def classify_area(entry: dict) -> str:
    exponent_ok = (abs(float(entry["alpha_loc"]) - 1.0) <= ALPHA_LOC_TOL
                   and abs(float(entry["alpha_fit"]) - 1.0) <= ALPHA_FIT_TOL)
    if not exponent_ok:
        return "NO_AREA_LAW"
    if bool(entry["subdivision_all_equal"]):
        return "AREA_LAW_CLEAN"
    return "AREA_LAW_SINGLE_DIAMOND_ONLY"


def classify_defect(entry: dict, baseline: float) -> str:
    threshold = VANISH_FRACTION * baseline
    geometric_ok = bool(entry["kms_state_geometric"]) and bool(entry["kms_covariant"])
    p_series, e_series, k_series = entry["P_series"], entry["E_series"], entry["K_series"]
    if (_vanishes(p_series, threshold) and _vanishes(e_series, threshold)
            and _vanishes(k_series, threshold) and geometric_ok):
        return "DEFECT_ELIMINATED"
    alternative = any(
        _vanishes(fam["P_series"], threshold) and _vanishes(fam["E_series"], threshold)
        for fam in entry.get("nonkms_families", {}).values()
    )
    noncovariant = (not bool(entry["kms_covariant"])
                    and _vanishes(p_series, threshold) and _vanishes(e_series, threshold))
    if alternative or noncovariant:
        return "KMS_BREAK"
    return "CONSTANT_O1_OBSTRUCTION"


def classify_lock(t4: dict) -> str:
    target = float(t4["log10_kdS_target"])
    for cand in t4.get("lambda_free_candidates", []):
        if bool(cand["unique"]) and abs(float(cand["log10_k"]) - target) <= LOCK_DECADE_TOL:
            return "NON_CIRCULAR_DERIVATION"
    tautological = (float(t4["elasticity_max_abs_dev"]) <= ELASTICITY_TOL
                    and float(t4["decades_swept"]) >= MIN_DECADES
                    and bool(t4["ablation_all_k_solvable"]))
    if tautological:
        return "TAUTOLOGICAL_REENCODING"
    return "INDETERMINATE"


def reduce(summary: dict, gate: dict | None = None) -> dict:
    gate = gate if gate is not None else load_gate()
    if gate.get("track") != "W29-R3B" or not gate.get("frozen_before_numerical_sweeps"):
        raise ValueError("design gate is not the frozen W29-R3B gate")
    base = summary["baseline"]
    b = float(base["b"])
    baseline_ok = (abs(b - BASELINE_EXACT) <= BASELINE_TOL
                   and abs(float(base["paper2_block_B9"]) - PAPER2_BLOCK_B9) <= BASELINE_TOL
                   and abs(float(base["paper2_block_B12"]) - PAPER2_BLOCK_B12) <= BASELINE_TOL)
    out = {"track": "W29-R3B", "baseline_reproduced": baseline_ok, "baseline_b": b}
    if not baseline_ok:
        out["route_verdict"] = "BASELINE_NOT_REPRODUCED"
        return out
    bulk_alpha = float(summary["T2"]["bulk_alpha_fit"])
    out["bulk_control_alpha"] = bulk_alpha
    out["bulk_control_pass"] = abs(bulk_alpha - BULK_ALPHA) <= BULK_ALPHA_TOL
    if not out["bulk_control_pass"]:
        out["route_verdict"] = "PIPELINE_CONTROL_FAILED"
        return out
    out["ghost_control_pass"] = int(summary["T1"]["ghost_control_max_ghosts"]) > 0
    per = {}
    for name in DEFECT_CONSTRUCTIONS:
        row = {"defect": classify_defect(summary["T3"][name], b)}
        if name in ROUTE_CONSTRUCTIONS:
            row["positivity"] = classify_positivity(summary["T1"][name])
            row["area"] = classify_area(summary["T2"][name])
            row["cures_both"] = (row["positivity"] == "POSITIVE"
                                 and row["area"] == "AREA_LAW_CLEAN"
                                 and row["defect"] == "DEFECT_ELIMINATED")
        per[name] = row
    out["constructions"] = per
    route_rows = [per[n] for n in ROUTE_CONSTRUCTIONS]
    if any(r["cures_both"] for r in route_rows):
        route = "ROUTE_III_B_CURES_BOTH"
    elif any((r["positivity"] == "POSITIVE" and r["area"] == "AREA_LAW_CLEAN")
             or r["defect"] == "DEFECT_ELIMINATED" for r in route_rows):
        route = "ROUTE_III_B_PARTIAL"
    else:
        route = "ROUTE_III_B_FAILS"
    out["route_verdict"] = route
    out["ir_lock_verdict"] = classify_lock(summary["T4"])
    out["combined_label"] = f"{route} + {out['ir_lock_verdict']}"
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="W29-R3B frozen verdict reducer")
    parser.add_argument("summary", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "verdict.json")
    args = parser.parse_args()
    verdict = reduce(load_json(args.summary))
    text = json.dumps(verdict, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with open(args.out, "w", encoding="utf-8") as handle:
        handle.write(text)
    print(verdict["route_verdict"], verdict.get("ir_lock_verdict", ""))


if __name__ == "__main__":
    main()
