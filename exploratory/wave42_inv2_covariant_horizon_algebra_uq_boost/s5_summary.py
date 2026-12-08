"""Stage 5: assemble the numerical summary and apply the frozen reducer (verdict.py).

Reads results/s0..s4 and results/lean_status.json; writes results/summary.json and results/verdict.json.
This stage computes nothing new: every number is copied from a stage record.
"""
from __future__ import annotations

import common as C  # noqa: E402
import verdict

INVENTION_FILES = {"2A": "s1_inv2a.json", "2B": "s2_inv2b.json", "2C": "s3_inv2c.json"}


def load(name: str) -> dict:
    return C.read_json(C.RESULTS / name)


def build_summary() -> dict:
    s0 = load("s0_baseline.json")
    s4 = load("s4_corner.json")
    lean = load("lean_status.json")
    stages = {name: load(fname) for name, fname in INVENTION_FILES.items()}
    validity = max([s0["convention"]["standard_boost_closure_max_residual"]]
                   + [stages[n]["construction_validity_max_rel"] for n in stages])
    common = {
        "baseline_b_abs_err": s0["baseline_b_abs_err"],
        "baseline_profile_exact": bool(s0["exact_profile_matches_gate"] and s0["diag_matches_50_over_7"]),
        "paper2_crosscheck_max_abs": s0["paper2_crosscheck_max_abs"],
        "construction_validity_max_rel": validity,
    }
    inventions = {}
    for name, rec in stages.items():
        inv = dict(rec["gate_fields"])
        inv.update(s4["gate_common"])
        if name == "2C":
            inv["sew_min_rel_eig"] = min(s4["gate_common"]["sew_min_rel_eig"], s4["sew_min_rel_eig_2C"])
        inv["alpha_local_top"] = s4["alpha_local_top"][name]
        inventions[name] = inv
    return {
        "common": common,
        "lean": {
            "errors": lean["errors"], "warnings": lean["warnings"], "sorry": lean["sorry_count"],
            "mutations_total": lean["mutations_total"], "mutations_killed": lean["mutations_killed"],
            "theorems": lean["theorem_count"],
        },
        "inventions": inventions,
    }


def main() -> dict:
    summary = build_summary()
    result = verdict.reduce(summary)
    C.write_json(C.RESULTS / "summary.json", summary)
    C.write_json(C.RESULTS / "verdict.json", result)
    C.record_decision("S5", "frozen reducer applied to the assembled summary",
                      "verdict.py and design_gate.json are unchanged since the Task-0 commit; every summary number is "
                      "copied from a stage record",
                      f"label={result['label']}")
    return result


if __name__ == "__main__":
    res = main()
    print(res["label"])
    for name, flags in res["flags"].items():
        print(name, {k: v for k, v in flags.items()})
