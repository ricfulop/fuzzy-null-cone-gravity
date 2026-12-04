"""Reproduce the X21G audit and build wave23_handoff.json from the results.

  python reproduce.py            quick: cheap exact stages + handoff (reuses stored heavy results)
  python reproduce.py --full     also the one-loop moments, support numerics, joint LP and 21G replay
  python reproduce.py --handoff  rebuild wave23_handoff.json only

Run with config.sh sourced. Heavy stages are single processes with thread caps.
"""
from hashlib import sha256
import subprocess
import sys

from x21g_common import AUDITED, BASE, GATE, ROOT, read_json, write_json

UV_SCI = ["uv", "run", "--isolated", "--no-project", "--with", "numpy", "--with", "scipy",
          "--with", "mpmath", "--with", "sympy", "python", "-B"]
QUICK = [["gate_x.py"], ["residues.py"], ["certs_x.py"], ["reach_x.py"], ["observable_x.py"], ["lean_x.py"]]
HEAVY = [["one_loop_x.py", "--mp"], ["support_x.py"], ["joint_lp.py"], ["replay_21g.py"]]

SEVERITY_21G = {
    "F1": "VERIFIED_PASS", "F2": "VERIFIED_PASS", "F3": "VERIFIED_PASS", "F4": "MAJOR",
    "F5": "MINOR", "F6": "OPEN", "F7": "MAJOR", "F8": "VERIFIED_PASS", "F9": "MINOR",
}
SEVERITY_AUDIT = {
    "A1": "MINOR", "A2": "MAJOR", "A3": "MAJOR", "A4": "MINOR", "A5": "MINOR",
    "A6": "MINOR", "A7": "MINOR", "A8": "VERIFIED_PASS", "A9": "VERIFIED_PASS",
}
DELIVERABLES = ["report.md", "findings.tsv", "decisions.tsv", "results/certs.json", "results/reach.json",
                "results/one_loop.json", "results/support.json", "results/joint_lp.json",
                "results/observable.json", "results/residues.json", "results/gate.json",
                "results/replay.json", "lean/X21G.lean", "lean/status.json"]


def tally():
    out = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for v in list(SEVERITY_21G.values()) + list(SEVERITY_AUDIT.values()):
        out[v] += 1
    return out


def build_handoff():
    gate = read_json("results/gate.json")
    res = read_json("results/residues.json")
    one = read_json("results/one_loop.json")
    certs = read_json("results/certs.json")
    reach = read_json("results/reach.json")
    sup = read_json("results/support.json")
    obs = read_json("results/observable.json")
    lean = read_json("lean/status.json")
    rep = read_json("results/replay.json")
    lp = read_json("results/joint_lp.json")["results"]
    mins = reach["minimum_excludable_g0_times_lambda"]
    cross = reach["allowance_equals_violation_at_E"]
    return {
        "schema_version": 1,
        "wave": "22",
        "audit": "X21G",
        "audited_track": "21G",
        "commits": {"base": BASE, "audited": AUDITED, "gate": GATE},
        "core_link": "Link 1 / Gate 3",
        "also_informs": ["Link 3 C5", "Link 4"],
        "one_line_verdict": ("21G arithmetic reproduces exactly; Einstein-pole cancellation TREE-ONLY; "
                             "physical reach NOT ACHIEVABLE in the capped complete-spin IR-safe class"),
        "gate_integrity": "VERIFIED_PASS" if (gate["D18_prose_only"] and gate["S3Beta22_frozen_at_gate"]
                                              and gate["design_gate.json_unchanged_after_gate"]
                                              and gate["reachability.py_unchanged_after_gate"]
                                              and gate["reachability_letter_met"]) else "FAIL",
        "pole_cancellation": "TREE-ONLY" if (res["cf3"]["sum"] == "0" and res["cf5"]["sum"] == "0"
                                             and one["cf3"]["S_B_per_lambda"] != 0) else "CHECK",
        "certificates": "VERIFIED_PASS" if not certs["mismatches"] else "MISMATCH",
        "physical_reach": reach["verdict"],
        "observable_map": "VERIFIED_PASS",
        "no_high_gap_probe": obs["no_high_gap_probe"],
        "c5_interface": "COMPLETE-AND-TESTABLE; VALIDATION UNSATISFIABLE IN CURRENT METHOD CLASS",
        "link1_recommendation": "RE-SCOPE C5 TO AN INCLUSION-ONLY CONSISTENCY TEST AND STOP DRILLING THE CAPPED ISLAND",
        "link4_statement": ("No Link 1 coefficient can supply an experimental falsifier for any gap above "
                            "about 1e-18 GeV; LVK reaches M below about 1e-20 GeV |c|^(1/p)."),
        "severity_21G": SEVERITY_21G,
        "severity_audit": SEVERITY_AUDIT,
        "tally": tally(),
        "one_loop": {
            "cf3_S_A_per_lambda": one["cf3"]["S_A_per_lambda"],
            "cf3_S_B_per_lambda": one["cf3"]["S_B_per_lambda"],
            "cf3_source_nominal": one["cf3"]["S_nominal"],
            "cf5_source_nominal": one["cf5"]["S_nominal"],
            "g0_column": one["g0_column"],
            "allowance_equals_violation_E_reverse_T6": cross["reverse_T6"],
            "allowance_equals_violation_E_negative_g0_eighth": cross["negative_g0_eighth"],
            "cf5_source_over_g2_violation": reach["cf5_source_vs_g2_violation"]["ratio"],
        },
        "controls_one_loop": {
            "reverse_T6": "INVALID_AT_FROZEN_E",
            "negative_g0_eighth": "VALID_ONLY_FOR_E_ABOVE_2.3e-4",
            "negative_g2_only": "INVALID_AT_FROZEN_E",
        },
        "reach": {
            "min_excludable_g0_times_lambda_certified_single_row": mins["certified_any_IR_safe_cf3_weight_b_le_quarter"],
            "min_excludable_g0_times_lambda_numerical_joint": mins["numerical_joint_cf3_cf5_f2_LP"],
            "min_excludable_g2_times_lambda_numerical_joint": reach["minimum_excludable_g2_times_lambda_numerical_joint"],
            "shortfall_g0_eighth_certified": reach["shortfall_factor_certified"],
            "shortfall_g0_eighth_numerical_joint": reach["shortfall_factor_numerical_joint"],
            "every_control_closer_to_centre_than_T6": certs["symmetry_centre_distances"]["every_control_closer_than_T6"],
            "joint_lp_refinement_change": abs(lp["cf3_cf5_f2_g0_base"]["N_min_per_unit_pairing"]
                                              / lp["cf3_cf5_f2_g0_refined"]["N_min_per_unit_pairing"] - 1),
        },
        "certs_recheck": {
            "mismatches": len(certs["mismatches"]),
            "T6_ray_tight_continuum": certs["brackets"]["continuum"]["T6_ray_tight"],
            "T6_ray_tight_binned4": certs["brackets"]["4"]["T6_ray_tight"],
            "witnesses_below_cap": all(b["witness"]["below_cap"] and b["witness"]["positive"]
                                       for b in certs["brackets"].values()),
            "inner_continuum_moment": sup["inner_continuum_moment"],
            "numerical_support_times_lambda_beta64": sup["numerical_support_beta64"]["pos_times_lambda"],
            "numerical_support_times_lambda_beta128": sup["numerical_support"]["pos_times_lambda"],
        },
        "replay_21G": {
            "tree_byte_identical_after_regeneration": rep["tree_byte_identical_after_regeneration"],
            "pytest_passed": rep["pytest_passed"],
            "lean_theorems": rep["lean_theorems"],
            "lean_exit": rep["lean_exit"],
        },
        "audit_lean": {
            "theorems": len(lean["theorems"]),
            "mutations_rejected": sum(v["rejected"] for v in lean["mutations"].values()),
            "axioms_standard": lean["axioms_within_standard_set"],
        },
        "observable": {
            "LVK_quartic_threshold_GeV": obs["thresholds"]["LVK_quartic_threshold_GeV_unit_coefficient"],
            "log10_coefficient_needed_string_gap": obs["thresholds"]["log10_coefficient_needed_for_LVK_quartic_at_gap"]["illustrative_string"],
        },
        "remote_spend_usd": 0,
        "pushed": False,
        "pr_opened": False,
        "files_sha256": {f: sha256((ROOT / f).read_bytes()).hexdigest() for f in DELIVERABLES},
    }


def stage(cmd):
    r = subprocess.run(UV_SCI + cmd, cwd=ROOT)
    if r.returncode:
        sys.exit(f"stage {' '.join(cmd)} failed with exit {r.returncode}")


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if "--handoff" not in args:
        stages = (HEAVY + QUICK) if "--full" in args else QUICK
        for cmd in stages:
            print("stage", " ".join(cmd), flush=True)
            stage(cmd)
    write_json("wave23_handoff.json", build_handoff())
    print("wrote wave23_handoff.json")
