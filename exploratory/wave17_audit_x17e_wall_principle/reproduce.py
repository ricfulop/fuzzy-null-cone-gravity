"""Audit X17E: regenerate every result file, then aggregate the headline JSONs.

Usage: python3 reproduce.py [stage ...]
Stages, in order: frobenius handoff finite_bath area lean winding spin hygiene figure aggregate.
With no arguments every stage runs (about 15 minutes on local CPU; winding about 2 min,
spin about 5 min, hygiene about 6 min). `aggregate` alone rebuilds audit_results.json
and wave18_handoff.json from the component files and is what the tests compare against.
"""

import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STAGES = ["frobenius", "handoff", "finite_bath", "area", "lean", "winding", "spin", "hygiene", "figure", "aggregate"]
T17E = "582dc8e8c4a9710f978e8d54160fccd67a3a412c"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def dump(name, payload):
    (HERE / name).write_text(json.dumps(payload, indent=1, allow_nan=False) + "\n")


def load(name):
    return json.loads((HERE / name).read_text())


def run_stage(stage):
    if stage == "frobenius":
        import frobenius
        dump("frobenius_results.json", {"resonance": frobenius.check_resonance(),
                                        "small_gap": frobenius.check_small_gap_algebra(),
                                        "rational_barriers": frobenius.check_rational_barriers()})
    elif stage == "aggregate":
        dump("audit_results.json", aggregate())
        dump("wave18_handoff.json", wave18_handoff(load("audit_results.json")))
    else:
        script = {"handoff": "handoff_audit.py", "finite_bath": "finite_bath_audit.py", "area": "area_check.py",
                  "lean": "lean_audit.py", "winding": "run_winding.py", "spin": "spin_scan.py",
                  "hygiene": "hygiene_audit.py", "figure": "make_figure.py"}[stage]
        subprocess.run([sys.executable, script], cwd=HERE, check=True)


def aggregate():
    wind = load("winding_audit_results.json")
    spin = load("spin_scan_results.json")
    bath = load("finite_bath_audit_results.json")
    hand = load("handoff_audit_results.json")
    hyg = load("hygiene_results.json")
    lean = load("lean_audit_results.json")
    area = load("area_check_results.json")
    frob = load("frobenius_results.json")
    rows = [r for e in wind["events"].values() for r in e["rows"]]
    flips = {e: sorted({f["count_with_minus_B"] for f in v["port_flip"]}) for e, v in wind["events"].items()}
    local = {e: rows_e[0]["ray_crossing_count"] for e, rows_e in
             ((e, [r for r in v["rows"] if r["threshold_M"] == 1e-6]) for e, v in wind["events"].items())}
    mutations = hyg["json_mutations"]
    return {
        "schema": "wave17_audit_x17e_wall_principle_v1",
        "audited_commit": T17E, "base_commit": BASE,
        "verdict": "HOLD_CONFIRMED_WITH_SCOPE_CHANGES",
        "sub_verdicts": {"wall_principle": "CHANGED", "finite_bath": "CONFIRMED", "threshold_count": "CHANGED",
                         "echo_bank": "CONFIRMED", "regulator_scope": "CONFIRMED"},
        "no_derived_kerr_echo_status": "CONDITIONAL",
        "severity_tally": {"CRITICAL": 0, "MAJOR": 2, "MINOR": 5, "VERIFIED_PASS": 6, "OPEN": 2},
        "symbolic_residuals_zero": all(v == "0" for v in frob["resonance"].values()),
        "critical_spin_22": {"numerical": spin["critical_spin_22_numerical"],
                             "certified_bracket": spin["critical_spin_22_certified_bracket"]},
        "corotation_phase_rad": {e: v["corotation_phase_rad"] for e, v in wind["events"].items()},
        "radial_vs_frobenius_phase_max_abs_diff": max(abs(v["arg_B0_radial"] - v["arg_minus_iD"])
                                                      for v in spin["radial_crosscheck"].values()),
        "local_small_gap_count_adopted_port": local,
        "local_small_gap_count_flipped_port": {e: v[0] for e, v in flips.items()},
        "posterior_surrogate_prob_count_differs": {e: v["surrogate_prob_count_differs_from_median"]
                                                   for e, v in spin["posterior_surrogate"].items()},
        "critical_spin_inside_90pct": {e: v["a_c_inside_interval"] for e, v in spin["posterior_surrogate"].items()},
        "other_channels_count_zero_on_0p60_0p90": spin["other_channels_phi_negative_on_0p60_0p90"],
        "windings_replicated": len(rows),
        "windings_disagree": sum(not r["agrees_with_t17e"] for r in rows),
        "windings_max_noninteger_residue": max(abs(r["contour_winding"] - r["contour_winding_integer"]) for r in rows),
        "finite_bath_direct_max_relative_error": {e: {f: r["direct_max_relative_error"] for f, r in v["families"].items()}
                                                  for e, v in bath["events"].items()},
        "finite_bath_all_within_t17e_bounds": all(r["within_bound"] for v in bath["events"].values()
                                                  for r in v["families"].values()),
        "first_revival_s": {e: v["sign_reversed_revival_s_2pi_over_Delta"] for e, v in bath["events"].items()},
        "window_weight_at_train_end": {e: v["window_weight_at_train_end"] for e, v in bath["events"].items()},
        "unwindowed_lattice_factor_minus_1": {e: v["unwindowed_lattice_factor_at_train_end_minus_1"]
                                              for e, v in bath["events"].items()},
        "area_example_peak_abs_L_22": {e: v["peak_abs_L"] for e, v in area.items()},
        "handoff_integrity_pass": hand["pass"],
        "handoff_use_counts": hand["use_counts"],
        "t17e_pytest_counts": hyg["baseline_pytest"]["counts"],
        "t17e_json_mutations_caught": sum(m["caught"] for m in mutations.values()),
        "t17e_json_mutations_total": len(mutations),
        "t17e_uncaught_mutations": sorted(k for k, m in mutations.items() if not m["caught"]),
        "t17e_ancestry_ok": hyg["ancestry"]["base_35f67a9_is_ancestor"]
        and not any(v for k, v in hyg["ancestry"].items() if k.startswith("quarantined")),
        "t17e_mirror_identical": hyg["mirror_diff_r_returncode"] == 0,
        "lean": {"theorems": lean["theorems"], "live_mutations": len(lean["mutations"]), "axioms": lean["axioms"]},
        "recommendation": "Keep echoes as a low-priority phenomenological conditional search; move Gate 5 falsifier weight to w(z)/BAO.",
        "wave18_bridge": "Derive the projected force from Paper II's Schur-complement self-energy and test whether the wall coefficient depends on the free budget scale Q_*.",
    }


def wave18_handoff(audit):
    return {
        "schema": "wave17_audit_x17e_wave18_handoff_v1",
        "audited_commit": audit["audited_commit"],
        "status": "HOLD", "derived_echo": False, "new_rows": [],
        "bank_source_commit": "7ae8031a5e100f925038c4944a8cf8ba3e92a8ed",
        "bank_use_counts": audit["handoff_use_counts"],
        "local_count_caveat": {
            "critical_spin_22_certified_bracket": audit["critical_spin_22"]["certified_bracket"],
            "posterior_surrogate_prob_count_differs": audit["posterior_surrogate_prob_count_differs"],
            "port_flip_swaps_counts": audit["local_small_gap_count_flipped_port"] != audit["local_small_gap_count_adopted_port"],
        },
        "recommendation": audit["recommendation"],
        "wave18_bridge": audit["wave18_bridge"],
        "go_no_go": {
            "go": "gamma (or the Drude pair C, W) at the Kerr port is finite as B_ext grows and independent of Q_* up to a fixed power that a Paper II equation removes",
            "no_go": "gamma depends on Q_* or B_ext with no Paper II relation fixing them; then retire the derived-echo line and keep only conditional injections",
        },
    }


if __name__ == "__main__":
    chosen = sys.argv[1:] or STAGES
    for stage in STAGES:
        if stage in chosen:
            run_stage(stage)
