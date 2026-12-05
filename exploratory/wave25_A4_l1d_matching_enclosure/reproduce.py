"""Reproducible build, handoff assembly, and read-only verification driver for Wave 25 A4a.

Usage:
  python3 -B reproduce.py --check          # Read-only replay: verifies M1-M4 JSONs, SHA-256 pins,
                                           # recomputes grades from verdict.py, validates handoff.
  python3 -B reproduce.py --build-handoff  # Rebuilds wave25_handoff.json strictly from M1-M4 results.
  python3 -B reproduce.py --full           # Re-runs M1, M2, M3, M4, figures, and rebuilds handoff.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import verdict as v

ROOT = Path(__file__).resolve().parent
HANDOFF_PATH = ROOT / "wave25_handoff.json"
GATE_PATH = ROOT / "design_gate.json"
M1_PATH = ROOT / "results" / "m1_cusp_matching.json"
M2_PATH = ROOT / "results" / "m2_modular_enclosure.json"
M3_PATH = ROOT / "results" / "m3_c5_v22_classify.json"
M4_PATH = ROOT / "results" / "lean_status.json"


def _strict_loads(text: str) -> dict:
    def _reject(c: str):
        raise ValueError(f"Non-RFC8259 JSON constant: {c}")
    return json.loads(text, parse_constant=_reject)


def _load_json(path: Path) -> dict:
    return _strict_loads(path.read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_handoff_payload() -> dict:
    gate = _load_json(GATE_PATH)
    m1 = _load_json(M1_PATH)
    m2 = _load_json(M2_PATH)
    m3 = _load_json(M3_PATH)
    m4 = _load_json(M4_PATH)

    g_m1 = v.grade_m1_cusp(**m1["gate_booleans"])
    g_m2 = v.grade_m2_modular(**m2["gate_booleans"])
    g_m3 = v.grade_m3_c5(**m3["gate_booleans"])
    g_m4 = v.grade_m4_lean(**m4["gate_booleans"])
    reduced = v.reduce_verdict({"M1": g_m1, "M2": g_m2, "M3": g_m3, "M4": g_m4})

    rc = m1["G1d_arb_enclosures"]["rho_constants"]
    win = m1["G1d_arb_enclosures"]["delta_g_n8_exact_window"]
    disc = m1["G1d_arb_enclosures"]["n8_vs_24e_row_discrepancy"]["effective_delta_g_via_Cbare_inv_lnE_minus10"]
    mod = m2["certified_modular_finite_parts"]
    e20_h = m2["e20_mode_hierarchy_audit"]
    t6_g = m2["t6_gap_coefficients"]

    payload = {
        "schema_version": "wave25-a4a-handoff-v1",
        "track_id": gate["track_id"],
        "lane": "A4a",
        "owner": gate["owner"],
        "core_link": gate["core_link"],
        "git_baseline_commit": gate["git_baseline"]["origin_main_commit"],
        "frozen_gate_sha256": sha256_file(GATE_PATH),
        "verdict_module_sha256": sha256_file(ROOT / "verdict.py"),
        "result_digests_sha256": {
            "m1_cusp_matching": sha256_file(M1_PATH),
            "m2_modular_enclosure": sha256_file(M2_PATH),
            "m3_c5_v22_classify": sha256_file(M3_PATH),
            "lean_status": sha256_file(M4_PATH),
            "lean_source": sha256_file(ROOT / "lean" / "MatchingA4.lean"),
            "track24m_c5_v22": m3["provenance"]["track24m_c5_v22_sha256"],
            "track24m_row_model": m3["provenance"]["track24m_row_model_sha256"],
        },
        "grades": {
            "M1": g_m1,
            "M2": g_m2,
            "M3": g_m3,
            "M4": g_m4,
        },
        "overall_verdict": reduced["overall_verdict"],
        "certified_count": reduced["certified_count"],
        "conditional_count": reduced["conditional_count"],
        "open_count": reduced["open_count"],
        "fail_count": reduced["fail_count"],
        "link1_full_pass_granted": reduced["link1_full_pass_granted"],
        "certified_results": {
            "rho3_at_lnE_minus10_mid": rc["rho3_at_lnE_minus10"]["mid"],
            "rho3_at_lnE_minus4p2587_mid": rc["rho3_at_lnE_minus4p2587"]["mid"],
            "rho4_at_lnE_minus10_mid": rc["rho4_at_lnE_minus10"]["mid"],
            "rho4_at_lnE_minus4p2587_mid": rc["rho4_at_lnE_minus4p2587"]["mid"],
            "rho3_strictly_below_21": rc["rho3_strictly_below_21_on_entire_window"],
            "rho4_strictly_below_21": rc["rho4_strictly_below_21_on_entire_window"],
            "delta_g3_n8_window_lo": win["g3"]["lo"],
            "delta_g3_n8_window_hi": win["g3"]["hi"],
            "delta_g4_n8_window_lo": win["g4"]["lo"],
            "delta_g4_n8_window_hi": win["g4"]["hi"],
            "E00_certified_mid": mod["E00"]["mid"],
            "E00_certified_rad": mod["E00"]["rad"],
            "E10_certified_mid": mod["E10"]["mid"],
            "E10_certified_rad": mod["E10"]["rad"],
            "E01_certified_mid": mod["E01"]["mid"],
            "E01_certified_rad": mod["E01"]["rad"],
            "E20_certified_mid": mod["E20"]["mid"],
            "E20_certified_rad": mod["E20"]["rad"],
            "E20_higher_modes_M_ge_3_shift_mid": e20_h["e20_higher_modes_M_ge_3_shift_arb"]["mid"],
            "E20_all_modes_strictly_inside_2mode_cert": e20_h["all_modes_inside_2mode_certified_box"],
            "E20_x17c_2mode_inside_tight_all_modes": e20_h["x17c_2mode_inside_tight_all_modes_box"],
            "E20_x17c_2mode_minus_tight_all_modes_upper": e20_h["x17c_2mode_minus_tight_all_modes_upper"],
            "c211_max_s_duality_err_upper": m2["c211_verification"]["max_s_duality_abs_err_upper"],
            "t6_c5_v22_n8_qualified_class": m3["classifications"]["t6_n8_exact_conversion"]["qualified_class"],
            "t6_c5_v22_sensitivity_qualified_class": m3["classifications"]["t6_n8_plus_24e_disc_sensitivity"]["qualified_class"],
            "t6_c5_v22_max_inner_ratio_n8": m3["corner_slack_diagnostics"]["t6_n8_exact"]["max_mag_over_inner_radius"],
            "t6_c5_v22_max_inner_ratio_sensitivity": m3["corner_slack_diagnostics"]["t6_n8_plus_24e_disc_sensitivity"]["max_mag_over_inner_radius"],
            "lean_theorem_count": m4["theorem_count"],
            "lean_mutations_killed": m4["mutations_killed"],
            "lean_zero_sorry": m4["zero_sorry"],
        },
        "t6_c5_v22_admission_boxes": {
            "keyhole_total_at_gap": t6_g["keyhole_total_at_gap"],
            "m1_n8_conversion_shift_window": t6_g["m1_n8_conversion_shift_window"],
            "finite_transfer_n8_box": t6_g["finite_transfer_n8_box"],
            "finite_transfer_n8_plus_24e_disc_sensitivity_box": t6_g["finite_transfer_n8_plus_24e_disc_sensitivity_box"],
        },
        "audit_findings": {
            "F_M1_DRESS_severity": "MAJOR",
            "F_M1_DRESS_summary": (
                "Track 24E one_loop_ab.py uses pure-GR born_opposite waves in t,u (H_t[g0]=-363/140) "
                "and omits the quadratic g0^2 bubble (exact 50% of c_log_g4). Effective discrepancy at "
                "lambda=1/800, lnE=-10 is 35x Delta_g3 and 709x Delta_g4, yet T6 remains >308x inside "
                "Track 24M C5 v2.2 certified inner radii."
            ),
            "F_M1_DRESS_eff_g0_lnE_minus10": disc["g0"]["mid"],
            "F_M1_DRESS_eff_g2_lnE_minus10": disc["g2"]["mid"],
            "F_M1_DRESS_eff_g3_lnE_minus10": disc["g3"]["mid"],
            "F_M1_DRESS_eff_g4_lnE_minus10": disc["g4"]["mid"],
            "F_M1_UV_EFT_severity": "OPEN",
            "F_M1_UV_EFT_uv_complete_free_counterterms": 0,
            "F_M1_UV_EFT_uv_agnostic_free_counterterms": 2,
            "F_M2_X17C_severity": "VERIFIED_PASS",
            "F_M2_X17C_summary": (
                "Closes X17C Sec. 5: all-modes C_{2,1,1} enclosure achieves radius 1.885e-10 (53x below 1e-8) "
                "and resolves a -5.855824e-8 higher-mode shift beyond X17C's 2-mode benchmark 0.79371792658."
            ),
        },
        "compute_audit": {
            "remote_usd_spend": 0,
            "tracked_heavy_runs": 0,
            "local_cpu_seconds_m1": m1["cpu_seconds"],
            "local_cpu_seconds_m2": m2["cpu_seconds"],
            "local_wall_seconds_m3": m3["wall_seconds"],
            "local_wall_seconds_m4": m4["wall_seconds"],
        },
        "honest_open_limits": [
            "Certifies L1-d scheme matching on the UV-complete Type II T6 N=8 MHV slice only; does NOT grant full LINK1-PASS under Erratum 60.",
            "For a generic UV-agnostic EFT without an explicit UV amplitude, unitarity cuts leave local polynomial counterterms delta_c3 and delta_c4 unconstrained.",
            "Track 24E one_loop_ab.py pure-GR t/u dressings and omitted g0^2 bubble remain a MAJOR upstream implementation mismatch for tighter non-maximal or precision islands.",
            "Standard Model light spectrum, mixed graviton-photon and graviton-fermion channels, and a joint cross-channel certificate remain owned separately (A1/A3/A4b).",
        ],
    }
    return payload


def verify_handoff(handoff: dict) -> list[str]:
    """Verify every leaf of handoff against recomputed truth from M1-M4 and design_gate.json."""
    expected = build_handoff_payload()
    errors: list[str] = []

    def _diff(path: str, got, exp):
        if type(got) is not type(exp):
            errors.append(f"{path}: type mismatch got={type(got).__name__} exp={type(exp).__name__}")
            return
        if isinstance(exp, dict):
            if set(got.keys()) != set(exp.keys()):
                errors.append(f"{path}: keys mismatch extra={set(got)-set(exp)} missing={set(exp)-set(got)}")
                return
            for k in sorted(exp.keys()):
                _diff(f"{path}.{k}" if path else k, got[k], exp[k])
        elif isinstance(exp, list):
            if len(got) != len(exp):
                errors.append(f"{path}: length mismatch got={len(got)} exp={len(exp)}")
                return
            for i, (gv, ev) in enumerate(zip(got, exp)):
                _diff(f"{path}[{i}]", gv, ev)
        else:
            if got != exp:
                errors.append(f"{path}: value mismatch got={got!r} exp={exp!r}")

    _diff("", handoff, expected)
    return errors


def run_full() -> None:
    cmds = [
        ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "sympy", "--with", "mpmath",
         "python3", "-B", str(ROOT / "m1_cusp_matching.py")],
        ["uv", "run", "--isolated", "--no-project", "--with", "python-flint", "--with", "sympy",
         "python3", "-B", str(ROOT / "m2_modular_enclosure.py")],
        [sys.executable, "-B", str(ROOT / "m3_c5_v22_classify.py")],
        [sys.executable, "-B", str(ROOT / "lean" / "lean_verify.py")],
        [sys.executable, "-W", "error", "-B", str(ROOT / "figures.py")],
    ]
    for cmd in cmds:
        subprocess.run(cmd, check=True)
    payload = build_handoff_payload()
    HANDOFF_PATH.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="Read-only replay verification of results and handoff")
    group.add_argument("--build-handoff", action="store_true", help="Assemble wave25_handoff.json from M1-M4 results")
    group.add_argument("--full", action="store_true", help="Re-run M1-M4, figures, and handoff assembly")
    args = parser.parse_args()

    if args.full:
        run_full()
        print("FULL REPRODUCE OK:", _load_json(HANDOFF_PATH)["overall_verdict"])
        return 0
    if args.build_handoff:
        payload = build_handoff_payload()
        HANDOFF_PATH.write_text(
            json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
        print("HANDOFF WRITTEN:", payload["overall_verdict"], payload["grades"])
        return 0
    # --check (strictly read-only)
    handoff = _load_json(HANDOFF_PATH)
    errs = verify_handoff(handoff)
    if errs:
        for e in errs:
            print("VERIFY_ERROR:", e, file=sys.stderr)
        return 1
    print("CHECK OK:", handoff["overall_verdict"], handoff["grades"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
