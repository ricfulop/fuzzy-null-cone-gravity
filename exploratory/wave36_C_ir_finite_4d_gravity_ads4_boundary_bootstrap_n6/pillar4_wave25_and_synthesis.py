"""Pillar 4: Live Audited Wave 25 Link-1 Floor Replay & Frozen Verdict Synthesis.

Live-replays and SHA-256-verifies all 5 pinned audited Wave 25 files on
origin/main = 1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb using exact Fraction
arithmetic, runs live quarantine ancestor checks, aggregates Pillars 1-3,
evaluates the frozen Task-0 verdict classifier (verdict.py), and writes both
results/pillar4_wave25_and_verdict.json and w36c_interface.json.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
from fractions import Fraction
from typing import Any

from verdict import QUARANTINED_COMMITS, classify_verdict

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent


def _strict_dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verify_quarantine_live() -> dict[str, int]:
    out: dict[str, int] = {}
    for sha in QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
            capture_output=True,
            text=True,
        )
        out[sha] = int(proc.returncode)
    return out


def replay_wave25_link1_floor() -> dict[str, Any]:
    """Live SHA-256 and exact Fraction verification of the 5 pinned Wave 25 files on 1dcaa9a6."""
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]

    sha_checks: dict[str, dict[str, Any]] = {}
    loaded: dict[str, dict[str, Any]] = {}
    all_sha_match = True
    for key, spec in pinned.items():
        fpath = REPO_ROOT / spec["path"]
        actual_sha = _sha256_file(fpath)
        ok = actual_sha == spec["sha256"]
        all_sha_match = all_sha_match and ok
        sha_checks[key] = {
            "path": spec["path"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual_sha,
            "sha256_match": ok,
        }
        loaded[key] = json.loads(fpath.read_text(encoding="utf-8"))

    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_s4"]
    g2 = loaded["A3g_g2"]

    # Exact Fraction checks across A5 C3, A5 C4, A1c E3, A2d S4, A3g G2
    c1 = Fraction(c3["common_c1"])
    me = Fraction(c3["common_M_primary_GeV"])
    H0 = Fraction(c3["common_H0_GeV"])
    H0_over_me = H0 / me
    assert c1 == Fraction(2801, 100)
    assert me == Fraction(10219979, 20000000000)
    assert H0_over_me == Fraction(c3["per_mir_scheme"]["H0_over_me"]["m_IR_over_M"])

    # A5 C4 audit status & mutation battery
    c4_mutations_passed = int(c4["mutations_passed"])
    c4_mutations_total = int(c4["mutations_total"])
    c4_open_ids = [b["id"] for b in c4["open_link1_blockers_ledger"]]
    assert c4_mutations_passed == 30 and c4_mutations_total == 30
    assert c4["mutation_escaped"] is False
    assert c4["link1_pass_forged"] is False
    assert "L1-OPEN-03" in c4_open_ids

    # A2d exact rational slopes and intercepts (F_g3_imp and F_g4_imp)
    a2d_g3_slope = Fraction(s4["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["log_slope_exact"])
    a2d_g3_intercept = Fraction(s4["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["intercept_exact"])
    a2d_g4_slope = Fraction(s4["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["log_slope_exact"])
    a2d_g4_intercept = Fraction(s4["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["eft_bound"]["intercept_exact"])
    assert a2d_g3_slope == Fraction(12492480, 330151)
    assert a2d_g3_intercept == Fraction(-75018944, 1650755)
    assert a2d_g4_slope == Fraction(99, 7)
    assert a2d_g4_intercept == Fraction(-2171, 140)

    # A1c pure-g2 slope check (3243/125 = 25.944)
    a1c_pure_g2_mg = float(
        e3["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["pure_g2_sharp"]["M_g_ub"]["float_outward"]
    )
    a1c_pure_g2_exact = Fraction(3243, 125)
    assert abs(a1c_pure_g2_mg - float(a1c_pure_g2_exact)) < 1e-9

    # Exact channel hierarchy across all 3 audited IR schemes: A5 binding < A2d hh < A3g hpsi and A5 < A1c
    scheme_rows = []
    all_hierarchies_exact = True
    for scheme in ("1e-6", "1e-10", "H0_over_me"):
        c3s = c3["per_mir_scheme"][scheme]
        a5_b_tilde = Fraction(str(c3s["common_bmax_tilde_dimless"]))
        a5_b_phys = Fraction(str(c3s["common_bmax_physical_GeV_inv"]))
        a2d_raw_mb = int(s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]["b_lin_max_int"])
        a3g_raw_mb = int(g2["a5_pinned_pending_channel_intake"]["b_raw_Mb_max_binding"][scheme])
        a3g_tilde = int(g2["a5_pinned_pending_channel_intake"]["b_tilde_max_binding"][scheme])
        a1c_b_phys_lb = float(e3["ir_impact_parameter_ceilings"][scheme]["b_phys_max_GeV_inv_lb"]["float_outward"])
        a1c_exceeds = bool(e3["ir_impact_parameter_ceilings"][scheme]["a1c_min_b_tilde_exceeds_a5_binding_cap"])

        # Verify A3g exact B_raw == B_tilde - 1 and exact ordering A5 < A2d < A3g and A5 < A1c
        ok_hier = (
            (a3g_raw_mb == a3g_tilde - 1)
            and (a5_b_tilde < a2d_raw_mb < a3g_raw_mb)
            and a1c_exceeds
            and (float(a5_b_phys) < a1c_b_phys_lb)
        )
        all_hierarchies_exact = all_hierarchies_exact and ok_hier
        scheme_rows.append(
            {
                "scheme": scheme,
                "m_IR_over_M_exact": str(c3s["m_IR_over_M"]),
                "a5_binding_b_tilde_exact": str(a5_b_tilde),
                "a5_binding_b_phys_GeV_inv": float(a5_b_phys),
                "a2d_hh_F_g4_raw_Mb_int": a2d_raw_mb,
                "a3g_hpsi_raw_Mb_int": a3g_raw_mb,
                "a1c_floor_b_phys_GeV_inv_lb": a1c_b_phys_lb,
                "ratio_a2d_over_a5": float(Fraction(a2d_raw_mb) / a5_b_tilde),
                "ratio_a3g_over_a5": float(Fraction(a3g_raw_mb) / a5_b_tilde),
                "hierarchy_A5_lt_A2d_lt_A3g_and_A1c_verified": ok_hier,
            }
        )

    verified = bool(all_sha_match and all_hierarchies_exact)
    return {
        "baseline_commit": gate["baseline_commit"],
        "sha256_checks": sha_checks,
        "all_5_sha256_verified": all_sha_match,
        "exact_rationals": {
            "common_c1_exact": str(c1),
            "common_M_primary_me_GeV_exact": str(me),
            "common_H0_GeV_exact": str(H0),
            "H0_over_me_exact": str(H0_over_me),
            "a1c_pure_g2_slope_exact": str(a1c_pure_g2_exact),
            "a2d_g3_log_slope_exact": str(a2d_g3_slope),
            "a2d_g3_intercept_exact": str(a2d_g3_intercept),
            "a2d_g4_log_slope_exact": str(a2d_g4_slope),
            "a2d_g4_intercept_exact": str(a2d_g4_intercept),
        },
        "a5_c4_ledger": {
            "mutations_passed": c4_mutations_passed,
            "mutations_total": c4_mutations_total,
            "mutation_escaped": bool(c4["mutation_escaped"]),
            "open_blocker_ids": c4_open_ids,
            "l1_open_03_present": "L1-OPEN-03" in c4_open_ids,
        },
        "scheme_hierarchy_table": scheme_rows,
        "all_hierarchies_exact": all_hierarchies_exact,
        "p4_wave25_link1_floor_verified": verified,
    }


def run_pillar4_and_synthesize(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Replay Wave 25, evaluate frozen Task-0 verdict classifier, and build interface JSON."""
    w25 = replay_wave25_link1_floor()
    quarantine_rc = _verify_quarantine_live()

    governance = {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": quarantine_rc,
    }

    evidence = {
        "governance": governance,
        "p1_dirichlet_scalar_functional_reproduced": bool(
            p1["summary_flags"]["p1_dirichlet_scalar_functional_reproduced"]
        ),
        "p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d": bool(
            p1["summary_flags"]["p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d"]
        ),
        "p2_spinning_crossing_gram_psd_closed": bool(
            p2["summary_flags"]["p2_spinning_crossing_gram_psd_closed"]
        ),
        "p2_spinning_boundary_or_crossing_obstructed": bool(
            p2["summary_flags"]["p2_spinning_boundary_or_crossing_obstructed"]
        ),
        "p3_ads4_cft3_dispersive_bounds_verified": bool(
            p3["summary_flags"]["p3_ads4_cft3_dispersive_bounds_verified"]
        ),
        "p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed": bool(
            p3["summary_flags"]["p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed"]
        ),
        "p3_ads4_limit_obstructed_for_flat_ds_chiral_sm": bool(
            p3["summary_flags"]["p3_ads4_limit_obstructed_for_flat_ds_chiral_sm"]
        ),
        "p4_wave25_link1_floor_verified": bool(w25["p4_wave25_link1_floor_verified"]),
        "open_construction_gaps_remain": True,
    }

    verdict_record = classify_verdict(evidence)

    p4_out = {
        "pillar": "P4_wave25_link1_floor_and_verdict_synthesis",
        "wave25_live_replay": w25,
        "quarantine_live_exit_codes": quarantine_rc,
        "frozen_verdict_output": verdict_record,
    }

    interface = {
        "schema_version": "w36c-interface-v1",
        "track": "W36-C",
        "title": "IR-Finite 4D Gravity Positivity & AdS4/CFT3 Bootstrap for N6",
        "branch": "research/wave36-C-ir-finite-4d-gravity-ads4-boundary-bootstrap-n6-2026-12-07",
        "baseline_commit": "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
        "verdict": verdict_record["verdict"],
        "l1_open_03_status": verdict_record["l1_open_03_status"],
        "n6_higher_spin_status": verdict_record["n6_higher_spin_status"],
        "obstruction_reasons": verdict_record["obstruction_reasons"],
        "governance": governance,
        "unaudited_candidate_tags": {
            "2d7ad976": "W26-1R_UNAUDITED_CANDIDATE",
        },
        "excluded_refuted_commits": ["ab0ae252"],
        "highlights": {
            "p1_dong_4p53_reproduced": p1["nominal_Y0_65_n13"]["ir_log_replacement_constant"],
            "p1_stable_n1_Y0_375_constant": p1["stable_n1_Y0_375"]["ir_log_replacement_constant"],
            "p1_sinh_vs_spectral_rel_err": p1["nominal_Y0_65_n13"]["sinh_vs_spectral_rel_err"],
            "p1_appendix_d_min_exact": p1["appendix_d_bernstein_exact"]["min_bernstein_exact"],
            "p2_photon_J1_crossed_u_min_K_ell": (
                p2["wigner_crossing_obstruction"]["partial_wave_kernel_scans"][0]["spins"]["photon_J1"]["min_K_same_crossed_u_cut"]
            ),
            "p2_graviton_J2_crossed_u_min_K_ell": (
                p2["wigner_crossing_obstruction"]["partial_wave_kernel_scans"][0]["spins"]["graviton_J2"]["min_K_same_crossed_u_cut"]
            ),
            "p2_graviton_J2_unpolarized_avg_min_K_ell": (
                p2["wigner_crossing_obstruction"]["partial_wave_kernel_scans"][0]["spins"]["graviton_J2"]["min_K_unpolarized_avg"]
            ),
            "p2_c_EM_plus_SM48_exact": p2["wgc_and_w35c2_comparison"]["c_EM_plus_SM48_exact"],
            "p3_ads4_g2_slope_2106_10274": p3["ads4_scalar_sum_rule_2106_10274"]["g2_8piG_log_slope_float"],
            "p3_ads4_cT_prefactor_2106_10274": p3["ads4_scalar_sum_rule_2106_10274"]["g2_cT_prefactor_float"],
            "p3_ds4_S2_shapiro_flip_deg": p3["ads4_vs_flat_ds_chiral_sm_gap_audit"]["gap_2_lambda_sign_and_ds4_shapiro_flip"]["S2_sign_flip_angle_deg"],
            "p4_wave25_5_of_5_sha256_verified": w25["all_5_sha256_verified"],
        },
    }
    return p4_out, interface


def main() -> None:
    out_dir = TRACK_DIR / "results"
    p1 = json.loads((out_dir / "pillar1_dirichlet_slab.json").read_text(encoding="utf-8"))
    p2 = json.loads((out_dir / "pillar2_spinning_dd_extension.json").read_text(encoding="utf-8"))
    p3 = json.loads((out_dir / "pillar3_ads4_cft3_bootstrap.json").read_text(encoding="utf-8"))
    p4_out, interface = run_pillar4_and_synthesize(p1, p2, p3)
    (out_dir / "pillar4_wave25_and_verdict.json").write_text(_strict_dumps(p4_out), encoding="utf-8")
    (TRACK_DIR / "w36c_interface.json").write_text(_strict_dumps(interface), encoding="utf-8")
    print("Verdict:", interface["verdict"])
    print("L1-OPEN-03 status:", interface["l1_open_03_status"])
    print("N6 status:", interface["n6_higher_spin_status"])
    print("Wave 25 5/5 SHA verified:", p4_out["wave25_live_replay"]["all_5_sha256_verified"])


if __name__ == "__main__":
    main()
