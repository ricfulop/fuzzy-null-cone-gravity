"""Deterministic reproduction entry point for Wave 25 C2b (Non-Diagonal Fibered IIB).

Runs Tasks T1-T6 from frozen design_gate.json:
  - T1: Decoupled K3-fibered LVS invariance + coupled intersecting-divisor LVS test
  - T2: Pure pLVS 1-loop/BBHL dominance + universal perturbative-axion no-go theorem
  - T3: Polytope 249 exact full N=1 SUGRA (LS22 S1-S9, BCLS24 M1-M8) + NP axion lifting
  - T4: Non-diagonal K3-fibered KKLT/racetrack on Polytope 249, P4_{1,1,2,2,6}[12], P4_{1,1,2,2,2}[8]
  - T5: Exact orientifold, Lefschetz, tadpole, Freed-Witten, chiral D7 & Link 4 handoff
  - T6: Pure-Init Lean 4.36.0 certification + independent SymPy/NumPy cross-check

Usage:
  python3 -B reproduce.py           # full replay, writes JSON outputs
  python3 -B reproduce.py --check   # replays and verifies committed handoff byte-identically
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import lean_verify
import sugra_core as sc
import sugra_independent as si
import topology_and_handoff as th
import verdict as v


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=False, allow_nan=False) + "\n"


def derive_grades(
    t1: dict[str, Any],
    t1_sym: dict[str, Any],
    t2: dict[str, Any],
    t2_sym: dict[str, Any],
    t3: dict[str, Any],
    t4: dict[str, Any],
    t5: dict[str, Any],
    ind: dict[str, Any],
    lean_res: dict[str, Any],
) -> dict[str, str]:
    """Compute all 6 per-task grades purely from measured outputs (never hard-coded)."""
    # T1: check decoupled invariance and coupled non-diagonal escape
    dec_invar = (
        t1_sym["exact_all_orders_identity"]
        and all(r["exact_diag_vs_fibred_vf_rel_diff"] < 1e-12 for r in t1["decoupled_fibred_lvs"])
    )
    coupled_runaway = all(
        r["fiber_runaway_to_zero"] for r in t1["coupled_nondiag_lvs_fiber_stability"] if r["eps"] != "0"
    )
    if dec_invar and coupled_runaway:
        g_t1 = "INHERITED_WITH_COUPLED_TEST"
    elif not coupled_runaway:
        g_t1 = "COUPLED_ESCAPE_FOUND"
    else:
        g_t1 = "FAIL"

    # T2: pure perturbative obstructions
    if (
        t2["all_exceed_unity"]
        and not t2["any_passes_loop_control"]
        and t2_sym["ratio_Y_matches_exact"]
        and t2_sym["ratio_V_matches_exact"]
        and ind["t2_axion_nogo_passed"] == ind["t2_axion_nogo_random_trials"]
        and lean_res["passed"]
    ):
        g_t2 = "OBSTRUCTED_PURE_PERTURBATIVE"
    else:
        g_t2 = "ESCAPED_PERTURBATIVE"

    # T3: Polytope 249 exact SUGRA + NP lifting
    # All S1-S9 fail loop control (>1); M1-M8 fail both stretch and loop control;
    # S8 NP lifting gives positive 6x6 Hessian ONLY conditionally on K3 rigidification AND still fails loop control.
    any_plvs_loop_ok = any(r["passes_loop_control_0p5"] for r in t3["ls22_table3_audit"])
    s8_lift = t3["s8_np_axion_lifting_test"]
    if any_plvs_loop_ok and s8_lift["hessian_6x6_strictly_pos_def"] and not s8_lift["conditional_on_k3_rigidification"]:
        g_t3 = "PASS_CONTROLLED_C1"
    elif any_plvs_loop_ok and s8_lift["hessian_6x6_strictly_pos_def"]:
        g_t3 = "CONDITIONAL_NP_LIFTING"
    else:
        g_t3 = "OBSTRUCTED_CONTROL"

    # T4: Non-diagonal K3-fibered KKLT/racetrack
    # Check whether any benchmark has strict positive 2*h11 Hessian + unit stretch + alpha' <= 0.1.
    # Because basis K3 divisors have h^{2,0}=1 (chi(O_D)=2) and |W0| is not yet from an explicit PFV,
    # a controlled strict-positive-Hessian solution is graded CONDITIONAL_ADS_SUSY (honest per design_gate.json!).
    controlled_pos = [
        b for b in t4["nondiag_kklt_benchmarks"]
        if b["strict_positive_hessian"]
        and b["passes_unit_stretch"]
        and b["passes_alpha_prime_0p1"]
        and b["max_DW_residual"] < 1e-12
    ]
    if controlled_pos:
        # Honest condition: basis K3/nef divisors are non-rigid (h^{2,0} >= 1) and PFV |W0| is unconstructed
        g_t4 = "CONDITIONAL_ADS_SUSY"
    else:
        g_t4 = "OBSTRUCTED"

    # T5: orientifold, tadpole, Freed-Witten, chirality & Link 4 handoff
    # x7_flip clears X23G tadpole before rigidification (88 > 77.33), avoids non-chiral K3 O7 trap,
    # has even Freed-Witten parity, but requires non-pullback K3 flux for 3 generations (pullback gcd=2)
    # and drops to 76 < 77.33 after minimal K3-root rigidification (-12 cover units) => CONDITIONAL!
    x7 = t5["poly249_involutions"]["x7_flip"]
    if (
        x7["O7_is_ample_not_repeated_K3"]
        and x7["clears_x23g_tc_3stack"]
        and not x7["requires_nonpullback_K3_flux_for_3gen"]
        and x7["remaining_clears_x23g_tc"]
    ):
        g_t5 = "PASS"
    elif x7["O7_is_ample_not_repeated_K3"] and x7["clears_x23g_tc_3stack"]:
        g_t5 = "CONDITIONAL"
    else:
        g_t5 = "FAIL"

    # T6: Lean 4.36.0 + independent cross-check <= 1e-9
    g_t6 = "PASS" if (lean_res["passed"] and ind["all_crosschecks_below_1e9"]) else "FAIL"

    return {
        "T1_fibred_lvs_inheritance": g_t1,
        "T2_plvs_loop_control_and_axion_nogo": g_t2,
        "T3_poly249_exact_sugra_and_np_lifting": g_t3,
        "T4_nondiagonal_kklt_racetrack_and_coupled": g_t4,
        "T5_chiral_d7_tadpole_and_link4_handoff": g_t5,
        "T6_lean_and_independent_crosscheck": g_t6,
    }


def run_all() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    t0 = time.process_time()
    gate_bytes = (HERE / "design_gate.json").read_bytes()
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()
    gate = json.loads(gate_bytes)

    t1 = sc.run_t1_fibred_lvs()
    t1_sym = si.symbolic_fibred_lvs_invariance()
    t2 = sc.run_t2_plvs_obstructions()
    t2_sym = si.symbolic_plvs_loop_dominance()
    t3 = sc.run_t3_poly249_sugra()
    t3_p3_err = si.symbolic_ls22_p3_erratum_proof()
    t3["ls22_p3_missing_square_erratum"] = t3_p3_err
    t4 = sc.run_t4_nondiagonal_kklt()
    t5 = th.poly249_topology_and_chirality()
    ind = si.independent_check_kklt_and_plvs(t3, t4)
    ind["ls22_p3_missing_square_confirmed"] = t3_p3_err["missing_square_erratum_confirmed"]
    ind["all_crosschecks_below_1e9"] = bool(
        ind["all_crosschecks_below_1e9"] and t3_p3_err["missing_square_erratum_confirmed"]
    )
    lean_res = lean_verify.verify_lean()
    link4 = th.build_link4_handoff(t3, t4, t5)

    grades = derive_grades(t1, t1_sym, t2, t2_sym, t3, t4, t5, ind, lean_res)
    verdict_out = v.compute_verdict(grades, gate)
    cpu_sec = round(time.process_time() - t0, 3)

    results = {
        "schema_version": "wave25-c2b-results-v1",
        "design_gate_sha256": gate_sha,
        "verdict_summary": verdict_out,
        "T1_fibred_lvs_inheritance": {**t1, "symbolic_exact_identity": t1_sym},
        "T2_plvs_loop_control_and_axion_nogo": {**t2, "symbolic_exact_identity": t2_sym},
        "T3_poly249_exact_sugra_and_np_lifting": t3,
        "T4_nondiagonal_kklt_racetrack_and_coupled": t4,
        "T5_chiral_d7_tadpole_and_link4_handoff": t5,
        "T6_independent_crosscheck": ind,
        "T6_lean_summary": {
            "passed": lean_res["passed"],
            "theorem_count": lean_res["theorem_count"],
            "warnings_count": lean_res["warnings_count"],
            "sorry_count": lean_res["sorry_count"],
            "all_mutations_rejected": lean_res["all_mutations_rejected"],
        },
        "cpu_seconds": cpu_sec,
    }

    # Build deterministic handoff JSON (excludes wall/cpu timer so --check is byte-identical!)
    b0 = t4["nondiag_kklt_benchmarks"][0]
    s2 = t3["ls22_table3_audit"][1]
    s8 = t3["ls22_table3_audit"][7]
    m1 = t3["bcls24_table1_audit"][0]
    m7 = t3["bcls24_table1_audit"][6]
    handoff = {
        "schema_version": "wave25-c2b-handoff-v1",
        "track": "wave25_C2b_nondiagonal_fibered_iib",
        "owner": "@boron",
        "design_gate_sha256": gate_sha,
        "verdict": verdict_out["verdict"],
        "link3_status_delta": verdict_out["link3_status_delta"],
        "grades": verdict_out["grades"],
        "headline_metrics": {
            "t1_decoupled_all_orders_identity": t1_sym["exact_all_orders_identity"],
            "t1_chi224_p2_u_exact": round(t1["decoupled_fibred_lvs"][0]["u_exact_fibred_3mod"], 6),
            "t1_chi420_appA_u_exact": round(t1["decoupled_fibred_lvs"][1]["u_exact_fibred_3mod"], 6),
            "t1_coupled_eps_causes_fiber_runaway": all(
                r["fiber_runaway_to_zero"] for r in t1["coupled_nondiag_lvs_fiber_stability"] if r["eps"] != "0"
            ),
            "t2_plvs_a_zeta3_over_2zeta2": round(t2["a_plvs_zeta3_over_2zeta2"], 6),
            "t2_plvs_loop_over_bbhl_at_gs0p10": round(t2["gs_scan"][0]["abs_dY_1loop_over_dY_BBHL"], 6),
            "t2_plvs_loop_over_bbhl_at_gs0p30": round(t2["gs_scan"][7]["abs_dY_1loop_over_dY_BBHL"], 6),
            "t2_axion_nogo_trials_passed": ind["t2_axion_nogo_passed"],
            "t3_poly249_Pi7_certified": t5["poly249_exact_identities"]["Pi_7_certified"],
            "t3_poly249_Pi7_printed_typo": t5["poly249_exact_identities"]["Pi_7_printed_in_LS22_eq519"],
            "t3_LS22_S2_V_pub_typo_detected": not s2["V_pub_matches_2t3"],
            "t3_LS22_P3_missing_square_confirmed": t3_p3_err["missing_square_erratum_confirmed"],
            "t3_LS22_S8_V_exact_4x4_over_eq61_ratio": round(s8["V_exact_4x4_over_eq61_ratio"], 4),
            "t3_LS22_S8_tau_str": round(s8["tau_str"], 4),
            "t3_S8_np_lifted_6x6_pos_def": t3["s8_np_axion_lifting_test"]["hessian_6x6_strictly_pos_def"],
            "t3_BCLS24_M1_tau_str_f": round(m1["tau_str_f"], 6),
            "t3_BCLS24_M7_tau_str_f": round(m7["tau_str_f"], 6),
            "t4_poly249_Nc8_abs_W0": float(f"{b0['abs_W0_required']:.6e}"),
            "t4_poly249_Nc8_tau_str": round(b0["tau_str"][0], 4),
            "t4_poly249_Nc8_alpha_ratio": round(b0["alpha_prime_ratio"], 6),
            "t4_poly249_Nc8_strict_pos_hessian": b0["strict_positive_hessian"],
            "t4_poly249_Nc8_min_m2L2": round(min(b0["canonical_m2L2"]), 4),
            "t4_poly249_Nc8_mkk_L_ads": round(b0["mkk_L_ads_scale_sep"], 4),
            "t5_poly249_x7_Q_cover_3stack": int(t5["poly249_involutions"]["x7_flip"]["Q_D3_cover_3stack"]),
            "t5_poly249_x7_tc_cover_need": round(t5["poly249_involutions"]["x7_flip"]["tc_cover_threshold_2_3"], 4),
            "t5_poly249_x7_remaining_after_rigid": t5["poly249_involutions"]["x7_flip"]["remaining_cover_after_rigid"],
            "t5_poly249_pullback_chiral_gcd": t5["poly249_involutions"]["x7_flip"]["pullback_integer_flux_chiral_gcd"],
            "t6_lean_theorems": lean_res["theorem_count"],
            "t6_lean_mutations_rejected": sum(1 for m in lean_res["mutations"] if m["rejected_by_lean"]),
            "t6_indep_max_rel_err_below_1e9": ind["all_crosschecks_below_1e9"],
        },
        "link4_handoff_file": "link4_handoff.json",
    }
    return results, handoff, link4, lean_res


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed handoff and lean status match exact replay")
    args = parser.parse_args()

    results, handoff, link4, lean_res = run_all()
    if args.check:
        committed_handoff = (HERE / "wave25_handoff.json").read_text(encoding="utf-8")
        if committed_handoff != canonical_json(handoff):
            raise SystemExit("ERROR: wave25_handoff.json differs from exact replay!")
        committed_link4 = (HERE / "link4_handoff.json").read_text(encoding="utf-8")
        if committed_link4 != canonical_json(link4):
            raise SystemExit("ERROR: link4_handoff.json differs from exact replay!")
        if not lean_res["passed"]:
            raise SystemExit("ERROR: Lean verification failed!")
        print("CHECK PASS:", handoff["verdict"], "theorems=", lean_res["theorem_count"])
        return

    (HERE / "results.json").write_text(canonical_json(results), encoding="utf-8")
    (HERE / "wave25_handoff.json").write_text(canonical_json(handoff), encoding="utf-8")
    (HERE / "link4_handoff.json").write_text(canonical_json(link4), encoding="utf-8")
    (HERE / "lean_status.json").write_text(canonical_json(lean_res), encoding="utf-8")
    print(canonical_json(handoff))


if __name__ == "__main__":
    main()
