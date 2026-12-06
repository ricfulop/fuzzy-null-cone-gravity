"""Stage W3 runner: Execute turnkey Link-3 UV-matching evaluator unit suite on uv_eft_gate.py
and emit results/w3_uv_eft_gate.json graded by frozen verdict.grade_w3."""
from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import uv_eft_gate as GATE
import verdict as V

RESULTS_DIR = LANE / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def run_unit_suite(*, write_output: bool = True) -> dict[str, Any]:
    t0 = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")
    bounds = GATE.load_certified_bounds(LANE)

    # Physical Hubble-scale L_H0 = ln(m_e / H_0) ~ 89.2603 and intermediate scale m_IR/M = 1e-6 (L ~ 13.8155)
    m_e = 0.51099895e-3
    H0 = 1.43692352e-42
    eps_h0 = H0 / m_e
    L_h0 = math.log(1.0 / eps_h0)
    L_1e6 = math.log(1.0e6)

    cases: list[dict[str, Any]] = [
        # 1. Standard Model 1-loop charged-matter EFT at M = m_e, m_IR = H_0 (physical GeV units) -> ADMISSIBLE
        {
            "case_id": "sm_1loop_hadronic_piK_physical_GeV",
            "expected_status": "ADMISSIBLE",
            "params": {
                "units": "physical_GeV",
                "M_s": m_e,
                "M_KK": 10.0 * m_e,
                "M_P_GeV": 2.43536e18,
                "m_IR_over_M": eps_h0,
                "g_2": 1.91146e8,      # GeV^-4 (from 1-loop e + mu + tau + q + pi/K + W)
                "f_2": -5.2123e7,      # GeV^-4
                "g_3": 0.0,
                "beta": 24.710418,     # GeV^-2 (exact 1-loop hadronic_piK, mostly-plus Erratum E1 sign)
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 2. Weakly-coupled string benchmark (M_s = 1e16 GeV, M_KK = 5e16 GeV, positive EFT couplings) -> ADMISSIBLE
        {
            "case_id": "weak_coupling_string_vacuum_admissible",
            "expected_status": "ADMISSIBLE",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e16,
                "M_KK": 5.0e16,
                "m_IR_over_M": 1.0e-6,
                "g_2": 12.0,
                "f_2": 2.5,
                "g_3": 0.8,
                "beta": 0.5,
                "c_R2": 1.25,
                "c_hpsi": 0.1,
                "c_R2F2": 0.2,
                "c_hh": 4.0,
                "c_4psi": 2.0,
            },
        },
        # 3. KK-dominated weakly-coupled vacuum (M_KK < M_s => M_eff = M_KK) -> ADMISSIBLE
        {
            "case_id": "kk_dominated_vacuum_M_KK_binding",
            "expected_status": "ADMISSIBLE",
            "params": {
                "units": "dimensionless_M",
                "M_s": 2.0e16,
                "M_KK": 3.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": 5.0,
                "f_2": -1.0,
                "g_3": -0.5,
                "beta": -0.25,
                "c_R2": -4.0,
                "c_hpsi": -0.3,
            },
            "assert_binding_scale": "M_KK",
        },
        # 4. Pure-g2 Cartesian + A1c + HMRV-optimum survivor strictly EXCLUDED by coupled pure-g2 SDP!
        {
            "case_id": "cartesian_survivor_excluded_by_coupled_pure_g2",
            "expected_status": "REJECT_COUPLED_SDP",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": eps_h0,
                "g_2": -23.0 * L_h0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
            "assert_excluded_only_by_coupled": True,
            "assert_failed_contains": "W2_coupled_pure_g2",
        },
        # 5. RN-WGC Cartesian + A1c 2x2 + W1 survivor strictly EXCLUDED by coupled Witness 1 (gg + hgamma)!
        {
            "case_id": "cartesian_survivor_excluded_by_witness1_rn_wgc",
            "expected_status": "REJECT_COUPLED_SDP",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": eps_h0,
                "g_2": -1500.0,
                "f_2": -4800.0,
                "g_3": 0.0,
                "beta": 20.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
            "assert_excluded_only_by_coupled": True,
            "assert_failed_contains": "W2_witness1_gg_hgamma_2x2",
        },
        # 6. h-gamma beta^2 survivor of W1 (phi_84: 21 L) strictly EXCLUDED by coupled W2 phi_univ (23/3 L)!
        {
            "case_id": "w1_beta2_survivor_excluded_by_w2_phi_univ",
            "expected_status": "REJECT_COUPLED_SDP",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": 500.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 13.0,  # beta^2 = 169: < 21*13.82 - 53.2 = 237 (W1 PASS), > (23/3)*13.82 - 19 = 87 (W2 FAIL!)
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
            "assert_excluded_only_by_coupled": True,
            "assert_failed_contains": "W2_pure_hgamma_beta2_univ",
        },
        # 7. Cross-sector 4x4 Cartesian survivor (large |beta*g_3| + |c_R2F2|) EXCLUDED ONLY by Witness 2 (4x4)!
        {
            "case_id": "cartesian_survivor_excluded_by_witness2_4x4_cross",
            "expected_status": "REJECT_COUPLED_SDP",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": 10.0,
                "f_2": 0.0,
                "g_3": 2.0e5,
                "beta": 2.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
                "c_R2F2": 1.5e7,
            },
            "assert_excluded_only_by_coupled": True,
            "assert_failed_contains": "W2_witness2_gg_hh_4x4",
        },
        # 8. 4-sector 5x5 Cartesian survivor (excessive |c_hpsi|) EXCLUDED ONLY by Witness 3 (5x5)!
        {
            "case_id": "cartesian_survivor_excluded_by_witness3_5x5_hpsi",
            "expected_status": "REJECT_COUPLED_SDP",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": 10.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 3.0e7,  # (1/19500)*3.0e7 = 1538.5 > c1_W3*L + c0_W3 + 10 ~ 905!
            },
            "assert_excluded_only_by_coupled": True,
            "assert_failed_contains": "W2_witness3_4sector_5x5",
        },
        # 9. Gross single-channel g_2 violation -> REJECT_SINGLE_CHANNEL
        {
            "case_id": "single_channel_g2_violation_rejected",
            "expected_status": "REJECT_SINGLE_CHANNEL",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": -50.0 * L_1e6,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 10. 4D Gauss-Bonnet c_R2 topological invariance check (huge finite c_R2 does NOT falsely reject)
        {
            "case_id": "c_R2_4d_topological_invariance_check",
            "expected_status": "ADMISSIBLE",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "m_IR_over_M": 1.0e-6,
                "g_2": 5.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 1.0e6,
                "c_hpsi": 0.0,
            },
        },
        # 11. Fail-closed invalid: missing required key c_hpsi
        {
            "case_id": "fail_closed_missing_required_key",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
            },
        },
        # 12. Fail-closed invalid: NaN coupling
        {
            "case_id": "fail_closed_nan_coupling",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "g_2": float("nan"),
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 13. Fail-closed invalid: boolean masquerading as int/float
        {
            "case_id": "fail_closed_boolean_masquerade",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "g_2": True,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 14. Fail-closed invalid: negative cutoff scale M_s <= 0
        {
            "case_id": "fail_closed_negative_cutoff_scale",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "units": "dimensionless_M",
                "M_s": -1.0e15,
                "M_KK": 2.0e15,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 15. Fail-closed invalid: Planckian cutoff M_eff >= 0.5 * M_P (violates weak coupling M << M_P!)
        {
            "case_id": "fail_closed_planckian_scope_violation",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "units": "dimensionless_M",
                "M_s": 2.0e18,
                "M_KK": 3.0e18,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
            },
        },
        # 16. Fail-closed invalid: Inf in c_R2
        {
            "case_id": "fail_closed_inf_c_R2",
            "expected_status": "FAIL_CLOSED_INVALID",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.0e15,
                "M_KK": 2.0e15,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": float("inf"),
                "c_hpsi": 0.0,
            },
        },
    ]

    case_results: list[dict[str, Any]] = []
    passed = 0
    coupled_excl_seen = False
    invalid_rej_seen = False
    honest_seen = True

    for spec in cases:
        res = GATE.evaluate_uv_vacuum(spec["params"], bounds=bounds)
        ok = (res["status"] == spec["expected_status"])
        if spec.get("assert_binding_scale"):
            ok = ok and (res.get("binding_uv_scale_source") == spec["assert_binding_scale"])
        if spec.get("assert_excluded_only_by_coupled"):
            ok = ok and (res.get("excluded_only_by_coupled_sdp") is True)
            if ok:
                coupled_excl_seen = True
        if spec.get("assert_failed_contains"):
            ok = ok and (spec["assert_failed_contains"] in res.get("failed_bounds", []))
        if spec["expected_status"] == "FAIL_CLOSED_INVALID" and ok:
            invalid_rej_seen = True

        hoa = res.get("honest_open_assumptions", {})
        if not (
            hoa.get("weak_coupling_M_ll_MP") is True
            and hoa.get("tree_level_regge_lt_s2") is True
            and hoa.get("flat_space_m_IR_cutoff") is True
            and hoa.get("link1_full_pass_claimed") is False
            and hoa.get("link1_full_pass_granted") is False
        ):
            honest_seen = False
            ok = False

        if ok:
            passed += 1
        case_results.append({
            "case_id": spec["case_id"],
            "expected_status": spec["expected_status"],
            "actual_status": res["status"],
            "passed": ok,
            "excluded_only_by_coupled_sdp": res["excluded_only_by_coupled_sdp"],
            "failed_bounds": res["failed_bounds"],
            "validation_errors": res["validation_errors"],
            "min_single_channel_margin": res.get("min_single_channel_margin"),
            "min_coupled_margin": res.get("min_coupled_margin"),
        })

    out: dict[str, Any] = {
        "schema_version": "wave26-1-w3-link3-uv-eft-gate-v1",
        "obstruction_found": False,
        "evaluator_module": "uv_eft_gate.py",
        "evaluator_module_tested": True,
        "test_cases_total": len(cases),
        "test_cases_passed": passed,
        "coupled_strictly_excludes_cartesian_survivor": coupled_excl_seen,
        "fail_closed_invalid_inputs_rejected": invalid_rej_seen,
        "honest_open_assumptions_reported": honest_seen,
        "honest_open_assumptions": dict(GATE.HONEST_OPEN_ASSUMPTIONS),
        "cases": case_results,
        "elapsed_seconds": round(time.time() - t0, 3),
    }
    st3, r3 = V.grade_w3(out, gate)
    out["stage_grade"] = st3
    out["stage_failure_reasons"] = r3
    if write_output:
        out_path = RESULTS_DIR / "w3_uv_eft_gate.json"
        out_path.write_text(V.dumps_strict_json(out), encoding="utf-8")
        print(f"=== Stage W3 COMPLETE in {out['elapsed_seconds']}s: {passed}/{len(cases)} cases passed, grade={st3}, reasons={r3} ===")
    assert st3 == "CERTIFIED", f"Stage W3 NOT CERTIFIED: {r3}"
    return out


if __name__ == "__main__":
    run_unit_suite()
