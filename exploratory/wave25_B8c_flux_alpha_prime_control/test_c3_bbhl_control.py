"""Tests for Task C3: 80-digit BBHL negative-xi LVS obstruction, alpha'/worldsheet controls, & B8b export."""
from __future__ import annotations

import mpmath as mp

from task_c3_bbhl_alpha_prime_control import LANE_DIR, _eval_bbhl_and_lvs_derivative, run_task_c3
from verdict import loads_strict_json


def test_c3_matches_disk_and_negative_xi_bbhl() -> None:
    out = run_task_c3(LANE_DIR)
    disk = loads_strict_json((LANE_DIR / "results" / "c3_bbhl_alpha_prime_control.json").read_text(encoding="utf-8"))
    assert out == disk

    ref04 = out["bbhl_reference_champions"]["KS_74_4_04_chi_140_w8"]
    assert abs(ref04["xi_bbhl"] - (-0.3392215715)) < 1e-8
    assert ref04["xi_hat"] < -4.96 and ref04["lvs_alpha_prime3_sign_obstructed"] is True
    assert ref04["V_min_for_eps_le_0p05"] > 49.0

    # Positive-control check: if chi = -204 (h21 > h11, CKM94-like), xi > 0 and nsb > 0 (LVS sign unobstructed)
    pos_ctrl = _eval_bbhl_and_lvs_derivative(-204, mp.mpf("0.1"), mp.mpf("10000"))
    assert pos_ctrl["xi_bbhl"] > 0 and pos_ctrl["lvs_alpha_prime3_sign_obstructed"] is False

    # Verify B8b expects_from_B8c interface keys across all 5 B6b and all 12 B1c witnesses
    req_keys = {
        "witness_id",
        "chamber_id",
        "g_s",
        "W0_abs_dkm",
        "Q_PFV",
        "case_i_margin",
        "fan_binding_verified",
        "fan_binding_scope",
        "xi_bbhl",
        "V_min_for_alpha_prime_0p05_outward_upper",
        "worldsheet_volume_frame_assumption",
        "worldsheet_einstein_t_E_cutoff_for_0p01",
        "alpha_prime_gv_control_certified",
    }
    assert len(out["expects_from_B8c_ks106_17_conditional"]) == 12
    for row in out["expects_from_B8c_ks74_04"]:
        assert req_keys <= set(row)
        assert row["fan_binding_verified"] is True
        assert row["primal_r11_r13_binding_verified"] is True
        assert row["alpha_prime_gv_control_certified"] is False
        assert row["V_min_alpha_prime_frame"] == "einstein_frame_V_E"
    w8_out = out["expects_from_B8c_ks74_04"][0]
    assert abs(w8_out["eps_alpha_prime_if_V_cy_min_einstein_frame"] - 1.2389549e-7) < 1e-12
    assert abs(w8_out["eps_alpha_prime_if_V_cy_min_string_frame"] - 8.45367e-9) < 1e-13
    for row in out["expects_from_B8c_ks106_17_conditional"]:
        assert req_keys <= set(row)
        assert row["fan_binding_verified"] is True
        assert row["mirror_chamber_binding_verified"] is True
        assert row["primal_r19_r30_binding_verified"] is False
        assert row["alpha_prime_gv_control_certified"] is False
        assert row["V_min_alpha_prime_frame"] == "einstein_frame_V_E"
        assert row["synthetic_V200_frame"] == "einstein_frame_V_E"
        assert abs(row["eps_alpha_prime_at_synthetic_V_s_200"] - 0.001235735725) < 1e-11
        assert row["passes_alpha_prime_0p05_at_synthetic_V_s_200"] is True

    # Verify @nickel #3973 outward-upper guarantee (binary64 AND JSON decimal >= exact 80-digit floor)
    mp.mp.dps = 80
    for row in out["expects_from_B8c_ks74_04"] + out["expects_from_B8c_ks106_17_conditional"]:
        v_exact = mp.mpf(row["V_min_for_alpha_prime_0p05_40d"])
        v_up = row["V_min_for_alpha_prime_0p05_outward_upper"]
        assert mp.mpf(v_up) >= v_exact
        assert mp.mpf(repr(v_up)) >= v_exact
        assert row["worldsheet_volume_frame_assumption"] == "string_frame_t_s"
        assert row["total_primal_gv_and_loop_control_certified"] is False

    # Verify @krypton #3801 & @voxel #3975 1:2:3 dilaton ladder BBHL V_min, Einstein cutoffs, and V=200 FAIL/PASS/PASS
    by_idx = {r["witness_index"]: r for r in out["expects_from_B8c_ks106_17_conditional"]}
    assert abs(by_idx[14]["V_min_for_alpha_prime_0p05"] - 326.3959505683) < 1e-6
    assert abs(by_idx[72]["V_min_for_alpha_prime_0p05"] - 115.3983949993) < 1e-6
    assert abs(by_idx[4]["V_min_for_alpha_prime_0p05"] - 62.8149299743) < 1e-6
    assert by_idx[14]["passes_alpha_prime_0p05_at_synthetic_V200"] is False
    assert by_idx[72]["passes_alpha_prime_0p05_at_synthetic_V200"] is True
    assert by_idx[4]["passes_alpha_prime_0p05_at_synthetic_V200"] is True
    assert abs(by_idx[14]["worldsheet_einstein_t_E_cutoff_for_0p01"] - 2.96246) < 1e-4
    assert abs(by_idx[72]["worldsheet_einstein_t_E_cutoff_for_0p01"] - 2.09477) < 1e-4
    assert abs(by_idx[4]["worldsheet_einstein_t_E_cutoff_for_0p01"] - 1.71038) < 1e-4
    assert by_idx[14]["worldsheet_einstein_exp_at_t_E_1"] > 0.20

    assert out["chamber_verdicts_preview"]["KS_74_4_04"]["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert out["chamber_verdicts_preview"]["KS_106_4_17"]["verdict"] == "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"
