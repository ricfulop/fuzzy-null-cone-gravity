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

    # Verify B8b expects_from_B8c interface keys across all 5 B6b and 3 B1c witnesses
    req_keys = {
        "witness_id",
        "chamber_id",
        "g_s",
        "W0_abs_dkm",
        "Q_PFV",
        "case_i_margin",
        "fan_binding_verified",
        "xi_bbhl",
        "alpha_prime_gv_control_certified",
    }
    for row in out["expects_from_B8c_ks74_04"] + out["expects_from_B8c_ks106_17_conditional"]:
        assert req_keys <= set(row)
        assert row["fan_binding_verified"] is True
        assert row["alpha_prime_gv_control_certified"] is False

    assert out["chamber_verdicts_preview"]["KS_74_4_04"]["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert out["chamber_verdicts_preview"]["KS_106_4_17"]["verdict"] == "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"
