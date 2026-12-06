"""Regression & determinism suite for B8b Task H3 (task_h3_kklt_hessian_and_obstruction.py)."""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from task_h3_kklt_hessian_and_obstruction import run_task_h3
from verdict import dumps_strict_json, loads_strict_json


def test_h3_kklt_hessian_farkas_nogo_and_scaling_reproducible() -> None:
    committed_path = HERE / "results" / "h3_kklt_hessian_and_obstruction.json"
    assert committed_path.exists(), "Missing committed results/h3_kklt_hessian_and_obstruction.json"
    committed_raw = committed_path.read_text(encoding="utf-8")
    committed = loads_strict_json(committed_raw)

    recomputed = run_task_h3(write_output=False)
    assert dumps_strict_json(recomputed) + "\n" == committed_raw
    assert hashlib.sha256((dumps_strict_json(recomputed) + "\n").encode("utf-8")).hexdigest() == hashlib.sha256(
        committed_raw.encode("utf-8")
    ).hexdigest()

    # Consumer interface contract checks (13/13 B8a D05 + 9/9 B8c D08)
    cc = committed["consumer_interface_contract_audit"]
    assert cc["expects_from_B8a_count"] == 13 and cc["expects_from_B8a_all_present"] is True
    assert cc["expects_from_B8c_count"] == 9 and cc["expects_from_B8c_all_present"] is True

    # Summary checks
    s = committed["h3_summary"]
    assert s["all_36_farkas_duals_exact_zero_residual"] is True
    assert s["all_3_canonical_74_4_chambers_susy_DW0_obstructed_for_all_pfaffians"] is True
    assert s["all_4_chambers_kahler_metric_spd_and_fd_verified"] is True
    assert s["all_3_full_2N_susy_calibration_controls_match_x2_minus_2_pm_x"] is True
    assert s["both_r11_146x146_nullspace_controls_verify_exact_ker_q_zeros"] is True
    assert s["ks106_1_2_3_tree_scaling_and_bbhl_breaking_verified"] is True
    assert s["physical_bulk_kklt_vacuum_found_on_74_4"] is False

    # C5 separate tensors R11 (506) != R13 (501)
    c5 = committed["c5_separate_tensors_r11_vs_r13"]
    assert c5["r11_kappa_count"] == 506
    assert c5["r13_kappa_count"] == 501
    assert c5["distinct_tensors_verified"] is True
    assert c5["symmetric_difference_triples_count"] > 0

    # Exact Farkas-to-F-Term SUSY No-Go on R11, R13, R69 + negative-xi BBHL C8
    ch = committed["chambers_kahler_and_farkas_f_term_audit"]
    assert ch["KS_74_4_04_R11_canonical"]["farkas_to_f_term_susy_nogo"]["delta0_obstructed_e3_rays"] == [16, 24, 40]
    assert ch["KS_74_4_04_R13_canonical"]["farkas_to_f_term_susy_nogo"]["delta0_obstructed_e3_rays"] == [16, 24, 40]
    assert ch["KS_74_4_28_R69_canonical"]["farkas_to_f_term_susy_nogo"]["delta0_obstructed_e3_rays"] == [2, 11, 62, 79]
    assert ch["KS_74_4_28_R69_canonical"]["reference_flux_witness"] == "XB6b_w[2]"
    for cid, cdat in ch.items():
        assert cdat["stretched_aligned_feasible_b8a"] is False
        assert cdat["kahler_metric_V500_bbhl_negative_xi_C8"]["negative_xi_lowers_noscale_below_3"] is True
        assert cdat["kahler_metric_V500_bbhl_negative_xi_C8"]["K_ij_strictly_spd"] is True
        assert cdat["kahler_metric_V500_bbhl_negative_xi_C8"]["fd_verification"]["rel_err_K_ij_vs_real_fd"] < 1e-6
        assert cdat["kahler_metric_V500_bbhl_negative_xi_C8"]["fd_verification"]["rel_err_K_ij_vs_complex_step"] < 5e-11

    # Live 146x146 & 116x116 SUSY pairing calibration controls
    for key, dim_exp in (
        ("R11_146x146_tree", 146),
        ("R11_146x146_neg_xi_BBHL", 146),
        ("KS59_R7_116x116_neg_xi_BBHL", 116),
    ):
        ctrl = committed["susy_pairing_calibration_controls"][key]
        assert ctrl["control_classification"] == "CALIBRATION_SUSY_PAIRING_CONTROL_NOT_PHYSICAL_VACUUM"
        assert ctrl["hessian_dim"] == dim_exp
        assert ctrl["full_2N_hessian_fd_vs_analytic_rel_err"] < 1e-7
        assert ctrl["max_rel_err_analytic_pairing_tt"] < 1e-9
        assert ctrl["max_rel_err_analytic_pairing_cc"] < 1e-9
        assert ctrl["max_rel_err_fd_pairing_tt"] < 1e-4
        assert ctrl["max_rel_err_fd_pairing_cc"] < 1e-4
        assert ctrl["all_pairs_above_bf_neg_9_4"] is True

    # Live 146x146 R11 nullspace controls (3 and 2 exact zero axion eigenmodes)
    n70 = committed["r11_146x146_nullspace_controls"]["R11_delta0_rank70_ker3"]
    n71 = committed["r11_146x146_nullspace_controls"]["R11_shift01_rank71_ker2"]
    assert n70["control_classification"] == "SYNTHETIC_NULLSPACE_CONTROL"
    assert n70["exact_zero_axion_eigenmodes_measured"] == 3
    assert n70["max_O1_axion_shift_VF_delta"] == 0.0
    assert n70["max_H146_ker_q_rel_residual"] < 1e-14
    assert n71["exact_zero_axion_eigenmodes_measured"] == 2
    assert n71["max_O1_axion_shift_VF_delta"] == 0.0
    assert n71["max_H146_ker_q_rel_residual"] < 1e-14

    # KS_106_4_17 1:2:3 tree scaling + BBHL breaking
    lad = committed["ks106_1_2_3_scaling_and_bbhl_control"]
    assert lad["max_tree_level_1_2_3_ratio_err"] < 1e-13
    assert lad["bbhl_breaks_1_2_3_via_gs_minus_3_2"] is True
