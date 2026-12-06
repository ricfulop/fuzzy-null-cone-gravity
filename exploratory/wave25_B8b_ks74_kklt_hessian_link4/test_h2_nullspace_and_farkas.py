"""Regression & determinism suite for B8b Task H2 (task_h2_nullspace_and_farkas.py)."""
from __future__ import annotations

import hashlib
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from task_h2_nullspace_and_farkas import run_task_h2
from verdict import dumps_strict_json, loads_strict_json


def test_h2_nullspace_farkas_spread_and_bbhl_reproducible() -> None:
    committed_path = HERE / "results" / "h2_nullspace_and_farkas.json"
    assert committed_path.exists(), "Missing committed results/h2_nullspace_and_farkas.json"
    committed_raw = committed_path.read_text(encoding="utf-8")
    committed = loads_strict_json(committed_raw)

    recomputed = run_task_h2(write_output=False)
    assert dumps_strict_json(recomputed) + "\n" == committed_raw
    assert hashlib.sha256((dumps_strict_json(recomputed) + "\n").encode("utf-8")).hexdigest() == hashlib.sha256(
        committed_raw.encode("utf-8")
    ).hexdigest()

    # Part A: 13/13 marks, all 7 det=1 (74,4) have ker(q) >= 3, unique R11/R13 at 70/73, 6 full-rank controls
    pa = committed["part_a_contracted_bulk_nullspace"]
    assert pa["total_marks_audited"] == 13
    assert pa["det1_74_4_marks_with_positive_ker_q"] == 7
    assert pa["unique_det1_74_4_max_rank_mark_ids"] == [
        "KS_74_4_04_CASE1_R11_782c8242",
        "KS_74_4_04_CASE1_R13_7fc44ead",
    ]
    assert len(pa["full_rank_zero_ker_q_marks"]) == 6
    assert "KS_106_4_17_CASE1_P2_R19_ef94b3dd" in pa["full_rank_zero_ker_q_marks"]
    assert "KS_106_4_17_CASE1_P2_R30_5e244fb2" in pa["full_rank_zero_ker_q_marks"]
    assert all(r["complementary_4x4_det_abs"] == 6 and r["div_bulk_plus_S_is_Q_basis"] for r in pa["records"])

    # Part B: exact x=1 SUSY-AdS companion pair (0, -2) strictly above BF (-9/4)
    pb = committed["part_b_susy_ads_x1_companion_pair"]
    assert pb["m_plus_sq_over_m32_sq_exact"] == "0"
    assert pb["m_minus_sq_over_m32_sq_exact"] == "-2"
    assert pb["bf_margin_at_x1_exact"] == "1/4"
    assert pb["strictly_above_bf_at_x1"] is True

    # Part C: 16/16 R11 contracted-bulk Farkas duals exact zero residual
    pc = committed["part_c_r11_contracted_bulk_farkas_16of16"]
    assert pc["r11_cones_count"] == 386
    assert pc["h_curve_D11_dot_D2_equals_neg3_D11"] is True
    assert pc["farkas_duals_verified_count"] == 16
    assert pc["all_16_farkas_duals_exact_zero_residual"] is True
    assert pc["per_cone_ray_certificates"]["CY"]["82"]["min_t_lower_bound_exact"] == "109"
    assert pc["per_cone_ray_certificates"]["CY"]["16"]["min_t_lower_bound_exact"] == "31"
    assert pc["per_cone_ray_certificates"]["CY"]["24"]["min_t_lower_bound_exact"] == "174"
    assert pc["per_cone_ray_certificates"]["CY"]["40"]["min_t_lower_bound_exact"] == "129"

    # Part D: 13/13 strong LP spread certificates (11 exact dual m* + 2 KS_59_3_02 primal witnesses)
    pd = committed["part_d_triangulation_independent_spread_duals_13of13"]
    assert pd["total_duals_verified"] == 13
    assert pd["all_13_exact_match"] is True
    assert pd["uniform_6_1_feasible_mark_ids"] == [
        "KS_59_3_02_CASE1_R27_71d95d44",
        "KS_59_3_02_CASE1_R7_c6d57df3",
    ]
    by_mid = {r["mark_id"]: r for r in pd["records"]}
    assert by_mid["KS_74_4_04_CASE1_R11_782c8242"]["certified_spread_exact"] == "101/3"
    assert by_mid["KS_74_4_28_CASE1_R69_53b6e8b0"]["certified_spread_exact"] == "107/39"
    assert by_mid["KS_106_4_17_CASE1_P2_R19_ef94b3dd"]["certified_spread_exact"] == "23/6"
    assert by_mid["KS_106_4_17_CASE1_P2_R30_5e244fb2"]["certified_spread_exact"] == "23/6"

    # Part E: 80-digit xi_BBHL, #3973 outward floors (6/12 inward display caught), #3975 cutoffs, #4005 6/6 signed sum
    pe = committed["part_e_exact_80digit_bbhl_and_ks106_ladder"]
    assert pe["xi_bbhl_exact_table"]["140"]["xi_bbhl_10digit"] == "-0.3392215715"
    assert pe["xi_bbhl_exact_table"]["204"]["xi_bbhl_10digit"] == "-0.4942942899"
    assert pe["xi_bbhl_exact_table"]["112"]["xi_bbhl_10digit"] == "-0.2713772572"
    assert pe["ks106_12of12_v200_classifications_match_exact"] is True
    assert pe["ks106_exported_display_V_min_inward_rounded_count"] == 6
    by_w = {r["witness_index"]: r for r in pe["ks106_bbhl_and_frame_tagged_worldsheet_audit"]}
    assert Fraction(by_w[4]["V_min_outward_upper_4dp"]) >= Fraction(628150, 10000)
    assert by_w[14]["einstein_frame_tE_cutoff_for_0p01"] == 2.96246
    assert by_w[72]["einstein_frame_tE_cutoff_for_0p01"] == 2.09477
    assert by_w[4]["einstein_frame_tE_cutoff_for_0p01"] == 1.71038
    s5 = pe["ks106_6of6_signed_5shell_ladder_sum"]
    assert s5["all_6_positive_real_phase_zero"] is True
    assert s5["common_value_20digit"].startswith("6.5123315211022035485")
    assert s5["spread_across_6_witnesses"] < 1e-30
