"""Physics, live numerical cross-checks, and verdict replay tests for W46-EIKONAL-BRIDGE."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import e1_acv_eikonal_resummation as E1  # noqa: E402
import e2_tidal_horizon_crossover as E2  # noqa: E402
import verdict as V  # noqa: E402


def test_e1_overlap_and_50digit_certification() -> None:
    e1 = C.read_json(C.RESULTS / "e1_acv_eikonal_resummation.json")
    ov = e1["overlap_and_50digit_certification"]
    assert ov["overlap_pole_sum_vs_regge_certified"] is True
    assert ov["max_overlap_re_rel"] < 1e-3
    assert ov["max_overlap_im_rel"] < 1e-3
    assert ov["max_mp50_arb_rel"] < 1e-12


def test_e1_live_unitarity_and_causality_spot_checks() -> None:
    m_uv = 4.01e17 / C.M_P_GEV
    for sqs in (0.01, 0.35, 1.0, 8.0, 10.0):
        r_s = C.schwarzschild_radius_mp(sqs)
        ev = E1.evaluate_eikonal_channels(sqs, r_s, m_uv, include_3pm=True)
        m3 = E1._s_eik_metrics(ev["matrix_3x3"])
        assert m3["max_s_eik_dag_s"] <= 1.0 + 1e-12
        assert m3["min_im_delta_eig"] >= -1e-12
        # Equivalence principle: hh_pm and hpsi_32 match at leading order
        d_hh = ev["channels"]["hh_pm"].real
        d_hp = ev["channels"]["hpsi_32"].real
        assert abs(d_hh - d_hp) / max(abs(d_hh), 1e-12) < 0.05


def test_e1_born_violation_restored_by_eikonal() -> None:
    e1 = C.read_json(C.RESULTS / "e1_acv_eikonal_resummation.json")
    ext = e1["global_extrema"]
    assert ext["max_born_dag_s_sqrt_s_ge_035"] > 100.0
    assert ext["max_s_eik_dag_s_ge_Rs"] <= 1.0 + 1e-12
    assert ext["min_im_delta_ge_Rs"] >= -1e-12
    assert ext["min_dReDelta_dE_ge_Rs"] > 0.0
    assert e1["cemz_negative_control"]["superluminal_advance_detected"] is True
    assert e1["cemz_negative_control"]["min_dReDelta_dE_eigenvalue"] < -1.0


def test_e1_1pm_2pm_3pm_and_elastic_cut() -> None:
    e1 = C.read_json(C.RESULTS / "e1_acv_eikonal_resummation.json")
    pm = e1["pm_expansion_and_elastic_cut"]
    assert pm["shapiro_1pm_2pm_3pm_certified"] is True
    assert pm["delta_2pm_massless_classical"] == 0.0
    assert pm["theta_3pm_rel_err"] < 1e-12
    assert pm["subthreshold_elastic_optical_err"] < 1e-12
    assert pm["max_shapiro_gr_rel_err"] < 1e-9


def test_e1_stieltjes_hankel_strictly_positive() -> None:
    m_uv = 4.01e17 / C.M_P_GEV
    for b_mult in (0.05, 0.5, 1.0, 5.0, 20.0):
        val = E1.hankel_stieltjes_s_uv(b_mult / m_uv, m_uv)
        assert val > 0.0


def test_e2_four_rungs_crossover_and_arb_check() -> None:
    e2 = C.read_json(C.RESULTS / "e2_tidal_horizon_crossover.json")
    assert e2["gate_flags"]["E2_CROSSOVER_PASS"] is True
    assert len(e2["muv_rungs"]) == 4
    assert e2["max_root_bracket_rel"] < 1e-10
    assert e2["max_arb_crosscheck_rel"] < 1e-11
    assert e2["monotonicity_sqrt_s_Rs_eq_ell_UV_decreasing"] is True
    assert e2["monotonicity_sqrt_s_BH_decreasing"] is True
    assert e2["all_sqrt_s_BH_exceed_Rs_eq_ell_UV"] is True

    # Live recomputation of R_s = ell_UV identity and Im delta at sqrt(s_BH)
    for row in e2["muv_rungs"]:
        m_uv = row["M_UV_over_M_P"]
        assert math.isclose(row["sqrt_s_Rs_eq_ell_UV_M_P"], 4.0 * math.pi / m_uv, rel_tol=1e-12)
        e_bh = row["sqrt_s_BH_Im1_M_P"]
        im_live = E2.im_delta_acv_gauss(C.schwarzschild_radius_mp(e_bh), e_bh, m_uv)
        assert abs(im_live - 1.0) < 1e-10


def test_e2_classical_breakdown_values() -> None:
    e2 = C.read_json(C.RESULTS / "e2_tidal_horizon_crossover.json")
    rows = {round(r["b_over_Rs"], 6): r for r in e2["classical_breakdown_boundary"]["rows"]}
    assert rows[0.5]["pm_expansion_param_Rs_over_b_sq"] == 4.0
    assert rows[0.5]["regime"] == "CLASSICAL_COLLAPSE_BREAKDOWN_INTERIOR"
    assert rows[1.0]["pm_expansion_param_Rs_over_b_sq"] == 1.0
    assert rows[1.0]["Theta_1PM_rad"] == 2.0
    assert math.isclose(rows[1.0]["Theta_3PM_over_Theta_1PM"], 2.0 / 3.0, rel_tol=1e-12)


def test_e3_area_level_map_and_commutator_subdominance() -> None:
    e3 = C.read_json(C.RESULTS / "e3_principal3d_horizon_bridge.json")
    assert e3["gate_flags"]["E3_BRIDGE_COMPATIBLE"] is True
    cmap = {r["sqrt_s_M_P"]: r for r in e3["collision_area_level_map_0p01_to_10_M_P"]}
    assert cmap[8.0]["A_Pl"] == 128.0
    assert cmap[8.0]["k_floor_A_over_4"] == 32
    assert cmap[8.0]["p_eq_k_plus_2"] == 34
    assert cmap[10.0]["A_Pl"] == 200.0
    assert cmap[10.0]["k_floor_A_over_4"] == 50
    assert cmap[10.0]["p_eq_k_plus_2"] == 52

    lad = e3["principal3d_ladder_comparison"]
    assert -2.01 < lad["slope_P3D_comm_single_top4"] < -1.99
    assert -2.01 < lad["slope_P3D_comm_two_top4"] < -1.99
    assert lad["P3D_comm_strictly_subdominant_above_SM48_BH"] is True
    # Verify exact match with W45-PRINCIPAL3D read-only committed summary
    p3d_sum = C.read_json(C.W45_PRINCIPAL3D_LANE / "results" / "summary.json")
    p3d_two = p3d_sum["designs"]["A"]["comm15"]["two_worst_by_rung"]
    for idx, r in enumerate(lad["rungs"]):
        assert math.isclose(r["P3D_comm_two_OA2"], p3d_two[idx], rel_tol=1e-14)


def test_e3_species_bound_vs_area_exponent_and_honest_boundary() -> None:
    e3 = C.read_json(C.RESULTS / "e3_principal3d_horizon_bridge.json")
    sp = e3["species_bound_vs_area_exponent"]
    assert math.isclose(sp["W45_PRINCIPAL3D_alpha_local_top"], 0.995649306785, rel_tol=1e-11)
    assert math.isclose(sp["asymptotic_raw_S_over_SBH_200_ln2"], 200.0 * math.log(2.0), rel_tol=1e-12)
    assert sp["SM48_area_headroom_over_BH_min"] > 6.0
    assert sp["Nf48_area_headroom_over_BH_min"] > 4.0
    hb = e3["honest_breakdown_boundary"]
    assert hb["classical_collapse_boundary_b_lt_Rs"] is True
    assert hb["black_hole_interior_dynamics_claimed"] is False
    assert hb["full_4d_qg_consistency_claimed"] is False
    assert hb["paper1_paper2_regulators_equated"] is False
    assert hb["regulators_identified_with_k"] is False


def test_frozen_verdict_replays_byte_identical() -> None:
    v_in = C.read_json(C.RESULTS / "verdict_inputs.json")
    v_disk = (C.RESULTS / "verdict.json").read_text(encoding="utf-8")
    v_eval = V.evaluate(v_in)
    assert V.dump_strict_json(v_eval) == v_disk
    assert v_eval["verdict"] == "EIKONAL_UNITARY_BRIDGE_VERIFIED"
