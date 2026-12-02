#!/usr/bin/env python3
"""Behavioral pytest verification for the Bridge A and Bridge E adversarial audit."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

import audit_bridge_a_and_e as audit


@pytest.fixture(scope="module")
def audit_payload() -> dict:
    return audit.run_all_audits()


def test_bridge_a_rerun_determinism_and_sds_mpmath(audit_payload: dict) -> None:
    p = audit_payload["bridgeA_rerun_parity"]
    assert p["present"] is True
    assert p["exact_match"] is True
    assert p["max_rel_diff"] < 1e-12

    mp_check = audit_payload["bridgeA_sds_and_hp_audit"]
    assert mp_check["mpmath_50digit_max_rb_err"] < 1e-12
    assert mp_check["mpmath_50digit_max_rc_err"] < 1e-12
    assert mp_check["mpmath_50digit_max_area_err"] < 1e-11


def test_bridge_a_unnormalized_bug_and_ceiling_spectator_obstruction(audit_payload: dict) -> None:
    c_aud = audit_payload["bridgeA_ceiling_and_unnormalized_audit"]
    assert c_aud["sparse_vs_dense_jmax4_max_err"] < 1e-12
    assert c_aud["jmax8_interior_algebra_err"] < 1e-12

    scan = {round(r["E_Nariai"], 4): r for r in c_aud["normalized_lambda_nariai_scan"]}
    assert scan[12.0]["reported_unnormalized_defect"] < 1e-9
    assert scan[12.0]["true_normalized_surviving_defect"] > 5.0
    assert scan[14.0]["true_normalized_surviving_defect"] > 0.05

    # Low-energy (2,3) collapses with smooth Gamma clock, whereas near-ceiling (6,7) stays O(53)
    # until survival_prob hits exact zero at k_clock=36
    low_rows = {r["k_clock"]: r for r in c_aud["ceiling_spectator_audit"]["low_ir_2_3"]["rows"]}
    ceil_rows = {r["k_clock"]: r for r in c_aud["ceiling_spectator_audit"]["at_ceil_6_7"]["rows"]}
    assert low_rows[36.0]["normalized_surviving_defect_l2"] < 1e-8
    surviving_ceil = [
        r["normalized_surviving_defect_l2"]
        for r in ceil_rows.values()
        if r["survival_prob"] > 0.0 and r["normalized_surviving_defect_l2"] is not None
    ]
    assert len(surviving_ceil) == 4
    assert min(surviving_ceil) > 50.0
    assert ceil_rows[36.0]["survival_prob"] == 0.0
    assert ceil_rows[36.0]["normalized_surviving_defect_l2"] is None


def test_bridge_a_bounded_gsl_upper_ceiling_turnover(audit_payload: dict) -> None:
    scans = audit_payload["bridgeA_gsl_turnover_audit"]["scans"]
    cap30 = {r["k_clock"]: r for r in scans["E_Nariai_30"]}
    # Tighter Nariai cap E=30 shows strong upper-wall GSL degradation once q_peak approaches ceiling
    assert cap30[52.0]["abs_err"] > cap30[16.0]["abs_err"]
    assert cap30[60.0]["survival_trace"] < 0.01


def test_bridge_e_euler_plucker_and_bmn_convergence(audit_payload: dict) -> None:
    e = audit_payload["bridgeE_audit"]
    for row in e["pillar1_euler_triangulation"]:
        assert row["is_full_triangulation"] is True
        geom_rhs = (row["n_edges"] / row["N_p"]) * row["mean_edge_len_lP"] * math.log2(math.sqrt(3.0))
        assert abs(row["H_local_bits_per_puncture"] - geom_rhs) < 1e-12
        if row["N_p"] == 12:
            # Finite-polyhedron Euler curvature E/Np = 2.5 lowers bits/puncture below large-Np plateau
            assert 2.0 < row["H_local_bits_per_puncture"] < 2.2
        elif row["N_p"] >= 64:
            assert 2.5 < row["H_local_bits_per_puncture"] < 2.7

    pl = {r["level_k"]: r for r in e["pillar4_plucker_global_min"]}
    assert pl["inf"]["S13_global_min_over_CP1"] < 1e-10
    assert pl[4]["S13_global_min_over_CP1"] > 0.64
    assert pl[3]["S13_global_min_over_CP1"] > 0.79

    bmn3 = {r["alpha"]: r for r in e["pillar3_bmn_convergence"]["n_cut_3"]["rows"]}
    bmn4 = {r["alpha"]: r for r in e["pillar3_bmn_convergence"]["n_cut_4"]["rows"]}
    assert bmn4[0.0]["E0_rel_diff"] < 0.25 * bmn3[0.0]["E0_rel_diff"]
    assert bmn4[2.0]["E0_rel_diff"] < 0.30 * bmn3[2.0]["E0_rel_diff"]
    assert bmn4[2.0]["E0_rel_diff"] < 1.2e-3
    assert bmn4[2.0]["S_X1"] > bmn3[2.0]["S_X1"]
