"""Frozen Task-0 gate tests for Wave 27 Track W27-2B.

Verifies schema integrity, strict reachability of all three verdict classes,
and live single-criterion grade-flip mutations across G1..G5.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from verdict import (
    VERDICT_HOLD,
    VERDICT_OBSTRUCTED,
    VERDICT_VIABLE,
    evaluate_track,
    load_gate,
)

HERE = Path(__file__).resolve().parent


def _ideal_synthetic_candidate() -> dict:
    """Synthetic baseline candidate that passes every frozen gate G1..G5."""
    return {
        "id": "synthetic_viable_control",
        "generations": 3,
        "exact_chiral_index": 3,
        "kk_gap": 1.25,
        "light_mode_max": 0.0,
        "mirror_present": False,
        "mirror_mass_over_mw": None,
        "uses_offshell_warp_factor": False,
        "contains_sm_gauge_group": True,
        "exotic_chiral_states": 0,
        "max_abs_sm_anomaly": 0.0,
        "k_Y": 5.0 / 3.0,
        "g3_sq_over_g2_sq": 1.0,
        "thooft_coupling": 1.0,
        "all_extra_u1_mass_derived": True,
        "has_ew_higgs_doublet": True,
        "yukawa_rank_up": 3,
        "yukawa_rank_down": 3,
        "yukawa_rank_lepton": 3,
        "higgs_vev_preserves_chirality": True,
        "eom_residual_pure_ikkt": 0.0,
        "eom_residual_claimed_potential": 0.0,
        "min_bosonic_hessian_eig": 0.0,
        "nonlinear_collapse_delta_v": 0.0,
        "requires_link2_breaking_soft_susy_tuning": False,
        "fabricated_proxy_spectrum_used": False,
        "num_cutoffs_diagonalized": 4,
    }


def test_design_gate_schema_and_strict_json() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw)
    assert gate["track_id"] == "W27-2B"
    assert gate["fabricated_proxy_spectrum_allowed"] is False
    assert set(gate["verdict_classes"]) == {
        VERDICT_VIABLE,
        VERDICT_OBSTRUCTED,
        VERDICT_HOLD,
    }
    assert len(gate["candidate_families"]) == 3
    assert abs(gate["thresholds"]["target_k_Y"] - 5.0 / 3.0) < 1e-12


def test_reachability_all_three_verdict_classes() -> None:
    gate = load_gate()

    # 1. Reach IKKT_CHIRAL_SM_VIABLE (both mirror-free and decoupled-mirror routes)
    c_viable = _ideal_synthetic_candidate()
    res_viable = evaluate_track([c_viable], gate=gate)
    assert res_viable["verdict"] == VERDICT_VIABLE
    assert res_viable["fabricated_proxy_spectrum_used"] is False

    c_viable_decoupled_mirror = copy.deepcopy(c_viable)
    c_viable_decoupled_mirror["exact_chiral_index"] = 0
    c_viable_decoupled_mirror["mirror_present"] = True
    c_viable_decoupled_mirror["mirror_mass_over_mw"] = 25.0
    assert evaluate_track([c_viable_decoupled_mirror], gate=gate)["verdict"] == VERDICT_VIABLE

    # 2. Reach IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS
    c_tachyon = copy.deepcopy(c_viable)
    c_tachyon["min_bosonic_hessian_eig"] = -0.33548
    res_obs = evaluate_track([c_tachyon], gate=gate)
    assert res_obs["verdict"] == VERDICT_OBSTRUCTED
    assert res_obs["candidate_evaluations"][0]["grades"]["G4"] == "FAIL"

    # 3. Reach HOLD_EXACT_OPEN_GAP
    c_open = copy.deepcopy(c_viable)
    c_open["min_bosonic_hessian_eig"] = None
    res_hold = evaluate_track([c_open], gate=gate)
    assert res_hold["verdict"] == VERDICT_HOLD
    assert res_hold["candidate_evaluations"][0]["grades"]["G4"] == "OPEN"
    assert evaluate_track([], gate=gate)["verdict"] == VERDICT_HOLD


def test_live_grade_flips_across_all_gates() -> None:
    gate = load_gate()
    base = _ideal_synthetic_candidate()
    assert evaluate_track([base], gate=gate)["verdict"] == VERDICT_VIABLE

    # G1 flip: degenerate mirrors (m_mirror/m_W = 1.0) -> OBSTRUCTED
    m_mirror = copy.deepcopy(base)
    m_mirror["exact_chiral_index"] = 0
    m_mirror["mirror_present"] = True
    m_mirror["mirror_mass_over_mw"] = 1.0
    r = evaluate_track([m_mirror], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G1"] == "FAIL"
    assert r["verdict"] == VERDICT_OBSTRUCTED

    # G1 flip: off-shell warp factor -> OBSTRUCTED
    m_warp = copy.deepcopy(base)
    m_warp["uses_offshell_warp_factor"] = True
    r = evaluate_track([m_warp], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G1"] == "FAIL"
    assert r["verdict"] == VERDICT_OBSTRUCTED

    # G2 flip alone (k_Y != 5/3 without G1/G4 obstruction) -> HOLD
    m_ky = copy.deepcopy(base)
    m_ky["k_Y"] = 11.0 / 9.0
    r = evaluate_track([m_ky], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G2"] == "FAIL"
    assert r["verdict"] == VERDICT_HOLD

    # G3 flip alone (Yukawa rank 2 without G1/G4 obstruction) -> HOLD
    m_yuk = copy.deepcopy(base)
    m_yuk["yukawa_rank_up"] = 2
    r = evaluate_track([m_yuk], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G3"] == "FAIL"
    assert r["verdict"] == VERDICT_HOLD

    # G4 flip: off-shell EOM residual -> OBSTRUCTED
    m_eom = copy.deepcopy(base)
    m_eom["eom_residual_claimed_potential"] = 0.42
    r = evaluate_track([m_eom], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G4"] == "FAIL"
    assert r["verdict"] == VERDICT_OBSTRUCTED

    # G4 flip: nonlinear collapse along flat zero mode -> OBSTRUCTED
    m_nl = copy.deepcopy(base)
    m_nl["nonlinear_collapse_delta_v"] = -8.0
    r = evaluate_track([m_nl], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G4"] == "FAIL"
    assert r["verdict"] == VERDICT_OBSTRUCTED

    # G4 flip: Link-2-breaking soft-SUSY fine-tuning -> OBSTRUCTED
    m_susy = copy.deepcopy(base)
    m_susy["requires_link2_breaking_soft_susy_tuning"] = True
    r = evaluate_track([m_susy], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G4"] == "FAIL"
    assert r["verdict"] == VERDICT_OBSTRUCTED

    # G5 flip: insufficient matrix cutoffs (< 3) -> HOLD (not certified obstruction)
    m_cut = copy.deepcopy(base)
    m_cut["num_cutoffs_diagonalized"] = 2
    m_cut["min_bosonic_hessian_eig"] = -1.0
    r = evaluate_track([m_cut], gate=gate)
    assert r["candidate_evaluations"][0]["grades"]["G5"] == "FAIL"
    assert r["verdict"] == VERDICT_HOLD

    # Proxy spectrum strictly forbidden at both candidate and track levels
    m_proxy = copy.deepcopy(base)
    m_proxy["fabricated_proxy_spectrum_used"] = True
    with pytest.raises(ValueError, match="fabricated_proxy_spectrum_used"):
        evaluate_track([m_proxy], gate=gate)
    with pytest.raises(ValueError, match="fabricated_proxy_spectrum_used"):
        evaluate_track([base], gate=gate, fabricated_proxy_spectrum_used=True)


def test_multi_candidate_aggregation_precedence() -> None:
    gate = load_gate()
    viable = _ideal_synthetic_candidate()
    obstructed = copy.deepcopy(viable)
    obstructed["id"] = "obstructed_family"
    obstructed["min_bosonic_hessian_eig"] = -0.5
    open_cand = copy.deepcopy(viable)
    open_cand["id"] = "open_family"
    open_cand["min_bosonic_hessian_eig"] = None

    # One viable candidate beats obstructed/open candidates
    assert evaluate_track([obstructed, open_cand, viable], gate=gate)["verdict"] == VERDICT_VIABLE
    # One open candidate prevents premature OBSTRUCTED verdict
    assert evaluate_track([obstructed, open_cand], gate=gate)["verdict"] == VERDICT_HOLD
    # All candidates obstructed -> OBSTRUCTED
    obstructed_2 = copy.deepcopy(obstructed)
    obstructed_2["id"] = "obstructed_family_2"
    assert evaluate_track([obstructed, obstructed_2], gate=gate)["verdict"] == VERDICT_OBSTRUCTED
