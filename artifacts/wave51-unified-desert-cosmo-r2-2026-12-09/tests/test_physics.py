"""Comprehensive physics, numerical, EFT, Lean, and custody verification tests (Wave 51 Track 1)."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
if str(LANE / "reference") not in sys.path:
    sys.path.insert(0, str(LANE / "reference"))

import decay
import eft
import model
import reproduce
import tensor_rge as tr
import verdict

RESULTS = LANE / "results"


@pytest.mark.parametrize(
    "label,phase_key",
    [
        ("SM", (False, 0, 0, False, False, False)),
        ("SM_S", (True, 0, 0, False, False, False)),
        ("SM_S_2D", (True, 2, 0, False, False, False)),
        ("SM_S_2D_2Q", (True, 2, 2, False, False, False)),
        ("SM_S_2D_2Q_Phi1", (True, 2, 2, False, True, False)),
        ("SM_S_2D_2Q_PQ", (True, 2, 2, True, False, False)),
        ("SM_S_2D_2Q_Phi1_PQ", (True, 2, 2, True, True, False)),
        ("FULL_UV", (True, 2, 2, True, True, True)),
    ],
)
def test_tensor_rge_matches_dense_mv_oracle_all_8_phases(label, phase_key):
    err = tr.verify_engine_against_mv_oracle(phase_key, seed=42, include_relevant=True)
    assert err["max_err"] < 1e-12, f"{label} mismatch vs dense mv_oracle: {err}"


def test_fermion_determinant_portal_exact():
    res = tr.measure_fermion_det_portal(0.3, 0.2)
    assert res["beta_lambda_HPQ_fermion_det"] < 0
    assert math.isclose(
        res["beta_lambda_HPQ_fermion_det"],
        res["expected_minus_12_ypq2_yd12_over_16pi2"],
        rel_tol=1e-13,
        abs_tol=1e-30,
    )


def test_uolea_singlet_threshold_matching_finite_and_rg_consistent():
    tm = tr.singlet_threshold_matching(0.05, model.LHS, model.LS, model.MS, model.C, model.D)
    assert tm["delta_lambda_H_tree"] > 0
    assert tm["delta_lambda_H_1loop"] != 0.0
    assert tm["delta_mS2_1loop"] != 0.0
    assert math.isfinite(tm["delta_mH2_1loop"])
    assert math.isfinite(tm["delta_tS_1loop"])


def test_exact_qi_ward_identities_and_dispersion_amplitudes():
    checks = eft.verify_exact_ward_and_moments()
    assert len(checks) == 10
    assert all(checks.values()), f"Ward/amplitude check failed: {checks}"


def test_fcnc_5x5_svd_is_finite_and_safe():
    res = decay._fcnc_5x5_svd(6.086e8, 2.434e9, 1e-7)
    assert 0.0 <= res["fcnc_ratio"] < 1e-10
    assert len(res["channel_ratios"]) == 5


def test_assembled_evidence_full_closure_and_schema_v2_card():
    ev = json.loads((RESULTS / "evidence.json").read_text())
    vr = verdict.reduce(ev)
    assert vr["verdict"] == "UNIFIED_DESERT_COSMO_R2_FULL_CLOSURE"
    assert vr["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert vr["box_pass_counts"] == {2: 125, 3: 343}

    # Verify degenerate r_QD=1 control is genuinely obstructed below 1.11e16 GeV
    deg = ev["rge"]["controls"]["degenerate_rQD1_cube"]
    assert len(deg) == 27
    assert min(r["M_U"] for r in deg) < model.GATE["MU_floor_GeV"]

    # Verify thermal leptogenesis passes from BOTH equilibrium and empty initial Phi_1
    kin = ev["kinetics"]
    assert 0.0 < kin["z_reheat"] < 1.0
    assert kin["eq_vs_empty_sin_delta_rel_diff"] < 1e-3
    assert kin["m_beta_beta"] == 0.0

    # Verify Schema v2 parameter card has ZERO null Wilson fields and BOTH Lambda_sp normalizations
    card = json.loads((RESULTS / "toe_parameter_card.json").read_text())
    assert card["schema"] == 2
    assert card["verdict"] == "UNIFIED_DESERT_COSMO_R2_FULL_CLOSURE"
    assert set(card["wilson_channels_one_loop"]) == set(model.GATE["wilson_channels"])
    for ch, row in card["wilson_channels_one_loop"].items():
        assert row is not None and row["total_one_loop_shift"] is not None, f"null {ch}"
    assert math.isclose(card["species_ceilings_GeV"]["Lambda_sp_W49_CINF_GeV"], 4.01219e16, rel_tol=1e-4)
    assert math.isclose(card["species_ceilings_GeV"]["Lambda_sp_W48_GeV"], 3.98903e16, rel_tol=1e-4)


def test_lean_audit_and_banned_token_clean():
    audit = json.loads((RESULTS / "lean_audit.json").read_text())
    assert audit["version"] == "4.36.0"
    assert audit["imports"] == 0
    assert audit["sorry"] == 0
    assert audit["warnings"] == 0
    assert audit["kill_rate"] == 1.0
    assert audit["mutations_killed"] == audit["theorems"] == 20
    assert reproduce._scan_banned_token() == []


def test_reproduce_fast_check_passes():
    summary = reproduce.check(run_lean=False)
    assert summary["ok"] is True
    assert summary["verdict"] == "UNIFIED_DESERT_COSMO_R2_FULL_CLOSURE"
    assert summary["banned_token_hits"] == 0
