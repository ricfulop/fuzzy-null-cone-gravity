"""Comprehensive physics, copositivity, all-regime reheating, 4-way leptogenesis, EFT, Lean, and hygiene tests (R4)."""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
if str(LANE / "reference") not in sys.path:
    sys.path.insert(0, str(LANE / "reference"))

import copositivity as cop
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
        ("SM_S_Phi1", (True, 0, 0, False, True, False)),
        ("SM_S_2D", (True, 2, 0, False, False, False)),
        ("SM_S_2D_Phi1", (True, 2, 0, False, True, False)),
        ("SM_S_2D_Phi1_Phi2", (True, 2, 0, False, True, True)),
        ("SM_S_2D_2Q_Phi1_Phi2", (True, 2, 2, False, True, True)),
        ("FULL_UV", (True, 2, 2, True, True, True)),
    ],
)
def test_tensor_rge_matches_dense_mv_oracle_all_8_r4_phases(label, phase_key):
    res = tr.verify_engine_against_mv_oracle(phase_key, seed=42, include_relevant=True, return_vectors=True)
    assert res["max_err"] < 1e-12, f"{label} mismatch vs dense mv_oracle: {res}"
    rv = res["raw_vectors"]
    assert len(rv["active_coupling_names"]) == len(rv["engine_beta_1loop"]) == len(rv["oracle_beta_1loop"])
    assert len(rv["engine_beta_2loop"]) == len(rv["oracle_beta_2loop"]) == len(rv["active_coupling_names"])
    if label == "FULL_UV":
        assert len(rv["active_coupling_names"]) == 67


def test_fermion_determinant_portal_and_uolea_matching():
    res = tr.measure_fermion_det_portal(0.3, 0.2)
    assert res["beta_lambda_HPQ_fermion_det"] < 0
    assert math.isclose(
        res["beta_lambda_HPQ_fermion_det"],
        res["expected_minus_12_ypq2_yd12_over_16pi2"],
        rel_tol=1e-13,
        abs_tol=1e-30,
    )
    tm = tr.singlet_threshold_matching(0.05, model.LHS, model.LS, model.MS, model.C, model.D)
    assert tm["delta_lambda_H_tree"] > 0
    assert tm["delta_lambda_H_1loop"] != 0.0
    assert tm["delta_mS2_1loop"] != 0.0
    assert math.isfinite(tm["delta_mH2_1loop"]) and math.isfinite(tm["delta_tS_1loop"])


def test_five_field_copositivity_and_unit_sphere_bound():
    bad_diag = [0.0143, 5.0e-7, 0.1, 0.05, 0.05]
    bad_portals = {k: 0.0 for k in cop.PORTAL_KEYS}
    bad_portals["H_S"] = -7.0e-4
    cert_bad = verdict.check_five_field_copositivity(bad_diag, bad_portals)
    assert cert_bad["copositive"] is False
    assert cert_bad["sylvester_ok"] is False

    x = np.zeros(tr.NSTATE, dtype=float)
    x[tr.IX["lH"]] = 0.014
    x[tr.IX["lS"]] = 5.0e-7
    x[tr.IX["lPQ"]] = 0.10
    x[tr.IX["lP1"]] = 0.05
    x[tr.IX["lP2"]] = 0.05
    x[tr.IX["lHS"]] = 3.16e-4
    x[tr.IX["lHPQ"]] = -1.7e-9
    x[tr.IX["lP12_3"]] = 1.0e-2
    x[tr.IX["lP12_4"]] = -2.0e-5
    x[tr.IX["lP12_5r"]] = 1.5e-5
    x[tr.IX["lP12_6r"]] = -3.0e-5
    x[tr.IX["lP12_7i"]] = 2.0e-5
    x[tr.IX["lHP12_3r"]] = 1.0e-5
    x[tr.IX["lSP12_r"]] = -1.0e-8

    cert = cop.certify_active_state(x, (True, 2, 2, True, True, True))
    assert cert["copositive"] is True
    assert 0.0 < cert["active_unit_sphere_V4_lower_bound"] <= cert["active_unit_sphere_V4_upper_bound"]
    rng = np.random.default_rng(2026)
    vecs = rng.normal(size=(2500, 15))
    vecs /= np.linalg.norm(vecs, axis=1, keepdims=True)
    for v in vecs:
        v4 = cop.evaluate_exact_quartic_V4(x, v)
        assert v4 >= cert["active_unit_sphere_V4_lower_bound"] - 1e-14


def test_exact_qi_ward_identities_and_fcnc_bounds():
    checks = eft.verify_exact_ward_and_moments()
    assert set(checks) == set(model.GATE["required_ward_checks"])
    assert all(checks.values())
    conv = eft.derive_crossing_average_moments()
    assert conv["summed_forward_moment_over_crossing_avg"] == 2

    res_vl = decay._fcnc_5x5_svd(2.294e8, 2.753e9, 1e-7)
    assert 0.0 <= res_vl["fcnc_ratio"] < 1e-10
    res_ch = decay._charm_phi1_fcnc_bound(2.0e8, 8.0e8, 1.5e-3, 0.1)
    assert res_ch["tree_level_fcnc"] == 0.0
    assert 0.0 <= res_ch["charm_phi1_fcnc_ratio"] < 1e-10


def test_assembled_r4_unconditional_closure_evidence():
    ev = json.loads((RESULTS / "evidence.json").read_text())
    vr = verdict.reduce(ev)
    assert vr["verdict"] == "UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE"
    assert vr["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert vr["box_pass_counts"] == {2: 125, 3: 343}
    assert vr["recomputed_oracle_max_err"] <= 1e-12

    # Pillar R1: 5-field copositivity, unit-sphere bound > 0, backward SM M_Z extension, charm FCNC
    b3 = ev["rge"]["box_summaries"]["3"]
    assert all(v > 0.0 for v in b3["min_diagonals_5_global"].values())
    assert b3["min_unit_sphere_V4_lower_bound_global"] > 0.0
    assert b3["min_gershgorin_ratio_global"] > 0.9999
    assert ev["rge"]["backward_sm_mz_extension"]["min_lambda_H_MZ_to_mt"] > 0.0
    assert ev["rge"]["decay"]["charm_phi1_fcnc_ratio"] < 1e-10

    # Pillar R2: ALL 9 reheating regimes strictly > M_Phi1 = 2e8 GeV, thermally blocked, positive rates
    rh = ev["cosmology"]["reheating"]
    regs = rh["regimes"]
    assert set(regs) == set(model.GATE["required_reheating_regimes"])
    for rname, reg in regs.items():
        assert reg["T_reh_GeV"] > model.P["M_Phi1"], f"Regime {rname} fell below M_Phi1"
        assert 0.0 < reg["z_reheat"] < 1.0
        assert reg["H_eq_GeV"] > 0.0 and reg["Gamma_total_eq_GeV"] > 0.0 and reg["G_22_eq_GeV"] > 0.0
        assert reg["rho_R_eq_GeV4"] > 0.0 and reg["rho_S_eq_GeV4"] > 0.0
        assert reg["on_shell_1to2_blocked_at_Treh"] is True
        assert reg["G_12_eq_GeV"] == 0.0

    # Pillar R3: Field-by-field Phi1 match + 4-way single-phase <= 0.1 sigma + Delta N_eff <= 0.17
    kin = ev["kinetics"]
    for k in model.GATE["required_phi1_state_fields"]:
        assert kin["phi1_state"][k] == ev["rge"]["phi1_state"][k]
    assert kin["max_4way_planck_sigma_offset"] <= 0.1
    assert kin["Delta_N_eff_1gen_frag"] < kin["Delta_N_eff_3gen_distributed_frag"] < kin["Delta_N_eff_3gen_full_FD_frag"] <= 0.17
    assert kin["m_beta_beta"] == 0.0

    # Pillar R4: 36 1x + 36 2x live AMD-01 admissible (incl. sub_S = 5e7 GeV) + 8 controls
    ef = ev["eft"]
    assert len(ef["live_scores"]) == 36
    assert len(ef["live_scores_2x"]) == 36
    assert len(ef["controls"]) == 8
    sub_s_rows = [r for r in ef["live_scores"] if r["rung"] == "sub_S"]
    assert len(sub_s_rows) == 4
    assert all(math.isclose(r["scale_GeV"], 5.0e7, rel_tol=1e-12) for r in sub_s_rows)
    assert all(r["status"] == "ADMISSIBLE" for r in ef["live_scores"] + ef["live_scores_2x"])

    card = json.loads((RESULTS / "toe_parameter_card.json").read_text())
    assert reproduce._find_nulls(card) == []
    assert card["schema"] == 2
    assert card["verdict"] == "UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE"


def test_lean_audit_and_hygiene_clean():
    audit = json.loads((RESULTS / "lean_audit.json").read_text())
    assert audit["version"] == "4.36.0"
    assert audit["imports"] == 0
    assert audit["sorry"] == 0
    assert audit["warnings"] == 0
    assert audit["kill_rate"] == 1.0
    assert audit["mutations_killed"] == audit["theorems"] == 32
    hygiene = reproduce._scan_hygiene()
    assert not any(hygiene.values()), f"Hygiene violation: {hygiene}"


def test_reproduce_fast_check_passes():
    summary = reproduce.check(run_lean=False)
    assert summary["ok"] is True
    assert summary["verdict"] == "UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE"
    assert summary["card_null_fields"] == 0
    assert summary["hygiene_hits"] == 0
