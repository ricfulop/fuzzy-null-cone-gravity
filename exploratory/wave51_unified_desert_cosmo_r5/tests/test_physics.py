"""Comprehensive physics, rank-2 VL decay, G_22-closed reheating, Phi_2-washout kinetics, exact-chirality EFT, Lean, and hygiene tests (R5)."""
from __future__ import annotations

import hashlib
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
import reheating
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
def test_tensor_rge_matches_dense_mv_oracle_all_8_r5_phases(label, phase_key):
    res = tr.verify_engine_against_mv_oracle(phase_key, seed=42, include_relevant=True, return_vectors=True)
    assert res["max_err"] < 1e-12, f"{label} mismatch vs dense mv_oracle: {res}"
    rv = res["raw_vectors"]
    assert len(rv["active_coupling_names"]) == len(rv["engine_beta_1loop"]) == len(rv["oracle_beta_1loop"])
    assert len(rv["engine_beta_2loop"]) == len(rv["oracle_beta_2loop"]) == len(rv["active_coupling_names"])
    if label == "FULL_UV":
        assert len(rv["active_coupling_names"]) == 69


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
    bad_diag = [0.0143, 5.0e-7, 0.1, 0.05, 0.08]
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
    x[tr.IX["lP2"]] = 0.08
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


def test_rank2_vl_decay_no_qperp_and_ll_charm_fcnc():
    vl = decay._rank2_vl_widths_and_fcnc(2.302e8, 2.763e9, 1e-7)
    assert vl["q_yukawa_rank"] == 2
    assert vl["d_yukawa_rank"] == 2
    assert vl["n_stable_Q"] == 0
    assert vl["n_stable_D"] == 0
    assert min(vl["q_singular_values"]) > 0.0
    assert min(vl["d_singular_values"]) > 0.0
    assert min(vl["q_width_matrix_eigenvalues_GeV"]) > 0.0
    assert min(vl["d_width_matrix_eigenvalues_GeV"]) > 0.0
    assert vl["tau_max_s"] < 1e-12
    assert 0.0 <= vl["fcnc_ratio"] < 1e-10

    ch = decay._charm_fcnc_full(2.0e8, 8.0e8, 4.5e-4, 0.50, vl["Q2_tree_Z_charm_C1_GeV_m2"])
    assert ch["includes_V_cs_squared"] is True
    assert ch["includes_LL_QCD_running"] is True
    assert ch["phi1"]["tree_level_DeltaC2"] == 0.0
    assert ch["phi2"]["tree_level_DeltaC2"] == 0.0
    assert ch["charm_total_fcnc_ratio"] < 1e-6
    assert ch["charm_C4_bound_ratio"] < 1e-6


def test_bose_and_oscillation_quadrature_convergence():
    qv = reheating.verify_quadrature()
    assert qv["bose_max_rel_err"] < 1e-6
    assert qv["osc_max_rel_err"] < 1e-6


def test_exact_qi_ward_and_single_chirality_eft_kernels():
    checks = eft.verify_exact_ward_and_moments()
    conv = eft.derive_crossing_average_moments()
    checks.update({
        "heavy_scalar_hpsi_PL_1over9600": math.isclose(conv["c_hpsi_heavy_scalar_PL_avg"], 1.0 / 9600.0, rel_tol=1e-9),
        "heavy_scalar_hpsi_PR_1over4800": math.isclose(conv["c_hpsi_heavy_scalar_PR_avg"], 1.0 / 4800.0, rel_tol=1e-9),
        "heavy_vl_hpsi_PL_1over6400": math.isclose(conv["c_hpsi_heavy_vl_PL_avg"], 1.0 / 6400.0, rel_tol=1e-9),
        "heavy_vl_hpsi_PR_7over38400": math.isclose(conv["c_hpsi_heavy_vl_PR_avg"], 7.0 / 38400.0, rel_tol=1e-9),
    })
    assert set(checks) == set(model.GATE["required_ward_checks"])
    assert all(checks.values())
    assert conv["summed_forward_moment_over_crossing_avg"] == 2
    assert math.isclose(conv["c_hpsi_heavy_scalar_crossing_avg"], 1.0 / 3200.0, rel_tol=1e-9)


def test_immutable_task0_files_unchanged():
    for rel, expected_sha in reproduce.IMMUTABLE_TASK0_SHA256.items():
        actual = hashlib.sha256((LANE / rel).read_bytes()).hexdigest()
        assert actual == expected_sha, f"Task-0 immutable file altered: {rel}"


def test_assembled_r5_unconditional_closure_evidence():
    ev = json.loads((RESULTS / "evidence.json").read_text())
    vr = verdict.reduce(ev, lane_dir=LANE)
    assert vr["verdict"] == "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE"
    assert vr["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert vr["box_pass_counts"] == {2: 125, 3: 343}
    assert vr["degenerate_rQD1_pass_count"] == 0
    assert vr["recomputed_oracle_max_err"] <= 1e-12
    assert vr["diagnostics"]["VL_rank2_nondegenerate"] is True
    assert vr["diagnostics"]["charm_LL_Vcs2_verified"] is True
    assert vr["diagnostics"]["bose_and_osc_quadrature"] is True
    assert vr["diagnostics"]["tfrag_2to2_sensitivity"] is True

    # Pillar R1: 69-state 5-field copositivity, rank-2 VL non-degeneracy, LL QCD charm FCNC
    b3 = ev["rge"]["box_summaries"]["3"]
    assert ev["rge"]["total_certified_knots"] >= 208_560
    assert all(v > 0.0 for v in b3["min_diagonals_5_global"].values())
    assert b3["min_unit_sphere_V4_lower_bound_global"] > 0.0
    assert b3["min_gershgorin_ratio_global"] > 0.9999
    assert ev["rge"]["backward_sm_mz_extension"]["min_lambda_H_MZ_to_mt"] > 0.0
    dec = ev["rge"]["decay"]
    assert dec["q_yukawa_rank"] == 2 and dec["d_yukawa_rank"] == 2
    assert dec["n_stable_Q"] == 0 and dec["n_stable_D"] == 0
    assert dec["tau_max_s"] < 1e-12
    assert dec["charm_total_fcnc_ratio"] < 1e-6

    # Pillar R2: ALL 9 G_22-closed reheating regimes > M_Phi1, 24-variant T_frag grid, wall T_c consistency
    rh = ev["cosmology"]["reheating"]
    assert rh["g22_kinematic_closure_enforced"] is True
    regs = rh["regimes"]
    assert set(regs) == set(model.GATE["required_reheating_regimes"])
    for rname, reg in regs.items():
        assert reg["T_reh_GeV"] > model.P["M_Phi1"], f"Regime {rname} fell below M_Phi1"
        assert 0.0 < reg["z_reheat"] < 1.0
        assert reg["H_eq_GeV"] > 0.0 and reg["Gamma_total_eq_GeV"] > 0.0
        assert reg["rho_R_eq_GeV4"] > 0.0 and reg["rho_S_eq_GeV4"] > 0.0
        assert reg["on_shell_1to2_blocked_at_Treh"] is True
        assert reg["G_12_eq_GeV"] == 0.0
        assert reg["m_H_thermal_at_Treh_GeV"] > reg["omega_S_at_Treh_GeV"]
        assert reg["G_22_eq_GeV"] == 0.0
    sens = rh["tfrag_2to2_sensitivity"]
    assert len(sens["rows"]) == 24
    assert sens["T_frag_over_MPhi1_min"] > 2.5
    wall = ev["cosmology"]["wall"]
    assert wall["T_ann_over_T_dom"] > 100.0
    assert wall["physical_gstar"]["T_ann_over_T_dom"] > 100.0
    assert wall["histories"]["coherent"]["forms_before_annihilation"] is True
    assert wall["histories"]["fragmented"]["forms_before_annihilation"] is True

    # Pillar R3: Full Phi_1+Phi_2 washout, massive Q/D thresholds, 4-way single-phase <= 0.1 sigma, physical T_dec
    kin = ev["kinetics"]
    assert kin["phi2_washout_included"] is True
    assert kin["vl_massive_thresholds_included"] is True
    assert kin["gstar_rho_used_in_H"] is True
    assert 0.0 < kin["canonical_sin_delta"] <= 1.0
    assert kin["annihilation_table_max_rel_err"] < 1e-6
    for k in model.GATE["required_phi1_state_fields"]:
        assert kin["phi1_state"][k] == ev["rge"]["phi1_state"][k]
    assert kin["Delta_N_eff_1gen_frag"] < kin["Delta_N_eff_3gen_distributed_frag"] < kin["Delta_N_eff_3gen_full_FD_Tdec"] <= 0.17
    assert kin["Delta_N_eff_3gen_full_FD_SM_axion"] <= 0.17
    assert kin["m_beta_beta"] == 0

    # Pillar R4: Exact single-chirality c_hpsi, 36 1x + 36 2x live AMD-01 admissible (incl. sub_S) + 8 controls
    ef = ev["eft"]
    assert ef["c_hpsi_chirality_exact"] is True
    assert len(ef["live_scores"]) == 36
    assert len(ef["live_scores_2x"]) == 36
    assert len(ef["controls"]) == 8
    sub_s_rows = [r for r in ef["live_scores"] if r["rung"] == "sub_S"]
    assert len(sub_s_rows) == 4
    assert all(math.isclose(r["scale_GeV"], 5.0e7, rel_tol=1e-12) for r in sub_s_rows)
    assert all(r["status"] == "ADMISSIBLE" for r in ef["live_scores"] + ef["live_scores_2x"])

    # Schema v3 ToE Parameter Card (zero nulls, Horizon/5pt pillar continuity)
    card = json.loads((RESULTS / "toe_parameter_card.json").read_text())
    assert reproduce._find_nulls(card) == []
    assert card["schema"] == 3
    assert card["verdict"] == "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE"
    hp = card["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
    assert hp["primary_pr"] == 96 and hp["cross_family_audit_pr"] == 98


def test_lean_audit_and_hygiene_clean():
    audit = json.loads((RESULTS / "lean_audit.json").read_text())
    assert audit["version"] == "4.36.0"
    assert audit["imports"] == 0
    assert audit["sorry"] == 0
    assert audit["warnings"] == 0
    assert audit["kill_rate"] == 1.0
    assert audit["mutations_killed"] == audit["theorems"] == 46
    hygiene = reproduce._scan_hygiene()
    assert not any(hygiene.values()), f"Hygiene violation: {hygiene}"


def test_reproduce_fast_check_passes():
    summary = reproduce.check(run_lean=False)
    assert summary["ok"] is True
    assert summary["verdict"] == "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE"
    assert summary["card_null_fields"] == 0
    assert summary["hygiene_hits"] == 0
