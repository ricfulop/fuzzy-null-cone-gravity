"""Comprehensive physics, copositivity, reheating, kinetics, EFT, Lean, and custody tests (Wave 51 Track 6, R3)."""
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


def test_five_field_copositivity_rejects_audit_counterexample_and_bounds_exact_V4():
    # Audit counterexample: all 5 diagonals > 0, yet lHS = -7e-4 makes V4 unbounded below
    bad_diag = [0.0143, 5.0e-7, 0.1, 0.05, 0.05]
    bad_portals = {k: 0.0 for k in cop.PORTAL_KEYS}
    bad_portals["H_S"] = -7.0e-4
    cert_bad = verdict.check_five_field_copositivity(bad_diag, bad_portals)
    assert cert_bad["copositive"] is False
    assert cert_bad["sylvester_ok"] is False

    # Construct an explicit 67-state UV quartic vector and verify exact V4 >= copositive lower bound on S^14
    x = np.zeros(tr.NSTATE, dtype=float)
    x[tr.IX["lH"]] = 0.025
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
    diag5 = cert["diag5_raw"]
    portals10 = cert["portals10_raw"]
    assert cert["copositive"] is True
    rng = np.random.default_rng(2026)
    vecs = rng.normal(size=(2500, 15))
    vecs /= np.linalg.norm(vecs, axis=1, keepdims=True)
    for v in vecs:
        v4 = cop.evaluate_exact_quartic_V4(x, v)
        r = np.array([
            0.5 * np.dot(v[0:4], v[0:4]),
            0.5 * v[4] * v[4],
            0.5 * np.dot(v[5:7], v[5:7]),
            0.5 * np.dot(v[7:11], v[7:11]),
            0.5 * np.dot(v[11:15], v[11:15]),
        ])
        lb = sum(diag5[i] * r[i] * r[i] for i in range(5))
        for i, j, key in verdict.PAIR_INDEX:
            lb += portals10[key] * r[i] * r[j]
        assert v4 >= lb - 1e-14
        assert v4 > 0.0


def test_exact_qi_ward_identities_and_crossing_average_factor_of_two():
    checks = eft.verify_exact_ward_and_moments()
    assert set(checks) == set(model.GATE["required_ward_checks"])
    assert all(checks.values()), f"Ward/amplitude check failed: {checks}"

    conv = eft.derive_crossing_average_moments()
    assert conv["summed_forward_moment_over_crossing_avg"] == 2
    assert conv["c_R2F2_summed_over_avg"] == 2
    assert conv["c_hpsi_summed_over_avg"] == 2
    assert math.isclose(conv["c_R2F2_scalar_summed"], 2.0 * conv["c_R2F2_scalar_crossing_avg"], rel_tol=1e-9)
    assert math.isclose(conv["c_R2F2_dirac_summed"], 2.0 * conv["c_R2F2_dirac_crossing_avg"], rel_tol=1e-9)
    assert math.isclose(conv["c_hpsi_heavy_scalar_summed"], 2.0 * conv["c_hpsi_heavy_scalar_crossing_avg"], rel_tol=1e-9)
    assert math.isclose(conv["c_hpsi_heavy_vl_summed"], 2.0 * conv["c_hpsi_heavy_vl_crossing_avg"], rel_tol=1e-9)


def test_fcnc_5x5_svd_is_finite_and_safe():
    res = decay._fcnc_5x5_svd(6.086e8, 2.434e9, 1e-7)
    assert 0.0 <= res["fcnc_ratio"] < 1e-10
    assert len(res["channel_ratios"]) == 5


def test_assembled_r3_evidence_resolves_all_5_audit_findings():
    ev = json.loads((RESULTS / "evidence.json").read_text())
    vr = verdict.reduce(ev)
    assert vr["verdict"] == "UNIFIED_DESERT_COSMO_R3_FULL_CLOSURE"
    assert vr["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert vr["box_pass_counts"] == {2: 125, 3: 343}
    assert vr["degenerate_rQD1_pass_count"] == 18

    # Finding 1: Full 5-field all-scale copositivity across all 343 box rows + honest 18/27 r_QD=1 control
    b3 = ev["rge"]["box_summaries"]["3"]
    assert all(v > 0.0 for v in b3["min_diagonals_5_global"].values())
    assert b3["min_copositivity_margin_global"] > 0.0
    assert b3["min_gershgorin_ratio_global"] > 0.9999
    assert b3["min_sylvester_minor_global"] > 0.0
    deg_sum = ev["rge"]["degenerate_rQD1_summary"]
    assert deg_sum["passed_fixed_proton_floor"] == 18
    assert deg_sum["failed_fixed_proton_floor"] == 9
    assert deg_sum["central_M_U_GeV"] > model.GATE["MU_floor_GeV"]
    assert deg_sum["M_U_min_GeV"] < model.GATE["MU_floor_GeV"]

    # Finding 2: Self-consistent finite-T reheating (no unblocked 1->2 width) + distinct inflation cutoffs
    rh = ev["cosmology"]["reheating"]
    assert rh["two_mH_over_MS_at_Treh"] > 1e5
    assert rh["on_shell_1to2_blocked_at_Treh"] is True
    assert rh["on_shell_1to2_rate_at_Treh_GeV"] == 0.0
    assert not math.isclose(rh["T_reh_GeV"], rh["T_reh_naive_vacuum_1to2_GeV"], rel_tol=0.1)
    assert rh["T_reh_GeV"] > model.P["M_Phi1"]
    assert rh["seed_independence_rel_diff_1e12_vs_1e18"] < 1e-6
    ms_map = {row["M_S_GeV"]: row for row in rh["M_S_scan"]}
    assert ms_map[1.0e7]["higgs_3sigma_stable"] is True
    assert ms_map[5.0e8]["higgs_3sigma_stable"] is False
    assert ms_map[1.0e9]["higgs_3sigma_stable"] is False

    inf = ev["cosmology"]["inflation"]
    assert math.isclose(inf["Lambda_uni_vac_GeV"], model.MP / model.P["xi_S"], rel_tol=1e-6)
    assert inf["Lambda_uni_bg_GeV"] > 1e20
    assert inf["s_star_MP"] > 1.0

    # Finding 3: Single canonical CP phase + massive g*_s + Phi_1 gauge thermalization + 1- & 3-gen Delta N_eff
    kin = ev["kinetics"]
    assert kin["equilibrium_Phi1"]["sin_delta"] == kin["empty_Phi1"]["sin_delta"] == kin["canonical_sin_delta"]
    assert kin["max_planck_sigma_offset"] < 0.05
    assert kin["gstar_s_reheat"] > 180.0
    assert kin["phi1_gauge_relaxation_over_H"] > 100.0
    assert 0.0 < kin["Delta_N_eff_1gen_active"] < kin["Delta_N_eff_3gen_distributed"] < kin["Delta_N_eff_3gen_full_FD"] <= 0.17
    assert kin["m_beta_beta"] == 0.0

    # Finding 4: Flavor-exact c_hpsi (Phi_{1,2} -> top == 0), 2x convention live check, and sub_S rung
    ef = ev["eft"]
    assert ef["probe_fermion_flavor"] == "top_gen3"
    assert ef["phi_quark_yukawa_flavor"] == "charm_gen2"
    chpsi_terms = {t["field"]: t["shift"] for t in ef["matching"]["c_hpsi"]["mass_terms"]}
    assert chpsi_terms["Phi1"] == 0.0 and chpsi_terms["Phi2"] == 0.0
    assert ef["companion_diagnostics"]["c_hpsi_charm_probe_GeV_m8"]["shift"] > 0.0
    assert ef["crossing_average_convention"]["unaveraged_2x_live_gate_all_admissible"] is True
    assert len(ef["live_scores"]) == 36
    sub_s_rows = [r for r in ef["live_scores"] if r["rung"] == "sub_S"]
    assert len(sub_s_rows) == 4
    assert all(r["scale_GeV"] < model.MS and "S" in {m["field"] for m in r["integrated_masses"]} for r in sub_s_rows)
    assert all(r["status"] == "ADMISSIBLE" for r in sub_s_rows)

    # Zero-null Schema v2 ToE parameter card
    card = json.loads((RESULTS / "toe_parameter_card.json").read_text())
    assert reproduce._find_nulls(card) == []
    assert card["schema"] == 2
    assert card["verdict"] == "UNIFIED_DESERT_COSMO_R3_FULL_CLOSURE"


def test_lean_audit_and_hygiene_clean():
    audit = json.loads((RESULTS / "lean_audit.json").read_text())
    assert audit["version"] == "4.36.0"
    assert audit["imports"] == 0
    assert audit["sorry"] == 0
    assert audit["warnings"] == 0
    assert audit["kill_rate"] == 1.0
    assert audit["mutations_killed"] == audit["theorems"] == 29
    hygiene = reproduce._scan_hygiene()
    assert not any(hygiene.values()), f"Hygiene violation: {hygiene}"


def test_reproduce_fast_check_passes():
    summary = reproduce.check(run_lean=False)
    assert summary["ok"] is True
    assert summary["verdict"] == "UNIFIED_DESERT_COSMO_R3_FULL_CLOSURE"
    assert summary["degenerate_rQD1_pass_count"] == 18
    assert summary["card_null_fields"] == 0
    assert summary["hygiene_hits"] == 0
