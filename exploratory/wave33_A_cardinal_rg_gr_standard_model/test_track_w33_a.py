"""End-to-end verification test suite for Wave 33 Track W33-A."""

from __future__ import annotations

import json
from pathlib import Path

from reproduce import (
    TASK0_PINNED_SHA256,
    TRACK_DIR,
    scan_hygiene,
    verify_git_and_task0,
)
from verdict import VERDICT_SCOPED_OBSTRUCTION, assert_strict_json_value, load_design_gate


def _load(rel: str) -> dict:
    p = TRACK_DIR / rel
    assert p.exists(), f"Missing artifact: {rel}"
    data = json.loads(p.read_text(encoding="utf-8"))
    assert_strict_json_value(data, rel)
    return data


def test_task0_immutability_and_git_quarantine() -> None:
    gate = load_design_gate(TRACK_DIR / "design_gate.json")
    prov = verify_git_and_task0(gate)
    assert prov["baseline_is_ancestor"] is True
    assert prov["quarantine_clean"] is True
    for commit in gate["quarantined_commits"]:
        assert prov["quarantined_commit_exit_codes"][commit] == 1
    assert prov["task0_diff_bytes"] == 0
    assert prov["task0_freeze_verified"] is True
    for fname in TASK0_PINNED_SHA256:
        assert prov["task0_sha256_matches"][fname] is True


def test_pillar1_sm_fermion_dominance_and_repairs() -> None:
    p1 = _load("results/pillar1_results.json")
    assert p1["execution_ok"] is True
    assert p1["mpmath_dps"] >= 100
    assert all(p1["checks"].values())
    assert p1["sm_3gen_threshold_audit"]["dof_counts"]["delta_45weyl_with_graviton"] == -60
    assert p1["sm_3gen_threshold_audit"]["dof_counts"]["delta_48weyl_with_graviton"] == -66
    assert p1["sympy_algebra"]["eq3_factor_of_3_erratum_detected"] is True
    assert p1["sympy_algebra"]["eq49_matches_eq47_exact"] is True
    assert p1["constructive_repairs"]["R1b_fermion_dominated_neg_lambda_bare"]["entropy_strictly_concave"] is True
    assert p1["constructive_repairs"]["R3_bosonic_dark_sector"]["max_thermal_bosons_dNeff_le_0p17"] == 6
    assert p1["constructive_repairs"]["R3_bosonic_dark_sector"]["R3_light_cold_repairs_pillar1_completely"] is True


def test_pillar2_collider_higgs_vise() -> None:
    p2 = _load("results/pillar2_results.json")
    assert p2["execution_ok"] is True
    assert p2["mpmath_dps"] >= 100
    assert all(p2["checks"].values())
    assert p2["vise_scan"]["simultaneous_pass_count"] == 0
    lhc = p2["vise_scan"]["lhc_14TeV_summary"]
    assert lhc["log10_N_over_SGH_obs"] > 60.5
    assert float(lhc["dMH2_veltman_over_mH2"]) > 600.0
    gut = p2["vise_scan"]["super_gut_1e16GeV_summary"]
    assert gut["log10_N_over_SGH_obs"] > 108.0
    assert gut["log10_dMH2_veltman_over_mH2"] > 26.0


def test_pillar3_phase_transitions_and_2loop() -> None:
    p3 = _load("results/pillar3_results.json")
    assert p3["execution_ok"] is True
    assert p3["mpmath_dps"] >= 100
    assert all(p3["checks"].values())
    assert p3["phase_transition_audit"]["branchA_fixed_N_SGH_obs"]["r1b_EW_125p25_overshoot_dex"] > 26.0
    assert p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]["branchB_genuinely_suppresses_ew_qcd_latent_heat"] is True
    assert p3["phase_transition_audit"]["branchB_fixed_N_14TeV"]["qcd_confinement_dof_jump"] == 23
    assert p3["two_loop_stability_audit"]["branchA_onshell_Higgs_outside_momentum_ball"] is True
    assert float(p3["two_loop_stability_audit"]["two_loop_higgs_dMH2_over_mH2"]["BranchB_14TeV"]) > 700.0


def test_pillar4_cosmo_desi_and_wave25_link1() -> None:
    p4 = _load("results/pillar4_results.json")
    assert p4["execution_ok"] is True
    assert p4["mpmath_dps"] >= 100
    assert all(p4["checks"].values())
    assert p4["fixed_N_cosmic_history"]["fixed_N_kills_high_scale_inflation"] is True
    assert p4["wave25_link1_calibration"]["all_pins_verified"] is True
    assert p4["wave25_link1_calibration"]["cardinal_ir_link1_calibration"]["link1_full_pass_granted"] is False
    models = {m["model"]: m for m in p4["dynamical_N_ckn_desi_cmb_bbn_ct"]["nuckn_models"]}
    assert models["LCDM_Planck18"]["R_CMB_tension_sigma"] < 0.5
    assert models["nuCKN_DESI_DR2_DESY5"]["R_CMB_tension_sigma"] > 50.0
    assert models["nuCKN_DESI_DR2_Pantheon"]["R_CMB_tension_sigma"] > 30.0
    assert models["nuCKN_DESI_DR2_DESY5"]["Delta_Neff_BBN"] > 0.30


def test_crosscheck_lean_figures_and_handoff() -> None:
    xc = _load("results/crosscheck_results.json")
    assert xc["passed"] is True
    assert xc["ast_zero_local_imports"] is True
    assert xc["checks_passed"] == xc["checks_total"] >= 20
    assert xc["max_rel_err"] < 1e-12

    lean = _load("results/lean_status.json")
    assert lean["build_ok"] is True
    assert lean["pure_init_no_mathlib"] is True
    assert lean["warnings"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert lean["classical_choice_used"] is False
    assert lean["theorem_count"] == 20
    assert lean["mutations_rejected"] == lean["mutations_total"] == 10
    assert lean["mutations_escaped"] == 0

    figs = _load("results/figure_font_audit.json")
    assert figs["figure_count"] >= 2
    assert figs["all_png_ge_300dpi"] is True
    assert figs["all_pdf_arial_only"] is True

    handoff = _load("wave33_A_handoff.json")
    assert handoff["frozen_verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert handoff["verdict_details"]["integrity_passed"] is True
    assert handoff["verdict_details"]["constructive_repairs_tested"] == 6
    assert handoff["verdict_details"]["viable_candidates"] == []
    assert handoff["link1_full_pass_granted"] is False
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_day0_pass_claimed"] is False
    assert handoff["gate_5_credit"] == "OPEN"
    assert handoff["fabricated_proxy_spectrum_used"] is False
    assert handoff["w26_1_ab0ae252_dependency_used"] is False
    assert handoff["remote_cloud_spend_usd"] == 0
    assert handoff["tracked_cloud_runs"] == 0

    iface = _load("interface_spec.json")
    assert iface["frozen_verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert iface["viable_survivors_count"] == 0
    assert len(iface["candidate_summary"]) == 7
    assert len(iface["requirements_for_W33B_W33C_to_break_vise"]) >= 4


def test_zero_banned_tokens_and_zero_home_leaks() -> None:
    hyg = scan_hygiene(TRACK_DIR)
    assert hyg["banned_token_hits"] == 0, hyg["banned_token_files"]
    assert hyg["home_path_leak_hits"] == 0, hyg["home_path_leak_files"]
    assert hyg["strict_rfc8259_json"] is True, hyg["json_errors"]
