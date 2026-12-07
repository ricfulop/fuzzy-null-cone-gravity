"""Comprehensive verification and hygiene tests for Wave 34 Track W34-A pipeline."""

from __future__ import annotations

import json
import math
from pathlib import Path

from reproduce import ARTIFACT_DIR, DETERMINISTIC_JSON_FILES, RESULTS_DIR, TRACK_DIR, verify_hygiene_and_governance
from verdict import VERDICT_OBSTRUCTION, evaluate_verdict, load_design_gate


def _load_json(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    obj = json.loads(text)
    json.dumps(obj, allow_nan=False)
    return obj


def test_results_and_verdict_consistency() -> None:
    res = _load_json(RESULTS_DIR / "wave34_A_results.json")
    verdict_disk = _load_json(RESULTS_DIR / "verdict.json")
    gate = load_design_gate()
    re_eval = evaluate_verdict(res["evidence"], gate)
    assert re_eval == verdict_disk
    assert verdict_disk["verdict"] == VERDICT_OBSTRUCTION
    assert verdict_disk["survivors_count"] == 0
    assert verdict_disk["errors"] == []


def test_pillar1_compression_screening_tradeoff() -> None:
    res = _load_json(RESULTS_DIR / "wave34_A_results.json")
    p1 = res["pillar1"]
    assert p1["mpmath_dps"] >= 100
    assert p1["sympy_proofs"]["all_sympy_proofs_exact"] is True
    assert p1["matrix_cauchy_interlacing"]["cauchy_interlacing_verified"] is True
    assert p1["matrix_cauchy_interlacing"]["global_trace_collapsed_despite_local_isometry"] is True
    assert p1["decoupled_architectures_tested"] >= 4
    br_a = p1["exact_structural_thresholds"]["branch_a_reference"]
    assert 26.7 < br_a["ew_overshoot_dex"] < 26.8
    assert 21.3 < br_a["qcd_overshoot_dex"] < 21.4
    assert float(p1["exact_structural_thresholds"]["eta_RG_crit_ew_100pct_R1b"]) > 1e53


def test_pillar2_dynamical_Nt_cosmology() -> None:
    res = _load_json(RESULTS_DIR / "wave34_A_results.json")
    p2 = res["pillar2"]
    assert p2["dynamical_Nt_laws_tested"] >= 4
    # Flat LCDM Planck 2018 calibration
    lcdm = p2["controls"]["LCDM_Planck2018"]
    assert abs(lcdm["cmb"]["R_CMB"] - 1.7496) < 0.001
    assert lcdm["cmb"]["R_CMB_sigma_abs"] < 0.2
    # DESI DR2 calibration matches 2503.14738v3 hr_d = 101.54 +/- 0.73 Mpc
    lcdm_desi = p2["controls"]["LCDM_DESI_DR2_fit"]
    assert abs(lcdm_desi["desi_dr2_bao"]["best_fit_hrd_Mpc"] - 101.54) < 0.1
    # Genuine kinematic passes exist across D1, D2a, D2b, D3
    assert p2["cosmo_kinematic_only_pass_count"] >= 6
    # Zero simultaneous holographic no-pretuning EWSB-safe survivors
    assert p2["full_pillar2_simultaneous_pass_count"] == 0
    # Forward GSL ODE matches analytical antiderivative to < 1e-9
    for row in p2["law_D3_gsl_horizon_step"]["z_step_sweep"]:
        assert row["gsl_monotonic_dN_dt_ge_0"] is True
        assert row["ode_vs_analytic_N_rel_err"] < 1e-9
        assert row["bekenstein_hawking_k1_allows_phantom_crossing"] is False


def test_pillar3_local_vs_global_higgs_theorem() -> None:
    res = _load_json(RESULTS_DIR / "wave34_A_results.json")
    p3 = res["pillar3"]
    assert p3["sympy_proofs"]["all_sympy_proofs_exact"] is True
    assert p3["compton_box_hierarchy"]["no_gravitational_compression_in_compton_box_at_14TeV"] is True
    bd = p3["blinov_draper_disjointness_theorem"]
    assert bd["intervals_strictly_disjoint"] is True
    assert bd["higgs_naturalness_n_max_with_uv_tail"] < 1.03
    assert bd["disjoint_gap_4_over_3_minus_n_max"] > 0.30
    assert bd["n2_CKN_full_with_3_2_tail_dMH2_over_mH2"] > 7.5e15
    assert p3["optical_theorem_ward_bounds"]["excluded_by_LHC_unitarity_and_ttbar_spectra"] is True


def test_pillar4_audited_wave25_and_interface() -> None:
    res = _load_json(RESULTS_DIR / "wave34_A_results.json")
    p4 = res["pillar4"]
    assert p4["all_7_pins_verified"] is True
    assert p4["a5_global_verdict"] == "LINK1-CONDITIONAL"
    assert p4["a5_link1_full_pass_granted"] is False
    assert p4["negative_controls"]["rejected_count"] == 3
    assert p4["ir_clearance"]["decoupled_clears_electron_QED_floor"] is True
    assert math.isfinite(p4["ir_clearance"]["W34A_decoupled_14TeV_log10_over_me"])

    iface = _load_json(RESULTS_DIR / "w34a_interface.json")
    assert iface["frozen_verdict"] == VERDICT_OBSTRUCTION
    assert iface["downstream_consumers"] == ["W34-B", "W34-C"]
    gov = iface["governance_flags"]
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["link1_full_pass_granted"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate_5_credit"] == "OPEN"
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0


def test_crosscheck_lean_and_figures_certificates() -> None:
    cc = _load_json(RESULTS_DIR / "crosscheck_results.json")
    assert cc["passed"] is True
    assert cc["ast_zero_local_imports"] is True
    assert cc["checks_passed"] == cc["checks_total"] == 24
    assert cc["max_rel_err"] < 1e-12

    ln = _load_json(RESULTS_DIR / "lean_status.json")
    assert ln["passed"] is True
    assert ln["pure_init_zero_imports"] is True
    assert ln["warning_count"] == 0
    assert ln["sorry_count"] == 0
    assert ln["native_decide_count"] == 0
    assert ln["classical_choice_used"] is False
    assert ln["theorem_count"] == 20
    assert ln["live_mutations_rejected"] == 10
    assert ln["live_mutations_escaped"] == 0

    fa = _load_json(RESULTS_DIR / "figure_audit.json")
    assert fa["all_figures_ok"] is True
    assert len(fa["figures"]) >= 2
    for fig in fa["figures"].values():
        assert fig["arial_only"] is True
        assert fig["dpi_ok"] is True


def test_hygiene_task0_quarantine_and_artifact_manifest() -> None:
    hyg = verify_hygiene_and_governance()
    assert hyg["all_hygiene_ok"] is True
    assert hyg["task0_4of4_sha256_ok"] is True
    assert hyg["task0_zero_byte_diff"] is True
    assert hyg["quarantine_all_exit_1"] is True
    assert hyg["banned_token_hits"] == []
    assert hyg["home_path_hits"] == []

    # Verify published artifact directory has all expected files and sha256.json
    assert (ARTIFACT_DIR / "report.md").is_file()
    manifest = _load_json(ARTIFACT_DIR / "sha256.json")
    assert "report.md" in manifest
    for fname in DETERMINISTIC_JSON_FILES:
        assert fname in manifest
        assert (ARTIFACT_DIR / fname).is_file()
    assert (TRACK_DIR / "lean" / "Wave34TrackA.lean").is_file()
