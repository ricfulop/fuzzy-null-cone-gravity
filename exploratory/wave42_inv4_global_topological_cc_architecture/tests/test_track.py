"""End-to-end verification tests for Wave 42 Invention Track INV-4 (W42-INV4)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from common import ARTIFACTS_DIR, REPO_ROOT, RESULTS_DIR, TRACK_DIR, verify_pinned_wave25_files
import reproduce as R
import verdict as V

BANNED_HARNESS_TOKENS = (
    "orx",
    "openresearch",
    "antigravity",
    "poteto",
    "claude",
    "gemini",
    "openai",
    "anthropic",
    "mcp_",
)


def _load_json(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def test_task0_immutability_and_quarantine() -> None:
    digests = R._verify_task0_immutability()
    assert len(digests) == 4
    fv = _load_json("final_verdict.json")
    assert fv["task0_sha256"] == digests
    q = fv["governance"]["quarantine_exit_codes"]
    assert set(q.keys()) == set(V.QUARANTINED_COMMITS)
    assert all(rc == 1 for rc in q.values())


def test_wave25_pins_and_link4_bao_replay() -> None:
    pins = verify_pinned_wave25_files()
    assert pins["all_verified"] is True
    assert pins["count_verified"] == 11
    p3 = _load_json("p3_4c_results.json")
    assert p3["desi_dr2_lcdm_replay"]["abs_diff_vs_pinned_g2a"] < 1e-12
    assert p3["desi_dr2_lcdm_replay"]["inside_95_cl"] is True
    assert p3["hde_hubble_horizon_link4_thermal"]["status"] == "EXCLUDED"
    assert p3["hde_hubble_horizon_link4_thermal"]["dneff_bbn"] > 13.0


def test_pillar1_4a_future_boundary_physics_and_non_circularity() -> None:
    p1 = _load_json("p1_4a_results.json")
    flrw = p1["4A1_flrw"]
    assert flrw["ew_crunch_eliminated"] is True
    assert flrw["qcd_crunch_eliminated"] is True
    assert abs(flrw["causal_pre_ew_ads_crunch_s"] - 4.0e-10) < 1e-12
    assert abs(flrw["causal_pre_qcd_ads_crunch_s"] - 1.09e-4) < 1e-6
    assert flrw["future_ds_S_hor_rel_err"] < 1e-10
    assert 13.5 < flrw["t_0_Gyr"] < 14.1

    pert = p1["4A1_perturbations"]
    assert pert["max_cmb_scalar_rel_diff_vs_gr"] < 1e-12
    assert pert["max_cmb_tensor_rel_diff_vs_gr"] < 1e-12
    assert pert["ppn_gamma_minus_1"] == 0.0
    assert pert["gw_cT_minus_1"] == 0.0
    assert pert["lee_2020_yukawa_alpha"] == 0.0

    rnc = p1["4A1_retrocausality_and_non_circularity"]
    assert rnc["symbolic_elasticity"] == "-1"
    assert rnc["elasticity_max_abs_dev_from_minus_1"] < 1e-70
    assert rnc["ablation_all_trials_solvable"] is True
    assert rnc["lambda_free_lock_reproduces_obs"] is False
    assert rnc["retrocausal_sm_higgs_future_transition_overshoot_dex"] > 85.0
    assert rnc["eternal_ds_survival_probability"] == 0.0


def test_pillar2_4b_lorentzian_uqsl2_and_2d_measure() -> None:
    p2 = _load_json("p2_4b_results.json")
    b1 = p2["4B1_lorentzian_picard_lefschetz"]
    assert b1["lorentzian_poly_strictly_uv_runaway"] is True
    assert b1["lorentzian_exp_strictly_uv_runaway"] is True
    assert b1["flt_all_modes_inverse_gaussian_unstable"] is True
    assert b1["euclidean_hawking_0p1_vs_obs_log10_bias"] > 1.2e123

    b2 = p2["4B2_uqsl2_discrete_measures"]
    assert b2["peaks"]["turaev_viro_gamma3"]["is_uv_boundary_runaway"] is True
    assert b2["peaks"]["uniform_k_gamma1"]["is_ir_boundary_runaway"] is True
    assert b2["peaks"]["flat_rho_total_entropy"]["dex_offset_from_obs"] > 85.0
    assert b2["peaks"]["flat_rho_generalized_entropy"]["is_flat_no_peak"] is True
    assert b2["peaks"]["tuned_gamma_5_3"]["dex_offset_from_obs"] > 9.0

    b3 = p2["4B3_2d_reheat_causal_diamond"]
    assert b3["total_grid_points"] == 2623
    assert b3["total_entropy_near_peak_in_hot_bb_small_lambda"] == 0
    assert b3["total_entropy_uv_dominance_over_obs_dex"] > 30.0


def test_independent_crosscheck_and_pure_init_lean() -> None:
    xc = _load_json("crosscheck_independent.json")
    assert xc["all_passed"] is True
    assert xc["passed_count"] == xc["total_count"] >= 25
    assert xc["ast_audit"]["ast_zero_local_imports"] is True
    assert xc["max_rel_err_all"] < 1e-12

    ln = _load_json("lean_verification.json")
    assert ln["p4_lean_nogo_verified"] is True
    assert ln["pure_init_zero_imports"] is True
    assert ln["warnings_count"] == 0
    assert ln["classical_choice_count"] == 0
    assert ln["theorem_count"] == 18
    assert ln["mutations_killed"] == 12
    assert ln["mutations_total"] == 12


def test_figures_arial_only_and_final_verdict() -> None:
    fa = _load_json("figure_audit.json")
    assert fa["figures_count"] == 2
    assert fa["all_arial_embedded"] is True
    assert fa["dpi"] == 300

    fv = _load_json("final_verdict.json")
    assert fv["verdict"] == "GLOBAL_CC_NOGO_PROVED"
    assert fv["constructive_count"] == 0
    assert fv["conditional_count"] == 0
    assert fv["closed_count"] == 7
    assert fv["governance"]["remote_cloud_spend_usd"] == 0
    assert fv["governance"]["tracked_cloud_runs"] == 0
    assert fv["governance"]["distinct_paper1_paper2_regulators_preserved"] is True


def test_report_hygiene_and_byte_identical_mirror() -> None:
    report_path = TRACK_DIR / "report.md"
    assert report_path.exists()
    text_lower = report_path.read_text(encoding="utf-8").lower()
    for tok in BANNED_HARNESS_TOKENS:
        assert tok not in text_lower, f"Banned token {tok!r} found in report.md"
    assert "ab0ae252" not in text_lower or "refuted" in text_lower

    assert ARTIFACTS_DIR.exists()
    proc = subprocess.run(
        ["diff", "-r", str(TRACK_DIR), str(ARTIFACTS_DIR)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0 and proc.stdout == "", f"Mirror drift:\n{proc.stdout}"
