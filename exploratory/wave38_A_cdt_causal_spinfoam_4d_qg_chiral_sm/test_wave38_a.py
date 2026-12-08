"""Comprehensive pytest suite (warning-as-error) for Wave 38 Track W38-A."""

from __future__ import annotations

import json
import pathlib
import re
import subprocess

import crosscheck_independent as xc_mod
import lean_verify as lean_mod
import make_figures as fig_mod
import pillar1_cdt_4d_qg_sm48 as p1_mod
import pillar2_causal_lorentzian_spinfoam as p2_mod
import pillar3_w35c2_uv_host_gate as p3_mod
import pillar4_wave25_link1_and_verdict as p4_mod
import verdict as frozen_verdict

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave38-A-cdt-causal-spinfoam-4d-qg-chiral-sm-2026-12-07"
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"

TASK0_COMMIT_SHA = "32efbc158925a8331f439044671c441aaf1f5889"
BANNED_TOKEN_RE = re.compile(r"o" + r"r" + r"x", re.IGNORECASE)
HOME_PREFIX = "/Us" + "ers/"


def test_pillar1_cdt_exact_minisuperspace_spectral_and_obstructions() -> None:
    p1 = json.loads((RESULTS_DIR / "p1_cdt_results.json").read_text(encoding="utf-8"))
    assert p1["p1_cdt_minisuperspace_and_flow_reproduced"] is True
    assert p1["p1_cdt_48w_uv_host_viable"] is False
    assert p1["p1_cdt_obstructed"] is True

    ms = p1["minisuperspace_exact"]
    assert ms["delta0_omega0_8over3_abs_err"] < 1e-75
    assert ms["euler_lagrange_checks"]["round_S4_omega0"]["max_euler_lagrange_abs_err"] < 1e-75
    assert ms["euler_lagrange_checks"]["round_S4_omega0"]["normalization_abs_err"] < 1e-75
    assert ms["euler_lagrange_checks"]["round_S4_omega0"]["on_shell_action_abs_err"] < 1e-75
    assert ms["continuum_s4_matching"]["gibbons_hawking_3pi_identity_abs_err"] < 1e-75
    assert abs(ms["continuum_s4_matching"]["paper_2408_eq23_denom_4_over_sqrt6"] - 1.63299316) < 1e-6

    cov = p1["fluctuation_covariance"]
    assert cov["propagating_spin2_graviton_confirmed"] is False
    scaled_vals = [row["scaled_rel_fluct_N4_quarter"] for row in cov["volume_scaling"]]
    assert all(0.70 < v < 0.78 for v in scaled_vals)
    assert all(row["positive_mode_count"] == row["total_nonzero_modes"] for row in cov["volume_scaling"])

    spec = p1["spectral_dimension"]
    assert spec["max_return_prob_ode_abs_err"] < 1e-75
    assert 1.80 < spec["D_S_sigma_to_0_exact_from_fit"] < 1.82

    uv = p1["cdt_frg_continuum_audit"]["ac_ds_scaling_fits"]
    assert uv["N4_41_eq57"]["at_time_collapse_margin"] == 0.0
    assert uv["average_eq51"]["z_sigma_eta_t_below_0p25"] < 1.0
    assert uv["average_eq51"]["meets_5sigma_uv_proof"] is False

    fol = p1["foliation_liv_chiral_sm_cc_audit"]
    assert fol["radiative_liv_percolation_grqc_0403053"]["exponential_exp_minus_x"]["fine_tuning_dex_vs_lhaaso"] > 14.0
    assert fol["chiral_sm48_triangulation_audit"]["spatial_3d_net_chirality"] == 0
    assert fol["chiral_sm48_triangulation_audit"]["euclidean_4d_net_chirality"] == 0
    assert fol["kappa4_cc_finetuning_audit"]["ew_overshoot_dex_w37b_ref"] > 54.6
    assert fol["kappa4_cc_finetuning_audit"]["qcd_overshoot_dex_w37b_ref"] > 43.7


def test_pillar2_causal_spinfoam_toller_rigidity_and_flatness() -> None:
    p2 = json.loads((RESULTS_DIR / "p2_spinfoam_results.json").read_text(encoding="utf-8"))
    assert p2["p2_spinfoam_toller_and_flatness_reproduced"] is True
    assert p2["p2_spinfoam_48w_uv_host_viable"] is False
    assert p2["p2_spinfoam_obstructed"] is True

    tol = p2["toller_t_matrix_verification"]
    assert tol["max_additive_identity_abs_err"] < 1e-75
    assert tol["max_toller_pole_cancellation_err"] < 1e-55
    assert all(row["abs_res_t_plus"] > 0.05 for row in tol["toller_pole_checks"])
    assert tol["barrett_crane_livine_oriti_max_err"] < 1e-75
    assert tol["single_exponential_phase_velocity_checks"][-1]["t_plus_rel_err_to_plus_rho"] < 1e-5

    rig = p2["four_simplex_causal_rigidity"]
    comb = rig["combinatorics_4simplex"]
    assert comb["total_wedge_configs"] == 1024
    assert comb["causal_configs"] == 16
    assert comb["cocausal_configs"] == 16
    assert comb["noncausal_configs"] == 992
    assert comb["causal_class_counts"] == {"0_5": 1, "1_4": 5, "2_3": 10}
    assert comb["causal_triangle_parity_all_plus1"] is True
    assert comb["cocausal_triangle_parity_all_minus1"] is True
    assert comb["causal_cocausal_disjoint"] is True
    assert rig["explicit_simplex_1_to_4"]["single_exponential_selected_uniquely"] is True
    assert rig["explicit_simplex_2_to_3"]["single_exponential_selected_uniquely"] is True
    assert rig["explicit_simplex_1_to_4"]["closure_norm_abs_err"] < 1e-75
    assert rig["explicit_simplex_2_to_3"]["closure_norm_abs_err"] < 1e-75
    assert rig["feynman_ieps_sum_rule_abs_err"] < 1e-75

    aud = p2["flatness_propagator_melon_sm48_audit"]
    assert all(r["rel_err"] < 0.02 for r in aud["flatness_problem_audit"]["delta3_table_x_replay_gamma_0p1"])
    assert aud["flatness_problem_audit"]["solar_horizon_min_4simplices_log10"] > 48.0
    assert aud["propagator_and_melon_audit"]["riello_1302_1781_deg_rank_drop"] == -8
    assert aud["propagator_and_melon_audit"]["riello_1302_1781_deg_power_enhancement"] == 1
    assert aud["area_gap_boost_chiral_sm_cc_audit"]["log10_dS_horizon_area_quanta"] > 122.0
    assert aud["area_gap_boost_chiral_sm_cc_audit"]["barnett_smolin_1507_01232_lqg_fermion_doubling"] is True


def test_pillar3_w35c2_uv_host_gate_and_pillar4_wave25_replay() -> None:
    p3 = json.loads((RESULTS_DIR / "p3_w35c2_host_gate.json").read_text(encoding="utf-8"))
    assert p3["p3_w35c2_four_criteria_host_found"] is False
    assert p3["p3_w35c2_both_discrete_models_obstructed"] is True
    assert p3["sm48_exact_invariants"]["c_weyl_exact"] == "73/30"
    assert p3["sm48_exact_invariants"]["a_euler_exact"] == "253/90"
    assert p3["sm48_exact_invariants"]["str_a0_exact"] == -68
    assert p3["cdt_w35c2_scorecard"]["criteria_passed"] == 0
    assert p3["causal_spinfoam_w35c2_scorecard"]["criteria_passed"] == 0

    p4 = p4_mod.run_pillar4_and_verdict(write_output=False)
    l1 = p4["wave25_link1_replay"]
    assert l1["all_5_of_5_sha256_verified"] is True
    assert l1["all_3_schemes_exact_fraction_verified"] is True
    assert l1["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert l1["erratum60_status"]["link1_full_pass_granted"] is False
    assert l1["a5_c4_mutations_killed"] == "30/30"
    assert all(rc == 1 for rc in p4["quarantine_ancestor_exit_codes"].values())
    assert set(p4["quarantine_ancestor_exit_codes"].keys()) == set(frozen_verdict.QUARANTINED_COMMITS)
    assert p4["verdict_output"]["verdict"] == "SCOPED_OBSTRUCTION_DISCRETE_4D_QG"


def test_independent_crosschecker_ast_and_values() -> None:
    ast_res = xc_mod.verify_zero_local_imports_ast()
    assert ast_res["zero_local_imports_verified"] is True
    xc_res = xc_mod.run_independent_crosscheck(write_output=False)
    assert xc_res["all_independent_checks_passed"] is True
    assert xc_res["p2_90dps_toller_independent_abs_err"] < 1e-85


def test_lean_436_pure_init_certificate_and_mutations() -> None:
    lean_res = lean_mod.verify_lean_certificate(write_output=False)
    assert "4.36.0" in lean_res["lean_version"]
    assert lean_res["pure_init_only"] is True
    assert lean_res["external_imports_count"] == 0
    assert lean_res["compile_ok"] is True
    assert lean_res["warnings_count"] == 0
    assert lean_res["theorem_count"] >= 10
    assert lean_res["axiom_audit"]["clean_pure_init_kernel"] is True
    assert lean_res["mutations_rejected"] >= 8
    assert lean_res["all_mutations_rejected"] is True


def test_figures_arial_only_and_dpi() -> None:
    audit = json.loads((RESULTS_DIR / "figure_audit.json").read_text(encoding="utf-8"))
    assert audit["dpi"] == 300
    assert audit["font_family"] == "Arial"
    assert audit["palette"] == "Okabe-Ito"
    assert len(audit["figures"]) >= 2
    pdf_paths = [TRACK_DIR / spec["pdf"] for spec in audit["figures"].values()]
    png_paths = [TRACK_DIR / spec["png"] for spec in audit["figures"].values()]
    assert all(p.exists() and p.stat().st_size > 10_000 for p in pdf_paths + png_paths)
    live_fonts = fig_mod.audit_pdf_fonts(pdf_paths)
    assert live_fonts["all_pdfs_arial_only_embedded"] is True


def test_task0_freeze_zero_byte_diff_and_repo_hygiene() -> None:
    rel_frozen = [
        f"exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/{f}"
        for f in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
    ]
    diff_proc = subprocess.run(
        ["git", "diff", TASK0_COMMIT_SHA, "--", *rel_frozen],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff_proc.stdout == "", f"Frozen Task-0 files diverged:\n{diff_proc.stdout}"

    # Verify zero home-path leaks, zero banned tokens, strict RFC-8259 JSON across track & artifacts
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ".tsv"}
    for root in (TRACK_DIR, ARTIFACTS_DIR):
        assert root.exists(), f"Missing directory {root}"
        for fpath in sorted(root.rglob("*")):
            if not fpath.is_file() or "__pycache__" in fpath.parts:
                continue
            if fpath.suffix in text_exts or fpath.name == "SHA256SUMS":
                text = fpath.read_text(encoding="utf-8")
                assert HOME_PREFIX not in text, f"Home path leak in {fpath.relative_to(REPO_ROOT)}"
                assert not BANNED_TOKEN_RE.search(text), f"Banned token in {fpath.relative_to(REPO_ROOT)}"
                if fpath.suffix == ".json":
                    json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def test_pillar1_and_pillar2_live_recomputation_smoke() -> None:
    # Ensure functions run cleanly with zero warnings in pytest -W error
    ms = p1_mod.compute_cdt_minisuperspace_exact(dps=80)
    assert ms["delta0_omega0_8over3_abs_err"] < 1e-75
    tol = p2_mod.verify_toller_t_matrices(dps=80)
    assert tol["max_additive_identity_abs_err"] < 1e-75
    p3 = p3_mod.run_pillar3(write_output=False)
    assert p3["p3_w35c2_both_discrete_models_obstructed"] is True
