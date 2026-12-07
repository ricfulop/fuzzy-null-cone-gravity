"""End-to-end verification test suite for Wave 38 Track W38-B (pytest -W error)."""
from __future__ import annotations

import ast
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from crosscheck_independent import run_independent_crosscheck, verify_own_zero_local_imports
from figures import audit_pdf_fonts
from verdict import OBSTRUCTION, evaluate_verdict, load_design_gate

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave38-B-horava-lifshitz-z3-lorentz-violating-sm-2026-12-07"


def test_strict_json_outputs_exist_and_parse() -> None:
    required = [
        RESULTS_DIR / "p1_results.json",
        RESULTS_DIR / "p2_results.json",
        RESULTS_DIR / "p3_results.json",
        RESULTS_DIR / "p4_results.json",
        RESULTS_DIR / "crosscheck_results.json",
        RESULTS_DIR / "summary_verdict.json",
        RESULTS_DIR / "figure_font_audit.json",
        TRACK_DIR / "w38b_interface.json",
    ]
    for path in required:
        assert path.exists(), f"Missing output file: {path.name}"
        data = json.loads(path.read_text(encoding="utf-8"))
        # Strict RFC-8259 re-serialization check
        json.dumps(data, allow_nan=False)


def test_pillar1_projectable_and_khronometric_physics() -> None:
    p1 = json.loads((RESULTS_DIR / "p1_results.json").read_text(encoding="utf-8"))
    proj = p1["projectable"]
    khron = p1["khronometric"]

    assert proj["all_unitary_lambda_gradient_unstable"] is True
    assert proj["all_ghost_window_negative_kinetic"] is True
    assert proj["barvinsky_all_flow_out_match"] is True
    assert proj["barvinsky_fpA_verification"]["rel_err_k_I"] < 1e-3
    assert proj["barvinsky_fpB_verification"]["rel_err_k_II"] < 2e-3
    assert proj["ir_strong_coupling_collapse_1007_3503"]["Lambda_p_upper_eV"] < 1e-17

    assert khron["adm_khronometric_exact_dictionary_verified"] is True
    assert khron["bbn_exact_gamma_ceiling_at_alpha0_beta0"] == "2/21"
    assert khron["global_max_M_sc_post_gw170817_GeV"] < khron["crab_nebula_universal_M_LV_GeV"]
    assert khron["global_max_M_sc_alpha_eq_2beta_GeV"] < 2e11
    assert khron["khronometric_universal_lifshitz_scale_excluded"] is True
    assert khron["khronometric_perturbative_uv_renormalization_proved"] is False


def test_pillar2_percolation_and_sm48_speed_rg_crucible() -> None:
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    perc = p2["radiative_percolation"]
    rg = p2["sm48_speed_rg"]

    assert abs(perc["nonproj_quad_div_at_MP_1010_5249"]) > 4e-3
    assert abs(perc["proj_quad_div_at_MP_1805_10299"]) > 2.5e-2
    assert perc["uninvited_guest_1604_04215"]["ghost_or_tachyon_inevitable"] is True
    for b in perc["uninvited_guest_1604_04215"]["benchmarks"]:
        assert b["catastrophic_ir_tachyon"] is True
    assert perc["optimistic_log_suppressed_M_star_ceilings"]["sme_qgamma_1e_23"]["M_star_max_PS_eq59_log_GeV"] < 2e7

    assert rg["sm48_group_checks"]["total_weyl_fermions"] == 48
    assert rg["sm48_group_checks"]["gamma_matrix_max_row_sum_abs"] < 1e-15
    assert rg["sm48_group_checks"]["qcd_nf6_speed_exponent_exact"] == "68/63"
    assert rg["sm48_group_checks"]["qed_nf1_speed_exponent_exact"] == "3"

    rg_mp = rg["rg_runs"]["M_UV_MP_2p44e18_GeV"]
    assert rg_mp["max_dex_suppression_across_all_pairs"] < 1.5
    assert rg_mp["option1_qgamma_overshoot_dex_vs_1e_23"] > 20.0
    assert rg_mp["option1_egamma_overshoot_dex_vs_1e_20"] > 17.0
    assert rg_mp["graviton_and_sterile_nuR_rg_suppression_factor"] == 1.0
    assert rg["repair_audits"]["susy_khronon_ostrogradsky_obstruction_1109_4495"] is True
    assert rg["repair_audits"]["susy_lifshitz_gauge_z1_collapse_1106_2035"] is True


def test_pillar3_chiral_z3_vac_energy_and_a5_incompatibility() -> None:
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))
    chiral = p3["chiral_fermions_z3"]
    vac = p3["vacuum_energy_cc_vise"]
    a5 = p3["a5_dispersion_audit"]

    assert chiral["sm48_anomaly_audit"]["all_6_anomalies_cancel_exact"] is True
    assert chiral["chiral_sm48_anomalies_preserved_at_odd_z3"] is True
    assert chiral["z3_matter_gauge_or_2loop_lv_obstructed"] is True

    assert vac["supertrace_a0"]["str_a0_SM48"] == -68
    assert vac["supertrace_a0"]["str_a0_SM48_plus_GR"] == -66
    assert vac["supertrace_a0"]["str_a0_SM48_plus_HL"] == -65
    assert vac["z3_uv_weighted_dimension_exact"] == 6
    assert abs(vac["ir_phase_transition_cc_vise"]["ew_overshoot_dex"] - 54.67) < 0.01
    assert abs(vac["ir_phase_transition_cc_vise"]["qcd_overshoot_dex"] - 43.80) < 0.01
    assert vac["ir_phase_transition_cc_vise"]["ir_cc_screening_mechanism_exists"] is False

    assert a5["all_positive_k_strictly_superluminal"] is True
    assert a5["closes_L1_OPEN_03"] is False
    assert a5["superluminal_z3_incompatible_with_a5_relativistic_dispersion"] is True


def test_pillar4_wave25_lean_and_independent_crosscheck() -> None:
    p4 = json.loads((RESULTS_DIR / "p4_results.json").read_text(encoding="utf-8"))
    w25 = p4["wave25_replay"]
    lean = p4["lean_certificate"]

    assert w25["all_5_sha256_verified"] is True
    assert w25["all_exact_fractions_verified"] is True
    assert w25["wave25_all_5_sha256_and_fractions_verified"] is True
    assert w25["summary_values"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert w25["summary_values"]["link1_full_pass_granted"] is False

    assert lean["lean_pure_init_verified"] is True
    assert "4.36.0" in lean["lean_version"]
    assert lean["theorem_count"] >= 10
    assert lean["live_mutations_rejected"] >= 8
    assert lean["warning_count"] == 0
    assert lean["forbidden_token_count"] == 0

    ast_audit = verify_own_zero_local_imports()
    assert ast_audit["zero_local_imports_verified"] is True
    cc = run_independent_crosscheck()
    assert cc["crosscheck_zero_local_imports_and_pass"] is True
    assert cc["checks_passed"] == cc["checks_total"]


def test_verdict_and_governance_invariants() -> None:
    gate = load_design_gate()
    sv = json.loads((RESULTS_DIR / "summary_verdict.json").read_text(encoding="utf-8"))
    iface = json.loads((TRACK_DIR / "w38b_interface.json").read_text(encoding="utf-8"))

    re_eval = evaluate_verdict(sv["evidence"], gate=gate)
    assert re_eval["verdict"] == sv["verdict"] == iface["verdict"] == OBSTRUCTION
    assert sv["integrity_passed"] is True
    assert len(sv["obstruction_reasons"]) == 3

    gov = iface["governance"]
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gov["link1_full_pass"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate5_credit"] == "OPEN"
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0
    assert gov["distinct_paper1_paper2_regulators_preserved"] is True

    # Live quarantine ancestor check
    for sha in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, f"Quarantined commit {sha} is an ancestor of HEAD!"


def test_figures_exist_and_arial_only_embedded() -> None:
    pdfs = [
        FIGURES_DIR / "fig1_projectable_vs_khronometric_gw170817_vise.pdf",
        FIGURES_DIR / "fig2_sm48_lv_percolation_rg_and_vac_energy_vise.pdf",
    ]
    pngs = [
        FIGURES_DIR / "fig1_projectable_vs_khronometric_gw170817_vise.png",
        FIGURES_DIR / "fig2_sm48_lv_percolation_rg_and_vac_energy_vise.png",
    ]
    for f in pdfs + pngs:
        assert f.exists() and f.stat().st_size > 10000, f"Missing or tiny figure: {f.name}"
    for pdf in pdfs:
        audit = audit_pdf_fonts(pdf)
        assert audit["arial_only_embedded_verified"] is True, f"Font audit failed for {pdf.name}: {audit}"


def test_zero_home_path_leaks_and_zero_banned_acronym() -> None:
    home_tok = "/Us" + "ers/"
    banned_tok = "o" + "r" + "x"
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ""}
    scan_roots = [TRACK_DIR]
    if ARTIFACTS_DIR.exists():
        scan_roots.append(ARTIFACTS_DIR)

    for root in scan_roots:
        for path in root.rglob("*"):
            if not path.is_file() or "__pycache__" in path.parts or ".pytest_cache" in path.parts:
                continue
            if path.suffix.lower() in {".png", ".pdf"}:
                continue
            if path.suffix.lower() not in text_exts and path.name != "SHA256SUMS":
                continue
            text = path.read_text(encoding="utf-8")
            assert home_tok not in text, f"Home-path leak in {path}"
            assert banned_tok not in text.lower(), f"Banned 3-letter runner acronym in {path}"
