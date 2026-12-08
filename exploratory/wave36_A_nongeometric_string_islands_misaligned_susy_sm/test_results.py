"""End-to-end verification tests for Wave 36 Track W36-A results, Lean cert, figures, and hygiene.

Run with: `pytest -p no:cacheprovider -W error -v` (zero warnings, zero skips).
"""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path
import re
import subprocess

import verdict

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parent.parent
RESULTS_DIR = LANE_DIR / "results"
FIG_DIR = LANE_DIR / "figures"
ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "wave36-A-nongeometric-string-islands-misaligned-susy-sm-2026-12-07"

TASK0_COMMIT = "b90a47e730fa2b0bbb33bb244aa4aaad17470dd6"
TASK0_FILES = ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py")
TASK0_SHA256 = {
    "design_gate.json": "9e23d150923d4e2c52b392c12d391e22495e33805b0a319176ee9995530288f5",
    "verdict.py": "0c9ee9167d075bad2f45539f5849aaa7992efbaa4bd678dc4db39cd7b7fd4fc6",
    "test_gate.py": "3681471405b90bb83de285f977792bfa5d9671d8e79697ddabcd2ec6ae7c1a10",
    "conftest.py": "6571b806995bbd1ce931bb9b1b035e840736f2a23f89620161ce49d6fc94fd38",
}
BANNED_TOKEN = "".join(["o", "r", "x"])
HOME_LEAK_TOKEN = "".join(["/", "Us", "ers", "/"])


def _load_json(path: Path) -> dict:
    return verdict.strict_json_loads(path.read_text(encoding="utf-8"))


def test_task0_freeze_custody_and_quarantine() -> None:
    gate = verdict.load_gate()
    for fname in TASK0_FILES:
        digest = hashlib.sha256((LANE_DIR / fname).read_bytes()).hexdigest()
        assert digest == TASK0_SHA256[fname], f"Task-0 SHA-256 drift on {fname}"
    diff = subprocess.run(
        ["git", "diff", TASK0_COMMIT, "HEAD", "--"]
        + [f"exploratory/wave36_A_nongeometric_string_islands_misaligned_susy_sm/{f}" for f in TASK0_FILES],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff.stdout == "", f"Non-zero git diff on frozen Task-0 files:\n{diff.stdout}"
    for qsha in gate["quarantined_commits_must_not_be_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", qsha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 1, f"Quarantined commit {qsha} must return exit code 1, got {proc.returncode}"


def test_pillar1_partition_functions_and_misaligned_susy() -> None:
    p1 = _load_json(RESULTS_DIR / "pillar1_partition_functions.json")
    c1a = p1["class_1a_typeII_pointwise_v1zero"]
    assert c1a["KKS_Z2xZ2_2602_07113"]["pointwise_Z_zero"] is True
    assert c1a["KKS_Z2xZ2_2602_07113"]["max_abs_ZF_L_times_ZF_R"] < 1e-25
    assert c1a["Z3xZ3_unshifted_vs_Delta27_2602_07113"]["delta27_pointwise_Z_zero"] is True
    assert c1a["Z3xZ3_unshifted_vs_Delta27_2602_07113"]["delta27_commuting_pairs"] == 297
    assert c1a["Z3xZ3_unshifted_vs_Delta27_2602_07113"]["unshifted_fg_matches_3q19_Eq5p5_rel_err"] < 1e-3
    assert c1a["S3_2607_15349_Eq5p4"]["pointwise_Z_zero"] is True
    assert c1a["S3xSL23_2607_15349_Eq5p36"]["pointwise_Z_zero"] is True
    assert c1a["S3xSL23_2607_15349_Eq5p36"]["commuting_pairs"] == 3024

    c1b = p1["class_1b_rigid_heterotic_islands"]
    assert c1b["SO16xSO16_10D_benchmark"]["T_invariance_rel_err"] < 1e-25
    assert c1b["SO16xSO16_10D_benchmark"]["S_invariance_rel_err"] < 1e-25
    assert abs(c1b["SO16xSO16_10D_benchmark"]["AGMV_1986_units_2pi_alpha_prime_m5"] - 0.0371) < 2e-4
    assert c1b["AFLP_2407_09597_6D"]["S_invariance_rel_err"] < 1e-25

    for key, exp_z0 in (("ell1", -280), ("ell2", -280), ("ell3", -24)):
        mod = c1b["AFLP_2407_09597_4D"][key]
        assert mod["T_invariance_rel_err"] < 1e-25
        assert mod["S_invariance_rel_err"] < 1e-25
        assert mod["discrete_torsion_Lambda_10_01_abs"] < 1e-25
        assert mod["exact_integer_level_matched_degeneracies"]["0/4"] == exp_z0
        assert mod["exact_integer_level_matched_degeneracies"]["-1/4"] == 0
        assert mod["exact_integer_level_matched_degeneracies"]["-2/4"] == 0
        assert mod["dmm_supertrace"]["dmm_verified_to_1e_minus_2"] is True
    assert c1b["AFLP_2407_09597_4D"]["ell2"]["isospectral_rel_diff_vs_ell1"] < 1e-25

    btv = c1b["BTV_2406_00185_quasicrystal_Z5"]
    assert btv["lattice_L_EqA14"]["det_G_L"] == 5
    assert btv["quasicrystal_Gamma5_22_EqA7_A12"]["det_G_5"] == 5
    assert btv["quasicrystal_Gamma5_22_EqA7_A12"]["isometric_gluing_norm2_match"] is True
    assert btv["massless_spectrum_4D_TableI"]["n_b_minus_n_f"] == -260
    assert btv["massless_spectrum_4D_TableI"]["su3_cubic_anomaly_exact"] == 0
    assert btv["one_loop_cc_EqB5_B8_B11"]["Omega_4D_rel_diff"] < 0.005
    assert btv["one_loop_cc_EqB5_B8_B11"]["Omega_6D_rel_diff"] < 0.005
    assert btv["one_loop_cc_EqB5_B8_B11"]["Omega_8D_rel_diff"] < 0.005

    c1c = p1["class_1c_super_noscale_scherk_schwarz"]
    assert c1c["gamma22_shift_modular_checks"]["max_S_rel_err"] < 1e-12
    assert c1c["gamma22_shift_modular_checks"]["max_T_rel_err"] < 1e-12
    assert abs(c1c["fitted_scaling"]["generic_power_law_slope_dlogV_dlogT2"] + 2.0) < 0.05
    assert abs(c1c["fitted_scaling"]["partial_sns_power_law_slope_dlogV_dlogT2"] + 2.0) < 0.05
    assert c1c["fitted_scaling"]["exponential_beats_power_law_by_orders"] is True


def test_pillar2_trilemma_and_frozen_verdict() -> None:
    p2 = _load_json(RESULTS_DIR / "pillar2_trilemma_and_repairs.json")
    assert p2["dkv_typeII_obstruction"]["c_min_exceeds_9"] is True
    assert p2["dkv_typeII_obstruction"]["massless_quark_doublet_impossible"] is True
    assert p2["killing_spinor_dichotomy"]["S3_single_chirality_survivors"] == 0
    assert p2["rigid_v1_floor"]["proves_nb_eq_nf_insufficient_at_rigid_point"] is True
    assert p2["repair_r1_discrete_torsion_2407_09597"]["discrete_torsion_inert_for_all_ell"] is True
    assert p2["repair_r2_z5_shift_scan"]["total_Z5_shift_pairs_E8xE7"] == 660
    assert p2["repair_r2_z5_shift_scan"]["simultaneous_survivors_passing_CC_and_dilaton_gates"] == 0

    v_in = _load_json(RESULTS_DIR / "candidates_and_verdict_input.json")
    v_out = _load_json(RESULTS_DIR / "verdict.json")
    recomputed = verdict.evaluate_verdict(v_in)
    assert recomputed == v_out
    assert v_out["verdict"] == verdict.VERDICT_OBSTRUCTION
    assert len(v_out["obstructed_candidates"]) == 11
    assert len(v_out["open_gap_candidates"]) == 0
    assert len(v_out["passing_candidates"]) == 0


def test_pillar3_dilaton_twoloop_and_dark_dimension() -> None:
    p3 = _load_json(RESULTS_DIR / "pillar3_dilaton_twoloop_swampland.json")
    assert p3["dine_seiberg_perturbative"]["three_loop_metastable_ds_window"]["loop_expansion_broken_everywhere"] is True
    assert p3["dine_seiberg_perturbative"]["one_two_loop_v1_negative_control"]["is_strictly_ads_minimum"] is True
    btv_b = p3["nonperturbative_and_btv_confining"]["btv_2406_00185_beta_functions"]
    assert abs(btv_b["b0_SO10"] - 9.0) < 1e-12
    assert abs(btv_b["b0_SU5"] - 1.5) < 1e-12
    assert abs(btv_b["b0_SU3"] + 33.5) < 1e-12
    assert abs(btv_b["b0_SU2"] + 121.0 / 6.0) < 1e-12
    assert btv_b["gs_required_for_SO10_condensate_to_match_V1"] > 3.0
    assert p3["sduality_modular_fixed_points"]["all_modular_fixed_points_violate_gs_lt_1"] is True
    assert p3["twoloop_and_dark_dimension_vise"]["dps_2512_20570_table3_audit"]["is_ds_saddle_not_minimum"] is True
    assert p3["twoloop_and_dark_dimension_vise"]["dps_2512_20570_table3_audit"]["violates_unscreened_lee2020_fifth_force"] is True


def test_pillar4_link1_floor_lean_and_crosscheck() -> None:
    gate = verdict.load_gate()
    p4 = _load_json(RESULTS_DIR / "pillar4_link1_floor.json")
    assert p4["all_5_files_verified"] is True
    assert len(p4["verified_files"]) == 5

    lean_cert = _load_json(RESULTS_DIR / "lean_certificate.json")
    thr = gate["verification_thresholds"]
    assert lean_cert["external_imports_count"] == 0
    assert lean_cert["warnings_count"] == 0
    assert lean_cert["compile_returncode"] == 0
    assert lean_cert["theorems_count"] >= thr["min_lean_theorems"]
    assert lean_cert["mutations_rejected"] >= thr["min_lean_mutations_killed"]
    assert lean_cert["all_mutations_rejected"] is True
    assert lean_cert["zero_classical_choice_and_zero_user_axioms"] is True

    xc = _load_json(RESULTS_DIR / "crosscheck_independent.json")
    assert xc["ast_import_audit"]["zero_local_imports_ast_verified"] is True
    assert xc["all_crosschecks_passed"] is True
    # Live AST check directly on crosscheck_independent.py
    tree = ast.parse((LANE_DIR / "crosscheck_independent.py").read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            assert node.level == 0
            assert not (node.module or "").startswith(("verdict", "pillar", "lean_verify"))
        elif isinstance(node, ast.Import):
            for alias in node.names:
                assert not alias.name.startswith(("verdict", "pillar", "lean_verify"))


def test_figures_fonts_dpi_and_repo_hygiene() -> None:
    expected_figs = [
        "fig1_misaligned_susy_and_super_noscale",
        "fig2_trilemma_and_dkv_obstruction",
        "fig3_dilaton_and_swampland_vise",
    ]
    for stem in expected_figs:
        png = FIG_DIR / f"{stem}.png"
        pdf = FIG_DIR / f"{stem}.pdf"
        assert png.exists() and png.stat().st_size > 10_000
        assert pdf.exists() and pdf.stat().st_size > 10_000
        # Verify exact 300 dpi via PNG pHYs chunk (11811 pixels/meter ~ 300 dpi)
        raw = png.read_bytes()
        idx = raw.find(b"pHYs")
        assert idx != -1, f"Missing pHYs DPI metadata in {png.name}"
        px_per_m = int.from_bytes(raw[idx + 4 : idx + 8], "big")
        dpi = round(px_per_m * 0.0254)
        assert dpi == 300, f"Expected 300 dpi in {png.name}, got {dpi}"
        # Verify Arial-only embedded fonts via pdffonts
        pf = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True)
        lines = [ln for ln in pf.stdout.splitlines()[2:] if ln.strip()]
        assert len(lines) >= 1
        for ln in lines:
            parts = ln.split()
            font_name = parts[0]
            assert "Arial" in font_name, f"Non-Arial font {font_name} in {pdf.name}"
            assert "yes" in ln, f"Unembedded font in {pdf.name}: {ln}"

    # Zero home-path leaks and zero banned 3-letter runner acronym across ALL text files in lane + artifacts
    text_exts = {".py", ".json", ".md", ".lean", ".tsv", ".txt", ".yml", ".yaml", ""}
    scan_roots = [LANE_DIR]
    if ARTIFACTS_DIR.exists():
        scan_roots.append(ARTIFACTS_DIR)
    for root in scan_roots:
        for path in root.rglob("*"):
            if not path.is_file() or path.name.startswith(".") or "__pycache__" in path.parts:
                continue
            if path.suffix.lower() not in text_exts:
                continue
            txt = path.read_text(encoding="utf-8")
            assert HOME_LEAK_TOKEN not in txt, f"Home-path leak in {path.relative_to(REPO_ROOT)}"
            assert re.search(rf"\b{BANNED_TOKEN}\b", txt, flags=re.IGNORECASE) is None, (
                f"Banned runner acronym in {path.relative_to(REPO_ROOT)}"
            )
            if path.suffix.lower() == ".json":
                verdict.strict_json_loads(txt)
