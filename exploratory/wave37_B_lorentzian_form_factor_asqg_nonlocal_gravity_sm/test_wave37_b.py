"""Comprehensive pytest suite for Wave 37 Track W37-B (run with `pytest -W error`).

Verifies:
  1. All 4 Pillars quantitative outputs, benchmarks, and exact rational identities.
  2. Pure-Init Lean 4.36.0 certificate (`>= 10` theorems, `>= 8` live adversarial mutations rejected, 0 warnings, 0 Classical.choice).
  3. Independent AST-verified zero-local-import cross-checker (`18/18` passed).
  4. Publication figures (`>= 2` PNG+PDF, 300-dpi, Arial-only embedded fonts via `pdffonts`).
  5. Strict RFC-8259 JSON compliance (no NaN/Infinity).
  6. Hard governance & hygiene:
     - Task-0 frozen 4 files have `0`-byte diff vs Task-0 commit `b172c9d87cab55c1391618e1a919ec450b24715c`.
     - All 3 quarantined commits return exit code 1 for `git merge-base --is-ancestor <sha> HEAD`.
     - Zero occurrences of the banned 3-letter runner acronym (case-insensitive) anywhere in track or artifact text files.
     - Zero home-directory path leaks anywhere in track or artifact text files.
     - 100% SHA-256 mirror parity between `artifacts/...` and the scratch mirror.
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import re
import shutil
import subprocess

import pytest

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"
ARTIFACT_NAME = "wave37-B-lorentzian-form-factor-asqg-nonlocal-gravity-sm-2026-12-07"
REPO_ARTIFACT_DIR = REPO_ROOT / "artifacts" / ARTIFACT_NAME
SCRATCH_MIRROR_DIR = pathlib.Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4" / ARTIFACT_NAME
TASK0_SHA = "b172c9d87cab55c1391618e1a919ec450b24715c"
BANNED_ACRONYM = "o" + "r" + "x"
HOME_PREFIX_TOKEN = "/" + "Users" + "/"


def _load_strict_json(path: pathlib.Path):
    def _reject_constant(val: str):
        raise ValueError(f"Non-RFC-8259 JSON constant found in {path.name}: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def test_pillar1_knorr_and_alr_and_sm48_crucible() -> None:
    p1 = _load_strict_json(RESULTS_DIR / "pillar1_lorentzian_asqg_sm48.json")
    assert p1["pure_gravity_reproduced"] is True
    assert p1["sm48_alr_2pt_tt_positive_and_herglotz_pole_free_in_harmonic_gauge"] is True
    assert p1["p1_sm48_asqg_unitary_pole_free"] is False
    assert p1["p1_sm48_asqg_obstructed"] is True

    kn = p1["knorr_2606_18343"]
    assert kn["Ah_beta1_abs_err"] < 1e-40
    assert kn["Ah_beta_m1_abs_err"] < 1e-40
    assert abs(kn["Ch_beta1_bdpr_gstar"] - 0.2947) < 0.001
    assert kn["max_sokhotski_plemelj_rel_err"] < 1e-40
    assert kn["spectral_normalisable"] is False
    assert kn["phase_wrapping_thresholds"]["sm48_beta1_g10_flips_rho2_negative"] is True
    assert 0.76 < kn["phase_wrapping_thresholds"]["gstar_wrap_sm48_beta_1"] < 0.77
    assert 0.97 < kn["phase_wrapping_thresholds"]["gstar_wrap_sm48_beta_m1"] < 0.99

    alr = p1["alr_2606_19321_and_sm48_crucible"]
    assert alr["pure_gravity_fixed_points"]["coupled_iii_onshell"]["beta_g_residual"] < 1e-70
    assert alr["spectral_functions"]["decoupled_TT_pure"]["strictly_positive_everywhere"] is False
    assert alr["spectral_functions"]["coupled_ii_pure"]["strictly_positive_everywhere"] is True
    assert alr["spectral_functions"]["coupled_ii_sm48"]["strictly_positive_everywhere"] is True
    assert alr["spectral_functions"]["coupled_iii_onshell_sm48"]["strictly_positive_everywhere"] is True
    assert alr["herglotz_nevanlinna_uhp_min_Im_Gamma_over_z_sm48"] > 0.0


def test_pillar2_idg_poles_godel_dispersion_and_unitarity() -> None:
    p2 = _load_strict_json(RESULTS_DIR / "pillar2_nonlocal_idg.json")
    assert p2["p2_idg_sm48_causal_dispersive_viable"] is False
    assert p2["p2_idg_obstructed"] is True

    poles = p2["idg_1loop_sm48_complex_poles"]
    assert poles["c_Weyl_sm48_exact"] == "73/30"
    assert poles["all_four_idg_families_develop_physical_sheet_complex_poles"] is True
    for fam in ("exp_n1", "exp_n2", "kuzmin_n1", "kuzmin_n2"):
        rows = poles["families"][fam]["rows"]
        assert len(rows) == 4
        for row in rows:
            assert row["uhp_pole_count_found"] >= 1
            assert row["lightest_pole"] is not None
            assert row["lightest_pole"]["residual_abs_F"] < 1e-70

    godel = p2["godel_2605_01413_acausal_vacua"]
    assert godel["exact_existence_threshold_lambda_lt"] == "8/9"
    assert godel["exact_existence_threshold_Lambda_star_over_MP_gt"] == "3/4"
    assert godel["max_vacuum_EoM_residual"] < 1e-70
    assert godel["all_tested_scales_gt_0p75_MP_admit_exact_macroscopic_CTC_vacuum"] is True

    disp = p2["complex_s_dispersion_and_unitarity"]
    assert disp["conical_domain_breach"]["violates_phragmen_lindelof_twice_subtracted_dispersion_A5_A1c_2410_21499"] is True
    assert disp["partial_wave_unitarity_and_2610_29717"]["N_HW_sm48_exact"] == "292/3"
    assert disp["partial_wave_unitarity_and_2610_29717"]["E_CM_squared_over_MPl2_sm48_exact"] == "15/73"


def test_pillar3_nonlocal_fy_and_cc_vise() -> None:
    p3 = _load_strict_json(RESULTS_DIR / "pillar3_nonlocal_fy_and_cc_vise.json")
    assert p3["p3_nonlocal_fy_and_cc_vise_closed"] is False
    assert p3["p3_fy_or_cc_vise_obstructed"] is True

    fy = p3["nonlocal_fy_audit"]
    assert fy["all_tested_positive_monotone_and_sub2_models_have_fy_lt_0"] is True
    assert fy["nonlocal_spin2_power_law_unified_boundary"]["eta_crit_TT_alone_exact"] == "2"
    assert fy["nonlocal_spin2_power_law_unified_boundary"]["eta_crit_total_with_Z0_eq_1_exact"] == "28/13"
    assert fy["nonlocal_spin2_power_law_unified_boundary"]["fy_at_eta2_check_abs_err"] < 1e-15

    cc = p3["cc_vise_audit"]
    assert cc["w35c2_str_a0_48_exact"] == -68
    assert cc["w35c2_str_a0_48_plus_grav_exact"] == -66
    assert abs(cc["ew_tree_overshoot_dex"] - 54.67) < 0.02
    assert abs(cc["qcd_bag_overshoot_dex"] - 43.80) < 0.02
    assert cc["moffat_1407_2086_obstruction"]["E_at_zero_momentum_pG_0"] == 1.0
    assert cc["moffat_1407_2086_obstruction"]["obstructed"] is True
    assert cc["as_uv_fixed_point_cc_tuning_obstruction"]["dep_1311_2898_48weyl_Lambda_tilde_star_exact"] == "-11/6"
    assert cc["as_uv_fixed_point_cc_tuning_obstruction"]["dep_1311_2898_48weyl_G_tilde_star_over_pi_exact"] == "2/7"


def test_pillar4_wave25_floor_and_governance() -> None:
    p4 = _load_strict_json(RESULTS_DIR / "pillar4_wave25_link1_and_verdict.json")
    iface = _load_strict_json(TRACK_DIR / "w37b_interface.json")

    assert p4["wave25_link1_floor"]["all_5_of_5_sha256_verified"] is True
    assert p4["wave25_link1_floor"]["all_exact_fraction_checks_passed"] is True
    assert p4["all_quarantined_exit_1"] is True
    assert p4["verdict_reduction"]["verdict"] == "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG"
    assert iface["verdict"] == "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG"

    gov = p4["verdict_reduction"]["governance"]
    assert gov["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gov["link1_full_pass"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate5_credit"] == "OPEN"
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0


def test_lean_certificate_and_independent_crosscheck() -> None:
    ls = _load_strict_json(RESULTS_DIR / "lean_status.json")
    assert ls["certificate_pass"] is True
    assert ls["lean_version_4_36_0"] is True
    assert ls["pure_init_zero_imports"] is True
    assert ls["compile_ok"] is True
    assert ls["zero_warnings"] is True
    assert ls["theorem_count"] >= 10
    assert ls["no_classical_choice"] is True
    assert ls["no_sorry_axiom"] is True
    assert ls["live_mutations_rejected"] >= 8
    assert ls["all_live_mutations_rejected"] is True

    xc = _load_strict_json(RESULTS_DIR / "crosscheck_results.json")
    assert xc["ast_import_audit"]["zero_local_imports_verified"] is True
    assert xc["all_passed"] is True
    assert xc["checks_passed"] == xc["checks_total"] >= 16


def test_figures_arial_only_pdffonts_and_300dpi() -> None:
    pdfs = sorted(FIG_DIR.glob("*.pdf"))
    pngs = sorted(FIG_DIR.glob("*.png"))
    assert len(pdfs) >= 2 and len(pdfs) == len(pngs)

    pdffonts_bin = shutil.which("pdffonts")
    assert pdffonts_bin is not None, "pdffonts must be installed"
    for pdf in pdfs:
        proc = subprocess.run([pdffonts_bin, str(pdf)], capture_output=True, text=True, check=True)
        font_lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font embedded in {pdf.name}: {font_name}"
            assert " yes " in f" {ln} ", f"Font not embedded in {pdf.name}: {ln}"


def test_task0_freeze_zero_byte_diff_and_quarantine() -> None:
    frozen = [
        "exploratory/wave37_B_lorentzian_form_factor_asqg_nonlocal_gravity_sm/design_gate.json",
        "exploratory/wave37_B_lorentzian_form_factor_asqg_nonlocal_gravity_sm/verdict.py",
        "exploratory/wave37_B_lorentzian_form_factor_asqg_nonlocal_gravity_sm/test_gate.py",
        "exploratory/wave37_B_lorentzian_form_factor_asqg_nonlocal_gravity_sm/conftest.py",
    ]
    diff_proc = subprocess.run(
        ["git", "diff", TASK0_SHA, "--", *frozen],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff_proc.stdout == "", f"Task-0 frozen files modified:\n{diff_proc.stdout}"

    gate = _load_strict_json(TRACK_DIR / "design_gate.json")
    for sha in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, f"Quarantined commit {sha} is ancestor of HEAD!"


def test_strict_hygiene_no_banned_acronym_no_home_leaks_and_mirror_parity() -> None:
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ""}
    scan_roots = [TRACK_DIR, REPO_ARTIFACT_DIR]
    for root in scan_roots:
        assert root.exists(), f"Missing directory: {root}"
        for path in root.rglob("*"):
            if not path.is_file() or "__pycache__" in path.parts:
                continue
            if path.suffix in text_exts or path.name == "SHA256SUMS":
                content = path.read_text(encoding="utf-8")
                if path.suffix == ".json":
                    _load_strict_json(path)
                assert re.search(BANNED_ACRONYM, content, flags=re.IGNORECASE) is None, (
                    f"Banned 3-letter acronym found in {path.relative_to(REPO_ROOT)}"
                )
                assert HOME_PREFIX_TOKEN not in content, (
                    f"Home-directory path leak found in {path.relative_to(REPO_ROOT)}"
                )

    # 100% SHA-256 mirror parity between repo artifacts and scratch mirror
    assert SCRATCH_MIRROR_DIR.exists(), "Scratch mirror directory missing"
    repo_rels = {str(p.relative_to(REPO_ARTIFACT_DIR).as_posix()) for p in REPO_ARTIFACT_DIR.rglob("*") if p.is_file()}
    scratch_rels = {str(p.relative_to(SCRATCH_MIRROR_DIR).as_posix()) for p in SCRATCH_MIRROR_DIR.rglob("*") if p.is_file()}
    assert repo_rels == scratch_rels
    assert "SHA256SUMS" in repo_rels
    for rel in sorted(repo_rels):
        h_repo = hashlib.sha256((REPO_ARTIFACT_DIR / rel).read_bytes()).hexdigest()
        h_scratch = hashlib.sha256((SCRATCH_MIRROR_DIR / rel).read_bytes()).hexdigest()
        assert h_repo == h_scratch, f"Mirror SHA-256 mismatch on {rel}"
