"""Comprehensive verification test suite for Wave 36 Track W36-C.

Covers Pillars 1-4 scientific outputs, AST-verified zero-local-import cross-checker,
Pure-Init Lean 4.36.0 certificate & live mutations, 300-dpi Arial-only PDF font audit,
frozen Task-0 immutability, quarantine isolation, strict RFC-8259 JSON, and hygiene.
"""

from __future__ import annotations

import ast
import hashlib
import json
import pathlib
import re
import subprocess
from fractions import Fraction

import pytest

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

TASK0_COMMIT = "4a68337169699a5aaeedb9deeed6454d7abb3e75"
TASK0_FROZEN_SHA256 = {
    "design_gate.json": "81bae3dd172af1f6ca3190c16be96b53b4b2191cf6880c6819cb6bd3c25fd445",
    "verdict.py": "9eb4813aba523ba96a1313fe3593a1411aad8bef998d6166798fdf08b130a20a",
    "test_gate.py": "4d116c93644a7c57712cd7ba2788da3529f1be77b0471ddd2bd243218930a21b",
    "conftest.py": "5622569434ba432bd40035c5cd5da0fd323306a50119d6ab5ebaa184e4e875fd",
}

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def _load_strict_json(path: pathlib.Path) -> dict:
    def _reject(tok: str) -> None:
        raise ValueError(f"Non-RFC8259 JSON constant: {tok}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_pillar1_dirichlet_slab_reproduction_and_stress_tests() -> None:
    p1 = _load_strict_json(RESULTS_DIR / "pillar1_dirichlet_slab.json")
    assert p1["mpmath_dps"] >= 80

    nom = p1["nominal_Y0_65_n13"]
    assert abs(nom["ir_log_replacement_constant"] - 4.53037664) < 1e-4
    assert abs(nom["Lambda2_B_g2"] - 3.110367e-2) < 1e-6
    assert abs(nom["Lambda2_B_g3"] - 7.15138e-4) < 1e-7
    assert abs(nom["g3_over_g2_coeff"] - 0.022992) < 1e-4
    assert abs(nom["Lambda2_B_grav_over_GN"] - 35.414886) < 1e-4
    assert nom["sinh_vs_spectral_rel_err"] < 1e-12
    assert abs(nom["g2_wall_layer_fraction"] - 5.9574e-8) < 1e-10
    assert abs(nom["g3_wall_layer_fraction"] - 8.5824e-6) < 1e-8

    # Appendix D exact Bernstein minimum
    bern = p1["appendix_d_bernstein_exact"]
    assert bern["all_bernstein_strictly_positive"] is True
    assert bern["exact_match_paper_233537_4718592"] is True
    assert Fraction(bern["min_bernstein_exact"]) == Fraction(233537, 4718592)

    # PSD on both s_parallel and u_parallel cuts
    gram = p1["gram_matrix_psd_both_cuts"]
    assert gram["all_cases_psd_both_cuts"] is True
    assert gram["global_min_eigenvalue"] >= -1e-15

    # Stable n=1 degradation & asymptotic scaling
    st = p1["stable_n1_Y0_375"]
    assert abs(st["ir_log_replacement_constant"] - 46.9419) < 1e-2
    assert st["ir_log_replacement_constant"] / nom["ir_log_replacement_constant"] > 10.0
    assert p1["summary_flags"]["p1_dirichlet_scalar_functional_reproduced"] is True
    assert p1["summary_flags"]["p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d"] is True


def test_pillar2_spinning_dd_obstruction_and_w35c2_wgc() -> None:
    p2 = _load_strict_json(RESULTS_DIR / "pillar2_spinning_dd_extension.json")
    hel = p2["dirichlet_helicity_flip_verification"]
    assert hel["photon_exact_helicity_flip_verified"] is True
    assert hel["graviton_exact_helicity_flip_verified"] is True
    assert hel["normal_polarization_eliminated_by_dirichlet"] is True

    wig = p2["wigner_crossing_obstruction"]
    assert wig["scalar_J0_psd_all_ell"] is True
    assert wig["photon_J1_crossed_cut_negative_obstruction"] is True
    assert wig["graviton_J2_crossed_cut_and_avg_negative_obstruction"] is True
    scan0 = wig["partial_wave_kernel_scans"][0]["spins"]
    assert scan0["scalar_J0"]["min_K_same_crossed_u_cut"] > 0.0
    assert scan0["photon_J1"]["min_K_same_crossed_u_cut"] < -0.07
    assert scan0["graviton_J2"]["min_K_same_crossed_u_cut"] < -0.08
    assert scan0["graviton_J2"]["min_K_unpolarized_avg"] < -0.03

    wgc = p2["wgc_and_w35c2_comparison"]
    assert Fraction(wgc["c_EM_exact"]) == Fraction(137, 60)
    assert Fraction(wgc["c_Weyl_SM48_exact"]) == Fraction(73, 30)
    assert Fraction(wgc["c_EM_plus_SM48_exact"]) == Fraction(277, 60)
    assert Fraction(wgc["w35c2_stelle_breach_ratio_sq_exact"]) == Fraction(3243, 250)

    flags = p2["summary_flags"]
    assert flags["p2_spinning_crossing_gram_psd_closed"] is False
    assert flags["p2_spinning_boundary_or_crossing_obstructed"] is True


def test_pillar3_ads4_cft3_bootstrap_n6_and_ds4_gaps() -> None:
    p3 = _load_strict_json(RESULTS_DIR / "pillar3_ads4_cft3_bootstrap.json")
    sr = p3["ads4_scalar_sum_rule_2106_10274"]
    assert Fraction(sr["c_T_free_over_c_T_8piG_exact"]) == Fraction(1, 256)
    assert Fraction(sr["I_g2_exact"]) == Fraction(557, 15)
    assert Fraction(sr["I_rem_exact"]) == Fraction(-33101, 15)
    assert Fraction(sr["g2_8piG_log_slope_exact"]) == Fraction(9825, 557)
    assert Fraction(sr["g2_cT_prefactor_exact"]) == Fraction(2515200, 557)
    assert abs(sr["log_argument_prefactor_alpha0"] - 0.123688) < 1e-4
    assert sr["flat_f_hat_strictly_positive"] is True
    assert sr["ads4_omega_strictly_positive_all_beta"] is True

    n6 = p3["n6_higher_spin_universality_test"]
    assert n6["eec_phase_blindness_eliminated_in_cft3"] is True
    assert n6["subplanckian_conditional_n6_tower_proved"] is True
    assert n6["planckian_n6_loophole_open_in_single_cft"] is True

    gap2 = p3["ads4_vs_flat_ds_chiral_sm_gap_audit"]["gap_2_lambda_sign_and_ds4_shapiro_flip"]
    assert abs(gap2["S2_sign_flip_angle_deg"] - 74.678135) < 1e-4
    assert gap2["S2_antipodal_G_not0"] < -0.079
    assert gap2["obstructed"] is True

    flags = p3["summary_flags"]
    assert flags["p3_ads4_cft3_dispersive_bounds_verified"] is True
    assert flags["p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed"] is False
    assert flags["p3_ads4_limit_obstructed_for_flat_ds_chiral_sm"] is True


def test_pillar4_wave25_replay_verdict_and_interface() -> None:
    p4 = _load_strict_json(RESULTS_DIR / "pillar4_wave25_and_verdict.json")
    w25 = p4["wave25_live_replay"]
    assert w25["all_5_sha256_verified"] is True
    assert w25["all_hierarchies_exact"] is True
    assert w25["p4_wave25_link1_floor_verified"] is True
    assert w25["a5_c4_ledger"]["l1_open_03_present"] is True
    assert w25["a5_c4_ledger"]["mutations_passed"] == 30
    assert w25["a5_c4_ledger"]["mutation_escaped"] is False

    iface = _load_strict_json(TRACK_DIR / "w36c_interface.json")
    assert iface["verdict"] == "SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT"
    assert len(iface["obstruction_reasons"]) == 3
    gov = iface["governance"]
    assert gov["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gov["link1_full_pass"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate5_credit"] == "OPEN"
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0
    assert iface["unaudited_candidate_tags"]["2d7ad976"] == "W26-1R_UNAUDITED_CANDIDATE"


def test_independent_crosschecker_ast_zero_local_imports_and_pass() -> None:
    cc_script = TRACK_DIR / "crosscheck_independent.py"
    tree = ast.parse(cc_script.read_text(encoding="utf-8"))
    local_modules = {p.stem for p in TRACK_DIR.glob("*.py")}
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            assert node.level == 0, "Relative imports forbidden in independent cross-checker"
            if node.module:
                imported.add(node.module.split(".")[0])
    assert imported.isdisjoint(local_modules), f"Local imports found: {imported & local_modules}"

    cc = _load_strict_json(RESULTS_DIR / "crosscheck_results.json")
    assert cc["all_checks_passed"] is True
    assert cc["checks_passed"] == cc["checks_total"]
    assert cc["checks_total"] >= 20
    assert cc["max_rel_err"] < 1e-10
    assert cc["ast_import_audit"]["zero_local_imports_certified"] is True


def test_lean_4_36_0_certificate_axioms_and_mutations() -> None:
    lean = _load_strict_json(RESULTS_DIR / "lean_status.json")
    assert lean["all_lean_gates_passed"] is True
    assert lean["lean_version_is_4_36_0"] is True
    assert lean["pure_init_zero_external_imports"] is True
    assert lean["zero_forbidden_source_tokens"] is True
    assert lean["compile_exit_code"] == 0
    assert lean["compile_warning_count"] == 0
    assert lean["public_theorems_count"] >= 8
    assert lean["all_expected_theorems_audited"] is True
    assert lean["zero_forbidden_axioms"] is True
    assert lean["mutations_total"] >= 8
    assert lean["mutations_rejected"] == lean["mutations_total"]
    assert lean["all_mutations_rejected"] is True


def test_figures_exist_and_arial_only_embedded_fonts() -> None:
    audit = _load_strict_json(RESULTS_DIR / "figure_font_audit.json")
    assert audit["figure_count"] >= 2
    assert audit["dpi"] == 300
    assert audit["required_font_family"] == "Arial"
    assert audit["palette"] == "Okabe-Ito"
    assert audit["all_pdfs_arial_only_embedded"] is True
    for entry in audit["files"]:
        pdf_path = TRACK_DIR / entry["pdf"]
        png_path = pdf_path.with_suffix(".png")
        assert pdf_path.is_file() and pdf_path.stat().st_size > 10_000
        assert png_path.is_file() and png_path.stat().st_size > 50_000
        assert entry["arial_only_embedded"] is True
        assert entry["non_arial_fonts"] == []
        assert entry["unembedded_fonts"] == []


def test_task0_immutability_and_quarantine_ancestors() -> None:
    for fname, expected in TASK0_FROZEN_SHA256.items():
        assert _sha256(TRACK_DIR / fname) == expected, f"Task-0 SHA-256 drifted for {fname}"

    frozen_paths = [
        f"exploratory/wave36_C_ir_finite_4d_gravity_ads4_boundary_bootstrap_n6/{f}"
        for f in TASK0_FROZEN_SHA256
    ]
    diff_proc = subprocess.run(
        ["git", "diff", TASK0_COMMIT, "--", *frozen_paths],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert diff_proc.stdout == "", f"Non-zero diff on frozen Task-0 files:\n{diff_proc.stdout}"

    for sha in QUARANTINED_COMMITS:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
        ).returncode
        assert rc == 1, f"Quarantined commit {sha} must not be ancestor of HEAD (rc={rc})"


def test_strict_hygiene_no_home_path_or_banned_token_leaks() -> None:
    banned_token = chr(111) + chr(114) + chr(120)
    home_prefix = "/Us" + "ers/"
    text_exts = {".py", ".json", ".lean", ".md", ".txt"}
    for path in sorted(TRACK_DIR.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        if path.suffix.lower() not in text_exts:
            continue
        text = path.read_text(encoding="utf-8")
        rel = str(path.relative_to(TRACK_DIR))
        assert home_prefix not in text, f"Home-path leak in {rel}"
        assert not re.search(banned_token, text, flags=re.IGNORECASE), f"Banned token in {rel}"
        if path.suffix.lower() == ".json":
            _load_strict_json(path)
