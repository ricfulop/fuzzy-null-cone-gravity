"""Independent verification and invariant test suite for Wave 11 Pillar 2."""

from __future__ import annotations

import csv
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

PKG_DIR = Path(__file__).resolve().parent
REPO_ROOT = PKG_DIR.parents[1]
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module2a_s4_lorentzian_fluctuations_ghosts as mod2a
import module2b_emergent_corner_cs_and_gn as mod2b
import module2c_lorentzian_horizon_dof_scaling as mod2c
import pillar2_common as common

LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDF_FONTS_BIN = "/opt/homebrew/bin/pdffonts"
PDF_TEXT_BIN = "/opt/homebrew/bin/pdftotext"


def _strict_parse_constant(tok: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant forbidden: {tok}")


def _load_strict_json(name: str) -> dict:
    path = PKG_DIR / name
    assert path.exists(), f"Missing JSON deliverable: {path}"
    raw = path.read_text(encoding="utf-8")
    common.assert_no_forbidden_tokens(raw, label=name)
    return json.loads(raw, parse_constant=_strict_parse_constant)


def test_hygiene_confinement_and_strict_jsons() -> None:
    """Ensure zero banned tokens, strict RFC-8259 JSONs, and clean decisions.tsv."""
    checked = 0
    for path in sorted(PKG_DIR.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix in {".py", ".json", ".lean", ".md", ".tsv", ".svg"}:
            text = path.read_text(encoding="utf-8")
            common.assert_no_forbidden_tokens(text, label=str(path.relative_to(PKG_DIR)))
            checked += 1
    assert checked >= 15

    for json_name in ("module2a_results.json", "module2b_results.json", "module2c_results.json"):
        payload = _load_strict_json(json_name)
        assert isinstance(payload, dict) and payload

    tsv_path = PKG_DIR / "decisions.tsv"
    assert tsv_path.exists()
    with open(tsv_path, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    phases = {row["phase"] for row in rows}
    assert {"frame", "module2a", "module2b", "module2c", "lean4", "figures"}.issubset(phases)


def test_report_relative_links_and_constraints() -> None:
    """Ensure report.md contains only relative links inside the deliverable directory."""
    report_path = PKG_DIR / "report.md"
    assert report_path.exists()
    text = report_path.read_text(encoding="utf-8")
    common.assert_no_forbidden_tokens(text, label="report.md")

    forbidden_substrings = ("file://", "http://", "https://", "worktrees/", "/Users/")
    for bad in forbidden_substrings:
        assert bad not in text, f"Forbidden absolute/URI token {bad!r} in report.md"

    for target in re.findall(r"\[[^\]]+\]\(([^)]+)\)", text):
        assert not target.startswith("/"), f"Non-relative markdown link: {target}"
        resolved = (PKG_DIR / target).resolve()
        assert resolved.exists(), f"Broken relative link in report.md: {target}"
        assert PKG_DIR in resolved.parents or resolved == PKG_DIR


def test_heldout_n5_s4_algebra_and_module2a_spectra() -> None:
    """Verify Gate 0 S^4_N algebra live on held-out n=5 (N=56) and check module2a_results.json."""
    bg5 = mod2a.build_s4_background(5, physical_radius=False)
    gate5 = mod2a.verify_s4_gate0_algebra(bg5)
    assert len(bg5["X"]) == 5
    assert bg5["X"][0].shape == (56, 56)
    assert gate5["N"] == 56
    assert gate5["hermiticity_max_err"] <= 1e-15
    assert gate5["radial_casimir_4XX"] == pytest.approx(45.0, abs=1e-12)
    assert gate5["radial_casimir_max_err"] <= 1e-12
    assert gate5["so5_algebra_max_err"] <= 1e-13
    assert gate5["box_x_eq_4x_max_err"] <= 1e-13

    data = _load_strict_json("module2a_results.json")
    spectra = data["s4_spectra_n1_to_3"]
    assert [row["n"] for row in spectra] == [1, 2, 3]
    for row, exp_n, exp_N, exp_hs in zip(spectra, (1, 2, 3), (4, 10, 20), (35, 140, 371)):
        assert row["N"] == exp_N
        assert row["n_exact_gauge_zeros"] == exp_N**2 - 1
        assert row["gauge_zero_residual_fro"] <= 1e-12
        assert row["quad_spin2_14_cov_R1"] == pytest.approx(8.0 / (exp_n * (exp_n + 4)), abs=1e-12)
        assert row["radial_scalar_cov_R1"] == pytest.approx(48.0 / (exp_n * (exp_n + 4)), abs=1e-12)
        assert row["n_cov_flat_hs_modes"] == exp_hs
        assert row["critical_m0_sq_R1"] == pytest.approx(16.0 / (exp_n * (exp_n + 4)), abs=1e-12)
        if exp_n >= 2:
            assert row["tangent_spin2_35p_cov_R1"] == pytest.approx(32.0 / (exp_n * (exp_n + 4)), abs=1e-12)
    assert data["s4_n4_orbital_check"]["quad_spin2_14_cov_R1"] == pytest.approx(0.25, abs=1e-12)

    # D=6 vs D=10 1-loop supertrace protection
    st = data["s4_one_loop_supertraces"]
    assert len(st) == 6
    for entry in st:
        assert abs(entry["STr_M0"]) <= 1e-12
        assert abs(entry["STr_M2"]) / entry["F_sq_norm_pos"] <= 1e-12
        if entry["D"] == 6:
            assert entry["STr_M4_over_F_sq_norm"] == pytest.approx(2.0, abs=1e-11)
        elif entry["D"] == 10:
            assert abs(entry["STr_M4_over_F_sq_norm"]) <= 1e-12
            assert abs(entry["STr_M6"]) / entry["F_sq_norm_pos"] <= 1e-12
    for row in data["d10_suppression_summary"]:
        assert row["suppression_ratio_D6_over_D10_m0sq25"] > 100.0


def test_module2a_lorentzian_krein_and_brst_positivity() -> None:
    """Verify exact Sylvester inertia law and on-shell BRST TT spin-2 ghost freedom."""
    data = _load_strict_json("module2a_results.json")
    krein = data["lorentzian_finite_n_krein_audit"]
    assert [row["n"] for row in krein] == [1, 2, 3]
    for row in krein:
        d_su = row["d_su"]
        assert row["unconstrained_negative_control"]["n_neg_ghosts"] == d_su
        vl = row["constrained_V_L_inertia"]
        kgh = row["K_gh_Lor_inertia"]
        assert vl["sylvester_identity_err"] == 0
        assert vl["n_neg"] == kgh["n_pos_spacelike"]
        assert vl["n_zero_null_gauge"] == kgh["n_zero_null"]
        assert vl["n_pos"] == 3 * d_su + kgh["n_neg_timelike"]
        tt = row["pure_spatial_TT_subspace"]
        assert tt["dim"] == 3 * d_su
        assert tt["C_lor_max_err"] <= 1e-12
        assert tt["G_kin_min"] == pytest.approx(1.0, abs=1e-11)
        assert tt["G_kin_max"] == pytest.approx(1.0, abs=1e-11)
        assert row["spatial_quadrupole_spin2_check"]["G_kin_norm"] == pytest.approx(1.0, abs=1e-12)

    semi = data["semiclassical_so41_flrw_brst_audit"]
    assert semi["unconstrained_spin2_10comp"]["n_neg_ghosts"] == 3
    on_tt = semi["on_shell_spin2_brst_tt"]
    assert on_tt["n_physical_helicities"] == 2
    assert on_tt["n_neg_ghosts"] == 0
    assert on_tt["min_physical_krein_norm"] == pytest.approx(1.0, abs=1e-12)
    assert semi["spin1_brst_checks"]["null_on_shell_4d"]["n_neg_constrained"] == 0
    assert semi["spin1_brst_checks"]["null_on_shell_4d"]["n_pos_physical"] == 2
    assert semi["spin1_brst_checks"]["spacelike_off_shell_negative_control_4d"]["n_neg_constrained"] == 1
    assert semi["flrw_speed_of_light_sq"] == pytest.approx(1.0 / 3.0, abs=1e-12)


def test_heldout_pfaffian_conjugation_and_module2b_cs_gn() -> None:
    """Verify Pfaffian conjugation no-go on fresh random N=4 matrices and check module2b results."""
    rng = np.random.default_rng(20261202)
    N = 4
    T = common.su_n_basis(N)
    d_su = N**2 - 1

    def rand_herm(scale: float = 0.7) -> np.ndarray:
        coeffs = rng.normal(0.0, scale, size=d_su)
        return np.tensordot(coeffs, T, axes=(0, 0))

    X = [rand_herm() for _ in range(10)]
    X_flip_3d = [X[0], -X[1], -X[2], -X[3]] + X[4:]
    X_flip_x0 = [-X[0]] + X[1:]

    sigs = mod2b.bd.build_clifford_algebra(10)["sigmas_weyl"]
    U3 = np.real(sigs[1] @ sigs[2] @ sigs[3])
    U_big = np.kron(U3, np.eye(d_su, dtype=np.complex128))

    D_orig = mod2b.build_dirac_10d_weyl(X, T, sigs)
    D_3d = mod2b.build_dirac_10d_weyl(X_flip_3d, T, sigs)
    D_x0 = mod2b.build_dirac_10d_weyl(X_flip_x0, T, sigs)

    # Check skew-symmetry, U3 orthogonality, and exact conjugation identities independently
    assert np.max(np.abs(D_orig + D_orig.T)) <= 1e-13
    assert np.max(np.abs(U3.T @ U3 - np.eye(16))) <= 1e-14
    assert np.linalg.det(U3) == pytest.approx(1.0, abs=1e-13)
    assert np.max(np.abs(D_3d - (U_big @ (-D_x0) @ U_big.T))) <= 1e-13
    assert np.max(np.abs(D_orig.conj() - (-D_x0))) <= 1e-13

    def _log_abs_det_svd(M: np.ndarray) -> float:
        s = np.linalg.svd(M, compute_uv=False)
        return float(np.sum(np.log(s)))

    assert abs(_log_abs_det_svd(D_3d) - _log_abs_det_svd(D_orig)) <= 1e-11
    assert abs(_log_abs_det_svd(D_x0) - _log_abs_det_svd(D_orig)) <= 1e-11

    data = _load_strict_json("module2b_results.json")
    gate0 = data["test1_gate0_and_n23"]["gate0_3d_pv_fermion"]
    assert gate0["c3_rel_err"] <= 1e-4
    n23 = data["test1_gate0_and_n23"]["n2_n3_mw_reality"]
    assert n23["N2"]["pf_is_real"] and n23["N2"]["imag_over_abs_pf"] <= 1e-12
    assert n23["N3"]["pf_is_real"] and n23["N3"]["imag_over_abs_pf"] <= 1e-12

    conj = data["test1_pfaffian_parity_conjugation_identity"]
    assert conj["matrix_conjugation_identity_err"] <= 1e-13
    assert conj["abs_pf_even_rel_err"] <= 1e-12
    assert conj["pf_parity_conj_rel_err"] <= 1e-12

    cs = data["test1_chiral_6d_cs_induction_audit"]
    for zero_key in (
        "N6_static_X0_0_chiral_6D",
        "N6_missing_X9_0_X0_int",
        "N6_commuting_6D_X0_int",
        "N6_factorized_X0_ext_only",
    ):
        assert abs(cs[zero_key]["alpha_CS_ind_euc_phase_pf"]) <= 1e-10
        assert abs(cs[zero_key]["alpha_CS_ind_lorentzian_real"]) <= 1e-10
    for nonzero_key in (
        "N6_X0_internal_VEV_chiral_6D",
        "N6_X0_coupled_H_chiral_6D",
        "N4_S2_4_X0_nonzero_6D_flux",
    ):
        assert abs(cs[nonzero_key]["linear_deriv_at_0"]) <= 1e-4
        assert abs(cs[nonzero_key]["alpha_CS_ind_euc_phase_pf"]) > 1.0
        assert cs[nonzero_key]["euclidean_real_action_even_rel_err"] <= 1e-12

    # Emergent G_N checks & Jensen convexity invariant
    gn = data["test2_one_loop_emergent_gn"]
    a1 = gn["heat_kernel_a1_coefficients"]
    assert a1["scalar_minimal_xi0"] == pytest.approx(1.0 / 6.0, abs=1e-12)
    assert a1["scalar_conformal_xi16"] == pytest.approx(0.0, abs=1e-12)
    assert a1["mw_10d_spinor_4weyl"] == pytest.approx(2.0 / 3.0, abs=1e-12)
    assert a1["gauge_vector_plus_2ghosts"] == pytest.approx(-2.0 / 3.0, abs=1e-12)
    assert a1["total_10d_ikkt_multiplet_xi0"] == pytest.approx(1.0, abs=1e-12)
    assert abs(a1["total_10d_ikkt_multiplet_xi16"]) <= 1e-12

    for row in gn["fuzzy_6d_compactifications"]:
        if row["label"] == "Commuting_diag_N4_control":
            assert abs(row["inv16piGN_xi16_analytic_jensen"]) <= 1e-12
        else:
            val_j = row["inv16piGN_xi16_analytic_jensen"]
            val_q = row["inv16piGN_xi16_quad_Lam1000"]
            assert val_j > 0.0 and val_q > 0.0
            assert abs(val_q - val_j) / val_j <= 5e-3
    assert gn["magnetized_t6_landau_tower"]["inv16piGN_xi16_landau"] > 0.0
    w10 = gn["comparison_vs_wave10_fourway_closure"]
    assert w10["w10_MPl_std_sq_over_Ms_sq"] == pytest.approx(8.0 * math.pi * w10["w10_MPl_red_sq_over_Ms_sq"], rel=1e-12)
    assert w10["w10_MPl_red_sq_over_Ms_sq"] == pytest.approx(169.8856, rel=1e-4)
    assert w10["required_N_int_matrix_rank_xi0"] == pytest.approx(163.79, rel=1e-3)


def test_heldout_n5_x5_slices_and_module2c_dof_scaling() -> None:
    """Verify held-out n=5 (N=56) X_5 slice multiplicities and Paper II / N_dS comparison."""
    bg5 = mod2a.build_s4_background(5, physical_radius=False)
    eigs = np.round(np.linalg.eigvalsh(2.0 * bg5["X"][4].real), 8)
    vals, counts = np.unique(eigs, return_counts=True)
    assert vals.tolist() == [-5.0, -3.0, -1.0, 1.0, 3.0, 5.0]
    assert counts.tolist() == [6, 10, 12, 12, 10, 6]
    assert int(np.sum(counts)) == 56

    data = _load_strict_json("module2c_results.json")
    for row in data["dof_scaling_table"]:
        n = row["n"]
        assert row["dim_H_S4"] == (n + 1) * (n + 2) * (n + 3) // 6
        assert row["dim_End_S4"] == row["dim_H_S4"] ** 2
        assert row["dim_End_S2_hor"] == (n + 1) ** 2
        assert row["dim_slice_equator_S4"] == (n // 2 + 1) * (n - n // 2 + 1)
        assert 4 * row["dim_slice_equator_S4"] <= (n + 2) ** 2

    cosmo = data["cosmological_paper2_and_nds_comparison"]
    exps = cosmo["fitted_asymptotic_exponents_n200_to_3200"]
    assert 2.95 <= exps["dim_H_S4_exponent"] <= 3.01
    assert 5.95 <= exps["dim_End_S4_exponent"] <= 6.01
    assert 1.98 <= exps["dim_End_S2_horizon_exponent"] <= 2.01
    assert 1.98 <= exps["dim_equator_slice_S4_exponent"] <= 2.01

    reg_a = cosmo["regime_A_n_eq_R_dS_over_lP"]
    assert 0.4 < reg_a["ratio_S2_horizon_End_to_N_punc"] < 0.55
    assert reg_a["log10_S4_bulk_End_excess_over_k_dS"] > 240.0
    reg_b = cosmo["regime_B_dim_H_eq_N_dS_holographic_matrix"]
    assert reg_b["dim_End_S4_matched_eq_k_dS"] == pytest.approx(cosmo["constants"]["k_dS"], rel=1e-12)
    r_ds = cosmo["constants"]["R_dS_over_lP"]
    n_b = reg_b["n_bulk_for_dim_H_eq_N_dS"]
    assert reg_b["orbital_step_spacing_R_over_n_lP"] == pytest.approx(r_ds / n_b, rel=1e-12)
    assert reg_b["implied_L_nc_R_over_sqrt_n_lP"] == pytest.approx(r_ds / math.sqrt(n_b), rel=1e-12)


def test_lean4_theorems_offline_compile() -> None:
    """Verify Init-only Lean 4.36.0 file compiles with 0 sorry, 0 warnings, and allowed axioms."""
    lean_file = PKG_DIR / "wave11_pillar2_lorentzian_ikkt_theorems.lean"
    assert lean_file.exists()
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([LEAN_BIN, str(lean_file)], capture_output=True, text=True, env=env, check=False)
    assert proc.returncode == 0, f"Lean compile failed:\n{proc.stdout}\n{proc.stderr}"
    combined = proc.stdout + "\n" + proc.stderr
    assert "error:" not in combined.lower()
    assert "warning:" not in combined.lower()
    assert "sorryAx" not in combined
    expected_theorems = [
        "Wave11Pillar2.s4_hilbert_dim_slice_sum",
        "Wave11Pillar2.s4_spin2_casimir_gap_scaling",
        "Wave11Pillar2.s4_d10_one_loop_supertrace_protection",
        "Wave11Pillar2.lorentzian_brst_no_ghost_positivity",
        "Wave11Pillar2.pfaffian_parity_symmetry_no_go",
        "Wave11Pillar2.induced_gn_a1_weights_and_flux_convexity",
        "Wave11Pillar2.s4_bulk_vs_horizon_dof_inequalities",
    ]
    allowed_axioms = {"propext", "Classical.choice", "Quot.sound"}
    for thm in expected_theorems:
        m = re.search(rf"'{re.escape(thm)}' depends on axioms: \[([^\]]+)\]", proc.stdout)
        assert m is not None, f"Missing #print axioms output for {thm}"
        used = {tok.strip() for tok in m.group(1).split(",") if tok.strip()}
        assert used.issubset(allowed_axioms), f"Disallowed axioms for {thm}: {used}"


def test_arial_only_figure_triplets() -> None:
    """Verify all 3 figure triplets exist and PDFs embed only Arial fonts with zero ???."""
    fig_dir = PKG_DIR / "figures"
    stems = [
        "fig1_s4_spin2_and_d10_supertrace",
        "fig2_lorentzian_ghost_audit_and_induced_cs",
        "fig3_emergent_gn_and_horizon_dof_scaling",
    ]
    for stem in stems:
        for ext in (".png", ".pdf", ".svg"):
            p = fig_dir / f"{stem}{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing/empty figure {p}"
        pdf_path = fig_dir / f"{stem}.pdf"
        pf = subprocess.run([PDF_FONTS_BIN, str(pdf_path)], capture_output=True, text=True, check=True)
        font_lines = [ln for ln in pf.stdout.splitlines()[2:] if ln.strip()]
        assert font_lines, f"No fonts found in {pdf_path}"
        for ln in font_lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font {font_name!r} in {pdf_path}"
        pt = subprocess.run([PDF_TEXT_BIN, str(pdf_path), "-"], capture_output=True, text=True, check=True)
        assert "???" not in pt.stdout, f"Corrupted glyphs ('???') in {pdf_path}"
