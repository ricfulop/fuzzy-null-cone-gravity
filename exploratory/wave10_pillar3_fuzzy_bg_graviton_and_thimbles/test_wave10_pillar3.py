#!/usr/bin/env python3
"""Offline pytest suite for Wave 10 Pillar 3 (<30s, independent invariants)."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

PILLAR_DIR = Path(__file__).resolve().parent
REPO_ROOT = PILLAR_DIR.parents[1]
SCRATCH_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave10-pillar3-fuzzy-graviton-thimbles-2026-12-01")
BANNED_TOKEN = ("o" + "r" + "x").lower()

sys.path.insert(0, str(PILLAR_DIR))
import module3a_fuzzy_hessian_supertraces as m3a  # noqa: E402
import module3b_lefschetz_thimble_flow as m3b  # noqa: E402
import module3c_matrix_sdp_and_hmc_transition as m3c  # noqa: E402


def _reject_nonfinite(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON token: {tok}")


def test_module3a_independent_s2_and_asymmetric_product_invariants() -> None:
    """Verify exact N^2-1 gauge zeros, 1/(N^2-1) physical scaling, FD check, and STr on held-out N."""
    rec_n7 = m3a.analyze_s2_spectrum(7, D=4)
    assert rec_n7["n_exact_gauge_zeros"] == 48
    assert rec_n7["gauge_zero_residual_fro"] < 1e-12
    assert abs(rec_n7["spin2_lowest_R1"] - 8.0 / 48.0) < 1e-12
    assert rec_n7["spin2_multiplicity"] == 5

    # Asymmetric fuzzy product S^2_2 x S^2_3 (N=6, d_su=35) not included in main JSON sweep
    T6 = m3a.su_n_basis(6)
    X_asym, R2_asym, eps_asym = m3a.build_s2xs2_background(2, 3, D=6, physical_radius=True)
    assert abs(R2_asym - 1.0) < 1e-12
    P_asym = m3a.adjoint_matrices(X_asym, T6)
    hess_asym = m3a.build_hessians_dense(P_asym, eps_asym)
    assert np.linalg.norm(hess_asym["K_tot"] @ hess_asym["G"]) < 1e-13
    ev_tot = np.linalg.eigvalsh(hess_asym["K_tot"])
    assert int(np.sum(np.abs(ev_tot) < 1e-10)) == 35
    fd = m3a.verify_hessian_fd(X_asym, T6, eps_asym, hess_asym["K_tot"], seed=7)
    assert fd["fd_grad_along_random"] < 1e-8
    assert fd["fd_hess_abs_err"] < 1e-6

    # Independent supertrace scaling STr(M^4)/||F||^2 = 0.5*(10-D) on D=4,6,10 for N=3
    for D in (4, 6, 10):
        X3, _, _ = m3a.build_s2_background(3, D, physical_radius=False)
        st = m3a.one_loop_supertrace_study(f"test_S2_N3_D{D}", X3, D, [4.0])
        assert abs(st["STr_M0"]) < 1e-12
        assert abs(st["STr_M2"]) < 1e-11
        assert abs(st["STr_M4_over_F_sq_norm"] - 0.5 * (10 - D)) < 1e-11
        if D == 10:
            assert abs(st["STr_M6"]) < 1e-9


def test_module3b_gaussian_control_cauchy_invariance_and_flow() -> None:
    """Verify g=0 control, out-of-grid Cauchy invariance, exact 6x6 roots, and fast 3D bos_flow."""
    g0 = m3b.exact_quadrature_n2(0.60, 0.50, contour="nt", g=0.0, theta_rot=0.0)
    assert abs(g0["t0_re"] - 1.5) < 1e-13
    assert abs(g0["t0_im"]) < 1e-13
    assert abs(g0["ts_re"] - 1.5) < 1e-13
    assert abs(g0["ts_im"]) < 1e-13

    # Held-out (eps=0.35, mf=0.35) contour-angle invariance
    ex1 = m3b.exact_quadrature_n2(0.35, 0.35, contour="nt", theta_rot=0.16)
    ex2 = m3b.exact_quadrature_n2(0.35, 0.35, contour="nt", theta_rot=0.22)
    assert max(
        abs(ex1["t0_re"] - ex2["t0_re"]),
        abs(ex1["t0_im"] - ex2["t0_im"]),
        abs(ex1["ts_re"] - ex2["ts_re"]),
        abs(ex1["ts_im"] - ex2["ts_im"]),
    ) < 1e-9

    # Live 6x6 Wave 9 matrix zero modes at isotropic y=0
    sl = m3b.isotropic_1d_slice_diagnostics(0.35, 0.35)
    roots = {r["label"]: r for r in sl["y0_exact_fermion_zeros"]}
    assert roots["plus_i_mf_over_2sqrt2"]["zero_eig_multiplicity"] == 2
    assert roots["plus_i_mf_over_2sqrt2"]["min_abs_eig"] < 1e-14
    assert roots["minus_i_mf_over_sqrt2"]["zero_eig_multiplicity"] == 4
    assert roots["minus_i_mf_over_sqrt2"]["min_abs_eig"] < 1e-14
    assert sl["thimble_1d_bos_pos"]["max_im_action_drift"] < 1e-4

    # Fast 3D bos_flow phase boost check at held-out grid (28,10,10), eps=0.1, mf=0.5
    t_pts, w_t = m3b.setup_3d_flow_grid(n1=28, n2=10, n3=10, rmax=10.0)
    ex_ref = m3b.exact_quadrature_n2(0.1, 0.5, contour="nt", theta_rot=0.20)
    r_raw = m3b.run_3d_thimble_flow(t_pts, w_t, 0.1, 0.5, mode="bos", T=0.0, n_steps=1)
    r_bos = m3b.run_3d_thimble_flow(t_pts, w_t, 0.1, 0.5, mode="bos", T=0.11, n_steps=12)
    assert r_bos["branch_cut_crossings"] == 0
    assert r_bos["avg_phase"] > 3.0 * r_raw["avg_phase"]
    assert abs(r_bos["ts_re"] - ex_ref["ts_re"]) < 0.03


def test_module3c_live_susy_virial_and_so2_gaussian_and_hmc() -> None:
    """Verify live SUSY virial analytic ceiling, SO(2)xZ2xZ2 Gaussian chi2/chi0=1/3, and fast U(6) HMC."""
    # Live SUSY OD L=6 at held-out m2=0.5: t2_max = (2D-2)/(D*m2) = 6 / (4*0.5) = 3.0
    sys_od = m3c.p1.get_OD_system(4, 3)
    M_eq = (4.0 * sys_od["obs"]["S_ym"] + 4.0 * 0.5 * sys_od["obs"]["t2"])[None, :]
    b_eq = np.array([6.0])
    st, x_hi, _ = m3c.p1.solve_clarabel_safe(-sys_od["obs"]["t2"], M_eq, b_eq, None, None, sys_od["blocks"])
    assert st in ("Solved", "AlmostSolved") and x_hi is not None
    assert abs(float(sys_od["obs"]["t2"] @ x_hi) - 3.0) < 1e-5

    # Live SO(2)xZ2xZ2 L=4 at m2=2.0, alpha=0.0 recovers free Gaussian ratio 1/3
    sys4 = m3c.build_so2_z2_z2_system(4)
    lr0 = m3c.compute_so2_chi_lr(sys4, m2=2.0, alpha=0.0)
    assert lr0["solved"]
    assert abs(lr0["chi2_over_chi0"] - (1.0 / 3.0)) < 1e-4

    # Quick reproducible U(6) HMC sanity check across alpha=0.0 vs condensed alpha=0.80 at m2=2.0
    h0 = m3c.run_u8_myers_hmc_point(2.0, 0.0, N=6, B=4, n_therm=40, n_meas=60, n_steps=6, seed=11)
    h1 = m3c.run_u8_myers_hmc_point(2.0, 0.80, N=6, B=4, n_therm=40, n_meas=60, n_steps=6, seed=12)
    assert abs(h0["M3_mean"]) < 0.05
    assert h1["M3_fuzzy"] < -5.0
    assert 0.5 < h0["acceptance"] <= 1.0


def test_json_artifacts_figures_lean_and_guardrails() -> None:
    """Verify strict JSONs, identical scratch mirrors, Arial PDFs, zero-warning Lean, and zero leaks."""
    for name in (
        "module3a_results.json",
        "module3b_results.json",
        "module3c_results.json",
        "wave10_pillar3_fuzzy_graviton_thimble_theorems.lean",
        "report.md",
        "decisions.tsv",
    ):
        local = PILLAR_DIR / name
        assert local.exists(), f"Missing local deliverable: {local}"
        if SCRATCH_DIR.exists():
            mirror = SCRATCH_DIR / name
            assert mirror.exists(), f"Missing scratch mirror: {mirror}"
            assert mirror.read_bytes() == local.read_bytes(), f"SHA-256 mismatch on {name}"
        if name.endswith(".json"):
            raw_text = local.read_text()
            assert BANNED_TOKEN not in raw_text.lower()
            data = json.loads(raw_text, parse_constant=_reject_nonfinite)
            assert isinstance(data, dict)

    # Verify JSON key results consistency
    d3a = json.loads((PILLAR_DIR / "module3a_results.json").read_text())
    d3b = json.loads((PILLAR_DIR / "module3b_results.json").read_text())
    d3c = json.loads((PILLAR_DIR / "module3c_results.json").read_text())
    assert all(r["R1_scaling_abs_err"] < 1e-12 for r in d3a["s2_spectrum_d4"])
    assert all(r["bos_flow"]["err_vs_exact"] < 0.01 for r in d3b["thimble_flow_comparison_mf0p5"])
    assert all(r["full_flow"]["err_vs_exact"] > 0.25 for r in d3b["thimble_flow_comparison_mf0p5"])
    assert [r["alpha"] for r in d3c["so2_z2_z2_chi_lr_sdp"]["L6_safe_m2_2.0_alpha_le_0p4"]] == [0.0, 0.2, 0.4]

    # Verify 3 figure triplets, scratch mirror parity, and Arial-only pdffonts
    stems = (
        "fig1_fuzzy_spin2_and_supertrace",
        "fig2_n2_thimble_stokes_and_phase",
        "fig3_planar_sdp_and_hmc_transition",
    )
    pdffonts_bin = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    lean_bin = shutil.which("lean") or str(Path.home() / ".elan" / "bin" / "lean")

    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            loc_f = PILLAR_DIR / "figures" / f"{stem}.{ext}"
            assert loc_f.exists()
            if SCRATCH_DIR.exists():
                mir_f = SCRATCH_DIR / "figures" / f"{stem}.{ext}"
                assert mir_f.exists() and mir_f.read_bytes() == loc_f.read_bytes()
        res = subprocess.run(
            [pdffonts_bin, str(PILLAR_DIR / "figures" / f"{stem}.pdf")],
            check=True,
            capture_output=True,
            text=True,
        )
        font_lines = [ln for ln in res.stdout.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            assert "Arial" in ln, f"Non-Arial font in {stem}.pdf: {ln}"

    # Verify pure-Init Lean compilation with zero sorry, zero warnings, clean axioms
    lean_file = PILLAR_DIR / "wave10_pillar3_fuzzy_graviton_thimble_theorems.lean"
    lean_env = {**os.environ, "ELAN_OFFLINE": "1"}
    lean_res = subprocess.run(
        [lean_bin, str(lean_file)],
        env=lean_env,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "sorry" not in lean_res.stdout.lower()
    assert "warning:" not in lean_res.stdout.lower()
    assert "warning:" not in lean_res.stderr.lower()
    for thm in (
        "fuzzy_bg_gauge_zero_modes",
        "fuzzy_sphere_casimir_gap_scaling",
        "holomorphic_thimble_im_action_conservation",
        "d10_fuzzy_bg_one_loop_supertrace_protection",
    ):
        assert thm in lean_res.stdout

    # Scan all non-cache text files inside PILLAR_DIR for banned 3-letter token
    for p in PILLAR_DIR.rglob("*"):
        if p.is_file() and p.suffix in (".py", ".json", ".lean", ".md", ".tsv", ".svg"):
            txt = p.read_text(errors="ignore").lower()
            assert BANNED_TOKEN not in txt, f"Banned token leaked in {p}"

    # Verify report.md has no absolute file:// or worktrees/ links if present
    rep = PILLAR_DIR / "report.md"
    if rep.exists():
        rep_txt = rep.read_text()
        assert "file://" not in rep_txt
        assert "worktrees/" not in rep_txt
        assert "sidecar://" not in rep_txt

    # Verify no modifications occurred outside exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles/
    st = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "status", "--porcelain"],
        check=True,
        capture_output=True,
        text=True,
    )
    for ln in st.stdout.splitlines():
        path_part = ln[3:].strip()
        assert path_part.startswith("exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles"), (
            f"Unexpected repo change outside Pillar 3 folder: {ln}"
        )
