#!/usr/bin/env python3
"""Verification test suite for Wave 9 Wall 1B (Non-Meromorphic Unitarity & 6-Pt / Level-4 Closure)."""

from __future__ import annotations

import json
import math
import re
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import prong1_nonmeromorphic_unitarity_bootstrap as p1  # noqa: E402
import prong2_6pt_hodges_and_level4_closure as p2  # noqa: E402
import wave9_common as wc  # noqa: E402
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall1-nonmeromorphic-6pt-2026-12-01"
)
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
BANNED_TOKEN = "".join(("o", "r", "x"))
BANNED_RE = re.compile(rf"\b{BANNED_TOKEN}\b", re.IGNORECASE)


def _load_strict_json(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    assert not BANNED_RE.search(text), f"Banned token in {path}"
    assert BANNED_TOKEN not in text.lower(), f"Banned substring in {path}"

    def _reject_nonfinite(tok: str) -> None:
        raise AssertionError(f"Non-finite JSON constant {tok!r} in {path}")

    return json.loads(text, parse_constant=_reject_nonfinite)


def test_repo_and_scratch_hygiene_and_strict_json() -> None:
    """All repo & scratch files exist, are clean of banned tokens, and parse strictly."""
    for base in (THIS_DIR, SCRATCH_DIR):
        p1 = base / "prong1_nonmeromorphic_results.json"
        p2 = base / "prong2_6pt_level4_results.json"
        assert p1.exists() and p2.exists(), f"Missing results JSON under {base}"
        _load_strict_json(p1)
        _load_strict_json(p2)
        for ext in ("*.py", "*.lean", "*.md", "*.tsv", "*.svg"):
            for fp in base.rglob(ext):
                txt = fp.read_text(encoding="utf-8", errors="ignore")
                assert not BANNED_RE.search(txt), f"Banned word-boundary token in {fp}"
                assert BANNED_TOKEN not in txt.lower(), f"Banned substring in {fp}"


def test_prong1_benchmarks_unitarity_ceilings_and_controls() -> None:
    """Prong 1 satisfies Attack 1/2 parity, monotone unitarity contraction, Farkas ceilings, and controls."""
    d1 = _load_strict_json(THIS_DIR / "prong1_nonmeromorphic_results.json")
    bench = d1["benchmarks"]
    for lbl, err in bench["row_parity_max_rel_err"].items():
        assert err < 1e-12, f"Attack 1 parity error {err} on {lbl}"
    assert bench["typeII_VS_g0_err"] < 1e-12
    assert bench["heterotic_g0_err"] < 1e-12
    assert bench["unitarity_conversion_max_rel_err"] < 1e-12
    assert bench["unitarity_conversion_8piG1_prefactor"] == 8.0

    # Regime (a) linear positivity baseline
    ra = d1["regime_a_unbounded_linear"]
    assert ra["R10_p0995_full6"]["g0_max"] > 34.0
    assert ra["R12_p0995_full6"]["g0_max"] <= ra["R10_p0995_full6"]["g0_max"] + 1e-4
    assert ra["R12_p0995_full6"]["g0_max"] > 33.5
    assert ra["R10_p0995_full6"]["typeII_VS_contained"] is True
    assert ra["R12_p0995_full6"]["typeII_VS_contained"] is True

    # Regime (b) pure continuum Farkas ceilings: J<=40 <= J<=60 <= J<=80 <= full-b
    ceils_b = d1["regime_b_ceilings_M_max"]
    assert 0.0 < ceils_b["pure_J40"]["M_new_max_std"] <= ceils_b["pure_J60"]["M_new_max_std"] + 1e-4
    assert ceils_b["pure_J60"]["M_new_max_std"] <= ceils_b["pure_J80"]["M_new_max_std"] + 1e-4
    assert ceils_b["pure_J80"]["M_new_max_std"] <= ceils_b["pure_full_b"]["M_new_max_std"] + 1e-3
    assert 0.05 < ceils_b["R10_eik_r3"]["M_new_min_std"] < 0.15
    assert ceils_b["R10_eik_r3"]["farkas_low"]["certified_infeasible"] is True
    for cname, cdat in ceils_b.items():
        assert cdat["status"] == "certified_bracket", f"{cname} status={cdat['status']}"
        assert cdat["farkas"]["certified_infeasible"] is True

    # Regime (b) pure J<=60 and eikonal-tailed islands contract under strong coupling & keep symmetric f0
    j60_feas = [r for r in d1["regime_b_continuum_j60"] if r.get("feasible")]
    assert len(j60_feas) >= 3
    assert j60_feas[0]["g0_max"] <= ra["R10_p085_4curve_J60"]["g0_max"] + 1e-3
    assert j60_feas[-1]["g0_max"] < j60_feas[0]["g0_max"]
    r10_eik = [r for r in d1["regime_b_eikonal_R10"] if r.get("feasible")]
    assert len(r10_eik) >= 3
    assert r10_eik[-1]["g0_max"] < max(r["g0_max"] for r in r10_eik)
    eik_by_x = {round(float(r["M_new_over_MPl_std"]), 2): r for r in r10_eik}
    assert eik_by_x[0.35]["f0_min"] < -25.0 and eik_by_x[0.35]["f0_max"] > 25.0
    assert abs(eik_by_x[0.35]["f0_min"] + eik_by_x[0.35]["f0_max"]) < 0.1
    assert eik_by_x[0.50]["f0_min"] < -3.0 and eik_by_x[0.50]["f0_max"] > 3.0
    assert abs(eik_by_x[0.50]["f0_min"] + eik_by_x[0.50]["f0_max"]) < 0.05

    # Regime (c) BH continuum cuts & detached [M_min, M_max] feasibility intervals
    ga = d1["global_audit"]
    assert ga["all_pure_bh_no_eik_farkas_certified"] is True
    assert ga["max_rel_dual_gap"] < 1e-4
    assert ga["max_rel_eq_res"] < 1e-5
    assert ga["worst_psd_eig"] >= -5e-5
    assert ga["unitarity_capped_worst_psd_eig"] >= -5e-5

    ceils_c = d1["regime_c_ceilings_M_max"]
    for ckey in ("R10_bh_std_r084", "R10_bh_absorbed_084", "R12_bh_absorbed_084"):
        assert 0.35 < ceils_c[ckey]["M_new_max_std"] < 0.85
        assert ceils_c[ckey]["status"] == "certified_bracket"
        assert ceils_c[ckey]["farkas"]["certified_infeasible"] is True
        assert ceils_c[ckey]["farkas_low"]["certified_infeasible"] is True
    # R=12 absorbed BH strictly excludes canonical 8*pi*G=1 (0.1995) below detached window
    assert ceils_c["R12_bh_absorbed_084"]["M_new_min_std"] > 0.20

    # Positive & Negative controls
    ctrl = d1["controls"]
    pos_box = ctrl["positive_controls"]["smooth_vs_continuum_box"]
    assert pos_box["zero_narrow_poles"] is True
    assert pos_box["satisfies_Imf_le_2"] is True and pos_box["peak_Im_fJ_8piG1"] <= 2.0

    pos_cl = ctrl["positive_controls"]["clarabel_unitarity_box_x0p20"]
    assert pos_cl["feasible"] is True
    assert pos_cl["max_imf_sc"] <= 2.0 + 1e-7
    assert pos_cl["max_imf_cp_diag"] <= 2.0 + 1e-7
    assert abs(pos_cl["dual_target_dot_g0"] - 1.0) < 1e-4
    assert abs(pos_cl["dual_g0_upper_bound_check"] - pos_cl["g0_max"]) < 1e-3
    assert isinstance(pos_cl["box_dual_margin_VS"], float)

    neg_u = ctrl["negative_controls"]["unitarity_ceiling_violation"]
    assert neg_u["physical_cap_Imf_2_feasible"] is False
    assert neg_u["physical_cap_Imf_2_farkas"]["certified_infeasible"] is True
    assert neg_u["unphysical_cap_Imf_4_feasible"] is True

    neg_c = ctrl["negative_controls"]["cemz_shapiro_causality_violation"]
    assert neg_c["EH_min_Re_delta_s6p5"] > 0.0
    assert neg_c["R3_uncompleted_a3_4_min_Re_delta"] < 0.0
    assert neg_c["cemz_violated"] is True
    assert neg_c["kappa4_eikonal_gn0p1_feasible"] is False


def test_prong2_6pt_hodges_win2_sdp_and_level4() -> None:
    """Prong 2 satisfies 65-digit Hodges/double-soft/factorization, N<=20 SDP, n<=40, and Level-4 Cauchy."""
    d2 = _load_strict_json(THIS_DIR / "prong2_6pt_level4_results.json")

    pa = d2["part_a_6pt_hodges"]
    assert pa["momentum_cons_err"] < 1e-55
    assert pa["invariance"]["ref_spinor_rel_err"] < 1e-50
    assert pa["invariance"]["max_minor_rel_err"] < 1e-50
    assert pa["invariance"]["max_bose_S2xS4_rel_err"] < 1e-50
    assert pa["single_soft_6plus"][-1]["S0_rel_err"] < 1e-16
    assert pa["single_soft_6plus"][-1]["S0_plus_S1_rel_err"] < pa["single_soft_6plus"][-1]["S0_rel_err"]
    assert pa["single_soft_2minus_ratio_at_1e12"] < 1e-15
    assert len(pa["all_10_three_pt_poles_EH"]) == 10
    assert pa["max_EH_3pt_pole_residue"] < 1e-15

    svd = pa["p123_factorization_2x2_svd"]
    assert svd["Pure_EH_max_abs_res_at_1e22"] < 1e-17
    assert abs(svd["Pure_EH_linear_vanishing_ratio"] - 1e-4) < 1e-6
    assert svd["R3_tree_svd_s2_over_s1"] < 1e-25
    assert svd["S24_nonstring_svd_s2_over_s1"] < 1e-25
    assert svd["sig2sq_H3_paired_svd_s2_over_s1"] < 1e-25
    assert svd["nonfactorizing_contact_defect_svd_s2_over_s1"] > 0.1

    ds = pa["simultaneous_double_soft"]
    assert ds["same_helicity_5p6p_scaling"][-1]["rel_diff_S0_prod"] < 1e-13
    assert ds["commutator_Delta_1e8"] < 1e-7
    assert ds["commutator_Delta_1e10"] < 1e-9
    assert ds["commutator_Delta_scaling_ratio"] < 0.05
    assert ds["opposite_helicity_2m5p_EH_to_R3_ratio_at_1e10"] < 1e-15

    # Win2 Heterotic SDP N_cut <= 20
    w2 = d2["part_b1_win2_het_sdp_n20"]
    assert w2["vs_win2_obstructed"]["cg_max_analytic_schur"] == 0.0
    assert abs(w2["vs_win2_obstructed"]["cg_max_clarabel"]) <= 1e-4
    ncuts = [r["N_cut"] for r in w2["het_win2_by_N"]]
    for req_n in (8, 12, 16, 20):
        assert req_n in ncuts
    for r in w2["het_win2_by_N"]:
        assert r["sdp_vs_schur_diff"] <= 1e-12
        assert r["cg_max_clarabel"] is not None

    # n <= 40 helicity-split positivity
    n40 = d2["part_b2_helicity_split_n40"]
    assert n40["n_max"] == 40 and n40["dps"] == 80
    assert n40["heterotic_massive_single_minus_gS24_max_abs_cg"] > 1.0

    # Level-4 global Cauchy (equilibrated gelsy + QR dual at n_max_cauchy=36)
    l4 = d2["part_b3_level4_cauchy"]["runs"]
    for run_name, run_dat in l4.items():
        assert run_dat["n_max_cauchy"] == 36, f"{run_name} n_max_cauchy={run_dat['n_max_cauchy']}"
        assert run_dat["overdetermination_ratio"] > 1.7, f"{run_name} overdet={run_dat['overdetermination_ratio']}"
        for fam_name, fdat in run_dat["families"].items():
            assert fdat["dual_orthogonality_err"] < 1e-10, f"{run_name}/{fam_name} orth={fdat['dual_orthogonality_err']}"
            assert fdat["exact_dual_Linf_LB"] <= fdat["in_max_rel"] + 1e-9, (
                f"{run_name}/{fam_name} dual_lb={fdat['exact_dual_Linf_LB']} > in_max_rel={fdat['in_max_rel']}"
            )

    assert l4["FullDegen_AllowN1_nExact4"]["families"]["VS_minus_EH"]["in_max_rel"] < 1e-4
    assert l4["FullDegen_AllowN1_nExact4"]["families"]["S_2_4"]["in_max_rel"] < 1e-4
    assert l4["FullDegen_AllowN1_nExact4"]["families"]["H_3_m2"]["in_max_rel"] < 1e-4
    assert l4["SpinCap_NoN1_nExact4"]["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.50
    assert l4["FullDegen_NoN1_nExact4"]["families"]["VS_minus_EH"]["exact_dual_Linf_LB"] > 0.50
    assert l4["FullDegen_AllowN1_nExact4"]["families"]["NEG_DoublePole_n2"]["oos_crs_rel"] > 1.0
    assert l4["SpinCap_NoN1_nExact4"]["families"]["NEG_Spin2_n2_viol"]["in_max_rel"] > 2e-3
    assert l4["SpinCap_NoN1_nExact4"]["families"]["NEG_Spin2_n2_viol"]["exact_dual_Linf_LB"] > 5e-4
    assert l4["SpinCap_NoN1_nExact4"]["families"]["S_2_4"]["in_max_rel"] >= l4["SpinCap_NoN1_nExact3"]["families"]["S_2_4"]["in_max_rel"] - 5e-6
    assert l4["SpinCap_NoN1_nExact4"]["families"]["H_3_m2"]["in_max_rel"] >= l4["SpinCap_NoN1_nExact3"]["families"]["H_3_m2"]["in_max_rel"] - 5e-6
    assert l4["SpinCap_AllowN1_nExact4"]["families"]["S_2_4"]["in_max_rel"] <= l4["SpinCap_NoN1_nExact4"]["families"]["S_2_4"]["in_max_rel"] + 5e-6
    assert l4["SpinCap_AllowN1_nExact4"]["families"]["H_3_m2"]["in_max_rel"] <= l4["SpinCap_NoN1_nExact4"]["families"]["H_3_m2"]["in_max_rel"] + 5e-6


def test_live_prong1_and_prong2_unit_checks() -> None:
    """Fast live unit checks executing solve_clarabel_coupled_system, bisectors, eval_M6_EH_hodges, and hygiene."""
    # 1. Synthetic Clarabel system with extreme col_scales ~ 1e-5 testing obj_scale & dual_target_dot + Farkas ray
    rng = np.random.default_rng(42)
    nvar, n_sc, n_cp = 4, 8, 3
    M_sc = rng.uniform(0.1, 1.0, size=(n_sc, nvar))
    M_0p = rng.uniform(0.2, 1.0, size=(n_cp, nvar))
    M_4p = rng.uniform(0.2, 1.0, size=(n_cp, nvar))
    M_04 = np.zeros((n_cp, nvar))
    v_g0 = np.array([1.0e4, -2.0e4, 3.0e4, 4.0e4])
    v_f0 = np.array([0.0, 2.5e4, -1.5e4, 1.0e4])
    v_a3sq = np.array([1.0, 1.0, 0.0, 0.0])
    v_a3 = np.array([0.0, 0.0, 1.0, -1.0])
    w_true = np.full(n_sc, 0.4)
    u_true = np.full(n_cp, 0.5)
    v_rhs = (w_true @ M_sc + u_true @ (M_0p + M_4p)) - 2.0 * v_g0 - 0.5 * v_f0
    inv_c = np.ones(nvar)
    res_g = p1.solve_clarabel_coupled_system(M_sc, M_0p, M_4p, M_04, v_rhs, v_g0, v_a3sq, v_a3, v_f0, inv_c, objective="g0_max")
    res_f = p1.solve_clarabel_coupled_system(M_sc, M_0p, M_4p, M_04, v_rhs, v_g0, v_a3sq, v_a3, v_f0, inv_c, objective="f0_max")
    assert res_g["feasible"] is True and abs(res_g["dual_target_dot"] - 1.0) < 1e-5
    assert res_f["feasible"] is True and abs(res_f["dual_target_dot"] - 1.0) < 1e-5

    res_inf = p1.solve_clarabel_coupled_system(M_sc, M_0p, M_4p, M_04, 100.0 * v_rhs, v_g0, v_a3sq, v_a3, v_f0, inv_c, objective="g0_max")
    assert res_inf["feasible"] is False and (res_inf.get("farkas") or {}).get("certified_infeasible") is True

    # 2. Live bisector tests: uncertified_bracket safeguard & certified bracketing
    unc = p1.bisect_m_new_ceiling(
        lambda x: {"feasible": x <= 0.3, "g0": 10.0, "rel_dual_gap": 0.0, "status": "Solved" if x <= 0.3 else "InsufficientProgress", "farkas": {"certified_infeasible": False}},
        0.2, 0.6, n_bisect=5,
    )
    assert unc["status"] == "uncertified_bracket"

    lo_b = p1.bisect_m_new_lower(
        lambda x: {"feasible": x >= 0.25, "g0": 5.0, "rel_dual_gap": 0.0, "status": "Solved" if x >= 0.25 else "PrimalInfeasible", "farkas": {"certified_infeasible": x < 0.25}},
        0.1, 0.4, n_bisect=12,
    )
    assert lo_b["low_status"] == "certified_lower_bracket" and abs(lo_b["M_new_min_std"] - 0.25) < 1e-3

    # 3. Live 6-pt Hodges evaluation invariance at 55 digits
    with mp.workdps(55):
        ls6, tl6 = p2.make_generic_npt(6, scale="0.7")
        m_a = p2.eval_M6_EH_hodges(ls6, tl6, del_r=(0, 1, 2), del_c=(3, 4, 5))
        m_b = p2.eval_M6_EH_hodges(ls6, tl6, del_r=(1, 3, 5), del_c=(0, 2, 4))
        m_r = p2.eval_M6_EH_hodges(
            ls6, tl6,
            ref_x=[mp.mpc("0.31", "0.77"), mp.mpc("-0.91", "0.19")],
            ref_y=[mp.mpc("0.64", "-0.55"), mp.mpc("0.18", "0.83")],
        )
        perm = [1, 0, 5, 2, 4, 3]
        m_p = p2.eval_M6_EH_hodges([ls6[i] for i in perm], [tl6[i] for i in perm])
        assert float(abs(m_a - m_b) / abs(m_a)) < 1e-40
        assert float(abs(m_a - m_r) / abs(m_a)) < 1e-40
        assert float(abs(m_a - m_p) / abs(m_a)) < 1e-40

    # 4. wave9_common non-finite and banned-token guards
    with pytest.raises(AssertionError):
        wc.check_clean_and_finite({"bad": float("nan")})
    with pytest.raises(AssertionError):
        wc.check_clean_and_finite({"bad": BANNED_TOKEN})

    # 5. Live Attack 1 eval_row_mp parity check for b-continuum k4_0 (c4) 32-pt GL quadrature
    ctx_lite = p1.a1.build_context(p1.a1.MODE_COUPLED, R=10, p_max_f=0.85, p_ir_f=0.01, n_m2=6, n_b=6, dps=35)
    sl_l = ctx_lite["sl"]
    p_f, meas_f, Phi_b = ctx_lite["p_fine_f"], ctx_lite["meas_fine_f"], ctx_lite["Phi_base_fine_f"]
    p2_f = p_f * p_f
    p4_f = p2_f * p2_f
    m2_v, m_v = 100.0, 10.0
    m2sq = m2_v * m2_v
    dmp = m2_v - p2_f
    dpp = m2_v + p2_f
    th = 2.0 * np.arcsin(p_f / m_v)
    sq = np.sqrt(np.where(th > 1e-12, th / np.sin(th), 1.0))
    base_k4_coeff = p4_f * (-(4.0 * m2sq + m2_v * p2_f - 3.0 * p4_f)) / (m2_v * (dmp ** 2) * dpp)
    k4_jj_coeff = p4_f * (2.0 * p2_f * dmp) / (m2_v * (dmp ** 2) * dpp)
    xq32, wq32 = p1.leggauss(32)
    ba, bb = 120.0, 140.0
    b_q = 0.5 * (bb - ba) * xq32 + 0.5 * (bb + ba)
    wt_q = b_q * (0.5 * (bb - ba) * wq32)
    wt_sum = float(np.sum(wt_q))
    J0v = p1.sp_j0((0.5 * m_v) * b_q[:, None] * th[None, :]) * sq[None, :]
    J0_avg = (wt_q @ J0v) / wt_sum
    jj_avg = float(np.sum(wt_q * (0.25 * (b_q * b_q) * m2_v)) / wt_sum)
    k4_fixed = p1._b_continuum_k4_0(J0_avg, jj_avg, m2_v, p2_f, dmp, base_k4_coeff, k4_jj_coeff, meas_f, Phi_b)
    k4_ref = np.zeros_like(k4_fixed)
    for ib, bv in enumerate(b_q):
        r0p_mp, _, _ = ctx_lite["eval_row_mp"](("r2_2x2", m2_v, float(bv)))
        k4_ref += (wt_q[ib] / wt_sum) * np.array([float(x) for x in r0p_mp[sl_l["c4"]]])
    rel_k4_err = float(np.linalg.norm(k4_fixed - k4_ref) / max(1e-30, float(np.linalg.norm(k4_ref))))
    assert rel_k4_err < 1e-12, f"b-continuum k4_0 mismatch vs Attack 1 mpmath: {rel_k4_err}"


def test_lean_theorems_compile_zero_warnings_standard_axioms() -> None:
    """Lean 4.36.0 theorems compile cleanly with zero warnings, zero sorry, standard axioms only."""
    lean_file = THIS_DIR / "wall1_wave9_nonmero_6pt_theorems.lean"
    proc = subprocess.run([str(LEAN_BIN), str(lean_file)], capture_output=True, text=True, check=True)
    out = proc.stdout + "\n" + proc.stderr
    assert "warning:" not in out.lower() and "sorry" not in out.lower()
    expected = (
        "Wave9Wall1B.partial_wave_unitarity_disk_bounds",
        "Wave9Wall1B.monotone_feasible_set_contraction_under_cap",
        "Wave9Wall1B.monotone_dual_farkas_exclusion_under_cap",
        "Wave9Wall1B.gn_m2_suppressed_spectral_weight_bound",
        "Wave9Wall1B.six_pt_three_particle_rank1_factorization_identity",
        "Wave9Wall1B.simultaneous_double_soft_commutator_identity",
        "Wave9Wall1B.strong_coupling_and_6pt_exclusion_conjunction",
    )
    for thm in expected:
        assert thm in out, f"Missing Lean theorem {thm}"
    assert "sorryAx" not in out


def test_figures_exist_and_arial_only_pdfs() -> None:
    """Both figures exist in PNG/PDF/SVG in repo & scratch, and PDFs contain strictly Arial fonts."""
    figs = (
        "fig1_strongly_coupled_unitarity_islands",
        "fig2_6pt_hodges_and_level4_closure",
    )
    for stem in figs:
        for base in (THIS_DIR / "figures", SCRATCH_DIR / "figures"):
            for ext in ("png", "pdf", "svg"):
                fp = base / f"{stem}.{ext}"
                assert fp.exists() and fp.stat().st_size > 1024, f"Missing/empty figure {fp}"
        pdf_path = THIS_DIR / "figures" / f"{stem}.pdf"
        res = subprocess.run([str(PDF_FONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=True)
        lines = [ln.strip() for ln in res.stdout.splitlines()[2:] if ln.strip()]
        assert len(lines) >= 1, f"No fonts found in {pdf_path}"
        for ln in lines:
            font_name = ln.split()[0]
            assert "Arial" in font_name, f"Non-Arial font {font_name!r} in {pdf_path}"
