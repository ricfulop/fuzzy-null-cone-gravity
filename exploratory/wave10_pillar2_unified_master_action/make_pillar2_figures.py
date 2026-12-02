#!/usr/bin/env python3
"""Generate 3 publication-quality 300-dpi Arial-only figures (PNG/PDF/SVG) for Wave 10 Pillar 2."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter
import numpy as np

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module2b_susy_calibrated_3gen_branes as m2b
import module2c_fourway_closure_and_lambda as m2c
import pillar2_common as p2c

FIG_DIR = PKG_DIR / "figures"
PDF_FONTS_BIN = Path(os.environ.get("PDF_FONTS_BIN") or "/opt/homebrew/bin/pdffonts")

PAL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "red": "#D55E00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "grey": "#555555",
    "black": "#000000",
}


def setup_arial_style() -> None:
    """Configure Arial-only Matplotlib style with zero TeX/mathtext usage."""
    for fpath in (
        "/opt/X11/share/system_fonts/Supplemental/Arial.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    ):
        if os.path.exists(fpath):
            font_manager.fontManager.addfont(fpath)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "text.usetex": False,
        "text.parse_math": False,
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.8,
        "legend.frameon": True,
        "legend.framealpha": 0.95,
        "legend.edgecolor": "#CCCCCC",
        "figure.dpi": 300,
    })


def _log10_tick_formatter(val: float, _pos: Any) -> str:
    if val <= 0.0:
        return "0"
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        return f"10^{int(round(exp))}"
    return f"{val:.1e}"


def _verify_pdf_arial_strict(pdf_path: Path) -> List[str]:
    out = subprocess.check_output([str(PDF_FONTS_BIN), str(pdf_path)], text=True)
    lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise RuntimeError(f"No embedded fonts found in {pdf_path}: {out}")
    fonts: List[str] = []
    allowed = {"ArialMT", "Arial-BoldMT"}
    for ln in lines[2:]:
        fname = ln.split()[0]
        clean = fname.split("+", 1)[-1]
        fonts.append(clean)
        if clean not in allowed:
            raise AssertionError(f"Disallowed font '{fname}' in {pdf_path}; allowed={allowed}")
    return sorted(set(fonts))


def save_figure_triplet(fig: plt.Figure, stem_name: str) -> Dict[str, Any]:
    """Save 300-dpi PNG, PDF, and SVG and verify Arial-only fonts and banned tokens."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    stem = FIG_DIR / stem_name
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.08, facecolor="white")
    plt.close(fig)

    fonts = _verify_pdf_arial_strict(Path(f"{stem}.pdf"))
    svg_txt = Path(f"{stem}.svg").read_text(encoding="utf-8", errors="ignore")
    p2c.assert_no_forbidden_tokens(svg_txt, f"{stem_name}.svg")
    return {
        "png": str(FIG_DIR / f"{stem_name}.png"),
        "pdf": str(FIG_DIR / f"{stem_name}.pdf"),
        "svg": str(FIG_DIR / f"{stem_name}.svg"),
        "pdf_fonts": fonts,
    }


def make_fig1_corner_stiffness(d2a: Dict[str, Any]) -> Dict[str, Any]:
    """Figure 1: U_q(sl_2)_k Myers effective potential & R_*-invariant corner frequency."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.2, 4.9), constrained_layout=True)

    rs = np.linspace(0.0, 2.05, 240)
    k_styles = [
        (4, PAL["red"], "-", "k = 4 (c_q = 0.866)"),
        (8, PAL["blue"], "--", "k = 8 (c_q = 0.951)"),
        (16, PAL["green"], "-.", "k = 16 (c_q = 0.985)"),
        (32, PAL["black"], ":", "k = 32 (c_q = 0.996)"),
    ]
    g0 = 1.0
    alpha_cs = 0.8
    by_kj = {(r["level_k"], r["spin_j"]): r for r in d2a["myers_k_sweep"]}
    for k, col, ls, lbl in k_styles:
        row = by_kj[(k, 0.5)]
        vs = (g0 ** 2 * row["I4"] * rs ** 4 - alpha_cs * row["I3"] * rs ** 3) / row["I2"]
        axA.plot(rs, vs, color=col, ls=ls, lw=2.0, label=lbl)
        axA.scatter([row["r_min"]], [row["V_min"] / row["I2"]], color=col, s=34, zorder=6)

    row8 = by_kj[(8, 0.5)]
    v_ctrl = (g0 ** 2 * row8["I4"] * rs ** 4) / row8["I2"]
    axA.plot(rs, v_ctrl, color=PAL["grey"], ls="-", lw=1.6, alpha=0.85, label="alpha_CS = 0 control (r_min = 0)")
    axA.axhline(0.0, color="#888888", lw=0.8)
    axA.annotate(
        f"Myers saddle r_min = {row8['r_min']:.3f}\ngamma_{{eta,1}} = V''/I_2 = {row8['gamma_eta1']:.3f}",
        xy=(row8["r_min"], row8["V_min"] / row8["I2"]),
        xytext=(0.72, -1.65),
        fontsize=8.2,
        fontweight="bold",
        color=PAL["blue"],
        arrowprops={"arrowstyle": "->", "color": PAL["blue"], "lw": 1.1},
    )
    axA.set_xlabel("Fuzzy-cell radius r (Planck units)")
    axA.set_ylabel("Normalized potential V_eff(r) / I_2")
    axA.set_title("A. U_q(sl_2)_k Matrix YM + CS Myers Potential (j = 1/2)", fontweight="bold")
    axA.set_xlim(0.0, 2.02)
    axA.set_ylim(-2.1, 2.2)
    axA.grid(alpha=0.22, lw=0.6)
    axA.legend(loc="upper left", fontsize=7.8)

    r_sweep = d2a["quantum_ladder_r_invariance"]["r_star_sweep"]
    r_vals = np.array([r["R_star"] for r in r_sweep], dtype=float)
    om_analytic = np.array([math.sqrt(r["Omega_c_sq_analytic"]) for r in r_sweep], dtype=float)
    om_quantum = np.array([r["quantum_gap_E1_minus_E0"] / 0.05 for r in r_sweep], dtype=float)
    r_dense = np.geomspace(0.85, 10.0, 80)
    om_const = float(om_analytic[0])
    om_single_soft = om_const / r_dense

    axB.loglog(r_dense, np.full_like(r_dense, om_const), color=PAL["blue"], lw=2.1, label="Extensive tiling Omega_c (analytic, dOmega/dR_* = 0)")
    axB.loglog(r_vals, om_quantum, "o", color=PAL["green"], ms=6.8, zorder=7, label="Live spin-ladder gap Delta E_c / hbar")
    axB.loglog(r_dense, om_single_soft, color=PAL["red"], ls="--", lw=1.9, label="Non-extensive single sphere ~ 1 / R_* (soft IR)")

    wk_k4 = d2a["wenzl_kirillov_checks"][0]
    wk_k32 = d2a["wenzl_kirillov_checks"][-1]
    info_box = (
        f"Wenzl-Kirillov G_q > 0 (k = 4..32):\n"
        f"  V_{{1/2}}^x2 min eig: {wk_k4['v_half_gq_min_eig']:.3f} -> {wk_k32['v_half_gq_min_eig']:.3f}\n"
        f"  V_1^x2 min eig: {wk_k4['v_one_gq_min_eig']:.3f} -> {wk_k32['v_one_gq_min_eig']:.3f}\n"
        f"Quantum R_* drift: {d2a['quantum_ladder_r_invariance']['max_quantum_gap_R_drift']:.1e}"
    )
    axB.text(
        0.04, 0.06, info_box, transform=axB.transAxes,
        fontsize=7.9, va="bottom", ha="left",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F7F9FB", "edgecolor": "#BBBBBB"},
    )
    axB.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    axB.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.2g}"))
    axB.set_xlabel("Brown-York cavity radius R_* / l_P")
    axB.set_ylabel("Corner breathing frequency Omega_c (M_P)")
    axB.set_title("B. Exact R_*-Invariance vs Non-Extensive Soft Mode", fontweight="bold")
    axB.set_xlim(0.85, 10.0)
    axB.set_ylim(0.05, 1.3)
    axB.grid(True, which="both", alpha=0.22, lw=0.6)
    axB.legend(loc="upper right", fontsize=7.8)

    return save_figure_triplet(fig, "fig1_qdeformed_myers_and_corner_invariance")


def make_fig2_susy_and_sm_rg(d2b: Dict[str, Any], m_gap_ref_gev: float = 3.737e17) -> Dict[str, Any]:
    """Figure 2: 6D SUSY calibration / Higgs-stack audit and 1-loop SM vs MSSM RG."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)

    a2_grid = np.linspace(1.12, 5.0, 200)
    a3_fix = 2.0
    a1_bd_lin = 3.0 / (1.0 / a2_grid + 1.0 / a3_fix)
    a1_bd_atan = 3.0 / np.tan(np.arctan(1.0 / a2_grid) + np.arctan(1.0 / a3_fix))
    a1_wrap_atan_equal_a2_a3 = (a2_grid ** 2 - 1.0) / (2.0 * a2_grid)

    axA.plot(a2_grid, a1_bd_lin, color=PAL["sky"], ls="--", lw=1.9, label="Bridge D AB/AC linear (B_1 = B_2 + B_3)")
    axA.plot(a2_grid, a1_bd_atan, color=PAL["blue"], ls="-", lw=2.1, label="Bridge D AB/AC exact arctan (A_3 = 2)")
    axA.plot(a2_grid, a1_wrap_atan_equal_a2_a3, color=PAL["green"], ls="-.", lw=2.1, label="Wrapped 3-stack exact arctan (A_2 = A_3)")

    axA.scatter([2.0], [2.25], color=PAL["blue"], s=58, zorder=7)
    axA.annotate(
        "Bridge D exact point\n(A_1=2.25, A_2=2, A_3=2)\nAB/AC STr(M^2)=0\nBC=(-6,0,0): m^2=-2.67 < 0",
        xy=(2.0, 2.25), xytext=(1.16, 3.35),
        fontsize=7.7, color=PAL["red"], fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": PAL["red"], "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF5F0", "edgecolor": PAL["red"]},
    )

    axA.scatter([2.0], [0.75], color=PAL["green"], s=64, marker="D", zorder=8)
    axA.annotate(
        "Cured 3-stack exact arctan\n(A_1=0.75, A_2=2, A_3=2)\nAll 3 stacks N=1 calibrated\nInd=(+3, -3, 0), v_6=3.0",
        xy=(2.0, 0.75), xytext=(2.85, 0.25),
        fontsize=7.7, color=PAL["green"], fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": PAL["green"], "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#F0FAF5", "edgecolor": PAL["green"]},
    )

    axA.set_xlabel("Internal torus area A_2 (string units)")
    axA.set_ylabel("Calibrated first torus area A_1 (string units)")
    axA.set_title("A. 4D N=1 SUSY Calibration & Higgs-Stack Obstruction", fontweight="bold")
    axA.set_xlim(1.08, 5.05)
    axA.set_ylim(0.0, 5.45)
    axA.grid(alpha=0.22, lw=0.6)
    axA.legend(loc="upper left", fontsize=7.6)

    rg = d2b["rg_unification_and_bridge_b"]
    pdg = rg["pdg_inputs_MZ"]
    a0 = (pdg["alpha_1_inv_GUTnorm"], pdg["alpha_2_inv"], pdg["alpha_3_inv"])
    b_sm = (41.0 / 10.0, -19.0 / 6.0, -7.0)
    b_mssm = (33.0 / 5.0, 1.0, -3.0)

    log_mu = np.linspace(math.log10(m2b.M_Z_GEV), math.log10(m2c.M_PL_RED_GEV), 300)
    mu_vals = 10.0 ** log_mu
    log_msusy = math.log10(2000.0)
    a_susy = [a0[i] - (b_sm[i] / (2.0 * math.pi)) * math.log(2000.0 / m2b.M_Z_GEV) for i in range(3)]

    colors = (PAL["blue"], PAL["orange"], PAL["green"])
    names = ("alpha_1^-1 (5/3 Y)", "alpha_2^-1 (SU(2)_L)", "alpha_3^-1 (SU(3)_c)")
    for i in range(3):
        sm_curve = a0[i] - (b_sm[i] / (2.0 * math.pi)) * np.log(mu_vals / m2b.M_Z_GEV)
        axB.plot(log_mu, sm_curve, color=colors[i], ls=":", lw=1.45, alpha=0.80, label=f"SM {names[i]}")

        mssm_curve = np.where(
            log_mu <= log_msusy,
            sm_curve,
            a_susy[i] - (b_mssm[i] / (2.0 * math.pi)) * np.log(mu_vals / 2000.0),
        )
        axB.plot(log_mu, mssm_curve, color=colors[i], ls="-", lw=2.0, label=f"MSSM {names[i]}")

    m_ps_sm_log = rg["non_susy_sm_1loop"]["log10_M_PS_GeV"]
    m_ps_mssm_log = rg["susy_calibrated_1loop"]["MSSM_2TeV"]["log10_M_PS_GeV"]
    axB.axvline(m_ps_sm_log, color=PAL["grey"], ls="--", lw=1.2)
    axB.axvline(m_ps_mssm_log, color=PAL["black"], ls="-.", lw=1.4)
    axB.axvspan(math.log10(7.68e17), math.log10(1.80e18), color=PAL["red"], alpha=0.14, label="Bridge B M_new [7.68e17, 1.80e18]")
    axB.axvline(math.log10(m_gap_ref_gev), color=PAL["purple"], ls="-", lw=1.8, label=f"4-Way M_gap = {m_gap_ref_gev:.2e} GeV")

    axB.text(m_ps_sm_log - 0.15, 11.0, "SM M_PS\n1.0e13", fontsize=7.6, ha="right", color=PAL["grey"])
    axB.text(m_ps_mssm_log - 0.15, 51.0, "SUSY M_PS\n7.9e15", fontsize=7.6, ha="right", color=PAL["black"], fontweight="bold")
    axB.set_xlabel("Energy scale log10(mu / GeV)")
    axB.set_ylabel("Inverse gauge coupling alpha_i^-1(mu)")
    axB.set_title("B. 1-Loop SM vs SUSY RG to M_PS and Bridge B Cutoff", fontweight="bold")
    axB.set_xlim(1.9, 18.75)
    axB.set_ylim(0.0, 64.0)
    axB.grid(alpha=0.22, lw=0.6)
    axB.legend(loc="lower left", fontsize=7.0, ncol=2)

    return save_figure_triplet(fig, "fig2_susy_branes_higgs_and_sm_rg")


def make_fig3_fourway_closure_and_lambda(d2c: Dict[str, Any]) -> Dict[str, Any]:
    """Figure 3: 4-way coupling closure plane and Dark Energy Hilbert-space rank hierarchy."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)

    gs_grid = np.geomspace(0.05, 55.0, 200)
    by_lbl = {b["label"]: b for b in d2c["fourway_closure_benchmarks"]}
    b_wrap3 = by_lbl["Wrapped_Exact_Arctan_SUSY_v6_3.0_MSSM2TeV"]
    b_wrap6 = by_lbl["Wrapped_Exact_Arctan_LargeArea_v6_6.0_MSSM2TeV"]
    b_r8 = by_lbl["BridgeB_A2_R8_Ceiling_Saturated_7.68e17GeV"]
    b_ba = by_lbl["BridgeA_vs128_PureGravity_Cross_2.379e18GeV_EXCESS"]

    alpha_mssm = b_wrap3["alpha_GUT"]
    kappa_w = b_wrap3["kappa_DBI"]
    mgap_curve = m2c.M_PL_STD_GEV * np.sqrt(4.0 * gs_grid * alpha_mssm * kappa_w / (16.0 * math.pi ** 2))
    mgap_low_k = m2c.M_PL_STD_GEV * np.sqrt(4.0 * gs_grid * alpha_mssm * 1.15 / (16.0 * math.pi ** 2))

    axA.loglog(gs_grid, mgap_curve, color=PAL["blue"], lw=2.2, label=f"4-way closure (kappa_DBI = {kappa_w:.3f}, v_6=3 SUSY)")
    axA.loglog(gs_grid, mgap_low_k, color=PAL["sky"], ls="--", lw=1.7, label="4-way closure (kappa_DBI = 1.15, large torus)")
    axA.axhspan(7.68e17, 1.80e18, color=PAL["orange"], alpha=0.14, label="Bridge B SM species ceiling [7.68e17, 1.80e18] GeV")
    axA.axhline(7.884e15, color=PAL["green"], ls=":", lw=1.5, label="SUSY M_PS = 7.88e15 GeV")
    axA.axvline(1.0, color=PAL["red"], ls="-.", lw=1.5, label="Perturbative limit g_s = 1")
    axA.fill_between([0.05, 1.0], 7.884e15, 7.68e17, color=PAL["green"], alpha=0.07)

    pts_show = [
        (b_wrap3, "o", PAL["green"], f"Wrapped v_6=3 (g_s={b_wrap3['g_s_10D']:.2f})", (0.060, 5.4e17)),
        (b_wrap6, "s", PAL["blue"], f"Large v_6=6 (g_s={b_wrap6['g_s_10D']:.2f})", (0.078, 5.8e16)),
        (b_r8, "^", PAL["orange"], f"Bridge B A2 R=8 (g_s={b_r8['g_s_10D']:.2f})", (3.0, 1.9e17)),
        (b_ba, "X", PAL["red"], f"Bridge A vs128 (g_s={b_ba['g_s_10D']:.1f}, EXCESS)", (2.2, 3.2e18)),
    ]
    for b, mk, col, lbl, txt_xy in pts_show:
        axA.scatter([b["g_s_10D"]], [b["M_gap_GeV"]], marker=mk, color=col, s=62, zorder=8, edgecolors="white", linewidths=0.5)
        axA.annotate(
            lbl,
            xy=(b["g_s_10D"], b["M_gap_GeV"]),
            xytext=txt_xy,
            fontsize=7.6,
            fontweight="bold",
            color=col,
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.9},
        )

    axA.xaxis.set_major_formatter(FuncFormatter(_log10_tick_formatter))
    axA.yaxis.set_major_formatter(FuncFormatter(_log10_tick_formatter))
    axA.set_xlabel("10D string coupling g_s")
    axA.set_ylabel("Regge gap scale M_gap (GeV)")
    axA.set_title("A. 4-Way Coupling Closure & Perturbative Window", fontweight="bold")
    axA.set_xlim(0.05, 55.0)
    axA.set_ylim(5e15, 6e18)
    axA.grid(True, which="both", alpha=0.22, lw=0.6)
    axA.legend(loc="lower right", fontsize=7.3)

    de = d2c["dark_energy_hilbert_rank_identity"]
    qft_r8 = de["naive_qft_vs_observed_gap"]["A2_R8_uv_only"]
    qft_socp = de["naive_qft_vs_observed_gap"]["A4_SOCP32"]
    b_wrap = b_wrap3
    nariai_max_kby = 4.0 * de["k_dS_obs"] / (27.0 * math.pi)

    labels = [
        "Naive QFT (SOCP32)\n(M_new / M_Pl)^4",
        "Loop QFT (A2 R=8)\n(M_new / M_Pl)^4 / 16pi^2",
        "Observed Dark Energy\nLambda_obs * l_P^2",
        "HP Corner Rank\nk_BY,corr (v_6=3)",
        "Nariai Rank Bound\n4 k_dS / (27 pi)",
        "dS Matrix Rank\nN_dS = sqrt(k_dS)",
        "dS CS Level\nk_dS = 3pi/(Lam G hbar gam)",
    ]
    log_vals = [
        math.log10(qft_socp["Lambda_QFT_tree_lP2"]),
        math.log10(qft_r8["Lambda_QFT_loop_lP2"]),
        math.log10(de["Lambda_obs_lP2"]),
        math.log10(b_wrap["k_BY_corr_P2"]),
        math.log10(nariai_max_kby),
        de["log10_N_dS"],
        math.log10(de["k_dS_obs"]),
    ]
    bar_cols = [PAL["red"], PAL["orange"], PAL["blue"], PAL["green"], PAL["sky"], PAL["purple"], PAL["black"]]
    y_pos = np.arange(len(labels))
    bars = axB.barh(y_pos, log_vals, color=bar_cols, height=0.62, edgecolor="#222222", linewidth=0.5)
    axB.axvline(0.0, color="#333333", lw=1.0)
    for bar, lv in zip(bars, log_vals):
        x_txt = lv - 3.5 if lv < 0 else lv + 3.5
        ha = "right" if lv < 0 else "left"
        axB.text(x_txt, bar.get_y() + bar.get_height() / 2.0, f"{lv:+.1f}", va="center", ha=ha, fontsize=8.0, fontweight="bold")

    axB.set_yticks(y_pos)
    axB.set_yticklabels(labels, fontsize=8.0)
    axB.invert_yaxis()
    axB.set_xlabel("Base-10 logarithm (log10 value in Planck units)")
    axB.set_title("B. Dark Energy Rank Mapping vs QFT Vacuum-Energy Gap", fontweight="bold")
    axB.set_xlim(-145.0, 148.0)
    axB.grid(axis="x", alpha=0.22, lw=0.6)

    return save_figure_triplet(fig, "fig3_fourway_closure_and_lambda_rank")


def make_all_figures(log_decision: bool = False) -> Dict[str, Any]:
    """Load/recompute results, generate all 3 figures, and audit fonts."""
    setup_arial_style()
    d2a = json.loads((PKG_DIR / "module2a_results.json").read_text(encoding="utf-8"))
    d2b = json.loads((PKG_DIR / "module2b_results.json").read_text(encoding="utf-8"))
    d2c = json.loads((PKG_DIR / "module2c_results.json").read_text(encoding="utf-8"))

    m_gap_ref = d2c["fourway_closure_benchmarks"][0]["M_gap_GeV"]
    f1 = make_fig1_corner_stiffness(d2a)
    f2 = make_fig2_susy_and_sm_rg(d2b, m_gap_ref_gev=m_gap_ref)
    f3 = make_fig3_fourway_closure_and_lambda(d2c)

    if log_decision:
        p2c.append_decision(
            phase="figures",
            decision="Generated 3 300-dpi Arial-only PNG/PDF/SVG figures",
            why="Visualize Myers stiffness & R_* invariance, SUSY brane calibration & SM/MSSM RG, and 4-way closure + DE rank",
            evidence=f"figures/ (pdffonts: {f1['pdf_fonts']}, {f2['pdf_fonts']}, {f3['pdf_fonts']})",
            result="VERIFIED: ArialMT + Arial-BoldMT only, zero $...$ mathtext, zero banned tokens",
        )
    return {"fig1": f1, "fig2": f2, "fig3": f3}


if __name__ == "__main__":
    summary = make_all_figures()
    for name, info in summary.items():
        print(f"[figures] {name}: fonts={info['pdf_fonts']}, png={info['png']}")
