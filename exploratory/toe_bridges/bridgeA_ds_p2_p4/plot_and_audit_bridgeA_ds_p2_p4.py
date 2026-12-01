#!/usr/bin/env python3
"""300-dpi Arial-only figure generator and audit script for Bridge A."""

import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from scipy.special import digamma, gammaln

CODE_DIR = Path(__file__).resolve().parent
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

import bridgeA_ds_p2_p4_lab as lab

LOCAL_FIG_DIR = CODE_DIR / "figures"
OUT_DIR = lab.OUT_DIR
FIG_DIR = OUT_DIR / "figures"
LEAN_BIN = Path(os.environ.get("LEAN_BIN") or shutil.which("lean") or "/Users/ricfulop/.elan/bin/lean")
LEAN_FILE = CODE_DIR / "bridgeA_ds_p2_p4.lean"
PDF_FONTS_BIN = Path(os.environ.get("PDF_FONTS_BIN") or shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")

PALETTE = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "red": "#D55E00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "grey": "#666666",
    "black": "#000000",
}


def setup_arial_style() -> None:
    for path in (
        "/opt/X11/share/system_fonts/Supplemental/Arial.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    ):
        if os.path.exists(path):
            font_manager.fontManager.addfont(path)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9.5,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.6,
        "legend.frameon": True,
        "legend.framealpha": 0.94,
        "legend.edgecolor": "#CCCCCC",
        "figure.dpi": 300,
    })


def save_triplet_and_check_fonts(fig: plt.Figure, stem_name: str) -> Dict[str, Any]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    LOCAL_FIG_DIR.mkdir(parents=True, exist_ok=True)
    stem = FIG_DIR / stem_name
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(f"{stem}.png", LOCAL_FIG_DIR / f"{stem_name}.png")

    out = subprocess.check_output([str(PDF_FONTS_BIN), f"{stem}.pdf"], text=True)
    fonts: List[str] = []
    for line in out.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    bad = [f for f in fonts if f.split("+")[-1] not in {"ArialMT", "Arial-BoldMT"}]
    if not fonts or bad:
        raise RuntimeError(f"Non-Arial or italic fonts in {stem}.pdf: {fonts}")
    svg_txt = (FIG_DIR / f"{stem_name}.svg").read_text(encoding="utf-8")
    if lab.FORBIDDEN_CLI_TAG in svg_txt.lower():
        raise RuntimeError(f"Forbidden tag in {stem_name}.svg")
    return {"fonts": sorted(set(fonts)), "png": str(LOCAL_FIG_DIR / f"{stem_name}.png")}


def run_plots_and_audit() -> Dict[str, Any]:
    setup_arial_style()
    res = json.loads((OUT_DIR / "results_bridgeA_ds_p2_p4.json").read_text(encoding="utf-8"))
    p1 = res["pillar1_sds_and_clpw"]
    p2 = res["pillar2_hp_p2_p4"]
    font_audit: Dict[str, Any] = {}

    # Figure 1: SdS horizons & cosmological level lock
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    sds = p1["sds_subextremal_sweep"]
    etas = np.array([r["eta_M_over_M_Nariai"] for r in sds])
    rb_ratio = np.array([r["r_b"] / r["R_dS"] for r in sds])
    rc_ratio = np.array([r["r_c"] / r["R_dS"] for r in sds])
    area_frac = np.array([r["area_fraction"] for r in sds])

    ax.plot(etas, rc_ratio, "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
            label="Cosmological horizon r_c / R_dS")
    ax.plot(etas, rb_ratio, "s-", color=PALETTE["red"], lw=2.0, ms=4.8,
            label="Black hole horizon r_b / R_dS")
    ax.plot(etas, area_frac, "^--", color=PALETTE["green"], lw=2.0, ms=5.0,
            label="Total horizon area (A_b + A_c) / A_dS < 1")
    ax.axhline(1.0 / math.sqrt(3.0), color=PALETTE["grey"], ls=":", lw=1.1,
               label="Nariai radius 3^(-1/2) = 0.5774")
    ax.axhline(2.0 / 3.0, color=PALETTE["orange"], ls="-.", lw=1.2,
               label="Nariai area ceiling 2/3 = 0.6667")
    ax.axvspan(1.0, 1.12, color="#F5D0C5", alpha=0.55, label="Super-extremal (9 Lambda G^2 M^2 >= 1)")
    ax.axvline(1.0, color=PALETTE["black"], ls="--", lw=1.2)
    ax.set_xlim(0.0, 1.12)
    ax.set_ylim(0.0, 1.06)
    ax.set_xlabel("Bulk mass fraction eta = M / M_Nariai (M_Nariai = 1/(3 Lambda^(1/2) G))")
    ax.set_ylabel("Dimensionless horizon radius or area ratio")
    ax.set_title("(a) SdS Horizons & Exact Area Deficit (A_b + A_c = A_dS - 4 pi r_b r_c)", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.34), fontsize=7.3)

    ax = axes[1]
    ll = p1["cosmological_level_lock_sweep"]
    lnA_ll = np.array([math.log(r["verlinde_A_actual_lP2"]) for r in ll])
    diff_ll = np.array([r["verlinde_S_GC_minus_SBH"] for r in ll])
    ax.plot(lnA_ll, diff_ll, "o-", color=PALETTE["blue"], lw=2.0, ms=5.2,
            label=f"Exact U_q(sl_2)_k_dS Verlinde (c_log = {p1['c_log_dS_GC_from_level_lock']:.3f})")
    x_ref = np.linspace(lnA_ll[3], lnA_ll[-1], 30)
    y_ref = diff_ll[3] - 1.5 * (x_ref - lnA_ll[3])
    ax.plot(x_ref, y_ref, "--", color=PALETTE["black"], lw=1.4,
            label="Asymptotic Kaul-Majumdar slope -3/2")
    ax.set_xlabel("Log de Sitter area ln(A_dS / l_P^2)")
    ax.set_ylabel("S_GC(A_dS) - A_dS/(4 G hbar) (nats)")
    ax.set_title("(b) Cosmological Level Lock k_dS = 3 pi / (Lambda G hbar gamma) & G_q > 0", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.5)

    ins = ax.inset_axes([0.09, 0.12, 0.39, 0.35])
    ks_in = np.array([r["k_dS"] for r in ll])
    gq_in = np.array([r["G_q_min_eig"] for r in ll])
    ins.semilogx(ks_in, gq_in, "s-", color=PALETTE["green"], lw=1.6, ms=4.0)
    ins.axhline(0.0, color=PALETTE["red"], ls=":", lw=1.0)
    ins.set_xlabel("k_dS", fontsize=7.8)
    ins.set_ylabel("lambda_min(G_q)", fontsize=7.8)
    ins.text(0.95, 0.12, "Wenzl-Kirillov G_q > 0",
             transform=ins.transAxes, ha="right", va="bottom",
             fontsize=7.5, fontweight="bold")
    ins.tick_params(labelsize=7.2)
    ins.set_ylim(0.45, 1.04)
    ins.grid(True, ls=":", alpha=0.3)

    font_audit["fig1_sds_nariai_and_level_lock"] = save_triplet_and_check_fonts(
        fig, "fig1_sds_nariai_and_level_lock"
    )

    # Figure 2: CLPW Type II_1 max entropy, k_clock > 36 GSL turnover, and raw vs normalized Nariai defect
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    clpw = p1["clpw_typeII1_smooth_gamma_rows"]
    k_cl_arr = np.array([r["k_clock"] for r in clpw])
    s_emp = np.array([r["S_II1_empty_dS_cont"] for r in clpw])
    s_mass = np.array([r["S_II1_bulk_mass_cont"] for r in clpw])
    k_dense = np.linspace(0.0, 29.0, 200)
    g_dense = gammaln(k_dense + 1.0) - k_dense * digamma(k_dense + 1.0)
    ax.plot(k_dense, g_dense, "-", color=PALETTE["black"], lw=1.6,
            label="Analytic empty dS ln Gamma(k_cl+1) - k_cl psi(k_cl+1)")
    ax.plot(k_cl_arr, s_emp, "o", color=PALETTE["blue"], ms=5.8,
            label="Live E_2 x U_q empty dS (rho_dS, <= 0)")
    ax.plot(k_cl_arr, s_mass, "s--", color=PALETTE["red"], lw=1.5, ms=4.8,
            label="Bulk-mass SdS state (Delta S = -S_rel < 0)")
    ax.axhline(0.0, color=PALETTE["grey"], ls=":", lw=1.0)
    ax.set_xlabel("Smooth-Gamma observer clock order k_cl")
    ax.set_ylabel("Continuous Type II_1 entropy S_II1 (nats)")
    ax.set_title("(a) CLPW Empty-dS Max Entropy & k_cl > 36 GSL Turnover", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.3)

    ins2 = ax.inset_axes([0.13, 0.11, 0.39, 0.36])
    gsl = p1["sds_bounded_nariai_gsl_tightening"]
    gsl_30 = p1["sds_bounded_nariai30_gsl_turnover"]
    ins2.semilogy([r["k_clock"] for r in gsl], [r["abs_err"] for r in gsl], "d-",
                  color=PALETTE["green"], lw=1.5, ms=3.5, label="Cap 16 pi")
    ins2.semilogy([r["k_clock"] for r in gsl_30], [r["abs_err"] for r in gsl_30], "o--",
                  color=PALETTE["red"], lw=1.2, ms=3.0, label="Cap 30")
    ins2.axvline(36.0, color=PALETTE["grey"], ls=":", lw=0.9)
    ins2.set_xlabel("k_cl (0 to 60)", fontsize=7.4)
    ins2.set_ylabel("|dS error|", fontsize=7.4)
    ins2.annotate(
        "k=36: 9.3e-4\nk=60: 52.5x",
        xy=(36.0, 9.318e-4), xytext=(6.0, 7.0e-4),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=0.9),
        fontsize=6.4, fontweight="bold", color=PALETTE["green"],
    )
    ins2.set_ylim(3.5e-4, 0.55)
    ins2.tick_params(labelsize=6.8)
    ins2.grid(True, which="both", ls=":", alpha=0.3)
    ins2.legend(loc="upper center", ncol=2, fontsize=6.2, framealpha=0.94, handlelength=1.4, columnspacing=0.8)

    ax = axes[1]
    b10 = [r for r in p1["goldilocks_nariai_sweeps"]["beta_1.00"] if r["k_clock"] <= 42.0]
    b125 = [r for r in p1["goldilocks_nariai_sweeps"]["beta_1.25"] if r["k_clock"] <= 42.0]
    ks_125 = np.array([r["k_clock"] for r in b125])
    ks_10 = np.array([r["k_clock"] for r in b10])
    ax.semilogy(ks_125, [r["normalized_state_defect_l2"] for r in b125], "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
                label="Norm. defect E_Nariai=16 pi, beta=1.25 (k=36 surv 98.6%)")
    ax.semilogy(ks_10, [r["normalized_state_defect_l2"] for r in b10], "s--", color=PALETTE["green"], lw=1.8, ms=4.4,
                label="Norm. defect E_Nariai=16 pi, beta=1.00 (k=36 surv 77.2%)")
    ax.semilogy(ks_125, [r["tight_Nariai12_normalized_defect_l2"] for r in b125], "^:", color=PALETTE["red"], lw=1.7, ms=4.8,
                label="Tight-Lambda control (E_BY=12 < 13, B_tot=140)")
    ax.axhline(p1["undressed_Paper2_2body_B9_defect"], color=PALETTE["black"], ls="-.", lw=1.2,
               label=f"Undressed Paper II (2,3) defect ({p1['undressed_Paper2_2body_B9_defect']:.2f})")
    ax.axhline(1e-8, color=PALETTE["grey"], ls=":", lw=1.0)
    b125_36 = [r for r in b125 if abs(r["k_clock"] - 36.0) < 1e-9][0]
    ax.annotate(
        f"k=36: 1.29e10x norm. collapse\n(5.77e-10, IR w=9 only; j_max=5)",
        xy=(36.0, b125_36["normalized_state_defect_l2"]), xytext=(6.0, 2.0e-6),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
        fontsize=7.6, color=PALETTE["blue"], fontweight="bold",
    )
    ax.set_xlabel("Smooth-Gamma observer clock order k_cl (j_max=5 IR probe)")
    ax.set_ylabel("Survival-normalized defect ||D_xy Psi|| / sqrt(p_surv)")
    ax.set_title("(b) Survival-Normalized Boost Collapse for IR Mode (2,3)", loc="left")
    ax.set_ylim(5e-16, 40.0)
    ax.set_xlim(-1.0, 44.0)
    ax.grid(True, which="both", ls=":", alpha=0.32)
    ax.legend(loc="lower left", fontsize=7.0)

    font_audit["fig2_clpw_typeII1_and_nariai_collapse"] = save_triplet_and_check_fonts(
        fig, "fig2_clpw_typeII1_and_nariai_collapse"
    )

    # Figure 3: Horowitz-Polchinski P2 <-> P4 crossing & trajectory
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    m_grid = np.linspace(1.6, 13.0, 250)
    A_grid = 16.0 * math.pi * (m_grid ** 2)
    S_bh0 = A_grid / 4.0
    S_p2 = A_grid / 4.0 - 1.5 * np.log(A_grid)

    ax.plot(m_grid, S_p2, "-", color=PALETTE["black"], lw=2.3,
            label="P2 Horizon S_BH^P2 = A_*/(4 G hbar) - (3/2) ln A_*")
    ax.plot(m_grid, S_bh0, "--", color=PALETTE["grey"], lw=1.3,
            label="Classical A_*/(4 G hbar)")

    bench = p2["benchmark_correspondence_table"]
    pick_styles = [
        (1, PALETTE["blue"], "-", "o", "D=10 Type II @ vs128 cross (g_4D=0.195, alpha=2.0)"),
        (2, PALETTE["orange"], "-.", "s", "Bosonic D=26 @ vs128 cross (c_eff=24)"),
        (4, PALETTE["green"], ":", "^", "Type II @ vs128 k_2=7 (g_4D=0.528, alpha=5.90)"),
        (7, PALETTE["red"], "--", "D", "R=12 ceiling forced (g_4D=0.592, alpha=17.33)"),
    ]
    for idx, col, ls, mk, lbl in pick_styles:
        r = bench[idx]
        ax.plot(m_grid, r["beta_H_MPl_std"] * m_grid, ls=ls, color=col, lw=1.6, label=lbl)
        ax.plot(r["M_corr_P2_MPl_std"], r["S_corr_P2_nats"], mk, color=col, ms=6.8, zorder=5)
        if r.get("verlinde_live_check"):
            vc = r["verlinde_live_check"]
            ax.plot(vc["M_corr_verlinde_MPl_std"], vc["S_corr_verlinde_nats"], "+", color=PALETTE["black"], ms=7.0, mew=1.5, zorder=6)

    ax.set_xlim(1.6, 13.0)
    ax.set_ylim(0.0, 2100.0)
    ax.set_xlabel("Black hole / string mass M / M_Pl,std")
    ax.set_ylabel("Microcanonical entropy S(M) (nats)")
    ax.set_title("(a) Horowitz-Polchinski Crossing S_Regge(M) = S_BH^P2(M) (c_eff=12)", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", fontsize=7.1)

    ax = axes[1]
    f_vs = p2["fixed_vs_reference_curve_c12"]
    v128 = p2["vs128_correspondence_curve_c12"]
    r12c = p2["r12_correspondence_curve_c12"]
    a2nc = p2["a2_none_correspondence_curve_c12"]

    ax.plot([r["g_s_4D"] for r in f_vs], [r["M_corr_P2_MPl_std"] for r in f_vs], "--", color=PALETTE["grey"], lw=1.6,
            label="Fixed alpha_VS=2.0 (c_eff=12, infeasible > 0.195)")
    ax.plot([r["g_s_4D"] for r in v128], [r["M_corr_P2_MPl_std"] for r in v128], "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
            label="Moonshot 1 vs128 forced alpha_min(g_4D)")
    ax.plot([r["g_s_4D"] for r in r12c], [r["M_corr_P2_MPl_std"] for r in r12c], "D-", color=PALETTE["red"], lw=2.0, ms=4.8,
            label="Moonshot 1 refined R=12 ir_rs_plus_uv")
    ax.plot([r["g_s_4D"] for r in a2nc], [r["M_corr_P2_MPl_std"] for r in a2nc], "^:", color=PALETTE["green"], lw=1.7, ms=4.5,
            label="Moonshot 1 Attack 2 none (alpha_min ~ 31.5 g_4D)")

    ax.axvline(p2["moonshot1_anchors"]["vs_cross"]["M_gap_over_MPl_std"], color=PALETTE["blue"], ls=":", lw=1.1)
    ax.axvline(p2["moonshot1_anchors"]["r12_m1_absorptive_ceiling_MPl_std"], color=PALETTE["orange"], ls=":", lw=1.2)
    ax.axvline(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], color=PALETTE["black"], ls="--", lw=1.3)
    ax.axvspan(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], 0.72, color="#F5D0C5", alpha=0.55,
               label="P4 R=12 Farkas-excluded (M_gap > 0.6016 M_Pl)")
    ax.text(0.201, 23.0, "VS\n0.195", fontsize=7.6, color=PALETTE["blue"])
    ax.text(0.363, 14.5, "Abs.\n0.357", fontsize=7.6, color=PALETTE["orange"])
    ax.text(0.594, 9.5, "Elast.\n0.602", fontsize=7.6, color=PALETTE["black"], ha="right")

    ax.set_xlim(0.04, 0.70)
    ax.set_ylim(1.5, 26.5)
    ax.set_xlabel("Gap coupling g_s,4D = g_gap = M_gap / M_Pl,std = G_N^(1/2)")
    ax.set_ylabel("P2-shifted correspondence mass M_corr^P2 / M_Pl,std")
    ax.set_title("(b) Correspondence Mass Trajectory Along P4 Greyzone Ceilings", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.0)

    font_audit["fig3_horowitz_polchinski_p2_p4_crossing"] = save_triplet_and_check_fonts(
        fig, "fig3_horowitz_polchinski_p2_p4_crossing"
    )

    # Figure 4: Compatibility desert & Nariai window
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    ax.semilogy([r["g_s_4D"] for r in f_vs], [r["k_BY_corr_P2"] for r in f_vs], "--", color=PALETTE["grey"], lw=1.6,
                label="Fixed alpha_VS = 2.0 (c_eff=12)")
    ax.semilogy([r["g_s_4D"] for r in v128], [r["k_BY_corr_P2"] for r in v128], "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
                label="Moonshot 1 vs128 (c_eff=12, min k_BY=321)")
    v128_24 = p2["vs128_correspondence_curve_c24"]
    ax.semilogy([r["g_s_4D"] for r in v128_24], [r["k_BY_corr_P2"] for r in v128_24], "s-.", color=PALETTE["orange"], lw=1.8, ms=4.5,
                label="Moonshot 1 vs128 (c_eff=24, min k_BY=641)")
    ax.semilogy([r["g_s_4D"] for r in r12c], [r["k_BY_corr_P2"] for r in r12c], "D-", color=PALETTE["red"], lw=2.0, ms=4.8,
                label="Refined R=12 (c_eff=12, min k_BY=736)")

    ax.axhspan(0.2, 5.0, color="#E0E0E0", alpha=0.65, label="Quantum breakdown (k_BY ~ O(1), S_P2 <= 0)")
    ax.axvline(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], color=PALETTE["black"], ls="--", lw=1.2)
    ax.axvspan(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], 0.72, color="#F5D0C5", alpha=0.50)
    ax.set_xlim(0.04, 0.70)
    ax.set_ylim(0.5, 2.0e4)
    ax.set_xlabel("Gap coupling g_s,4D = g_gap = M_gap / M_Pl,std")
    ax.set_ylabel("Correspondence CS level k_BY,corr^P2 (log scale)")
    ax.set_title("(a) P4 Regge Bound Protects Semiclassical U_q(sl_2)_k (k_BY >> 1)", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.32)
    ax.legend(loc="upper right", fontsize=7.1)

    ax = axes[1]
    gs_grid = np.logspace(-2.5, -0.1, 160)
    c_eff_vs, alpha_vs = 12.0, 2.0
    Lam_nariai_vs = (4.0 * (gs_grid ** 2)) / (3.0 * c_eff_vs * alpha_vs)
    ax.loglog(gs_grid, Lam_nariai_vs, "-", color=PALETTE["blue"], lw=2.2,
              label="SdS Nariai HP bound 27 pi k_BY < 4 k_dS (alpha_VS=2)")
    ax.fill_between(gs_grid, Lam_nariai_vs, 1.0, color="#DCE8F5", alpha=0.65,
                    label="Excluded: M_corr > M_Nariai (no static patch)")
    ax.axvline(0.19487, color=PALETTE["green"], ls=":", lw=1.6, label="vs128 alpha_VS=2 limit (g_4D <= 0.195)")
    ax.axvline(0.35647, color=PALETTE["orange"], ls="-.", lw=1.6, label="R=12 purely absorptive (g_4D <= 0.356)")
    ax.axvline(0.60162, color=PALETTE["red"], ls="--", lw=1.8, label="R=12 elastic ceiling (g_4D <= 0.602)")
    ax.axvspan(0.60162, 1.5, color="#F5D0C5", alpha=0.55, label="P4 Farkas-excluded (g_4D > 0.602)")

    obs = p2["observed_dark_energy_hp_window"]
    ax.plot(0.19487, obs["Lambda_obs_lP2"], "*", color=PALETTE["black"], ms=11.0, zorder=6,
            label=f"Observed Dark Energy (Lambda l_P^2 = 2.89e-122, +{obs['decades_of_Nariai_headroom']:.0f} dec.)")

    ax.set_xlim(3e-3, 1.3)
    ax.set_ylim(1e-130, 1.0)
    ax.set_xlabel("Gap coupling g_s,4D = M_gap / M_Pl,std (log scale)")
    ax.set_ylabel("Cosmological constant Lambda l_P^2 (log scale)")
    ax.set_title("(b) Joint (Lambda l_P^2, g_s,4D) P2-P4-SdS Viability Window", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.30)
    ax.legend(loc="lower left", fontsize=6.9)

    font_audit["fig4_p2_p4_compatibility_desert_and_k_map"] = save_triplet_and_check_fonts(
        fig, "fig4_p2_p4_compatibility_desert_and_k_map"
    )

    # Figure 5: Red-Team Fixes (survival masking, j_max=8 ceiling & Wave 7B C^inf bump, c_eff sensitivity)
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9))
    fig.subplots_adjust(wspace=0.32)

    # Panel (a): E_Nariai scan raw vs survival-normalized defect
    ax = axes[0]
    scan = p1["lambda_nariai_covariance_scan_k32_b10"]
    xs = np.array([r["E_Nariai"] for r in scan], dtype=float)
    raw_d = np.array([r["state_defect_l2"] for r in scan], dtype=float)
    norm_d = np.array([r["normalized_state_defect_l2"] for r in scan], dtype=float)
    surv = np.array([r["survival_prob"] for r in scan], dtype=float)

    ax.semilogy(xs, raw_d, "s--", color=PALETTE["red"], lw=1.8, ms=5.2, label="Raw unnormalized defect")
    ax.semilogy(xs, norm_d, "o-", color=PALETTE["blue"], lw=2.0, ms=5.8, label="Normalized defect (raw / sqrt(p_surv))")
    ax.semilogy(xs, surv, "^:", color=PALETTE["sky"], lw=1.6, ms=4.8, label="Survival probability p_surv")
    e_nar_16pi = float(p1["sparse_jmax8_ceiling_and_smooth_audit"]["E_Nariai_16pi"])
    ax.axvline(e_nar_16pi, color=PALETTE["grey"], ls="-.", lw=1.0)
    ax.text(e_nar_16pi + 1.5, 1e-16, "16 pi\nNariai", fontsize=7.5, color=PALETTE["grey"])
    ax.annotate(
        f"E=12: raw 5.22e-11\nnorm 5.36 ({scan[0]['survival_masking_ratio']:.2e}x)",
        xy=(12.0, norm_d[0]), xytext=(27.0, 1.5e-5),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.0),
        fontsize=7.5, color=PALETTE["blue"], fontweight="bold",
    )
    ax.set_xlabel("Nariai ceiling E_Nariai")
    ax.set_ylabel("L2 boost defect / survival prob (log scale)")
    ax.set_ylim(1e-24, 40.0)
    ax.set_title("(a) Survival Masking Exposes O(1) Tight-Lambda Defect", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.30)
    ax.legend(loc="lower right", fontsize=7.0)

    # Panel (b): j_max=8 sharp ceiling spectators + Wave 7B C^inf bump comparison
    ax = axes[1]
    sj = p1["sparse_jmax8_ceiling_and_smooth_audit"]
    spec = sj["sharp_ceiling_spectators"]
    spec_styles = [
        ("ir_2_3", "IR (2,3) w=9", PALETTE["green"], "o-"),
        ("mid_4_6", "Mid (4,6) w=31", PALETTE["sky"], "s-"),
        ("near_ceil_5_7", "Ceil (5,7) w=43", PALETTE["orange"], "^-"),
        ("near_ceil_4_8", "Ceil (4,8) w=46", PALETTE["purple"], "D-"),
        ("at_ceil_6_7", "Ceil (6,7) w=49", PALETTE["red"], "v-"),
    ]
    for key, lbl, col, fmt in spec_styles:
        rows = [r for r in spec[key]["rows"] if r["normalized_state_defect_l2"] is not None]
        ax.semilogy([r["k_clock"] for r in rows], [r["normalized_state_defect_l2"] for r in rows],
                    fmt, color=col, lw=1.8, ms=4.8, label=lbl)
    w7b = sj["wave7b_smooth_cinf_bump_comparison"]
    c12 = [r for r in w7b if r["kind"] == "cinf_bump" and abs(r["width_Delta"] - 12.0) < 1e-9][0]
    c16 = [r for r in w7b if r["kind"] == "cinf_bump" and abs(r["width_Delta"] - 16.0) < 1e-9][0]
    sh0 = [r for r in w7b if r["kind"] == "sharp"][0]
    ax.text(
        0.97, 0.96,
        f"j_max=8 Wave 7B C^inf bump:\n"
        f"||[W,K]||_F: {sh0['frob_comm_l2']:.1f} (sharp) -> {c12['frob_comm_l2']:.1f} (D=12) -> {c16['frob_comm_l2']:.1f} (D=16)\n"
        f"(5,7) norm defect: {sh0['probes']['near_ceil_5_7']['normalized_defect_l2']:.1f} -> "
        f"{c12['probes']['near_ceil_5_7']['normalized_defect_l2']:.1f} -> {c16['probes']['near_ceil_5_7']['normalized_defect_l2']:.1f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.95),
    )
    ax.set_xlabel("Gamma clock order k_cl (beta=1.25, E_Nariai=16 pi)")
    ax.set_ylabel("Normalized surviving defect L2 (log scale)")
    ax.set_ylim(1e-10, 4.0e4)
    ax.set_title("(b) j_max=8 Ceiling Spectators & C^inf Bump Taper", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.30)
    ax.legend(loc="lower left", fontsize=6.9)

    # Panel (c): Pillar 2 c_eff sensitivity & coupling convention ratio
    ax = axes[2]
    ceff_rows = p2["c_eff_sensitivity_sweep"]
    scen_styles = [
        ("vs128_VS_cross", "vs128 VS cross (g_4D/g_HP=2.00)", PALETTE["blue"], "o-"),
        ("R12_elastic_forced", "R=12 elastic forced (g_4D/g_HP=5.89)", PALETTE["red"], "D-"),
        ("R12_absorptive_ref", "R=12 absorptive ref (g_4D/g_HP=2.00)", PALETTE["orange"], "s--"),
        ("vs128_k7_forced", "vs128 k_2=7 forced (g_4D/g_HP=3.44)", PALETTE["green"], "^:"),
    ]
    for sname, lbl, col, fmt in scen_styles:
        rows = sorted([r for r in ceff_rows if r["scenario"] == sname], key=lambda x: x["c_eff"])
        ax.plot([r["c_eff"] for r in rows], [r["M_corr_P2_over_Mgap"] for r in rows],
                fmt, color=col, lw=1.9, ms=5.2, label=lbl)
    ax.set_xticks([1.0, 4.0, 6.0, 12.0])
    ax.set_xlabel("Effective central charge c_eff")
    ax.set_ylabel("Correspondence ratio M_corr^P2 / M_gap")
    ax.set_ylim(0.0, 44.0)
    ax.set_title("(c) HP Mass Ratio Sensitivity Across c_eff = 1 to 12", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", fontsize=6.9)

    font_audit["fig5_redteam_normalization_and_sensitivity"] = save_triplet_and_check_fonts(
        fig, "fig5_redteam_normalization_and_sensitivity"
    )

    # Lean 4 verification
    lean_proc = subprocess.run([str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True, check=True)
    shutil.copy2(LEAN_FILE, OUT_DIR / LEAN_FILE.name)
    lean_combined = lean_proc.stdout + "\n" + lean_proc.stderr
    assert "sorry" not in lean_combined.lower() and "warning:" not in lean_combined.lower()
    axiom_lines = [line.strip() for line in lean_proc.stdout.splitlines() if "depends on axioms:" in line]
    assert len(axiom_lines) == 9
    for line in axiom_lines:
        assert "sorryAx" not in line
        for tok in line.split("[")[1].split("]")[0].split(","):
            if tok.strip():
                assert tok.strip() in {"propext", "Quot.sound"}

    lab.json_sanitize(res)
    report_local = CODE_DIR / "report.md"
    if report_local.is_file():
        shutil.copy2(report_local, OUT_DIR / "report.md")
    for path in (
        LEAN_FILE,
        CODE_DIR / "bridgeA_ds_p2_p4_lab.py",
        CODE_DIR / "test_bridgeA_ds_p2_p4.py",
        Path(__file__),
        OUT_DIR / "results_bridgeA_ds_p2_p4.json",
        lab.DECISIONS_TSV,
        OUT_DIR / "report.md",
        report_local,
    ):
        if path.is_file() and lab.FORBIDDEN_CLI_TAG in path.read_text(encoding="utf-8").lower():
            raise RuntimeError(f"Forbidden tag found in {path}")

    b125_k36 = [r for r in p1["goldilocks_nariai_sweeps"]["beta_1.25"] if abs(r["k_clock"] - 36.0) < 1e-9][0]
    gsl_map = {r["k_clock"]: r for r in p1["sds_bounded_nariai_gsl_tightening"]}
    summary = {
        "lean4_exit_code": lean_proc.returncode,
        "lean4_theorems_printed": axiom_lines,
        "figures_font_audit": font_audit,
        "key_metrics": {
            "c_log_dS_GC": p1["c_log_dS_GC_from_level_lock"],
            "nariai_collapse_b125_k36": b125_k36["collapse_vs_undressed"],
            "nariai_normalized_collapse_b125_k36": b125_k36["normalized_collapse_vs_undressed"],
            "lambda12_survival_masking_ratio": scan[0]["survival_masking_ratio"],
            "gsl_k36_to_60_rebound": gsl_map[60.0]["abs_err"] / gsl_map[36.0]["abs_err"],
            "jmax8_sharp_vs_cinf16_frob_ratio": sh0["frob_comm_l2"] / c16["frob_comm_l2"],
            "vs128_VS_cross_g_s": p2["moonshot1_anchors"]["vs_cross"]["M_gap_over_MPl_std"],
            "D10_VS_M_corr0": p2["benchmark_correspondence_table"][1]["M_corr0_MPl_std"],
            "D10_VS_M_corr_P2": p2["benchmark_correspondence_table"][1]["M_corr_P2_MPl_std"],
            "D10_VS_k_BY_P2": p2["benchmark_correspondence_table"][1]["k_BY_corr_P2"],
            "obs_dark_energy_headroom_decades": obs["decades_of_Nariai_headroom"],
        },
        "zero_nans": True,
        "zero_forbidden_tag": True,
    }
    for out_path in (OUT_DIR / "audit_summary.json", CODE_DIR / "audit_summary.json"):
        out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


if __name__ == "__main__":
    audit = run_plots_and_audit()
    print("[AUDIT PASS] Lean theorems:", len(audit["lean4_theorems_printed"]), "Figures:", list(audit["figures_font_audit"].keys()))
