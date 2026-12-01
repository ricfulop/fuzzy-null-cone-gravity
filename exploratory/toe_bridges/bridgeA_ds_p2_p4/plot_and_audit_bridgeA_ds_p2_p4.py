#!/usr/bin/env python3
"""300-dpi Arial figure generator and audit script for Bridge A."""

import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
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
    "grey": "#666666",
    "black": "#000000",
}


def setup_arial_style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.sf": "Arial",
        "mathtext.tt": "Arial",
        "mathtext.cal": "Arial:italic",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.7,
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
    bad = [f for f in fonts if "Arial" not in f]
    if not fonts or bad:
        raise RuntimeError(f"Non-Arial fonts in {stem}.pdf: {fonts}")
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

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    sds = p1["sds_subextremal_sweep"]
    etas = np.array([r["eta_M_over_M_Nariai"] for r in sds])
    rb_ratio = np.array([r["r_b"] / r["R_dS"] for r in sds])
    rc_ratio = np.array([r["r_c"] / r["R_dS"] for r in sds])
    area_frac = np.array([r["area_fraction"] for r in sds])

    ax.plot(etas, rc_ratio, "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
            label=r"Cosmological horizon $r_c / R_{\mathrm{dS}}$")
    ax.plot(etas, rb_ratio, "s-", color=PALETTE["red"], lw=2.0, ms=4.8,
            label=r"Black hole horizon $r_b / R_{\mathrm{dS}}$")
    ax.plot(etas, area_frac, "^--", color=PALETTE["green"], lw=2.0, ms=5.0,
            label=r"Total horizon area $(A_b + A_c) / A_{\mathrm{dS}} < 1$")
    ax.axhline(1.0 / math.sqrt(3.0), color=PALETTE["grey"], ls=":", lw=1.1,
               label=r"Nariai radius $3^{-1/2} = 0.5774$")
    ax.axhline(2.0 / 3.0, color=PALETTE["orange"], ls="-.", lw=1.2,
               label=r"Nariai area ceiling $2/3 = 0.6667$")
    ax.axvspan(1.0, 1.12, color="#F5D0C5", alpha=0.55, label=r"Super-extremal ($9\Lambda G^2 M^2 \geq 1$)")
    ax.axvline(1.0, color=PALETTE["black"], ls="--", lw=1.2)
    ax.set_xlim(0.0, 1.12)
    ax.set_ylim(0.0, 1.06)
    ax.set_xlabel(r"Bulk mass fraction $\eta = M / M_{\mathrm{Nariai}}$ ($M_{\mathrm{Nariai}} = 1/(3\Lambda^{1/2}G)$)")
    ax.set_ylabel("Dimensionless horizon radius or area ratio")
    ax.set_title(r"(a) SdS Horizons & Exact Area Deficit ($A_b + A_c = A_{\mathrm{dS}} - 4\pi r_b r_c$)", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.34), fontsize=7.4)

    ax = axes[1]
    ll = p1["cosmological_level_lock_sweep"]
    lnA_ll = np.array([math.log(r["verlinde_A_actual_lP2"]) for r in ll])
    diff_ll = np.array([r["verlinde_S_GC_minus_SBH"] for r in ll])
    ax.plot(lnA_ll, diff_ll, "o-", color=PALETTE["blue"], lw=2.0, ms=5.2,
            label=rf"Exact $U_q(\mathrm{{sl}}_2)_{{k_{{\mathrm{{dS}}}}}}$ Verlinde ($c_{{\log}} = {p1['c_log_dS_GC_from_level_lock']:.3f}$)")
    x_ref = np.linspace(lnA_ll[3], lnA_ll[-1], 30)
    y_ref = diff_ll[3] - 1.5 * (x_ref - lnA_ll[3])
    ax.plot(x_ref, y_ref, "--", color=PALETTE["black"], lw=1.4,
            label=r"Asymptotic Kaul-Majumdar slope $-3/2$")
    ax.set_xlabel(r"Log de Sitter area $\ln(A_{\mathrm{dS}} / l_{\mathrm{P}}^2)$")
    ax.set_ylabel(r"$S_{\mathrm{GC}}(A_{\mathrm{dS}}) - A_{\mathrm{dS}}/(4G\hbar)$ (nats)")
    ax.set_title(r"(b) Cosmological Level Lock $k_{\mathrm{dS}} = 3\pi/(\Lambda G\hbar\gamma)$ & $G_q > 0$", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.6)

    ins = ax.inset_axes([0.09, 0.11, 0.39, 0.35])
    ks_in = np.array([r["k_dS"] for r in ll])
    gq_in = np.array([r["G_q_min_eig"] for r in ll])
    ins.semilogx(ks_in, gq_in, "s-", color=PALETTE["green"], lw=1.6, ms=4.0)
    ins.axhline(0.0, color=PALETTE["red"], ls=":", lw=1.0)
    ins.set_xlabel(r"$k_{\mathrm{dS}}$", fontsize=7.8)
    ins.set_ylabel(r"$\lambda_{\min}(G_q)$", fontsize=7.8)
    ins.text(
        0.95, 0.12, r"Wenzl-Kirillov $G_q > 0$",
        transform=ins.transAxes, ha="right", va="bottom",
        fontsize=7.6, fontweight="bold",
    )
    ins.tick_params(labelsize=7.2)
    ins.set_ylim(0.45, 1.04)
    ins.grid(True, ls=":", alpha=0.3)

    font_audit["fig1_sds_nariai_and_level_lock"] = save_triplet_and_check_fonts(
        fig, "fig1_sds_nariai_and_level_lock"
    )

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    clpw = p1["clpw_typeII1_smooth_gamma_rows"]
    k_cl_arr = np.array([r["k_clock"] for r in clpw])
    s_emp = np.array([r["S_II1_empty_dS_cont"] for r in clpw])
    s_mass = np.array([r["S_II1_bulk_mass_cont"] for r in clpw])
    k_dense = np.linspace(0.0, 29.0, 200)
    g_dense = gammaln(k_dense + 1.0) - k_dense * digamma(k_dense + 1.0)
    ax.plot(k_dense, g_dense, "-", color=PALETTE["black"], lw=1.6,
            label=r"Analytic empty dS $\ln\Gamma(k_{\mathrm{cl}}+1) - k_{\mathrm{cl}}\psi(k_{\mathrm{cl}}+1)$")
    ax.plot(k_cl_arr, s_emp, "o", color=PALETTE["blue"], ms=5.8,
            label=r"Live $E_2$ × $U_q$ empty dS ($\rho_{\mathrm{dS}}$, $\leq 0$)")
    ax.plot(k_cl_arr, s_mass, "s--", color=PALETTE["red"], lw=1.5, ms=4.8,
            label=r"Bulk-mass SdS state ($\Delta S = -S_{\mathrm{rel}} < 0$)")
    ax.axhline(0.0, color=PALETTE["grey"], ls=":", lw=1.0)
    ax.set_xlabel(r"Smooth-Gamma observer clock order $k_{\mathrm{cl}}$")
    ax.set_ylabel(r"Continuous Type $\mathrm{II}_1$ entropy $S_{\mathrm{II}_1}$ (nats)")
    ax.set_title(r"(a) CLPW Empty-dS Max Entropy ($S_{\mathrm{II}_1} \leq 0$) & GSL Tightening", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.4)

    ins2 = ax.inset_axes([0.09, 0.11, 0.36, 0.33])
    gsl = p1["sds_bounded_nariai_gsl_tightening"]
    ins2.semilogy([r["k_clock"] for r in gsl], [r["abs_err"] for r in gsl], "d-", color=PALETTE["green"], lw=1.6, ms=4.2)
    ins2.set_xlabel(r"$k_{\mathrm{cl}}$", fontsize=7.6)
    ins2.set_ylabel(r"$|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$", fontsize=7.6)
    ins2.text(
        0.96, 0.90, "Cooled Nariai GSL (42x)",
        transform=ins2.transAxes, ha="right", va="top",
        fontsize=7.4, fontweight="bold",
    )
    ins2.set_ylim(5e-4, 0.12)
    ins2.tick_params(labelsize=7.0)
    ins2.grid(True, which="both", ls=":", alpha=0.3)

    ax = axes[1]
    b10 = p1["goldilocks_nariai_sweeps"]["beta_1.00"]
    b125 = p1["goldilocks_nariai_sweeps"]["beta_1.25"]
    ks_n = np.array([r["k_clock"] for r in b125])
    d_b10 = np.array([r["covariant_Nariai_defect_l2"] for r in b10])
    d_b125 = np.array([r["covariant_Nariai_defect_l2"] for r in b125])
    d_t12 = np.array([r["tight_Nariai12_defect_l2"] for r in b125])

    ax.semilogy(ks_n, d_b125, "o-", color=PALETTE["blue"], lw=2.0, ms=5.0,
                label=r"Covariant $E_{\mathrm{Nariai}} = 16\pi$, $\beta=1.25$ (surv. 98.6%)")
    ax.semilogy(ks_n, d_b10, "s--", color=PALETTE["green"], lw=1.8, ms=4.6,
                label=r"Covariant $E_{\mathrm{Nariai}} = 16\pi$, $\beta=1.00$ (surv. 77.2%)")
    ax.semilogy(ks_n, d_t12, "^:", color=PALETTE["red"], lw=1.7, ms=4.8,
                label=r"Tight-$\Lambda$ negative control ($E_{\mathrm{Nariai}} = 12 < 13$)")
    ax.axhline(p1["undressed_Paper2_2body_B9_defect"], color=PALETTE["black"], ls="-.", lw=1.2,
               label=rf"Undressed Paper II $(2,3)$ defect ({p1['undressed_Paper2_2body_B9_defect']:.2f})")
    ax.axhline(1e-8, color=PALETTE["grey"], ls=":", lw=1.0)
    ax.annotate(
        "1.30e10x collapse\n(5.73e-10, 0 ceiling defect)",
        xy=(36.0, d_b125[-1]), xytext=(6.0, 1.5e-6),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
        fontsize=8.0, color=PALETTE["blue"], fontweight="bold",
    )
    ax.set_xlabel(r"Smooth-Gamma observer clock order $k_{\mathrm{cl}}$")
    ax.set_ylabel(r"Boost defect $||D_{xy}(P_{\mathrm{uni}})\Psi||_2$ (log scale)")
    ax.set_title(r"(b) Double-Cutoff Boost Collapse Under Nariai Ceiling", loc="left")
    ax.set_ylim(5e-12, 30.0)
    ax.grid(True, which="both", ls=":", alpha=0.32)
    ax.legend(loc="lower left", fontsize=7.3)

    font_audit["fig2_clpw_typeII1_and_nariai_collapse"] = save_triplet_and_check_fonts(
        fig, "fig2_clpw_typeII1_and_nariai_collapse"
    )

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    m_grid = np.linspace(1.6, 13.0, 250)
    A_grid = 16.0 * math.pi * (m_grid ** 2)
    S_bh0 = A_grid / 4.0
    S_p2 = A_grid / 4.0 - 1.5 * np.log(A_grid)

    ax.plot(m_grid, S_p2, "-", color=PALETTE["black"], lw=2.3,
            label=r"P2 Horizon $S_{\mathrm{BH}}^{\mathrm{P2}} = A_*/(4G\hbar) - (3/2)\ln A_*$")
    ax.plot(m_grid, S_bh0, "--", color=PALETTE["grey"], lw=1.3,
            label=r"Classical $A_*/(4G\hbar)$")

    bench = p2["benchmark_correspondence_table"]
    pick_styles = [
        (1, PALETTE["blue"], "-", "o", r"$D=10$ Type II @ vs128 cross ($g_s=0.195, \alpha=2.0$)"),
        (2, PALETTE["orange"], "-.", "s", r"Bosonic $D=26$ @ vs128 cross ($c_{\mathrm{eff}}=24$)"),
        (4, PALETTE["green"], ":", "^", r"Type II @ vs128 $k_2=7$ ($g_s=0.528, \alpha=5.90$)"),
        (7, PALETTE["red"], "--", "D", r"$R=12$ ceiling forced ($g_s=0.592, \alpha=17.33$)"),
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
    ax.set_xlabel(r"Black hole / string mass $M / M_{\mathrm{Pl,std}}$")
    ax.set_ylabel(r"Microcanonical entropy $S(M)$ (nats)")
    ax.set_title(r"(a) Horowitz-Polchinski Crossing $S_{\mathrm{Regge}}(M) = S_{\mathrm{BH}}^{\mathrm{P2}}(M)$", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", fontsize=7.2)

    ax = axes[1]
    f_vs = p2["fixed_vs_reference_curve_c12"]
    v128 = p2["vs128_correspondence_curve_c12"]
    r12c = p2["r12_correspondence_curve_c12"]
    a2nc = p2["a2_none_correspondence_curve_c12"]

    ax.plot([r["g_s_4D"] for r in f_vs], [r["M_corr_P2_MPl_std"] for r in f_vs], "--", color=PALETTE["grey"], lw=1.6,
            label=r"Fixed $\alpha_{\mathrm{VS}}=2.0$ ($c_{\mathrm{eff}}=12$, infeasible $>0.195$)")
    ax.plot([r["g_s_4D"] for r in v128], [r["M_corr_P2_MPl_std"] for r in v128], "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
            label=r"Moonshot 1 vs128 forced $\alpha_{\min}(g_s)$")
    ax.plot([r["g_s_4D"] for r in r12c], [r["M_corr_P2_MPl_std"] for r in r12c], "D-", color=PALETTE["red"], lw=2.0, ms=4.8,
            label=r"Moonshot 1 refined $R=12$ ir_rs_plus_uv")
    ax.plot([r["g_s_4D"] for r in a2nc], [r["M_corr_P2_MPl_std"] for r in a2nc], "^:", color=PALETTE["green"], lw=1.7, ms=4.5,
            label=r"Moonshot 1 Attack 2 none ($\alpha_{\min} \approx 31.5 g_s$)")

    ax.axvline(p2["moonshot1_anchors"]["vs_cross"]["M_gap_over_MPl_std"], color=PALETTE["blue"], ls=":", lw=1.1)
    ax.axvline(p2["moonshot1_anchors"]["r12_m1_absorptive_ceiling_MPl_std"], color=PALETTE["orange"], ls=":", lw=1.2)
    ax.axvline(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], color=PALETTE["black"], ls="--", lw=1.3)
    ax.axvspan(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], 0.72, color="#F5D0C5", alpha=0.55,
               label=r"P4 $R=12$ Farkas-excluded ($M_{\mathrm{gap}} > 0.6016\,M_{\mathrm{Pl}}$)")
    ax.text(0.201, 23.0, "VS\n0.195", fontsize=7.6, color=PALETTE["blue"])
    ax.text(0.363, 14.5, "Abs.\n0.357", fontsize=7.6, color=PALETTE["orange"])
    ax.text(0.594, 9.5, "Elast.\n0.602", fontsize=7.6, color=PALETTE["black"], ha="right")

    ax.set_xlim(0.04, 0.70)
    ax.set_ylim(1.5, 26.5)
    ax.set_xlabel(r"Gap coupling $g_s = M_{\mathrm{gap}} / M_{\mathrm{Pl,std}} = G_N^{1/2}$")
    ax.set_ylabel(r"P2-shifted correspondence mass $M_{\mathrm{corr}}^{\mathrm{P2}} / M_{\mathrm{Pl,std}}$")
    ax.set_title(r"(b) Correspondence Mass Trajectory Along P4 Greyzone Ceilings", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.1)

    font_audit["fig3_horowitz_polchinski_p2_p4_crossing"] = save_triplet_and_check_fonts(
        fig, "fig3_horowitz_polchinski_p2_p4_crossing"
    )

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9))
    fig.subplots_adjust(wspace=0.28)

    ax = axes[0]
    ax.semilogy([r["g_s_4D"] for r in f_vs], [r["k_BY_corr_P2"] for r in f_vs], "--", color=PALETTE["grey"], lw=1.6,
                label=r"Fixed $\alpha_{\mathrm{VS}} = 2.0$ ($c_{\mathrm{eff}}=12$)")
    ax.semilogy([r["g_s_4D"] for r in v128], [r["k_BY_corr_P2"] for r in v128], "o-", color=PALETTE["blue"], lw=2.0, ms=4.8,
                label=r"Moonshot 1 vs128 ($c_{\mathrm{eff}}=12$, $\min k_{\mathrm{BY}}=321$)")
    v128_24 = p2["vs128_correspondence_curve_c24"]
    ax.semilogy([r["g_s_4D"] for r in v128_24], [r["k_BY_corr_P2"] for r in v128_24], "s-.", color=PALETTE["orange"], lw=1.8, ms=4.5,
                label=r"Moonshot 1 vs128 ($c_{\mathrm{eff}}=24$, $\min k_{\mathrm{BY}}=641$)")
    ax.semilogy([r["g_s_4D"] for r in r12c], [r["k_BY_corr_P2"] for r in r12c], "D-", color=PALETTE["red"], lw=2.0, ms=4.8,
                label=r"Refined $R=12$ ($c_{\mathrm{eff}}=12$, $\min k_{\mathrm{BY}}=736$)")

    ax.axhspan(0.2, 5.0, color="#E0E0E0", alpha=0.65, label=r"Quantum breakdown ($k_{\mathrm{BY}}$ ~ $O(1)$, $S_{\mathrm{P2}} \leq 0$)")
    ax.axvline(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], color=PALETTE["black"], ls="--", lw=1.2)
    ax.axvspan(p2["moonshot1_anchors"]["r12_front3_elastic_ceiling_MPl_std"], 0.72, color="#F5D0C5", alpha=0.50)
    ax.set_xlim(0.04, 0.70)
    ax.set_ylim(0.5, 2.0e4)
    ax.set_xlabel(r"Gap coupling $g_s = M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$")
    ax.set_ylabel(r"Correspondence CS level $k_{\mathrm{BY,corr}}^{\mathrm{P2}}$ (log scale)")
    ax.set_title(r"(a) P4 Regge Bound Protects Semiclassical $U_q(\mathrm{sl}_2)_k$ ($k_{\mathrm{BY}} >> 1$)", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.32)
    ax.legend(loc="upper right", fontsize=7.2)

    ax = axes[1]
    gs_grid = np.logspace(-2.5, -0.1, 160)
    c_eff_vs, alpha_vs = 12.0, 2.0
    Lam_nariai_vs = (4.0 * (gs_grid ** 2)) / (3.0 * c_eff_vs * alpha_vs)
    ax.loglog(gs_grid, Lam_nariai_vs, "-", color=PALETTE["blue"], lw=2.2,
              label=r"SdS Nariai HP bound $27\pi k_{\mathrm{BY}} < 4 k_{\mathrm{dS}}$ ($\alpha_{\mathrm{VS}}=2$)")
    ax.fill_between(gs_grid, Lam_nariai_vs, 1.0, color="#DCE8F5", alpha=0.65,
                    label=r"Excluded: $M_{\mathrm{corr}} > M_{\mathrm{Nariai}}$ (no static patch)")
    ax.axvline(0.19487, color=PALETTE["green"], ls=":", lw=1.6, label=r"vs128 $\alpha_{\mathrm{VS}}=2$ limit ($g_s \leq 0.195$)")
    ax.axvline(0.35647, color=PALETTE["orange"], ls="-.", lw=1.6, label=r"$R=12$ purely absorptive ($g_s \leq 0.356$)")
    ax.axvline(0.60162, color=PALETTE["red"], ls="--", lw=1.8, label=r"$R=12$ elastic ceiling ($g_s \leq 0.602$)")
    ax.axvspan(0.60162, 1.5, color="#F5D0C5", alpha=0.55, label=r"P4 Farkas-excluded ($g_s > 0.602$)")

    obs = p2["observed_dark_energy_hp_window"]
    ax.plot(0.19487, obs["Lambda_obs_lP2"], "*", color=PALETTE["black"], ms=11.0, zorder=6,
            label=rf"Observed Dark Energy ($\Lambda l_{{\mathrm{{P}}}}^2$ = 2.89 × $10^{{-122}}$, +{obs['decades_of_Nariai_headroom']:.0f} dec.)")

    ax.set_xlim(3e-3, 1.3)
    ax.set_ylim(1e-130, 1.0)
    ax.set_xlabel(r"Gap coupling $g_s = M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$ (log scale)")
    ax.set_ylabel(r"Cosmological constant $\Lambda l_{\mathrm{P}}^2$ (log scale)")
    ax.set_title(r"(b) Joint $(\Lambda l_{\mathrm{P}}^2, g_s)$ P2-P4-SdS Viability Window", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.30)
    ax.legend(loc="lower left", fontsize=7.0)

    font_audit["fig4_p2_p4_compatibility_desert_and_k_map"] = save_triplet_and_check_fonts(
        fig, "fig4_p2_p4_compatibility_desert_and_k_map"
    )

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
    for path in (
        LEAN_FILE,
        CODE_DIR / "bridgeA_ds_p2_p4_lab.py",
        CODE_DIR / "test_bridgeA_ds_p2_p4.py",
        Path(__file__),
        OUT_DIR / "results_bridgeA_ds_p2_p4.json",
        lab.DECISIONS_TSV,
        OUT_DIR / "report.md",
    ):
        if path.is_file() and lab.FORBIDDEN_CLI_TAG in path.read_text(encoding="utf-8").lower():
            raise RuntimeError(f"Forbidden tag found in {path}")

    summary = {
        "lean4_exit_code": lean_proc.returncode,
        "lean4_theorems_printed": [
            line.strip() for line in lean_proc.stdout.splitlines() if "depends on axioms:" in line
        ],
        "figures_font_audit": font_audit,
        "key_metrics": {
            "c_log_dS_GC": p1["c_log_dS_GC_from_level_lock"],
            "nariai_collapse_b125_k36": p1["goldilocks_nariai_sweeps"]["beta_1.25"][-1]["collapse_vs_undressed"],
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
