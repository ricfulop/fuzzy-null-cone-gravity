#!/usr/bin/env python3
"""Generate the 4 publication-grade 300-dpi Arial figures for Attack 3.

Reads ONLY the verified JSON files in ART_DIR and writes PNG (300 dpi), PDF, and SVG.
Verifies Arial-only font embedding with pdffonts when run.
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, List

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from families import delta_arc_M_lam, rho_star_M_lam

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack3-4d-powerlaw-5pt-klt-2026-11-30"
)

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_GREEN = "#009E73"
OI_VERMILION = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_YELLOW = "#F0E442"
OI_BLACK = "#1A1A1A"
OI_GRAY = "#6B7280"


def apply_arial_style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 10.0,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.5,
        "figure.titlesize": 12.5,
        "figure.titleweight": "bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def save_all_formats(fig: plt.Figure, stem: str) -> List[Path]:
    paths = []
    for ext in ("png", "pdf", "svg"):
        p = ART_DIR / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(p, **kwargs)
        paths.append(p)
    plt.close(fig)
    return paths


def make_fig1(g1: Dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), gridspec_kw={"width_ratios": [1.08, 1.04]})
    fig.subplots_adjust(left=0.065, right=0.985, top=0.85, bottom=0.14, wspace=0.40)

    # Panel (a): D=4 vs D=6,10 allowed c_max(n) across n = 3..120 for H_gamma=3^(2) & S_{2,4}
    win_h3 = g1["d4_vs_d_windows_n120"]["H_gam30_m2"]["levels"]
    ns = [r["n"] for r in win_h3 if r["n"] >= 3]
    d4_s_hi = [r["bounds"]["D4_s"]["cmax"] for r in win_h3 if r["n"] >= 3]
    d4_d22_hi = [r["bounds"]["D4_d22"]["cmax"] for r in win_h3 if r["n"] >= 3]
    d4_d44_hi = [r["bounds"]["D4_d44"]["cmax"] for r in win_h3 if r["n"] >= 3]
    d6_hi = [r["bounds"]["D6_s"]["cmax"] for r in win_h3 if r["n"] >= 3]
    d10_hi = [r["bounds"]["D10_s"]["cmax"] for r in win_h3 if r["n"] >= 3]

    # Running cumulative min_{3..k} c_max(k) gives global ceiling up to level n:
    def cum_min(vals: List[float]) -> List[float]:
        out, cur = [], float("inf")
        for v in vals:
            cur = min(cur, v)
            out.append(cur)
        return out

    c_d4s = cum_min(d4_s_hi)
    c_d22 = cum_min(d4_d22_hi)
    c_d44 = cum_min(d4_d44_hi)
    c_d6 = cum_min(d6_hi)
    c_d10 = cum_min(d10_hi)

    ax1.semilogy(ns, d4_s_hi, color=OI_BLUE, lw=1.2, alpha=0.35, ls=":", label=r"$D=4\ P_J$ per-level $c_{\max}(n)$")
    ax1.semilogy(ns, c_d4s, color=OI_BLUE, lw=2.4, label=r"$D=4\ P_J$ cumulative ceiling ($+11.19$)")
    ax1.semilogy(ns, c_d22, color=OI_SKY, lw=1.9, ls="--", label=r"$D=4\ d^J_{2,2}$ cumulative ($+20.67$)")
    ax1.semilogy(ns, c_d44, color=OI_GREEN, lw=1.7, ls="-.", label=r"$D=4\ d^J_{4,4}$ cumulative ($+28.72$)")
    ax1.semilogy(ns, c_d6, color=OI_ORANGE, lw=2.1, label=r"$D=6\ G_J^{(6)}$ cumulative ($+0.954$)")
    ax1.semilogy(ns, c_d10, color=OI_VERMILION, lw=2.4, label=r"$D=10\ G_J^{(10)}$ cumulative ($9.91 \times 10^{-5}$)")

    ax1.fill_between(ns, c_d10, c_d4s, color=OI_BLUE, alpha=0.08)
    ax1.annotate(
        r"$1.13 \times 10^5\times$" + "\n$D=4$-exclusive gap\nat $n=120$",
        xy=(120, c_d10[-1]),
        xytext=(84, 5e-3),
        fontsize=8.8,
        fontweight="bold",
        color=OI_BLACK,
        arrowprops=dict(arrowstyle="->", color=OI_VERMILION, lw=1.3),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=OI_VERMILION, lw=0.9),
    )

    # Inset showing float64 breakdown vs 110-digit exactness
    ins = ax1.inset_axes([0.14, 0.14, 0.38, 0.31])
    cb = g1["float64_cancellation_benchmark_Hgam2"]
    n_cb = [r["n"] for r in cb if r["n"] <= 80]
    digits_lost = [r["digits_cancelled_log10"] for r in cb if r["n"] <= 80]
    err_cb = [max(1e-16, min(1e8, r["float64_rel_err"])) for r in cb if r["n"] <= 80]
    ins.semilogy(n_cb, err_cb, "o-", color=OI_VERMILION, ms=3.5, lw=1.5)
    ins.axhline(1.0, color=OI_GRAY, ls="--", lw=0.9)
    ins.set_title("Float64 error on $H_2^{(2)}$", fontsize=7.8, fontweight="bold", pad=3)
    ins.set_xlabel("$n$", fontsize=7.5, labelpad=1)
    ins.set_ylabel("Rel. err", fontsize=7.5, labelpad=1)
    ins.tick_params(labelsize=7.0)
    ins.text(46, 80.0, "100% loss\n($n=50$)", fontsize=6.8, color=OI_VERMILION, fontweight="bold", ha="right")

    ax1.set_xlim(2, 123)
    ax1.set_ylim(4e-5, 1e3)
    ax1.set_xlabel("Spectrum level $n$")
    ax1.set_ylabel(r"Allowed coupling ceiling $c_{\max}$ for $F_{\mathrm{VS}} + c\,H_3^{(2)}$")
    ax1.set_title(r"(a) $D=4$ Exclusive Positivity Gap & Precision Need ($n \leq 120$)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)
    ax1.grid(True, which="major", alpha=0.22, lw=0.6)

    # Panel (b): Concave-vs-Convex D=4 Spinning Wigner-d Obstruction
    sc = g1["family_scans"]
    model_specs = [
        ("Coon $q=0.85, \\delta=0$", "Coon_sq_q0.85_d0"),
        ("Coon $q=0.85, \\delta=1$", "Coon_sq_q0.85_d1.00"),
        ("Accum $1+3(1-1/n)$", "Accum_d3_p1"),
        ("Curved $n^{0.85}$", "Curved_gamma_0.85"),
        ("Bespoke Eq. 9 ($\\delta=20$)", "Bespoke_Eq9_d20"),
        ("Curved $n^{1.25}$", "Curved_gamma_1.25"),
        ("Coon $q=1.25$ ($q>1$)", "Coon_sq_q1.25_d0"),
    ]
    y_pos = np.arange(len(model_specs))
    ch_keys = [("D4_s", "o", OI_BLUE, "Scalar $D=4\\ P_J$"),
               ("D4_d22", "s", OI_ORANGE, "Spinning $D=4\\ d^J_{2,2}$"),
               ("D4_d44", "^", OI_VERMILION, "Graviton $D=4\\ d^J_{4,4}$")]

    ax2.axvline(0.0, color=OI_BLACK, lw=1.1, ls="-")
    ax2.axvspan(-2.8, 0.0, color=OI_VERMILION, alpha=0.07)
    ax2.axvspan(0.0, 0.5, color=OI_GREEN, alpha=0.06)

    fail_tags = {
        0: (-0.52, 0.11, "fails $d_{22},d_{44}$ @ $n=3$"),
        1: (-0.52, 0.11, "fails $d_{22},d_{44}$ @ $n=2$"),
        2: (-0.52, 0.11, "fails $d_{22},d_{44}$ @ $n=4$"),
        3: (-0.42, 0.00, "$d_{22}$ @ $n=12$"),
        4: (-0.28, 0.08, "all ch @ $n=4,5$"),
    }
    for idx, (disp, key) in enumerate(model_specs):
        rec = sc[key]["channels"]
        for c_off, (ck, mk, col, lab) in zip([-0.22, 0.0, 0.22], ch_keys):
            val = rec[ck]["min_norm"]
            ax2.plot(
                val,
                idx + c_off,
                marker=mk,
                color=col,
                ms=6.5,
                linestyle="none",
                label=lab if idx == 0 else None,
            )
        if idx in fail_tags:
            tx, ty_off, txt = fail_tags[idx]
            ax2.text(tx, idx + ty_off, txt, va="center", ha="left", fontsize=7.5, color=OI_VERMILION, fontweight="bold")
        if idx == 3:
            ax2.text(-0.0015, idx + 0.22, "$d_{44}$ @ $n=23$", va="center", ha="right", fontsize=7.4, color=OI_VERMILION, fontweight="bold")

    ax2.set_xscale("symlog", linthresh=1e-4)
    ax2.set_xlim(-2.4, 0.45)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([m[0] for m in model_specs], fontsize=8.8)
    ax2.set_ylim(6.7, -0.95)
    ax2.set_xlabel(r"Minimum normalized partial-wave coefficient $\min_{n,J}(a_{n,J}/a_{\max})$")
    ax2.set_title("(b) Concave Spectra Pass Scalar $P_J$ Yet Fail $D=4$ Spinning $d^J$", pad=10)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax2.text(-0.08, -0.58, "FAIL (Ghosts)", color=OI_VERMILION, fontsize=8.5, fontweight="bold", ha="center", va="center")
    ax2.text(0.03, -0.58, "PASS (Tree Unitary)", color=OI_GREEN, fontsize=8.5, fontweight="bold", ha="center", va="center")
    ax2.grid(True, axis="x", alpha=0.22, lw=0.6)

    fig.suptitle(r"Attack 3 Gate 1: $D=4$-Exclusive Positivity Windows and Spinning Wigner-$d$ Obstruction", y=0.96)
    save_all_formats(fig, "fig1_d4_exclusive_windows_and_spinning_obstruction")


def make_fig2(g2: Dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.1))
    fig.subplots_adjust(left=0.07, right=0.98, top=0.86, bottom=0.14, wspace=0.26)

    # Panel (a): Fixed-angle hard scattering |s^4 f(s, -s/2)| at theta = 15 deg
    ha = g2["fixed_angle_hard_scattering"]["theta_15deg"]
    curves_a = [
        ("TypeII_VS", "Type II VS (ultrasoft, slope $-57.0$)", OI_BLACK, "-.", "o"),
        ("M_lam_2.0_rhostar", r"CHR $M_{\lambda=2, \rho_*}$ ($s^0$, slope $+0.04$)", OI_PURPLE, "-", "D"),
        ("H_gam_3.0_m2", r"$H_{\gamma=3.0}^{(2)}$ (power law, slope $-0.41$)", OI_VERMILION, "-", "s"),
        ("H_gam_2.0_m2", r"$H_{\gamma=2.0}^{(2)}$ (power law, slope $-1.92$)", OI_ORANGE, "-", "^"),
        ("H_gam_1.0_m2", r"$H_{\gamma=1.0}^{(2)}$ (power law, slope $-3.46$)", OI_BLUE, "-", "v"),
    ]
    for key, lab, col, ls, mk in curves_a:
        rec = ha[key]
        rs = rec["radii"]
        ys = [max(1e-65, v) for v in rec["abs_s4_f"]]
        ax1.loglog(rs, ys, marker=mk, ls=ls, color=col, lw=2.0, ms=6.0, label=lab)

    ax1.set_xlim(9, 95)
    ax1.set_ylim(1e-46, 5e2)
    ax1.set_xlabel(r"Hard-scattering energy scale $|s|$ ($\theta = 15$°, $t = -s/2$)")
    ax1.set_ylabel(r"Hard amplitude $|s^4 f(s, -s/2)|$")
    ax1.set_title("(a) Fixed-Angle Hard Scattering: Power-Law vs. Ultrasoft Decay")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=8.0)
    ax1.grid(True, which="major", alpha=0.24, lw=0.6)

    # Panel (b): B_2 Arc Deficit Delta_arc(lambda, rho; p^2) + Regge j(t) summary
    p2_smooth = np.linspace(0.06, 8.0, 240)
    # Use analytic helper avoiding exact (1-lam)/lam pole
    def eval_arc_curve(lam_v: float, rho_v: float, grid: np.ndarray) -> np.ndarray:
        vals = []
        for p2 in grid:
            denom = lam_v - 1.0 + lam_v * p2
            if abs(denom) < 0.06:
                vals.append(np.nan)
            else:
                vals.append(float(delta_arc_M_lam(str(lam_v), str(rho_v), str(float(p2)))))
        return np.array(vals)

    y_2_1 = eval_arc_curve(2.0, 1.0, p2_smooth)
    y_2_rs = eval_arc_curve(2.0, float(rho_star_M_lam("2.0")), p2_smooth)
    y_05_1 = eval_arc_curve(0.5, 1.0, p2_smooth)

    ax2.plot(p2_smooth, y_2_rs, color=OI_PURPLE, lw=2.2, label=r"$M_{\lambda=2, \rho_*=1.25}$ ($\Delta_{\mathrm{arc}} \neq 0$, pinned $j \approx 2.0$)")
    ax2.plot(p2_smooth, y_2_1, color=OI_VERMILION, lw=2.2, ls="-", label=r"$M_{\lambda=2, \rho=1}$ (sign flip $<0$ at $p^2 > 0.7$)")
    ax2.plot(p2_smooth, y_05_1, color=OI_ORANGE, lw=1.9, ls="--", label=r"$M_{\lambda=0.5, \rho=1}$ ($j_1(0)=3.0 > 2$, pole at $p^2=1$)")
    ax2.axhline(0.0, color=OI_BLUE, lw=2.3, ls="-", label=r"Type II VS & $H_\gamma^{(2)}$ ($\Delta_{\mathrm{arc}} \equiv 0$, $j \leq 2$)")

    # Overlay measured JSON markers from p2_grid
    for rec in g2["M_lambda_B2_arc_and_j1"]:
        if abs(rec["lam"] - 2.0) < 1e-6:
            ax2.plot(rec["p2_grid"], rec["delta_arc_rho1"], "o", color=OI_VERMILION, ms=4.5)
            ax2.plot(rec["p2_grid"], rec["delta_arc_rhostar"], "D", color=OI_PURPLE, ms=4.5)

    ax2.axhspan(-3.0, 0.0, color=OI_VERMILION, alpha=0.07)
    ax2.text(4.8, -0.88, "Shapiro time advance\n(negative Regge sign)", fontsize=8.2, color=OI_VERMILION, fontweight="bold", ha="center", va="center")
    ax2.set_xlim(0.05, 8.0)
    ax2.set_ylim(-1.6, 5.8)
    ax2.set_xlabel(r"Momentum transfer $p^2 = -t > 0$")
    ax2.set_ylabel(r"Normalized $B_2$ arc deficit $\Delta_{\mathrm{arc}}(\lambda,\rho;p^2)$")
    ax2.set_title(r"(b) Gate 2 $B_2$ Arc Deficit Kills $M_{\lambda,\rho}$ Even at $\rho = \rho_*$")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.8)
    ax2.grid(True, alpha=0.22, lw=0.6)

    fig.suptitle(r"Attack 3 Gate 2: Non-Ultrasoft Hard Scattering vs. Fixed-$t$ Regge and $B_2$ Arc Consistency", y=0.96)
    save_all_formats(fig, "fig2_regge_hard_scattering_and_arc_obstruction")


def make_fig3(g0: Dict[str, Any], g3: Dict[str, Any], g4: Dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.3), gridspec_kw={"width_ratios": [1.05, 1.05]})
    fig.subplots_adjust(left=0.07, right=0.98, top=0.86, bottom=0.14, wspace=0.28)

    # Panel (a): Gate 3 Positive Control (VS PSD up to n=20) vs Sharp Quantitative Defects
    sub_n = [r["n"] for r in g0["gate3_subleading_min_det_by_n"]]
    sub_det = [r["min_det_rel"] for r in g0["gate3_subleading_min_det_by_n"]]
    sub_lmin = [r["min_lmin_rel"] for r in g0["gate3_subleading_min_det_by_n"]]

    ax1.plot(sub_n, sub_det, "o-", color=OI_GREEN, lw=2.2, ms=5.0, label=r"Type II VS subleading $\min \det_{\mathrm{rel}}$ ($\geq 0.739$)")
    ax1.plot(sub_n, sub_lmin, "s--", color=OI_BLUE, lw=1.8, ms=4.5, label=r"Type II VS subleading $\min \lambda_{\min}/G_{11}$ ($\geq 0.731$)")
    ax1.axhline(0.0, color=OI_BLACK, lw=1.0, ls="-")

    # Add sharp defect bars on right inset or bottom negative symlog? Better: split inset cleanly showing quantitative defects!
    ax1.fill_between([2, 20.5], 0.0, 1.15, color=OI_GREEN, alpha=0.05)
    ax1.set_xlim(2.2, 20.4)
    ax1.set_ylim(-0.08, 1.12)
    ax1.set_xlabel("Level $n$ in Type II VS positive control ($J < 2n-2$)")
    ax1.set_ylabel(r"Normalized $2\times 2$ $(hh, h\sigma_1)$ Gram invariant")
    ax1.set_title(r"(a) Gate 3: Type II VS 5-pt Gram ($10^{-103}$ Rank-1) vs. Defects")

    # Clean inset comparing quantitative Gate 3 defects across ruled-out families
    ins3 = ax1.inset_axes([0.11, 0.18, 0.65, 0.40])
    sand123 = g3["Sandwich_3scale_Sylvester_and_2x2_Gram"][0]
    def_labels = [
        "VS lead\nrank-1",
        "Sandwich\n(1,2,3)",
        "Coon\n$q=0.85$",
        "$M_{\\lambda=0.5}$\nBCJ",
        "$S_{2,4}$\n$\\mathrm{Im}(t)$",
        "Doublet\n6pt $\\Delta$",
    ]
    def_vals = [
        max(1e-105, g0["gate3_max_abs_leading_det_rel"]),
        abs(sand123["sylvester_m2_J0"]["det"]),
        [r["alpha_q_5pt_mandelstam_defect"] for r in g3["Coon_q_KLT_and_BCJ"] if abs(r["q"] - 0.85) < 1e-6][0],
        [r["bcj_rel_defect"] for r in g3["M_lambda_KLT_and_BCJ"] if abs(r["lam"] - 0.5) < 1e-6][0],
        abs(g3["Subleading_Sat_root_splitting"]["n2_c_plus_0.5"][1][1]),
        g3["Doublet_Split_VS_positive_6pt_rank2"][1]["rank2_graviton_6pt_defect_Delta"],
    ]
    bar_cols = [OI_GREEN, OI_VERMILION, OI_ORANGE, OI_PURPLE, OI_SKY, OI_YELLOW]
    xp = np.arange(len(def_labels))
    ins3.bar(xp, def_vals, color=bar_cols, edgecolor=OI_BLACK, lw=0.7)
    ins3.set_yscale("log")
    ins3.set_ylim(1e-110, 1e8)
    ins3.set_xticks(xp)
    ins3.set_xticklabels(def_labels, fontsize=6.5, rotation=0, ha="center")
    ins3.tick_params(axis="y", labelsize=7.0)
    ins3.set_title("Gate 3 Exact Witnesses (Log Scale)", fontsize=7.8, fontweight="bold", pad=4)
    # Annotate key negative / exact values clearly below top ceiling
    ins3.text(0, 1e-95, r"$<10^{-102}$", ha="center", fontsize=6.4, color=OI_GREEN, fontweight="bold")
    ins3.text(1, 2e3, r"$\det=-210.5$", ha="center", fontsize=6.4, color=OI_VERMILION, fontweight="bold")

    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax1.grid(True, alpha=0.22, lw=0.6)

    # Panel (b): Gate 4 EFT (g_0, a_3^2) against Commit 5706406 Non-SUSY 4D Islands
    isl = g4["commit_5706406_island_bounds"]
    ax2.axvspan(isl["bh_matched_eta085_g0_min"], isl["bh_matched_eta085_g0_max"], color=OI_GREEN, alpha=0.10,
                label=rf"BH-matched ($\eta=0.85$): $g_0$ in $[{isl['bh_matched_eta085_g0_min']:.2f}, {isl['bh_matched_eta085_g0_max']:.1f}]$")
    ax2.axvline(isl["susy_stage1a_R10_p0995_g0_max"], color=OI_BLUE, ls="--", lw=1.6,
                label=rf"Stage 1A SUSY $R=10$ $g_0^{{\max}} = {isl['susy_stage1a_R10_p0995_g0_max']:.2f}$ ($a_3^2=0$)")
    ax2.axhline(isl["no_j0_R10_a3sq_max"], color=OI_VERMILION, ls=":", lw=1.7,
                label=rf"Non-SUSY no-$J_0$ $R=10$ $(a_3^2)_{{\max}} = {isl['no_j0_R10_a3sq_max']:.2f}$")
    ax2.axhline(isl["bh_matched_eta085_a3sq_max"], color=OI_GREEN, ls="-.", lw=1.4,
                label=rf"BH-matched $(a_3^2)_{{\max}} = {isl['bh_matched_eta085_a3sq_max']:.2f}$")

    eft = g4["eft_coordinates"]
    # Plot M_lam(rho_star) curve
    ml_rs = sorted([e for e in eft if e["group"] == "Group_a_M_lam_rhostar"], key=lambda x: x["lam"])
    ax2.plot([e["g0"] for e in ml_rs], [max(1e-3, e["a3_sq"]) for e in ml_rs], "-", color=OI_PURPLE, lw=1.8, alpha=0.75,
             label=r"CHR $M_{\lambda, \rho_*}$ ($\lambda \to 1/3^+$ escapes)")

    pts = [
        ("TypeII_VS", "Type II VS", OI_GREEN, "*", 12.0, (0.90, 0.52), "right"),
        ("F_VS_plus_Hgam3.0_D4max", r"$\mathrm{VS} + c_{\max} H_3^{(2)}$", OI_VERMILION, "^", 8.0, (1.45, 2.55), "center"),
        ("Sandwich_1_2_3", "Sandwich (1,2,3)", OI_ORANGE, "v", 7.5, (5.2, 1.85), "left"),
        ("Heterotic_String", "Heterotic ($p=1$)", OI_BLUE, "o", 7.5, (7.0, 0.42), "left"),
        ("Bosonic_String", "Bosonic ($p=2$)", OI_BLACK, "s", 7.0, (7.5, 1.32), "left"),
        ("Bos_plus_2.0_S24", r"Bos $+ 2 S_{2,4}$", OI_GRAY, "d", 6.5, (10.5, 0.88), "left"),
        ("M_lam_0.36_rhostar", r"$M_{\lambda=0.36, \rho_*}$", OI_PURPLE, "D", 6.5, (165.0, 0.52), "center"),
    ]
    eft_map = {e["label"]: e for e in eft}
    for key, text_lab, col, mk, ms, (x_txt, y_txt), ha_align in pts:
        e = eft_map[key]
        x_v, y_v = e["g0"], max(0.0, e["a3_sq"])
        ax2.plot(x_v, y_v, marker=mk, color=col, ms=ms, markeredgecolor=OI_BLACK, markeredgewidth=0.6, zorder=5)
        ax2.annotate(
            text_lab,
            xy=(x_v, y_v),
            xytext=(x_txt, y_txt),
            fontsize=7.6,
            fontweight="bold",
            color=col,
            ha=ha_align,
            va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.85, shrinkA=1, shrinkB=3),
        )

    ax2.set_xscale("log")
    ax2.set_xlim(0.55, 500.0)
    ax2.set_ylim(-0.35, 6.2)
    ax2.set_xlabel(r"Low-energy quartic Wilson coupling $g_0$ ($8\pi G = 1$, $M^2 = 1$)")
    ax2.set_ylabel(r"Cubic $R^3$ coupling $a_3^2 = \frac{1}{4}|\hat{g}_3|^2$")
    ax2.set_title(r"(b) Gate 4 EFT $(g_0, a_3^2)$ vs. Commit 5706406 Non-SUSY 4D Islands")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.grid(True, which="major", alpha=0.22, lw=0.6)

    fig.suptitle("Attack 3 Gates 3 & 4: 5-Point KLT Gram Obstructions and Bootstrap Island Trajectory", y=0.96)
    save_all_formats(fig, "fig3_5pt_klt_gram_n20_and_eft_island")


def make_fig4(ms: Dict[str, Any]) -> None:
    rows = ms["scorecard"]
    n_rows = len(rows)
    cols = ["Family", "Gate 1 (n<=120)", "Gate 2 (Regge/Hard)", "Gate 3 (5pt KLT/Gram)", "Gate 4\n(5706406 Island)", "Verdict"]
    col_widths = [0.21, 0.19, 0.18, 0.19, 0.14, 0.09]

    fig, ax = plt.subplots(figsize=(16.2, 9.8))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n_rows + 1.25)
    ax.axis("off")

    # Draw header row
    y_top = n_rows + 0.15
    x_cur = 0.0
    for c_name, cw in zip(cols, col_widths):
        rect = mpatches.Rectangle((x_cur, y_top), cw, 0.95, facecolor="#1F2937", edgecolor="white", lw=1.2)
        ax.add_patch(rect)
        ax.text(x_cur + cw / 2, y_top + 0.475, c_name, color="white", fontsize=9.4, fontweight="bold", ha="center", va="center", linespacing=1.15)
        x_cur += cw

    def _cell_style(text: str, col_idx: int, verdict: str) -> tuple[str, str]:
        if col_idx == 0:
            return "#F3F4F6", OI_BLACK
        if col_idx == 5:
            if "PASS" in verdict:
                return "#D1FAE5", "#065F46"
            if "KLT_OBSTRUCTED" in verdict:
                return "#FEF3C7", "#92400E"
            return "#FEE2E2", "#991B1B"
        up = text.upper()
        if "D4-EXCL PASS" in up:
            return "#E0F2FE", "#075985"
        if up.startswith("PASS"):
            return "#ECFDF5", "#065F46"
        if "OBSTRUCTED" in up or "D4_S; FAIL" in up:
            return "#FEF3C7", "#92400E"
        if "FAIL" in up:
            return "#FEE2E2", "#991B1B"
        return "#F9FAFB", OI_GRAY

    def _compact(s: str, max_len: int = 34) -> str:
        # Clean multiline wrapping without truncating any note
        words = s.split(" ")
        lines, cur = [], ""
        for w in words:
            if len(cur) + len(w) + 1 <= max_len:
                cur = (cur + " " + w).strip()
            else:
                if cur:
                    lines.append(cur)
                cur = w
        if cur:
            lines.append(cur)
        return "\n".join(lines[:5])

    for idx, r in enumerate(rows):
        y = n_rows - 1 - idx
        v_str = r["verdict"]
        row_cells = [
            _compact(r["family"], 30),
            _compact(r["gate1_n120"], 31),
            _compact(r["gate2_regge"], 30),
            _compact(r["gate3_5pt_gram"], 33),
            _compact(r["gate4_island"], 24),
            "PASS" if "PASS_ALL" in v_str else ("STRING" if "CONTROL" in v_str else ("KLT-OPEN" if "OPEN" in v_str or "KLT_OBSTRUCTED" in v_str else "FAIL")),
        ]
        x_cur = 0.0
        for ci, (txt, cw) in enumerate(zip(row_cells, col_widths)):
            bg, fg = _cell_style(txt if ci != 5 else v_str, ci, v_str)
            rect = mpatches.Rectangle((x_cur, y + 0.04), cw - 0.002, 0.92, facecolor=bg, edgecolor="#D1D5DB", lw=0.8)
            ax.add_patch(rect)
            fw = "bold" if ci in (0, 5) else "normal"
            ha = "left" if ci == 0 else "center"
            xp = x_cur + 0.008 if ci == 0 else x_cur + cw / 2
            ax.text(xp, y + 0.50, txt, color=fg, fontsize=7.6, fontweight=fw, ha=ha, va="center", linespacing=1.14)
            x_cur += cw

    ax.set_title(
        "Attack 3 Complete Four-Gate Obstruction Scorecard (110-Digit Verification Across Controls & Groups a, b, c)",
        fontsize=12.5,
        fontweight="bold",
        pad=10,
    )
    save_all_formats(fig, "fig4_attack3_four_gate_obstruction_scorecard")


def verify_pdffonts_arial(pdf_paths: List[Path]) -> None:
    for pdf in pdf_paths:
        res = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True)
        lines = [ln for ln in res.stdout.splitlines()[2:] if ln.strip()]
        fonts = [ln.split()[0] for ln in lines]
        print(f"pdffonts {pdf.name}: {fonts}")
        for fn in fonts:
            if "Arial" not in fn:
                raise AssertionError(f"Non-Arial font {fn} embedded in {pdf.name}!")


def main() -> None:
    apply_arial_style()
    g0 = json.loads((ART_DIR / "gate0_positive_control_vs.json").read_text())
    g1 = json.loads((ART_DIR / "gate1_positivity_n120_results.json").read_text())
    g2 = json.loads((ART_DIR / "gate2_regge_hard_scattering_results.json").read_text())
    g3 = json.loads((ART_DIR / "gate3_5pt_klt_gram_results.json").read_text())
    g4 = json.loads((ART_DIR / "gate4_eft_island_results.json").read_text())
    ms = json.loads((ART_DIR / "attack3_master_summary.json").read_text())

    make_fig1(g1)
    make_fig2(g2)
    make_fig3(g0, g3, g4)
    make_fig4(ms)

    pdfs = sorted(ART_DIR.glob("fig*_*.pdf"))
    assert len(pdfs) == 4, f"Expected 4 PDFs, found {len(pdfs)}"
    verify_pdffonts_arial(pdfs)
    print("ALL 4 FIGURES GENERATED AND VERIFIED ARIAL-ONLY!")


if __name__ == "__main__":
    main()
