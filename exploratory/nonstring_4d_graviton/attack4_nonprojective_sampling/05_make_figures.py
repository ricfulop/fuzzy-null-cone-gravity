#!/usr/bin/env python3
"""Step 6: Generate 4 publication-grade 300-dpi Arial-font figures (PNG, PDF, SVG)
for Attack 4 and strictly verify 100% Arial font embedding with pdffonts.

Outputs to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/figures/
    - fig1_baseline_and_stability.{png,pdf,svg}
    - fig2_4d_spinning_m_mpl_scaling.{png,pdf,svg}
    - fig3_nonproj_g4_g3_islands.{png,pdf,svg}
    - fig4_extremal_spectra_and_regge_bands.{png,pdf,svg}
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30"
)
FIG_DIR = ART_DIR / "figures"
PDFFONTS = "/opt/homebrew/bin/pdffonts"

# Strict Arial-only configuration (avoid relation/hat/sqrt TeX macros; use Unicode outside $...$)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "axes.unicode_minus": False,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_ORANGE = "#E69F00"
C_SKY = "#56B4E9"
C_BLACK = "#1A1A1A"
C_GRAY = "#666666"


def save_and_verify(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        out_p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out_p, bbox_inches="tight", dpi=300)
    plt.close(fig)

    pdf_p = FIG_DIR / f"{stem}.pdf"
    out = subprocess.check_output([PDFFONTS, str(pdf_p)], text=True)
    font_lines = [l.strip() for l in out.splitlines()[2:] if l.strip()]
    assert font_lines, f"No fonts found in {pdf_p}"
    fonts = [l.split()[0] for l in font_lines]
    bad = [f for f in fonts if "Arial" not in f]
    assert not bad, f"Non-Arial fonts embedded in {pdf_p}: {fonts}"
    print(f"  [SAVED & VERIFIED] {stem}.{{png,pdf,svg}} | pdffonts={fonts}")


def make_fig1(d_base: Dict[str, Any], d_bounds: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), constrained_layout=True)

    # Panel (a): Peng et al. (2604.15235) App. C D=4 running + D=5/D=6 checks
    ax = axes[0, 0]
    rows_c = d_base["peng_2604_15235"]["d4_app_c_table1"]
    fit_c = d_base["peng_2604_15235"]["d4_app_c_fit"]
    xs = np.array([r["ln_2Jmax"] for r in rows_c])
    ys_our = np.array([r["g2_min"] for r in rows_c])
    ys_pap = np.array([r["paper_val"] for r in rows_c])
    x_line = np.linspace(xs.min() - 0.1, xs.max() + 0.1, 100)
    y_line = fit_c["intercept"] + fit_c["slope"] * x_line
    y_eq_c3 = 72.24 - 34.1351 * x_line

    ax.plot(x_line, y_line, "-", color=C_BLUE, lw=1.8, label=f"Fit: {fit_c['intercept']:.2f} − {abs(fit_c['slope']):.2f} ln(2$J_{{\\max}}$), R$^2$={fit_c['r2']:.5f}")
    ax.plot(x_line, y_eq_c3, "--", color=C_ORANGE, lw=1.4, label="Peng et al. Eq. (C.3): 72.24 − 34.14 ln")
    ax.scatter(xs, ys_pap, s=65, facecolors="none", edgecolors=C_VERM, linewidths=1.8, zorder=4, label="Peng App. C Table 1")
    ax.scatter(xs, ys_our, s=28, color=C_BLUE, zorder=5, label="This work (max rel diff 0.22%)")
    ax.set_xlabel("ln(2$J_{\\max}$)")
    ax.set_ylabel("Lower bound $g_2$ / ($8\\pi G M^2$)")
    ax.set_title("(a) Peng et al. (2604.15235) App. C $D$=4 Running")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    d5_m = d_base["peng_2604_15235"]["d5_nonproj_m_mpl"][-1]["M_over_MPl"]
    d6_v = d_base["peng_2604_15235"]["d6_app_a1"]["val"]
    ax.text(
        0.04, 0.06,
        f"Sanity checks:\n• $D$=6 App. A.1: {d6_v:.5f} (ref −15.6864)\n• $D$=5 non-proj: $M/M_{{\\mathrm{{Pl}}}}$ = {d5_m:.3f} (ref ≈ 7.84)",
        transform=ax.transAxes, fontsize=8.0, bbox=dict(boxstyle="round,pad=0.35", fc="#F5F7FA", ec=C_GRAY, lw=0.8),
    )

    # Panel (b): Pasiecznik (2506.09884) numerical verification (< 1e-12 target)
    ax = axes[0, 1]
    pas = d_base["pasiecznik_2506_09884"]
    ms = pas["massive_spin_exchanges"]
    labels = [
        "Wigner $d_{4,4}, d_{4,0}$ vs 50-digit",
        "VS ($a$=−0.19, 8 rules)",
        "VS ($a$=−0.28, 8 rules)",
        "Spin-0 (++) 4-pole",
        "Regge Spin-2 (++, 8 rules)",
        "Regge Spin-4 (++, 8 rules)",
        "Massive (+−) 3-pole",
        "Coupled ($g, h$) $B^{(4,5)}$",
    ]
    errs = [
        max(pas["wigner_d"].values()),
        max(v["rel_err"] for v in pas["virasoro_shapiro"]["sum_rules"]["-0.19"].values()),
        max(v["rel_err"] for v in pas["virasoro_shapiro"]["sum_rules"]["-0.28"].values()),
        max(v["rel_err"] for v in ms["spin0_pp"].values()),
        max(v["rel_err"] for v in ms["spin2_reggeized"].values()),
        max(v["rel_err"] for v in ms["spin4_reggeized"].values()),
        max(v["rel_err"] for v in ms["spin_ge4_pm"].values()),
        max(1e-51, max(v["rel_err"] for v in ms["coupled_g_h"].values())),
    ]
    y_pos = np.arange(len(labels))
    colors_b = [C_SKY, C_BLUE, C_BLUE, C_GREEN, C_GREEN, C_GREEN, C_ORANGE, C_PURPLE]
    ax.barh(y_pos, errs, color=colors_b, height=0.62, edgecolor=C_BLACK, lw=0.6)
    ax.axvline(1e-12, color=C_VERM, ls="--", lw=1.6, label="Target tolerance ($10^{-12}$)")
    ax.set_xscale("log")
    ax.set_xlim(1e-55, 1e-9)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Maximum Relative Discrepancy across Sum Rules")
    ax.set_title("(b) Pasiecznik (2506.09884) CSDR Verification")
    ax.grid(axis="x", alpha=0.25, ls=":")
    for yp, er in zip(y_pos, errs):
        txt = f"{er:.1e}" if er > 1e-50 else "< $10^{-50}$"
        ax.text(max(er * 2.5, 5e-50), yp, txt, va="center", ha="left", fontsize=7.6)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    # Panel (c): Fixed-Na_low Plateau (Peng Fig. 21 analog in 4D spinning gravity)
    ax = axes[1, 0]
    fna_rows = d_bounds["stability_audit"]["fixed_na_plateau"]
    na_palette = {6: C_SKY, 8: C_BLUE, 10: C_GREEN, 12: C_ORANGE, 14: C_VERM}
    for na_v in [6, 8, 10, 12, 14]:
        sub = sorted([r for r in fna_rows if r["Na_low"] == na_v and r["success"]], key=lambda r: r["Jmax"])
        js = np.array([r["Jmax"] for r in sub])
        ks = np.array([r["k2_max"] for r in sub])
        ax.plot(js, ks, "o-", color=na_palette[na_v], lw=1.6, ms=4.5, label=f"$N_{{a,\\mathrm{{low}}}}$ = {na_v}")

    bessel_ceil = d_bounds["stability_audit"]["analytical_bessel_ceiling"]["k2_max_bessel_disk_4d"]
    ax.axhline(bessel_ceil, color=C_BLACK, ls="--", lw=1.4, label=f"Bessel-disk ceiling: 16$u_1 J_1(u_1)$ = {bessel_ceil:.2f}")
    ax.axhspan(15.2, 16.5, color=C_ORANGE, alpha=0.10, label="Regime II plateau band ($r$ ≈ 5.0)")
    # Highlight r=3.0 crossing locus
    r3_rows = sorted(d_bounds["mhv_lp_sweeps"]["std_r3p0_crossing"], key=lambda r: r["Jmax"])
    ax.plot([r["Jmax"] for r in r3_rows], [r["k2_max"] for r in r3_rows], "s--", color=C_PURPLE, lw=1.8, ms=5, label="Regime I locus ($r$ = 3.0)")
    ax.set_xlabel("Spin Truncation $J_{\\max}$")
    ax.set_ylabel("Upper Bound $8\\pi G_{\\max} M^2$")
    ax.set_ylim(0.0, 24.5)
    ax.set_xlim(14, 75)
    ax.set_title("(c) Fixed-$N_a$ Plateau vs Crossing-Regime Window")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.9, fontsize=7.3)

    # Panel (d): Dual LP Marginal Node-Weight Audit at Jmax=48
    ax = axes[1, 1]
    da = d_bounds["stability_audit"]["dual_node_audit"]
    w_r3 = da["r3p0_crossing_J48"]["b1_2_top_node_weights"]
    w_r5 = da["r5p0_plateau_J48"]["b1_2_top_node_weights"]
    idx = np.arange(len(w_r3))
    bw = 0.36
    ax.bar(idx - bw / 2, w_r3, width=bw, color=C_BLUE, edgecolor=C_BLACK, lw=0.6, label=f"Regime I ($r$=3.0, $8\\pi G_{{\\max}}$={da['r3p0_crossing_J48']['k2_max']:.2f})")
    ax.bar(idx + bw / 2, w_r5, width=bw, color=C_VERM, edgecolor=C_BLACK, lw=0.6, label=f"Regime II ($r$=5.0, $8\\pi G_{{\\max}}$={da['r5p0_plateau_J48']['k2_max']:.2f})")
    for i_x, (v1, v2) in enumerate(zip(w_r3, w_r5)):
        if v1 > 0.02:
            ax.text(i_x - bw / 2, v1 + 0.015, f"{v1:.2f}", ha="center", va="bottom", fontsize=7.3, color=C_BLUE)
        if v2 > 0.02:
            ax.text(i_x + bw / 2, v2 + 0.015, f"{v2:.2f}", ha="center", va="bottom", fontsize=7.3, color=C_VERM)
    ax.set_xticks(idx)
    ax.set_xticklabels([f"Node $i$={i}\n(IR→UV)" if i == 0 else f"Node $i$={i}" for i in idx])
    ax.set_ylim(0.0, 1.06)
    ax.set_ylabel("Normalized $B^{(1)}_2$ Dual Weight Contribution")
    ax.set_title("(d) Dual Node Weights Explaining Two Regimes ($J_{\\max}$=48)")
    ax.grid(axis="y", alpha=0.25, ls=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.suptitle("Attack 4 Self-Verification, Stability Audit & Two-Regime Duality in 4D Gravity", fontsize=12.0, fontweight="bold")
    save_and_verify(fig, "fig1_baseline_and_stability")


def make_fig2(d_base: Dict[str, Any], d_bounds: Dict[str, Any], d_isl: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2), constrained_layout=True)

    # Panel (a): M / M_Pl vs ln(2 J_max) across both regimes, scalar D=4, SOCP, Bessel & Exp 1C-SC
    ax = axes[0]
    sw = d_bounds["mhv_lp_sweeps"]

    def xy_mp(rows: List[Dict[str, Any]]) -> tuple[np.ndarray, np.ndarray]:
        rs = sorted(rows, key=lambda r: r["Jmax"])
        return np.array([r["ln_2Jmax"] for r in rs]), np.array([r["M_over_MPl"] for r in rs])

    # Regime I curves
    for br, col, mk, lbl in [
        ("std", C_BLUE, "o", "Regime I ($r$=3.0) std ($m_{J=0}^2$ ≥ $M^2$)"),
        ("gap4", C_GREEN, "^", "Regime I ($r$=3.0) gap4 ($m_{J=0}^2$ ≥ 4$M^2$)"),
        ("no_j0", C_PURPLE, "v", "Regime I ($r$=3.0) no $J$=0"),
    ]:
        x, y = xy_mp(sw[f"{br}_r3p0_crossing"])
        ax.plot(x, y, f"{mk}-", color=col, lw=1.8, ms=5.5, label=lbl)

    # Coupled SOCP check markers on Regime I std & no_j0
    sc_r1 = d_bounds["coupled_socp_sweeps"]["g3_zero"]["std_r3p0_crossing"]
    ax.scatter([r["ln_2Jmax"] for r in sc_r1], [r["M_over_MPl"] for r in sc_r1], s=85, facecolors="none", edgecolors=C_BLACK, linewidths=1.3, zorder=6, label="Coupled ($f,g,h$) SOCP ($g_3$=0)")

    # Shifted inverse-log fit for Regime I std
    pf = d_bounds["scaling_fits"]["r3p0_crossing"]["std"]["k2_max_vs_ln2J"]["shifted_inv_ln"]
    x_grid = np.linspace(math.log(32.0), math.log(160.0), 120)
    y_fit = np.sqrt(np.maximum(0.0, pf["A"] / (x_grid - pf["C"])))
    ax.plot(x_grid, y_fit, ":", color=C_BLUE, lw=1.4, label=f"Fit √[{pf['A']:.1f}/(ln(2J)−{pf['C']:.2f})], R$^2$={pf['r2']:.4f}")

    # Scalar D=4 non-proj
    xs_sc = [r["ln_2Jmax"] for r in d_base["peng_2604_15235"]["d4_scalar_nonproj"]]
    ys_sc = [r["M_over_MPl"] for r in d_base["peng_2604_15235"]["d4_scalar_nonproj"]]
    ax.plot(xs_sc, ys_sc, "d--", color=C_GRAY, lw=1.3, ms=4.5, label="Scalar $D$=4 non-proj baseline")

    # Regime II plateau curves
    x2, y2 = xy_mp(sw["std_r5p0_plateau"])
    x2n, y2n = xy_mp(sw["no_j0_r5p0_plateau"])
    ax.plot(x2, y2, "s-", color=C_VERM, lw=2.0, ms=5.5, label="Regime II plateau ($r$=5.0) std")
    ax.plot(x2n, y2n, "o--", color=C_ORANGE, lw=1.5, ms=4.5, label="Regime II plateau ($r$=5.0) no $J$=0")

    bessel_mp = d_bounds["stability_audit"]["analytical_bessel_ceiling"]["M_over_MPl_bessel_disk_4d"]
    exp1c_mp = d_isl["literature_and_exp1c_sc"]["exp1c_sc_5706406"]["strict_gap_crit_r10_pir001"]["M_over_MPl_crit"]
    ax.axhline(bessel_mp, color=C_BLACK, ls="--", lw=1.2, label=f"Bessel-disk ceiling ($M/M_{{\\mathrm{{Pl}}}}$={bessel_mp:.2f})")
    ax.axhline(exp1c_mp, color=C_SKY, ls="-.", lw=1.5, label=f"Exp 1C-SC R=10, $p_{{\\mathrm{{IR}}}}$=0.01 ({exp1c_mp:.2f})")

    ax.set_xlabel("ln(2$J_{\\max}$)")
    ax.set_ylabel("Max Scale Ratio $M / M_{\\mathrm{Pl}}$ = (8$\\pi G_{\\max} M^2$)$^{1/2}$")
    ax.set_ylim(1.45, 5.20)
    ax.set_xlim(3.35, 5.05)
    ax.set_title("(a) 4D Spinning Non-Projective $M / M_{\\mathrm{Pl}}$ Bounds ($J_{\\max}$=16..72)")
    ax.grid(alpha=0.25, ls=":")
    ax.text(
        0.97, 0.96,
        "Ref $D$=5 (Peng): $M/M_{\\mathrm{Pl}}$ ≈ 7.83",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF8ED", ec=C_ORANGE, lw=0.8),
    )
    ax.legend(loc="lower left", fontsize=6.5, ncol=2, columnspacing=0.9, handlelength=1.8, frameon=True, framealpha=0.92)

    # Panel (b): Projective g4/(8piG) scaling + B2_5 Pasiecznik calibration comparison
    ax = axes[1]
    pr = d_bounds["proj_sweeps"]
    xs_p = np.array([r["ln_2Jmax"] for r in pr["std"]])
    y_p_std = np.array([r["g4_max_norm"] for r in pr["std"]])
    y_p_noj0 = np.array([r["g4_max_norm"] for r in pr["no_j0"]])
    ax.plot(xs_p, y_p_std, "o-", color=C_BLUE, lw=1.8, ms=5.5, label="Projective 5-rule std ($m^2_{J=0}$ ≥ $M^2$)")
    ax.plot(xs_p, y_p_noj0, "v-", color=C_PURPLE, lw=1.8, ms=5.5, label="Projective 5-rule gap4 / no $J$=0")

    # Overlay calibrated 6-rule (+B2_5) values at Jmax=32, 48
    cal = d_isl["pasiecznik_b25_calibration"]["summary"]
    x_cal = [math.log(64.0), math.log(96.0)]
    y_cal_proj_std = [cal["b25_std_J32_proj"]["g4_over_k2_max"], cal["b25_std_J48_proj"]["g4_over_k2_max"]]
    y_cal_proj_nj0 = [cal["b25_no_j0_J32_proj"]["g4_over_k2_max"], cal["b25_no_j0_J48_proj"]["g4_over_k2_max"]]
    y_cal_f50_std = [cal["b25_std_J32_f50"]["g4_over_k2_max"], cal["b25_std_J48_f50"]["g4_over_k2_max"]]
    ax.plot(x_cal, y_cal_proj_std, "s--", color=C_VERM, lw=1.7, ms=6.0, label="6-rule (+$B^{(2)}_5$) projective std")
    ax.plot(x_cal, y_cal_proj_nj0, "^--", color=C_ORANGE, lw=1.7, ms=6.0, label="6-rule (+$B^{(2)}_5$) projective no $J$=0")
    ax.plot(x_cal, y_cal_f50_std, "D-", color=C_GREEN, lw=1.8, ms=6.0, label="6-rule non-proj ($f$=0.50 $k_{2,\\max}$) std")

    # Annotate Pasiecznik Fig. 7 scale ~ 25*ln(2J)
    ax.plot(xs_p, 25.0 * xs_p, ":", color=C_GRAY, lw=1.5, label="Pasiecznik Fig. 7 excl. matter ≈ 25 ln(2$J_{\\max}$)")

    ax.set_xlabel("ln(2$J_{\\max}$)")
    ax.set_ylabel("Upper Bound $g_{4,\\max} M^6 / (8\\pi G)$")
    ax.set_title("(b) Projective $g_4/(8\\pi G)$ Growth & $B^{(2)}_5$ Calibration")
    ax.set_xlim(3.35, 5.05)
    ax.set_ylim(0.0, 680.0)
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    fig.suptitle("Non-Projective 4D $M/M_{\\mathrm{Pl}}$ Ceilings vs Projective $g_4/(8\\pi G)$ Running", fontsize=12.0, fontweight="bold")
    save_and_verify(fig, "fig2_4d_spinning_m_mpl_scaling")


def make_fig3(d_isl: Dict[str, Any], d_bounds: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.0), constrained_layout=True)
    isls = d_isl["mhv_lp_islands"]
    socs = d_isl["coupled_socp_islands"]
    vs_g4 = d_isl["literature_and_exp1c_sc"]["virasoro_shapiro_type_ii"]["g4_over_k2"]

    def closed_lp_xy(isl_obj: Dict[str, Any]) -> tuple[List[float], List[float]]:
        pts = isl_obj["points"]
        px = [p["g4_over_k2"] for p in pts]
        py = [p["g3_abs_max"] for p in pts]
        if py and py[-1] > 1e-3:
            px = px + [isl_obj["g4_over_k2_max"]]
            py = py + [0.0]
        return px, py

    def plot_lp_island(ax: plt.Axes, key: str, color: str, ls: str, label: str, fill_alpha: float = 0.0) -> None:
        px, py = closed_lp_xy(isls[key])
        ax.plot(px, py, ls=ls, color=color, lw=1.8, label=label)
        if fill_alpha > 0.0:
            ax.fill(px + [px[0]], py + [0.0], color=color, alpha=fill_alpha)

    # Panel (a): Non-projective (g4/(8piG), |g3|) islands at Jmax=48 across coupling fractions & Regimes
    ax = axes[0, 0]
    plot_lp_island(ax, "std_J48_proj", C_GRAY, "--", "Projective ($k_2$→0, std)")
    plot_lp_island(ax, "std_J48_f10", C_SKY, "-", "$k_2$=0.10$k_{2,\\max}$ (std, $M/M_{\\mathrm{Pl}}$=0.84)", fill_alpha=0.07)
    plot_lp_island(ax, "std_J48_f50", C_BLUE, "-", "$k_2$=0.50$k_{2,\\max}$ (std, $M/M_{\\mathrm{Pl}}$=1.88)", fill_alpha=0.12)
    plot_lp_island(ax, "no_j0_J48_f50", C_PURPLE, "-.", "$k_2$=0.50$k_{2,\\max}$ (no $J$=0)")
    plot_lp_island(ax, "std_J48_f85", C_GREEN, "-", "$k_2$=0.85$k_{2,\\max}$ (std, $M/M_{\\mathrm{Pl}}$=2.45)", fill_alpha=0.14)
    plot_lp_island(ax, "std_J48_f95", C_ORANGE, "-", "$k_2$=0.95$k_{2,\\max}$ (std, $M/M_{\\mathrm{Pl}}$=2.59)")
    plot_lp_island(ax, "std_J48_r5p0_f50", C_VERM, ":", "Regime II ($r$=5.0) $k_2$=0.50$k_{2,\\max}$ ($M/M_{\\mathrm{Pl}}$=2.82)")
    ax.scatter([vs_g4], [0.0], marker="*", s=160, color=C_VERM, edgecolor=C_BLACK, zorder=10, label=f"Type II VS ({vs_g4:.2f}, 0)")
    ax.set_xlabel("$g_4 M^6 / (8\\pi G)$")
    ax.set_ylabel("Cubic Coupling |g$_3$| $M^4$")
    ax.set_xlim(-5.0, 445.0)
    ax.set_ylim(0.0, 142.0)
    ax.set_title("(a) Non-Projective Normalized Islands ($J_{\\max}$=48)")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)

    # Panel (b): Coupled (f,g,h) 2x2 PSD SOCP vs MHV LP tightening & B2_5 Pasiecznik Calibration
    ax = axes[0, 1]
    # Jmax=48 f50 LP vs SOCP (no_j0)
    px_nj, py_nj = closed_lp_xy(isls["no_j0_J48_f50_lp_match"])
    ax.plot(px_nj, py_nj, "--", color=C_PURPLE, lw=1.5, label="MHV LP $J$=48 no $J$=0 ($f$=0.50)")
    sl_nj_sc = sorted(socs["no_j0_J48_f50"]["slices"], key=lambda s: s["g3_abs"])
    sc_nj_x = [s["g4_over_k2_max"] for s in sl_nj_sc] + [s["g4_over_k2_min"] for s in reversed(sl_nj_sc)]
    sc_nj_y = [s["g3_abs"] for s in sl_nj_sc] + [s["g3_abs"] for s in reversed(sl_nj_sc)]
    ax.plot(sc_nj_x, sc_nj_y, "-", color=C_PURPLE, lw=2.0, label="Coupled SOCP $J$=48 no $J$=0 ($f$=0.50)")

    # Regime II J=32 std f50 LP vs SOCP (full closed boundary including non-zero g4_min > 0 pinch)
    px_r5, py_r5 = closed_lp_xy(isls["std_J32_r5p0_f50_lp_match"])
    ax.plot(px_r5, py_r5, "--", color=C_ORANGE, lw=1.5, label="MHV LP $J$=32 $r$=5.0 ($f$=0.50)")
    sl_r5_sc = sorted(socs["std_J32_r5p0_f50"]["slices"], key=lambda s: s["g3_abs"])
    sc_r5_x = [s["g4_over_k2_max"] for s in sl_r5_sc] + [s["g4_over_k2_min"] for s in reversed(sl_r5_sc)]
    sc_r5_y = [s["g3_abs"] for s in sl_r5_sc] + [s["g3_abs"] for s in reversed(sl_r5_sc)]
    ax.plot(sc_r5_x, sc_r5_y, "-", color=C_VERM, lw=2.0, label=f"Coupled SOCP $J$=32 $r$=5.0 ({socs['std_J32_r5p0_f50']['g3_tightening_factor']:.2f}× peak)")
    ax.fill(sc_r5_x, sc_r5_y, color=C_VERM, alpha=0.10)

    # Overlay 6-rule (+B2_5) calibrated islands at Jmax=32, 48
    cal_isl = d_isl["pasiecznik_b25_calibration"]["islands"]
    for ck, col, ls, lbl in [
        ("b25_std_J48_proj", C_GRAY, "-.", "6-rule (+$B^{(2)}_5$) proj $J$=48"),
        ("b25_std_J48_f50", C_BLUE, "-", "6-rule (+$B^{(2)}_5$) non-proj $J$=48 ($f$=0.50)"),
        ("b25_no_j0_J32_proj", C_SKY, ":", "6-rule (+$B^{(2)}_5$) proj $J$=32 no $J$=0"),
        ("b25_std_J32_f50", C_GREEN, "-", "6-rule (+$B^{(2)}_5$) non-proj $J$=32 ($f$=0.50)"),
    ]:
        px_c, py_c = closed_lp_xy(cal_isl[ck])
        ax.plot(px_c, py_c, ls=ls, color=col, lw=1.8, label=lbl)
    ax.scatter([vs_g4], [0.0], marker="*", s=140, color=C_VERM, edgecolor=C_BLACK, zorder=10)
    ax.set_xlabel("$g_4 M^6 / (8\\pi G)$")
    ax.set_ylabel("Cubic Coupling |g$_3$| $M^4$")
    ax.set_xlim(-2.0, 210.0)
    ax.set_ylim(0.0, 90.0)
    ax.set_title("(b) Coupled ($f,g,h$) SOCP & $B^{(2)}_5$ Calibration Tightening")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel (c): Deprojected (8*pi*G, g4) compact island at Jmax=48 + Exp 1C-SC Planck wall
    ax = axes[1, 0]
    envs = d_isl["deprojected_envelopes_J48"]
    for reg, br, col, ls, fa, lbl in [
        ("r5p0_plateau", "std", C_VERM, "-", 0.10, "Regime II ($r$=5.0) std"),
        ("r5p0_plateau", "no_j0", C_ORANGE, "--", 0.0, "Regime II ($r$=5.0) no $J$=0"),
        ("r3p0_crossing", "std", C_BLUE, "-", 0.16, "Regime I ($r$=3.0) std"),
        ("r3p0_crossing", "gap4", C_GREEN, "-.", 0.0, "Regime I ($r$=3.0) gap4 ($m^2_{J=0}$ ≥ 4)"),
        ("r3p0_crossing", "no_j0", C_PURPLE, ":", 0.0, "Regime I ($r$=3.0) no $J$=0"),
    ]:
        rows = envs[reg][br]
        ax.plot([r["k2"] for r in rows], [r["g4_max"] for r in rows], ls=ls, color=col, lw=1.8, label=lbl)
        if fa > 0.0:
            ax.fill([r["k2"] for r in rows] + [rows[-1]["k2"], rows[0]["k2"]], [r["g4_max"] for r in rows] + [0.0, 0.0], color=col, alpha=fa)

    # Virasoro-Shapiro ray g4 = 2*zeta(3)*k2
    k2_line = np.linspace(0.0, 16.5, 50)
    ax.plot(k2_line, vs_g4 * k2_line, "-", color=C_BLACK, lw=1.3, label=f"Type II VS line $g_4$ = 2$\\zeta$(3)·8$\\pi G$")
    k2_1c = d_isl["literature_and_exp1c_sc"]["exp1c_sc_5706406"]["strict_gap_crit_r10_pir001"]["k2_crit"]
    k2_bes = d_bounds["stability_audit"]["analytical_bessel_ceiling"]["k2_max_bessel_disk_4d"]
    ax.axvline(k2_bes, color=C_GRAY, ls="--", lw=1.2, label=f"Bessel-disk $8\\pi G$={k2_bes:.2f}")
    ax.axvline(k2_1c, color=C_SKY, ls="-.", lw=1.4, label=f"Exp 1C-SC R=10 wall={k2_1c:.2f}")
    ax.set_xlabel("Dimensionless Gravity Coupling $8\\pi G M^2$")
    ax.set_ylabel("Max Quartic Coupling $g_{4,\\max} M^8$")
    ax.set_xlim(0.0, 21.8)
    ax.set_ylim(0.0, 1650.0)
    ax.set_title("(c) Deprojected Compact ($8\\pi G$, $g_4$) Domain ($J_{\\max}$=48)")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel (d): Deprojected (8*pi*G, |g3|) compact domain at Jmax=48
    ax = axes[1, 1]
    for reg, br, col, ls, fa, lbl in [
        ("r5p0_plateau", "std", C_VERM, "-", 0.10, "Regime II ($r$=5.0) std"),
        ("r5p0_plateau", "no_j0", C_ORANGE, "--", 0.0, "Regime II ($r$=5.0) no $J$=0"),
        ("r3p0_crossing", "std", C_BLUE, "-", 0.16, "Regime I ($r$=3.0) std"),
        ("r3p0_crossing", "gap4", C_GREEN, "-.", 0.0, "Regime I ($r$=3.0) gap4"),
        ("r3p0_crossing", "no_j0", C_PURPLE, ":", 0.0, "Regime I ($r$=3.0) no $J$=0"),
    ]:
        rows = envs[reg][br]
        kx = [r["k2"] for r in rows]
        gy = [r["g3_abs_max"] for r in rows]
        ax.plot(kx, gy, ls=ls, color=col, lw=1.8, label=lbl)
        if fa > 0.0:
            ax.fill(kx + [kx[-1], kx[0]], gy + [0.0, 0.0], color=col, alpha=fa)

    ax.axvline(k2_bes, color=C_GRAY, ls="--", lw=1.2)
    ax.axvline(k2_1c, color=C_SKY, ls="-.", lw=1.4)
    ax.scatter([k2_bes, k2_1c], [12.0, 12.0], color=[C_GRAY, C_SKY], s=30, zorder=5)
    ax.text(k2_bes - 0.35, 165.0, f"Bessel\n{k2_bes:.2f}", ha="right", fontsize=7.5, color=C_GRAY)
    ax.text(k2_1c + 0.30, 165.0, f"Exp 1C-SC\n{k2_1c:.2f}", ha="left", fontsize=7.5, color=C_BLUE)
    ax.set_xlabel("Dimensionless Gravity Coupling $8\\pi G M^2$")
    ax.set_ylabel("Max Cubic Coupling |g$_3$|$_{\\max} M^4$")
    ax.set_xlim(0.0, 23.0)
    ax.set_ylim(0.0, 445.0)
    ax.set_title("(d) Deprojected Compact ($8\\pi G$, |g$_3$|) Domain ($J_{\\max}$=48)")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)

    fig.suptitle("Non-Projective 4D Spinning ($g_4$, |g$_3$|) Islands & Deprojected Planck Walls", fontsize=12.0, fontweight="bold")
    save_and_verify(fig, "fig3_nonproj_g4_g3_islands")


def make_fig4(d_spec: Dict[str, Any], npz: Any) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.2), constrained_layout=True)
    recs = d_spec["spectra_records"]
    # Colorblind-safe sequential white -> deep navy colormap for binary bang-bang 0 <= rho <= 2
    cmap_rho = LinearSegmentedColormap.from_list("bangbang_blue", ["#F8FAFC", "#A6CEE3", "#1F78B4", "#08306B"])

    def plot_spec_panel(ax: plt.Axes, tag: str, ch: str, title: str, show_theory_lines: bool = True) -> Any:
        rec = recs[tag]
        mus = npz[f"{tag}__mus"]
        j_arr = npz[f"{tag}__j_{ch}"]
        rho = npz[f"{tag}__rho_{ch}"]
        s_asc = mus[::-1]
        rho_asc = np.where(np.isnan(rho[:, ::-1]), 0.0, rho[:, ::-1])

        mask_s = s_asc <= 150.0
        s_sub = s_asc[mask_s]
        r_sub = rho_asc[:, mask_s]
        s_edges = np.empty(len(s_sub) + 1)
        if len(s_sub) > 1:
            mids = 0.5 * (s_sub[:-1] + s_sub[1:])
            s_edges[1:-1] = mids
            s_edges[0] = max(0.95, s_sub[0] - 0.5 * (s_sub[1] - s_sub[0]))
            s_edges[-1] = s_sub[-1] + 0.5 * (s_sub[-1] - s_sub[-2])
        step_j = float(j_arr[1] - j_arr[0])
        j_edges = np.concatenate([[j_arr[0] - 0.5 * step_j], j_arr + 0.5 * step_j])

        im = ax.pcolormesh(s_edges, j_edges, r_sub, vmin=0.0, vmax=2.0, cmap=cmap_rho, shading="flat", rasterized=True)

        # Overlay clean resolved quadratic bands (or disk outer edge in Regime II)
        all_bs = rec[ch]["bands"]
        res_bs = [b for b in all_bs if b.get("is_resolved_zebra_band", False)]
        plot_bs = res_bs[:3] if res_bs else all_bs[:1]
        for bi, b in enumerate(plot_bs):
            fp = b["fit_primary"]
            qd = fp["quadratic_s_of_J"]
            jf = np.linspace(max(4.0, fp["J_range"][0]), fp["J_range"][1], 60)
            sf = qd["b0"] + qd["b1"] * jf + qd["b2"] * (jf ** 2)
            ok = (sf >= 1.0) & (sf <= 150.0)
            pw = fp["powerlaw_J_of_s"]
            lbl = (
                f"Quad fit ($\\alpha$={pw['alpha']:.2f}, $b$={fp['impact_param_b']['b_mean']:.1f}, $R^2$={qd['r2']:.4f})"
                if bi == 0 else None
            )
            ax.plot(sf[ok], jf[ok], "-", color=C_VERM if bi == 0 else C_ORANGE, lw=2.0 if bi == 0 else 1.4, label=lbl)

        if show_theory_lines:
            s_th = np.linspace(1.0, 150.0, 200)
            # 1) Type II String Regge: J = 2*s + 2 (capped at Jmax)
            j_vs = 2.0 * s_th + 2.0
            m_vs = j_vs <= float(j_arr[-1])
            ax.plot(s_th[m_vs], j_vs[m_vs], "--", color=C_GREEN, lw=2.0, label="Type II String ($J$=2$s$+2, $\\alpha$=1)")
            # 2) 4D Extremal Kerr / Schwarzschild BH Regge: J = lambda_Pl * s
            lam = rec["lambda_Pl"]
            j_bh = lam * s_th
            m_bh = j_bh <= float(j_arr[-1])
            ax.plot(s_th[m_bh], j_bh[m_bh], "-.", color=C_PURPLE, lw=2.1, label=f"4D Extremal BH ($J$=$\\lambda_{{\\mathrm{{Pl}}}} s$, $\\alpha$=1)")

        ax.set_xscale("log")
        ax.set_xlim(1.0, 140.0)
        ax.set_ylim(float(j_arr[0]) - 0.5, float(j_arr[-1]) + 1.0)
        ax.set_xlabel("Mass Squared $s / M^2$ (log scale)")
        ax.set_ylabel("Spin $J$")
        ax.set_title(title)
        ax.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.92)
        return im

    # Panel (a): Regime I ++ at Jmax=72
    plot_spec_panel(
        axes[0, 0], "k2max_std_J72", "pp",
        "(a) Regime I ($r$=3.0) $\\rho_J^{++}(s)$ at $J_{\\max}$=72 (8$\\pi G_{\\max}$=6.18)",
        show_theory_lines=True,
    )
    # Panel (b): Regime I +- at Jmax=72
    im1 = plot_spec_panel(
        axes[0, 1], "k2max_std_J72", "pm",
        "(b) Regime I ($r$=3.0) $\\rho_J^{+−}(s)$ at $J_{\\max}$=72 (Even & Odd $J$)",
        show_theory_lines=True,
    )
    cbar = fig.colorbar(im1, ax=[axes[0, 0], axes[0, 1]], fraction=0.022, pad=0.02)
    cbar.set_label("Spectral Density $\\rho_J(s)$ (0 ≤ $\\rho_J$ ≤ 2)")

    # Panel (c): Regime II (r=5.0) solid black disk at Jmax=72
    ax = axes[1, 0]
    plot_spec_panel(
        ax, "k2max_std_r5p0_J72", "pp",
        "(c) Regime II ($r$=5.0) Black Disk $\\rho_J^{++}(s)$ & Outer Edge ($J_{\\max}$=72)",
        show_theory_lines=True,
    )
    b_res_pp = recs["k2max_std_J72"]["pp"]["b_means_resolved_descending"]
    b_sp_res = recs["k2max_std_J72"]["pp"]["b_spacings_resolved"]
    b_disk_info = recs["k2max_std_r5p0_J72"]["pp"]["bands"][0]["fit_primary"]
    b_disk = b_disk_info["impact_param_b"]["b_mean"]
    cb_r2 = b_disk_info["const_b_quadratic"]["r2"]
    ax.text(
        0.03, 0.96,
        f"Regime II outer edge: $b_{{\\mathrm{{IR}}}}$ = {b_disk:.1f}±1.9%\n($s$ = $s_0$ + (2$J/b$)$^2$ $R^2$ = {cb_r2:.4f})\nRegime I resolved $b$: {[round(v, 1) for v in b_res_pp]}\nMean Δ$b$ ≈ {np.mean(b_sp_res):.2f} (2$\\pi$√3 = 10.88)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=C_BLACK, alpha=0.92),
    )

    # Panel (d): Decisive Power-Law Exponent alpha across Jmax = 32..72 vs alpha=0.5, 1.0, 2.0
    ax = axes[1, 1]
    j_vals = np.array([32, 48, 64, 72], dtype=float)
    series_cfg = [
        ("r3p0", "std", "pp", -0.9, C_BLUE, "o", "Regime I ($r$=3.0) std ++ Resolved Band"),
        ("r3p0", "std", "pm", -0.3, C_GREEN, "s", "Regime I ($r$=3.0) std +− Resolved Band"),
        ("r3p0", "no_j0", "pp", 0.3, C_PURPLE, "^", "Regime I ($r$=3.0) no $J$=0 ++ Resolved Band"),
        ("r5p0", "std", "pp", 0.9, C_VERM, "D", "Regime II ($r$=5.0) Black-Disk Edge ($s_0$>0)"),
    ]
    for reg_key, br, ch, dx, col, mk, lbl in series_cfg:
        alphas, err_lo, err_hi = [], [], []
        for Jm in [32, 48, 64, 72]:
            tag = f"k2max_{br}_J{Jm}" if reg_key == "r3p0" else f"k2max_std_r5p0_J{Jm}"
            bs = recs[tag][ch]["bands"]
            res = [b for b in bs if b.get("is_resolved_zebra_band", False)]
            b_sel = res[0] if res else bs[0]
            pw = b_sel["fit_primary"]["powerlaw_J_of_s"]
            a_v = pw["alpha"]
            ci = pw["alpha_ci95"]
            alphas.append(a_v)
            err_lo.append(max(0.0, a_v - ci[0]))
            err_hi.append(max(0.0, ci[1] - a_v))
        ax.errorbar(j_vals + dx, alphas, yerr=[err_lo, err_hi], fmt=f"{mk}-", color=col, lw=1.6, ms=5.5, capsize=3, label=lbl)

    # Also mark f50 interior boundary corners at Jmax=48
    for ftag, ch, dy, col, mk, lbl in [
        ("f50_std_J48_g4max", "pp", 0.0, C_ORANGE, "*", "Corner $f$=0.50 $g_{4,\\max}$ (B1, $J$=48)"),
        ("f50_std_J48_g4min", "pp", 0.0, C_GRAY, "P", "Corner $f$=0.50 $g_{4,\\min}$ (Disk, $J$=48)"),
    ]:
        bs = recs[ftag][ch]["bands"]
        res = [b for b in bs if b.get("is_resolved_zebra_band", False)]
        b_sel = res[0] if res else bs[0]
        pw = b_sel["fit_primary"]["powerlaw_J_of_s"]
        ax.scatter([48.0], [pw["alpha"]], marker=mk, s=90 if mk == "*" else 55, color=col, edgecolor=C_BLACK, zorder=8, label=lbl)

    ax.axhline(0.5, color=C_BLACK, ls="--", lw=1.5, label="$\\alpha$ = 0.50: Quadratic / Bessel Bands ($s$ ~ $J^2$)")
    ax.axhline(1.0, color=C_SKY, ls="-.", lw=1.6, label="$\\alpha$ = 1.00: Linear String Regge & 4D Kerr BH ($J$ ~ $s$)")
    ax.axhline(2.0, color=C_ORANGE, ls=":", lw=1.6, label="$\\alpha$ = 2.00: Superlinear ($J$ ~ $s^2$)")
    ax.set_xticks([32, 48, 64, 72])
    ax.set_xlabel("Spin Truncation $J_{\\max}$")
    ax.set_ylabel("Fitted Scaling Exponent $\\alpha$ in $J(s)$ ~ $c s^{\\alpha}$")
    ax.set_ylim(0.25, 2.15)
    ax.set_xlim(28, 76)
    ax.set_title("(d) Decisive Regge Scaling Proof Across $J_{\\max}$ = 32..72 (95% CI)")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="center right", fontsize=6.7, frameon=True, framealpha=0.92)

    fig.suptitle("Extremal 4D Spinning Spectral Densities Select Quadratic Bands ($\\alpha$ ≈ 0.50), Not String or BH Scaling", fontsize=12.0, fontweight="bold")
    save_and_verify(fig, "fig4_extremal_spectra_and_regge_bands")


def main() -> None:
    d_base = json.loads((ART_DIR / "baseline_checks.json").read_text())
    d_bounds = json.loads((ART_DIR / "nonproj_4d_spinning_bounds.json").read_text())
    d_isl = json.loads((ART_DIR / "island_g4_g3_results.json").read_text())
    d_spec = json.loads((ART_DIR / "extremal_spectra_fits.json").read_text())
    npz = np.load(ART_DIR / "extremal_spectra_grids.npz")

    print("=== Generating & Font-Verifying 4 Attack 4 Figures ===")
    make_fig1(d_base, d_bounds)
    make_fig2(d_base, d_bounds, d_isl)
    make_fig3(d_isl, d_bounds)
    make_fig4(d_spec, npz)
    print("[ALL 4 FIGURES GENERATED AND VERIFIED 100% ARIAL]")


if __name__ == "__main__":
    main()
