#!/usr/bin/env python3
"""Generate 4 publication-grade Arial 300-dpi figures (PNG/PDF/SVG) for Attack 2."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import LogFormatterSciNotation
import numpy as np


ART_DIR_DEFAULT = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack2-4d-dynamical-eikonal-bh-2026-11-30"
)

# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_ORANGE = "#E69F00"
C_SKY = "#56B4E9"
C_BLACK = "#1A1A1A"
C_GRAY = "#6B7280"
C_RED = "#B91C1C"


def _setup_arial_style() -> None:
    """Enforce Arial typography everywhere so pdffonts shows strictly ArialMT/Bold/Italic."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.unicode_minus": False,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.8,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#D1D5DB",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": ":",
            "figure.titlesize": 12.0,
            "figure.titleweight": "bold",
        }
    )


def _save_all(fig: plt.Figure, out_dir: Path, stem: str) -> List[Path]:
    paths: List[Path] = []
    for ext in ("png", "pdf", "svg"):
        p = out_dir / f"{stem}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        paths.append(p)
    plt.close(fig)
    return paths


def _panel_tag(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.11,
        1.05,
        label,
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=C_BLACK,
    )


# ==============================================================================
# FIGURE 1: Dynamical Finite-s Eikonal Tail vs Stage 1C Hankel Tautology
# ==============================================================================
def make_fig1(data: Dict[str, Any], out_dir: Path) -> List[Path]:
    s1 = data["stage1_sweeps"]
    s4 = data["stage4_controls"]
    g0_vs = float(data["meta"]["G0_VS"])
    taut_ratio = float(s4["stage1c_tautology_ref"]["ratio"])

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), constrained_layout=True)

    # Panel (a): Eikonal graviton-pole saturation alpha_tot & alpha_UV vs lambda_Pl
    ax = axes[0, 0]
    _panel_tag(ax, "(a)")
    ax.axhline(
        taut_ratio,
        color=C_RED,
        ls="--",
        lw=1.8,
        label=f"Stage 1C scale-free Hankel tautology ({taut_ratio:.4f}, g0 = 0)",
    )
    styles = [
        ("ir_full_plus_uv", "alpha_tot", "Full eikonal IR+UV (α_tot)", C_BLUE, "-", "o"),
        ("ir_full_plus_uv", "alpha_uv", "UV eikonal only inside IR+UV (α_UV)", C_SKY, "--", "s"),
        ("ir_rs_plus_uv", "alpha_tot", "Truncated IR b ≥ R_S + UV (α_tot)", C_VERM, "-.", "^"),
        ("uv_only", "alpha_uv", "UV eikonal only, no IR eikonal (α_UV)", C_GREEN, ":", "d"),
    ]
    for model, key, lbl, col, ls, mk in styles:
        rows = s1["lam_sweep"][model]["std"]
        xs = [r["lambda_pl"] for r in rows]
        ys = [r[key] for r in rows]
        ax.semilogx(xs, ys, ls=ls, color=col, marker=mk, ms=4.5, lw=1.7, label=lbl)
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("Graviton-pole eikonal saturation fraction α")
    ax.set_ylim(0.0, 1.06)
    ax.set_title("Dynamical Pole Fraction vs Scale-Free Tautology")
    ax.legend(loc="lower left", fontsize=7.4)

    # Panel (b): Upper bound g0_max(lambda_Pl) and Planck walls
    ax = axes[0, 1]
    _panel_tag(ax, "(b)")
    curves = [
        ("ir_full_plus_uv", "std", "Full eikonal IR+UV (std)", C_BLUE, "-", "o"),
        ("ir_full_plus_uv", "pg_gap4", "Full eikonal IR+UV (m_0^2 ≥ 4)", C_SKY, "--", "s"),
        ("ir_rs_plus_uv", "std", "Truncated IR b ≥ R_S + UV (std)", C_VERM, "-", "^"),
        ("ir_rs_plus_uv", "pg_gap4", "Truncated IR b ≥ R_S + UV (m_0^2 ≥ 4)", C_ORANGE, "--", "v"),
        ("uv_only", "std", "UV eikonal only (std)", C_GREEN, "-.", "d"),
        ("no_eikonal", "std", "No eikonal tail (free UV, std)", C_GRAY, ":", "x"),
    ]
    for model, gap, lbl, col, ls, mk in curves:
        rows = [r for r in s1["lam_sweep"][model][gap] if r.get("feasible")]
        if rows:
            ax.loglog(
                [r["lambda_pl"] for r in rows],
                [r["g0_max"] for r in rows],
                ls=ls,
                color=col,
                marker=mk,
                ms=4.3,
                lw=1.7,
                label=lbl,
            )
    ax.axhline(g0_vs, color=C_BLACK, ls="--", lw=1.3, label=f"Type II VS 2ζ(3) = {g0_vs:.4f}")
    # Vertical Planck walls
    wall_specs = [
        ("uv_only", "std", C_GREEN, "UV wall"),
        ("no_eikonal", "std", C_GRAY, "Free wall"),
        ("ir_rs_plus_uv", "pg_gap4", C_ORANGE, "RS gap4 wall"),
        ("ir_rs_plus_uv", "std", C_VERM, "RS std wall"),
    ]
    y_text_pos = [3.4, 4.0e3, 180.0, 3.4]
    x_mult_ha = [(1.04, "left"), (0.94, "right"), (0.95, "right"), (1.04, "left")]
    for (m, g, col, txt), yt, (xm, ha_val) in zip(wall_specs, y_text_pos, x_mult_ha):
        wv = s1["planck_walls"][m][g]["lam_crit_mid"]
        ax.axvline(wv, color=col, ls=":", lw=1.2, alpha=0.85)
        ax.text(wv * xm, yt, f"{wv:.3f}", color=col, fontsize=7.3, fontweight="bold", rotation=90, va="bottom", ha=ha_val)
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("Certified upper bound g0_max (M^-4)")
    ax.set_ylim(1.0, 3.0e7)
    ax.set_title("Pure-Gravity g0 Upper Bounds and Planck Walls")
    ax.legend(loc="upper right", fontsize=7.0, ncol=1)

    # Panel (c): m_IR/M logarithmic sensitivity
    ax = axes[1, 0]
    _panel_tag(ax, "(c)")
    mir_rows = [r for r in s1["m_ir_sweep"] if r["model"] == "ir_full_plus_uv" and r["gap"] == "std" and r.get("feasible")]
    gn_cols = [(0.01, C_BLUE, "o"), (0.1, C_VERM, "s"), (0.5, C_GREEN, "^"), (1.0, C_PURPLE, "d")]
    for gn, col, mk in gn_cols:
        sub = sorted([r for r in mir_rows if abs(r["lambda_pl"] - gn) < 1e-12], key=lambda r: r["ln_M_over_mIR"])
        if not sub:
            continue
        lx = [r["ln_M_over_mIR"] for r in sub]
        gy = [r["g0_max"] for r in sub]
        fit_r = [f for f in s1["m_ir_fits"] if f["model"] == "ir_full_plus_uv" and f["gap"] == "std" and abs(f["lambda_pl"] - gn) < 1e-12]
        slope_str = f" (slope {fit_r[0]['slope_g0max_per_log']:+.1f})" if fit_r else ""
        ax.plot(lx, gy, marker=mk, ms=5.0, lw=1.8, color=col, label=f"λ_Pl = {gn}{slope_str}")
    ax.text(
        0.03,
        0.025,
        "Note: p_IR = 0.003 at r_min = 3, J_min = 20 is Farkas-infeasible\n(IR Coulomb tail pushes residual UV below eikonal threshold).",
        transform=ax.transAxes,
        fontsize=7.3,
        color=C_GRAY,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#E5E7EB"),
    )
    ax.set_xlabel("IR regulator hierarchy ln(M / m_IR)")
    ax.set_ylabel("Certified g0_max (M^-4)")
    ax.set_ylim(-18.0, 385.0)
    ax.set_title("IR Regulator Scaling across Weak & Strong Coupling")
    ax.legend(loc="upper left", fontsize=7.6)

    # Panel (d): Transition scale r_min sensitivity + K_0 vs log_reg phase check
    ax = axes[1, 1]
    _panel_tag(ax, "(d)")
    rmin_rows = [r for r in s1["transition_sweep"]["r_min"] if r["model"] == "ir_full_plus_uv" and r.get("feasible")]
    for gn, col, mk in ((0.01, C_BLUE, "o"), (0.1, C_VERM, "s"), (0.5, C_GREEN, "^"), (1.0, C_PURPLE, "d")):
        sub = sorted([r for r in rmin_rows if abs(r["lambda_pl"] - gn) < 1e-12], key=lambda r: r["r_min"])
        g_ref = [r["g0_max"] for r in sub if abs(r["r_min"] - 3.0) < 1e-9][0]
        ax.plot(
            [r["r_min"] for r in sub],
            [r["g0_max"] / g_ref for r in sub],
            marker=mk,
            ms=4.8,
            lw=1.7,
            color=col,
            label=f"λ_Pl = {gn} (norm to r_min = 3.0: g0_max = {g_ref:.1f})",
        )
    pm_rows = s1["transition_sweep"]["phase_mode"]
    n_k0_ok = sum(1 for r in pm_rows if r["phase_mode"] == "k0" and r.get("feasible"))
    n_k0_tot = sum(1 for r in pm_rows if r["phase_mode"] == "k0")
    n_log_ok = sum(1 for r in pm_rows if r["phase_mode"] == "log_reg" and r.get("feasible"))
    n_log_tot = sum(1 for r in pm_rows if r["phase_mode"] == "log_reg")
    ax.text(
        0.37,
        0.05,
        f"Phase kernel comparison (λ_Pl = 0.01..1.0):\n"
        f"• Smooth K0(m_IR b): {n_k0_ok}/{n_k0_tot} feasible\n"
        f"• Hard-cutoff log_reg: {n_log_ok}/{n_log_tot} feasible (all Farkas-infeasible)",
        transform=ax.transAxes,
        fontsize=7.5,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#D1D5DB"),
    )
    ax.axhline(1.0, color=C_GRAY, ls=":", lw=1.0)
    ax.axvline(3.0, color=C_GRAY, ls="--", lw=1.0)
    ax.set_ylim(0.82, 1.13)
    ax.set_xlabel("Dynamic transition multiple r_min = b_trans(s) / R_S(s)")
    ax.set_ylabel("Normalized g0_max / g0_max(r_min = 3)")
    ax.set_title("Transition-Scale Stability and Phase Kernel Audit")
    ax.legend(loc="upper left", fontsize=7.4)

    fig.suptitle("4D Finite-s Dynamical Eikonal Bootstrap vs Scale-Free Tautology", fontsize=12, fontweight="bold")
    return _save_all(fig, out_dir, "fig1_dynamical_eikonal_vs_tautology")


# ==============================================================================
# FIGURE 2: Deliverable 2a — Absorptive Black-Hole Core J_BH(s) ~ s^p
# ==============================================================================
def make_fig2(data: Dict[str, Any], out_dir: Path) -> List[Path]:
    s2 = data["stage2_bh_core"]
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.2), constrained_layout=True)

    # Panel (a): 2D A0 = rho(2-rho) heatmap for lambda_Pl = 0.5 + Schwarzschild & single-slice overlay
    ax = axes[0, 0]
    _panel_tag(ax, "(a)")
    hm_key = "ir_full_plus_uv_gn0.5"
    hm = s2["heatmaps"][hm_key]
    se = np.array(hm["s_edges"], dtype=np.float64)
    je = np.array(hm["j_edges"], dtype=np.float64)
    a0 = np.array([[np.nan if v is None else float(v) for v in row] for row in hm["a0_l1_core"]], dtype=np.float64)
    a0_ma = np.ma.masked_invalid(a0)
    cmap = LinearSegmentedColormap.from_list("abs_map", ["#F8FAFC", "#93C5FD", "#1D4ED8", "#111827"])
    cmap.set_bad("#F3F4F6")
    mesh = ax.pcolormesh(se, je, a0_ma, cmap=cmap, vmin=0.0, vmax=1.0, shading="flat")
    cbar = fig.colorbar(mesh, ax=ax, pad=0.02)
    cbar.set_label("Absorption A_0 = ρ(2 − ρ)", fontsize=8.5)
    s_line = np.linspace(4.0, float(se[-1]), 200)
    ax.plot(s_line, 0.5 * s_line, color="#FDE047", ls="--", lw=1.8, label="4D Schwarzschild J_S = G_N s (p = 1)")
    ax.plot(s_line, 0.80 * 0.5 * s_line, color="#FB923C", ls=":", lw=1.6, label="Eardley-Giddings 0.80 R_S")
    sl05 = [x for x in s2["method_a3_single_slice"] if x["model"] == "ir_full_plus_uv" and abs(x["lambda_pl"] - 0.5) < 1e-9 and x["eps"] == 0.01][0]
    ax.scatter(
        [q["s_k"] for q in sl05["slices"]],
        [q["j_bh_max"] for q in sl05["slices"]],
        c="#FFFFFF",
        edgecolors="#DC2626",
        s=34,
        lw=1.3,
        zorder=5,
        label="Unbiased slice max J_BH,max(s_k)",
    )
    ax.set_xscale("log")
    ax.set_xlim(4.0, float(se[-1]))
    ax.set_ylim(0.0, float(je[-1]))
    ax.set_xlabel("Mandelstam s / M^2")
    ax.set_ylabel("Effective spin J")
    ax.set_title("L1-Selected Absorptive Core A_0(s, J) at λ_Pl = 0.5")
    ax.legend(loc="upper left", fontsize=7.2)

    # Panel (b): Method A3 Single-slice J_BH,max(s_k) + 0.5 vs s log-log scaling
    ax = axes[0, 1]
    _panel_tag(ax, "(b)")
    sl_styles = [
        (0.1, "ir_full_plus_uv", 0.01, C_BLUE, "o"),
        (0.5, "ir_full_plus_uv", 0.01, C_VERM, "s"),
        (1.0, "ir_full_plus_uv", 0.01, C_GREEN, "^"),
        (0.5, "ir_rs_plus_uv", 0.01, C_PURPLE, "d"),
    ]
    for gn, mod, ep, col, mk in sl_styles:
        matches = [x for x in s2["method_a3_single_slice"] if x["model"] == mod and abs(x["lambda_pl"] - gn) < 1e-9 and abs(x["eps"] - ep) < 1e-9]
        if not matches:
            continue
        rec = matches[0]
        sv = np.array([q["s_k"] for q in rec["slices"]], dtype=np.float64)
        jv = np.array([q["j_bh_max"] + 0.5 for q in rec["slices"]], dtype=np.float64)
        is_int = np.array([q["j_bh_max"] < 0.98 * q["j_domain_cap"] for q in rec["slices"]], dtype=bool)
        fit = rec["ols_fit"]
        short_m = "IR+UV" if mod == "ir_full_plus_uv" else "RS+UV"
        if np.any(is_int):
            ax.loglog(sv[is_int], jv[is_int], marker=mk, ms=5.4, ls="None", color=col, markerfacecolor=col)
        if np.any(~is_int):
            ax.loglog(sv[~is_int], jv[~is_int], marker=mk, ms=5.0, ls="None", color=col, markerfacecolor="white", markeredgewidth=1.3)
        s_fit = np.geomspace(float(sv.min()), float(sv.max()), 80)
        if fit.get("p") is not None:
            ax.loglog(
                s_fit,
                float(fit["pref_C"]) * (s_fit ** float(fit["p"])),
                ls="-",
                lw=1.7,
                color=col,
                label=f"{short_m} λ={gn}: p = {fit['p']:.3f} ± {fit['p_se']:.3f} (R^2={fit['r2']:.3f})",
            )
    s_ref = np.geomspace(5.0, 240.0, 60)
    ax.loglog(s_ref, 0.35 * (s_ref ** 1.0), color=C_BLACK, ls="--", lw=1.2, label="Schwarzschild slope p = 1.0")
    ax.loglog(s_ref, 1.3 * (s_ref ** 0.5), color=C_GRAY, ls=":", lw=1.3, label="Fixed-b slope p = 0.5")
    ax.text(
        0.54,
        0.05,
        "Filled: J_BH < J_cap (low-s bound)\nOpen: reaches 3 R_S(s) eikonal cap",
        transform=ax.transAxes,
        fontsize=7.0,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#E5E7EB"),
    )
    ax.set_xlabel("Mandelstam s / M^2")
    ax.set_ylabel("J_BH,max(s) + 0.5")
    ax.set_title("Unbiased Single-Slice Black-Disk Scaling (1% g0 Tolerance)")
    ax.legend(loc="upper left", fontsize=7.1)

    # Panel (c): Method A1 + A3 Exponents p across selection regimes vs lambda_Pl
    ax = axes[1, 0]
    _panel_tag(ax, "(c)")
    a1_full = sorted([r for r in s2["method_a1"] if r["model"] == "ir_full_plus_uv"], key=lambda r: r["lambda_pl"])
    gns_a1 = [r["lambda_pl"] for r in a1_full]
    p_ref = [np.nan if r["ext_fits"]["all"]["j_ref"].get("p") is None else r["ext_fits"]["all"]["j_ref"]["p"] for r in a1_full]
    p_fixb8 = [np.nan if r["l1_runs"]["fixed_b8_eps0.01"]["fits"]["all"]["j_area"].get("p") is None else r["l1_runs"]["fixed_b8_eps0.01"]["fits"]["all"]["j_area"]["p"] for r in a1_full]
    p_grav_l1 = [np.nan if r["l1_runs"]["grav_2p5rs_eps0.01"]["fits"]["all"]["j_area"].get("p") is None else r["l1_runs"]["grav_2p5rs_eps0.01"]["fits"]["all"]["j_area"]["p"] for r in a1_full]
    ax.semilogx(gns_a1, p_grav_l1, marker="o", ms=5.5, lw=2.0, color=C_BLUE, label="L1 BH-window core (b ≤ 2.5 R_S)")
    ax.semilogx(gns_a1, p_fixb8, marker="s", ms=5.2, lw=1.8, color=C_GREEN, label="L1 fixed-b window (b ≤ 8 M^-1)")
    ax.semilogx(gns_a1, p_ref, marker="^", ms=5.2, lw=1.6, ls="--", color=C_ORANGE, label="Unconstrained reflective band (ρ ≥ 1.8)")

    # Overlay L2 2x2 PSD SDP grav points
    sdp_gns, sdp_pg = [], []
    for r in a1_full:
        l2 = (r.get("l2_runs") or {}).get("grav_2p5rs")
        if l2 and l2["fits"]["all"]["j_area"].get("p") is not None:
            sdp_gns.append(r["lambda_pl"])
            sdp_pg.append(l2["fits"]["all"]["j_area"]["p"])
    if sdp_gns:
        ax.semilogx(sdp_gns, sdp_pg, marker="D", ms=6.2, ls="None", color=C_RED, zorder=6, label="L2 Coupled 2x2 PSD SDP (b ≤ 2.5 R_S)")

    # Overlay Method A3 unbiased single-slice points
    sl_gns, sl_ps, sl_es = [], [], []
    for rec in sorted([x for x in s2["method_a3_single_slice"] if x["model"] == "ir_full_plus_uv" and x["eps"] == 0.01], key=lambda x: x["lambda_pl"]):
        sl_gns.append(rec["lambda_pl"])
        sl_ps.append(rec["ols_fit"]["p"])
        sl_es.append(rec["ols_fit"]["p_se"])
    ax.errorbar(sl_gns, sl_ps, yerr=sl_es, marker="*", ms=8.5, capsize=3.5, lw=1.6, ls="-.", color=C_PURPLE, label="Method A3 unbiased slice J_BH,max(s)")

    ax.axhline(1.0, color=C_BLACK, ls="--", lw=1.2, label="Schwarzschild J_S ~ s^1.0")
    ax.axhline(0.5, color=C_GRAY, ls=":", lw=1.2, label="Fixed-b Froissart-like s^0.5")
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("Fitted scaling exponent p (J_BH ~ s^p)")
    ax.set_ylim(-0.05, 1.55)
    ax.set_title("Scaling Exponents: Gravitational Core vs Fixed-b Window")
    ax.legend(loc="best", fontsize=7.0)

    # Panel (d): Method A2 uniform black-disk fraction beta* = B*/R_S
    ax = axes[1, 1]
    _panel_tag(ax, "(d)")
    a2_specs = [
        ("ir_full_plus_uv", 0.9, 0.01, "IR+UV: η = 0.9, 1% g0 loss", C_BLUE, "-", "o"),
        ("ir_full_plus_uv", 0.9, 0.05, "IR+UV: η = 0.9, 5% g0 loss", C_SKY, "--", "s"),
        ("ir_full_plus_uv", 0.9, None, "IR+UV: η = 0.9, feasibility ceiling", C_GREEN, ":", "^"),
        ("ir_rs_plus_uv", 0.9, 0.01, "RS+UV: η = 0.9, 1% g0 loss", C_VERM, "-.", "d"),
    ]
    for mod, eta, ep, lbl, col, ls, mk in a2_specs:
        sub = sorted(
            [r for r in s2["method_a2"] if r["model"] == mod and abs(r["eta"] - eta) < 1e-9 and (r["eps"] is None if ep is None else (r["eps"] is not None and abs(r["eps"] - ep) < 1e-9))],
            key=lambda r: r["lambda_pl"],
        )
        if sub:
            ax.semilogx([r["lambda_pl"] for r in sub], [r["beta_star"] for r in sub], ls=ls, color=col, marker=mk, ms=4.8, lw=1.8, label=lbl)
    ax.axhline(0.80, color=C_ORANGE, ls="--", lw=1.3, label="Eardley-Giddings (0.80 R_S)")
    ax.axhline(0.84, color=C_PURPLE, ls=":", lw=1.4, label="Yoshino-Rychkov (0.84 R_S)")
    ax.axhline(1.00, color=C_BLACK, ls="-.", lw=1.2, label="Extremal Kerr cap (1.00 R_S)")
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("Maximal uniform BH core β* = B* / R_S")
    ax.set_ylim(0.0, 3.25)
    ax.set_title("Black-Disk Radius B*/R_S vs 4D Semiclassical Benchmarks")
    ax.legend(loc="upper right", fontsize=7.0)

    fig.suptitle("Deliverable 2(a): Absorptive Black-Hole Core Radius Scaling J_BH(s) in 4D", fontsize=12, fontweight="bold")
    return _save_all(fig, out_dir, "fig2_absorptive_core_scaling_4d")


# ==============================================================================
# FIGURE 3: Deliverable 2b — Finite-G_N Pure-Gravity (g0, a3^2) Islands & SDP
# ==============================================================================
def make_fig3(data: Dict[str, Any], out_dir: Path) -> List[Path]:
    s3 = data["stage3_islands_sdp"]
    g0_vs = float(data["meta"]["G0_VS"])
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.2), constrained_layout=True)

    # Panel (a): 2D LP islands across lambda_Pl for ir_full_plus_uv (std)
    ax = axes[0, 0]
    _panel_tag(ax, "(a)")
    full_cols = [(0.1, C_SKY), (0.5, C_BLUE), (1.0, C_GREEN), (2.0, C_VERM)]
    for gn, col in full_cols:
        matches = [r for r in s3["lp_islands"] if r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - gn) < 1e-9]
        if not matches:
            continue
        isl = matches[0]["variants"]["std"]
        if not isl.get("feasible") or not isl.get("slices"):
            continue
        sl = isl["slices"]
        a3s = np.array([q["a3sq"] for q in sl], dtype=np.float64)
        glo = np.array([q["g0_lo"] for q in sl], dtype=np.float64)
        ghi = np.array([q["g0_hi"] for q in sl], dtype=np.float64)
        ax.fill_betweenx(a3s, glo, ghi, color=col, alpha=0.18)
        ax.plot(ghi, a3s, color=col, lw=1.9, label=f"λ_Pl = {gn}: g0 ≤ {isl['g0_max']:.1f}, a3^2 ≤ {isl['a3sq_max']:.1f}")
        ax.plot(glo, a3s, color=col, lw=1.4)
    ax.axvline(g0_vs, color=C_BLACK, ls="--", lw=1.2)
    ax.scatter([0.0, g0_vs], [0.0, 0.0], c=[C_BLACK, C_RED], s=48, zorder=6, marker="o")
    ax.annotate(f"Type II VS ({g0_vs:.2f}, 0)", xy=(g0_vs, 0.0), xytext=(g0_vs + 95, 28), arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0), fontsize=7.6, color=C_RED, fontweight="bold")
    ax.set_xlabel("Higher-derivative Wilson coupling g0 (M^-4)")
    ax.set_ylabel("a3^2 (M^-6)")
    ax.set_title("2D (g0, a3^2) Islands Across λ_Pl (Full IR+UV Eikonal)")
    ax.legend(loc="upper right", fontsize=7.2)

    # Panel (b): Scalar gap & BH core nesting near strong coupling
    ax = axes[0, 1]
    _panel_tag(ax, "(b)")
    lam_nw = float(s3["lam_near_wall"])
    # Pick ir_rs_plus_uv at lambda_pl = 1.0 (all 4 variants feasible cleanly) and lam_near_wall
    rec_rs_1 = [r for r in s3["lp_islands"] if r["model"] == "ir_rs_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]
    rec_rs_nw = [r for r in s3["lp_islands"] if r["model"] == "ir_rs_plus_uv" and abs(r["lambda_pl"] - lam_nw) < 1e-9][0]
    var_specs = [
        (rec_rs_1, "std", f"RS+UV λ=1.0 std", C_BLUE, "-", 0.14),
        (rec_rs_1, "pg_gap4", f"RS+UV λ=1.0 m_0^2 ≥ 4", C_VERM, "--", 0.20),
        (rec_rs_1, "pg_gap4_bh100", f"RS+UV λ=1.0 m_0^2 ≥ 4 + BH(1.0 R_S)", C_GREEN, "-.", 0.26),
        (rec_rs_nw, "std", f"RS+UV λ={lam_nw:.2f} near-wall std", C_PURPLE, "-", 0.28),
    ]
    for rec, vname, lbl, col, ls, al in var_specs:
        isl = rec["variants"][vname]
        if not isl.get("feasible") or not isl.get("slices"):
            ax.plot([], [], color=col, ls=ls, label=f"{lbl} (INF)")
            continue
        sl = isl["slices"]
        a3s = np.array([q["a3sq"] for q in sl], dtype=np.float64)
        glo = np.array([q["g0_lo"] for q in sl], dtype=np.float64)
        ghi = np.array([q["g0_hi"] for q in sl], dtype=np.float64)
        ax.fill_betweenx(a3s, glo, ghi, color=col, alpha=al)
        ax.plot(ghi, a3s, color=col, ls=ls, lw=1.9, label=f"{lbl} (g0 ≤ {isl['g0_max']:.2f})")
    ax.axvline(g0_vs, color=C_BLACK, ls="--", lw=1.4, label=f"2ζ(3) = {g0_vs:.4f}")
    ax.scatter([0.0, g0_vs], [0.0, 0.0], c=[C_BLACK, C_RED], s=44, zorder=6)
    ax.set_xlabel("g0 (M^-4)")
    ax.set_ylabel("a3^2 (M^-6)")
    ax.set_title("Effect of Scalar Gap m_0^2 ≥ 4 and BH Core near Wall")
    ax.legend(loc="upper right", fontsize=7.0)

    # Panel (c): Near-wall trajectory of g0_max vs 2*zeta(3)
    ax = axes[1, 0]
    _panel_tag(ax, "(c)")
    nw_sorted = sorted(s3["near_wall_scan"], key=lambda r: r["lambda_pl"])
    for gname, lbl, col, mk in (
        ("std", "RS+UV std", C_BLUE, "o"),
        ("pg_gap4", "RS+UV m_0^2 ≥ 4", C_VERM, "s"),
        ("no_j0", "RS+UV no J = 0", C_GREEN, "^"),
    ):
        pts = [(r["lambda_pl"], r[gname]["g0_max"]) for r in nw_sorted if r[gname].get("feasible")]
        # Prepend lambda=1.0 point from lp_islands for continuous trajectory
        p1 = rec_rs_1["variants"][gname]
        if p1.get("feasible"):
            pts = [(1.0, p1["g0_max"])] + pts
        pts.sort(key=lambda t: t[0])
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker=mk, ms=5.0, lw=1.9, color=col, label=lbl)
    min_full = s3["min_g0_max_ir_full"]
    min_info = s3["min_g0_max_overall"]
    nw_pinch = s3.get("near_wall_pinch_below_2zeta3", [])
    pinch_s = ", ".join(f"{r['frac_of_wall']:.3f}×wall: {r['g0_max']:.2f}" for r in nw_pinch) if nw_pinch else "none"
    ax.axhline(g0_vs, color=C_RED, ls="--", lw=1.5, label=f"Type II VS threshold 2ζ(3) = {g0_vs:.4f}")
    ax.text(
        0.03,
        0.05,
        f"Smooth IR+UV (λ ≤ 2.0): g0_max ≥ {min_full['value']:.2f} ({min_full['over_2zeta3']:.2f}× 2ζ(3)); GR & VS inside\n"
        f"RS+UV interior (≤ 0.95×wall): g0_max ≥ {min_info['value']:.2f} ({min_info['over_2zeta3']:.2f}× 2ζ(3)); a3^2 ≥ 6.95\n"
        f"RS+UV wall pinch ({pinch_s}):\n"
        f"  model-dependent IR-cut boundary pinch at a3^2 > 0 (excludes a3 = 0)",
        transform=ax.transAxes,
        fontsize=7.1,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#FEF2F2", ec="#FCA5A5"),
    )
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("g0_max (M^-4)")
    ax.set_yscale("log")
    ax.set_title("Near-Wall Trajectory vs Type II Virasoro-Shapiro Bound")
    ax.legend(loc="upper right", fontsize=7.4)

    # Panel (d): Coupled 2x2 PSD CLARABEL SDP vs Level-1 Box LP + SDP 2D boundary
    ax = axes[1, 1]
    _panel_tag(ax, "(d)")
    # Compare LP vs SDP 2D boundary at lambda_pl = 1.0 (ir_full_plus_uv & ir_rs_plus_uv)
    sdp_1_full = [r for r in s3["sdp_results"] if r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]
    lp_1_full = [r for r in s3["lp_islands"] if r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]
    if lp_1_full["variants"]["std"].get("feasible") and lp_1_full["variants"]["std"].get("slices"):
        sl_lp = lp_1_full["variants"]["std"]["slices"]
        ax.plot([q["g0_hi"] for q in sl_lp], [q["a3sq"] for q in sl_lp], color=C_BLUE, ls="--", lw=1.9, label=f"LP Box λ=1.0 (g0≤{lp_1_full['variants']['std']['g0_max']:.2f})")
    if sdp_1_full["variants"]["std"]["sdp_2x2"].get("feasible") and sdp_1_full["variants"]["std"]["sdp_2x2"].get("slices"):
        sl_sdp = sdp_1_full["variants"]["std"]["sdp_2x2"]["slices"]
        ax.plot([q["g0_hi"] for q in sl_sdp], [q["a3sq"] for q in sl_sdp], color=C_VERM, ls="-", lw=2.0, label=f"2x2 PSD SDP λ=1.0 (g0≤{sdp_1_full['variants']['std']['sdp_2x2']['g0_max']:.2f})")

    sdp_1_rs = [r for r in s3["sdp_results"] if r["model"] == "ir_rs_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]
    if rec_rs_1["variants"]["std"].get("feasible") and rec_rs_1["variants"]["std"].get("slices"):
        sl_rs_lp = rec_rs_1["variants"]["std"]["slices"]
        ax.plot([q["g0_hi"] for q in sl_rs_lp], [q["a3sq"] for q in sl_rs_lp], color=C_SKY, ls=":", lw=1.8, label=f"LP RS+UV λ=1.0 (g0≤{rec_rs_1['variants']['std']['g0_max']:.2f})")
    if sdp_1_rs["variants"]["std"]["sdp_2x2"].get("feasible") and sdp_1_rs["variants"]["std"]["sdp_2x2"].get("slices"):
        sl_rs_sdp = sdp_1_rs["variants"]["std"]["sdp_2x2"]["slices"]
        ax.plot([q["g0_hi"] for q in sl_rs_sdp], [q["a3sq"] for q in sl_rs_sdp], color=C_PURPLE, ls="-.", lw=1.9, label=f"2x2 SDP RS+UV λ=1.0 (g0≤{sdp_1_rs['variants']['std']['sdp_2x2']['g0_max']:.2f})")

    # Ratio summary box across all SDP runs
    rat_g = [v["sdp_over_lp_g0"] for row in s3["sdp_results"] for v in row["variants"].values() if v.get("sdp_over_lp_g0") is not None]
    rat_a = [v["sdp_over_lp_a3sq"] for row in s3["sdp_results"] for v in row["variants"].values() if v.get("sdp_over_lp_a3sq") is not None]
    ax.text(
        0.29,
        0.54,
        f"Identical-grid 2x2 PSD SDP / LP ratios:\n"
        f"• g0_max ratio: [{min(rat_g):.5f}, {max(rat_g):.5f}]\n"
        f"• a3^2_max ratio: [{min(rat_a):.5f}, {max(rat_a):.5f}]\n"
        f"• Worst PSD eig: {s3['worst_psd_eig']:.2e}",
        transform=ax.transAxes,
        fontsize=7.3,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#D1D5DB"),
    )
    ax.axvline(g0_vs, color=C_BLACK, ls="--", lw=1.1)
    ax.set_xlabel("g0 (M^-4)")
    ax.set_ylabel("a3^2 (M^-6)")
    ax.set_title("Exact 2x2 PSD CLARABEL SDP vs Level-1 Box LP")
    ax.legend(loc="lower right", fontsize=6.9)

    fig.suptitle("Deliverable 2(b): Finite-G_N Pure-Gravity (g0, a3^2) Islands and 2x2 PSD SDP", fontsize=12, fontweight="bold")
    return _save_all(fig, out_dir, "fig3_finite_gn_pure_gravity_islands")


# ==============================================================================
# FIGURE 4: Deliverable 2c — Anti-Tautology Controls & Grid Convergence Audit
# ==============================================================================
def make_fig4(data: Dict[str, Any], out_dir: Path) -> List[Path]:
    s4 = data["stage4_controls"]
    ac = data["audit_compact"]
    g0_vs = float(data["meta"]["G0_VS"])
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.0), constrained_layout=True)

    # Panel (a): 60-digit Type II Virasoro-Shapiro + GR containment & dual sign check
    ax = axes[0, 0]
    _panel_tag(ax, "(a)")
    for mod, lbl_m, col, mk in (
        ("ir_full_plus_uv", "IR+UV LP (a3^2 = 0)", C_BLUE, "o"),
        ("ir_rs_plus_uv", "RS+UV LP (a3^2 = 0)", C_VERM, "s"),
    ):
        sub = sorted([r for r in s4["vs_audit"] if r["model"] == mod], key=lambda r: r["lambda_pl"])
        ax.loglog([r["lambda_pl"] for r in sub], [r["lp_a3sq0_g0_max"] for r in sub], marker=mk, ms=5.0, lw=1.8, color=col, label=lbl_m)
    # Also overlay SDP a3^2 = 0 slice max
    sub_sdp = sorted([r for r in s4["vs_audit"] if r["model"] == "ir_full_plus_uv" and "sdp_a3sq0_g0_max" in r], key=lambda r: r["lambda_pl"])
    if sub_sdp:
        ax.loglog([r["lambda_pl"] for r in sub_sdp], [r["sdp_a3sq0_g0_max"] for r in sub_sdp], marker="D", ms=5.2, ls="--", color=C_GREEN, label="IR+UV 2x2 SDP (a3^2 = 0)")
    ax.axhline(g0_vs, color=C_RED, ls="--", lw=1.5, label=f"60-digit VS g0 = 2ζ(3) = {g0_vs:.4f}")
    kd = s4["kappa_diag"]
    n_k4_fk = sum(1 for r in kd["kappa4_finite_gn_checks"] if not r["feasible"] and r["farkas_certified"])
    n_k4_tot = len(kd["kappa4_finite_gn_checks"])
    n_vs_ok = sum(1 for r in s4["vs_audit"] if r["vs_contained_lp"] and r["gr_contained_lp"])
    ax.text(
        0.03,
        0.14,
        f"VS pole err (60-digit): {s4['vs_rel_pure_pole_err']:.2e}\n"
        f"VS & GR contained: {n_vs_ok}/{len(s4['vs_audit'])} (g0_min = 0.0)\n"
        f"κ=1 pole err: {kd['kappa1_pole_rel_err']:.2e}\n"
        f"κ=4 overshoot: {kd['kappa4_pole_ratio']:.4f}× ({n_k4_fk}/{n_k4_tot} Farkas INF)",
        transform=ax.transAxes,
        fontsize=7.3,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#D1D5DB"),
    )
    ax.set_ylim(1.5, 650.0)
    ax.set_xlabel("Planck coupling λ_Pl = G_N M^2")
    ax.set_ylabel("a3^2 = 0 slice upper bound g0_max (M^-4)")
    ax.set_title("Type II Virasoro-Shapiro & GR Containment + κ Audit")
    ax.legend(loc="upper right", fontsize=7.1)

    # Panel (b): Moment order R and p_max convergence
    ax = axes[0, 1]
    _panel_tag(ax, "(b)")
    for gn, gap, col, mk, ls in (
        (0.1, "std", C_BLUE, "o", "-"),
        (0.1, "pg_gap4", C_SKY, "s", "--"),
        (1.0, "std", C_VERM, "^", "-"),
        (1.0, "pg_gap4", C_ORANGE, "v", "--"),
    ):
        sub = sorted([r for r in s4["conv_R"] if r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - gn) < 1e-9 and r["gap"] == gap and r.get("feasible")], key=lambda r: r["R"])
        g8 = [r["g0_max"] for r in sub if r["R"] == 8][0]
        ax.plot([r["R"] for r in sub], [r["g0_max"] / g8 for r in sub], marker=mk, ms=5.0, ls=ls, lw=1.7, color=col, label=f"λ={gn} {gap} (R=8: {g8:.1f})")
    # Add p_max markers neatly at x-offset 12.6, 13.1, 13.6 or annotate cleanly on dual axis? Better: show R on x=6..12 and p_max note box
    pmax_txt_lines = []
    for gn in (0.1, 1.0):
        psub = sorted([r for r in s4["conv_pmax"] if r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - gn) < 1e-9 and r.get("feasible")], key=lambda r: r["p_max"])
        vals = ", ".join(f"{r['p_max']:.2f}:{r['g0_max']:.2f}" for r in psub)
        pmax_txt_lines.append(f"p_max sweep (λ={gn}): {vals}")
    pmax_txt_lines.append("Note: at λ=1.0, R=12 is Farkas-infeasible (Planck wall < 1.0)")
    ax.text(
        0.03,
        0.04,
        "\n".join(pmax_txt_lines),
        transform=ax.transAxes,
        fontsize=7.1,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#D1D5DB"),
    )
    ax.axhline(1.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_xticks([6, 8, 10, 12])
    ax.set_xlabel("Smearing basis moment order R")
    ax.set_ylabel("Normalized g0_max / g0_max(R = 8)")
    ax.set_title("Functional Moment Order R & p_max Convergence")
    ax.legend(loc="upper right", fontsize=7.2)

    # Panel (c): Discretization convergence (coarse, base, hires, fine) & quad_mult=1 vs 2 + beta*
    ax = axes[1, 0]
    _panel_tag(ax, "(c)")
    order = ["coarse", "base", "hires", "fine"]
    x_pos = np.arange(len(order))
    for gn, col, mk in ((0.1, C_BLUE, "o"), (1.0, C_VERM, "s")):
        ys = []
        for pname in order:
            row = [r for r in s4["conv_grid"] if r["preset"] == pname and r["quad_mult"] == 1 and r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - gn) < 1e-9][0]
            ys.append(row["g0_max"])
        rel = [y / ys[1] for y in ys]
        ax.plot(x_pos, rel, marker=mk, ms=5.5, lw=1.9, color=col, label=f"g0_max λ={gn} (base={ys[1]:.2f})")
    # Secondary axis for beta*(eta=0.9, eps=0.01) stability
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    for gn, col, mk in ((0.1, C_SKY, "^"), (1.0, C_ORANGE, "d")):
        bs = []
        for pname in order:
            row = [r for r in s4["conv_grid"] if r["preset"] == pname and r["quad_mult"] == 1 and r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - gn) < 1e-9][0]
            bs.append(row["beta_star_eta09_eps01"])
        ax2.plot(x_pos, bs, marker=mk, ms=5.0, ls="--", lw=1.5, color=col, label=f"β*(η=0.9) λ={gn}")
    ax2.set_ylim(0.0, 3.35)
    ax2.set_ylabel("β* = B* / R_S (dashed curves)", fontsize=9.0, color=C_GRAY)
    # quad_mult = 2 comparison note at base
    q1 = [r for r in s4["conv_grid"] if r["preset"] == "base" and r["quad_mult"] == 1 and r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]["g0_max"]
    q2 = [r for r in s4["conv_grid"] if r["preset"] == "base" and r["quad_mult"] == 2 and r["model"] == "ir_full_plus_uv" and abs(r["lambda_pl"] - 1.0) < 1e-9][0]["g0_max"]
    ax.text(
        0.03,
        0.42,
        f"quad_mult=2 vs 1 (λ=1.0, base): Δg0_max/g0_max = {abs(q2-q1)/q1:.2e}",
        transform=ax.transAxes,
        fontsize=7.3,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F9FAFB", ec="#D1D5DB"),
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(order)
    ax.axhline(1.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_ylim(0.985, 1.035)
    ax.set_xlabel("Spectral Grid Resolution Preset")
    ax.set_ylabel("Normalized g0_max / g0_max(base)")
    ax.set_title("Discretization, Quadrature & β* Grid Convergence")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", ncol=2, fontsize=6.6)

    # Panel (d): Global LP + SDP relative dual-gap distribution & strict 1e-9 audit
    ax = axes[1, 1]
    _panel_tag(ax, "(d)")
    lp_logs = np.log10(np.maximum(np.array(ac["lp_gaps"], dtype=np.float64), 1e-16))
    sdp_logs = np.log10(np.maximum(np.array(ac["sdp_gaps"], dtype=np.float64), 1e-16))
    bins = np.linspace(-16.2, -8.5, 36)
    ax.hist(lp_logs, bins=bins, color=C_BLUE, alpha=0.65, label=f"LP solves (n = {len(lp_logs)})")
    ax.hist(sdp_logs, bins=bins, color=C_VERM, alpha=0.72, label=f"2x2 PSD SDP solves (n = {len(sdp_logs)})")
    ax.axvline(-9.0, color=C_RED, ls="--", lw=1.8, label="Strict 10^-9 certification limit")
    gs = s4["global_certification_summary"]
    ax.text(
        0.22,
        0.61,
        f"Total certified solves: {gs['n_total_certified_solves']}\n"
        f"Violations > 10^-9: {gs['n_violations_1e9']}\n"
        f"Max LP dual gap: {gs['max_lp_dual_gap']:.2e}\n"
        f"Max SDP dual gap: {gs['max_sdp_dual_gap']:.2e}\n"
        f"Max eq residual: {gs['max_rel_eq_res_overall']:.2e}\n"
        f"Worst SDP eig: {gs['worst_psd_eig_overall']:.2e}",
        transform=ax.transAxes,
        fontsize=7.3,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#6EE7B7"),
    )
    ax.set_xlabel("log10(Relative Dual Gap)")
    ax.set_ylabel("Count of Audited Solves")
    ax.set_ylim(0, 1420)
    ax.set_title("Global Dual-Gap & PSD Unitarity Certification Audit")
    ax.legend(loc="upper left", fontsize=7.3)

    fig.suptitle("Deliverable 2(c): Explicit Anti-Tautology Controls, Convergence & Solver Audit", fontsize=12, fontweight="bold")
    return _save_all(fig, out_dir, "fig4_anti_tautology_and_convergence_audit")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Attack 2 Arial-only 300-dpi publication figures.")
    parser.add_argument("--input", type=str, default=str(ART_DIR_DEFAULT / "attack2_results.json"))
    parser.add_argument("--out-dir", type=str, default=str(ART_DIR_DEFAULT))
    args = parser.parse_args()

    _setup_arial_style()
    with open(args.input, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    for maker in (make_fig1, make_fig2, make_fig3, make_fig4):
        paths = maker(data, out_dir)
        print("Wrote:", ", ".join(str(p.name) for p in paths))


if __name__ == "__main__":
    main()
