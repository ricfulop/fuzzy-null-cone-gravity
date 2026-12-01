#!/usr/bin/env python3
"""
Generate publication-grade 300-dpi Arial-only figures for Bridge E
directly from the verified local-CPU JSON artifact.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

from bridgeE_tensor_spectrum_lab import DEFAULT_OUT_JSON


CODE_FIG_DIR = Path(__file__).resolve().parent / "figures"
ART_FIG_DIR = Path(DEFAULT_OUT_JSON).resolve().parent / "figures"

# Okabe-Ito colorblind-safe palette
OKABE_BLUE = "#0072B2"
OKABE_ORANGE = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_PURPLE = "#CC79A7"
OKABE_SKY = "#56B4E9"
OKABE_GOLD = "#E69F00"
SLATE = "#333333"
MUTED = "#777777"


def _configure_arial_style() -> None:
    """Register system Arial fonts and enforce Arial across text and mathtext."""
    candidates = [
        "/opt/X11/share/system_fonts/Supplemental/Arial.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Italic.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold Italic.ttf",
    ]
    for path in candidates:
        if os.path.exists(path):
            font_manager.fontManager.addfont(path)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "rm",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "font.size": 9.5,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.5,
            "axes.titleweight": "bold",
            "legend.fontsize": 8.0,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
        }
    )


def _save_multi_format(fig: plt.Figure, stem: str) -> List[Path]:
    """Save a figure in PNG, PDF, and SVG to both code and artifact directories."""
    saved: List[Path] = []
    for out_dir in (CODE_FIG_DIR, ART_FIG_DIR):
        out_dir.mkdir(parents=True, exist_ok=True)
        for ext in ("png", "pdf", "svg"):
            target = out_dir / f"{stem}.{ext}"
            fig.savefig(target, dpi=300, bbox_inches="tight", pad_inches=0.12)
            saved.append(target)
    plt.close(fig)
    return saved


def plot_fig1_horizon_mean_width_and_superposition(data: Dict[str, Any]) -> List[Path]:
    """Fig 1: Area-law vs radial GHZ scaling, Crofton W/R* convergence, and superposition cost."""
    p1 = data["pillar1_mean_width_and_horizon"]
    rows = p1["horizon_scaling"]

    Np = np.array([r["N_p"] for r in rows], dtype=float)
    R = np.array([r["R_star"] for r in rows], dtype=float)
    H_local = np.array([r["H_local_bits"] for r in rows], dtype=float)
    H_GHZ = np.array([r["H_GHZ_bits"] for r in rows], dtype=float)
    S_BH = np.array([r["S_BH_bits"] for r in rows], dtype=float)
    deficit = np.array([r["sphere_deficit_4_minus_W_over_R"] for r in rows], dtype=float)

    submod = p1["submodularity_audit"]
    ratio_1024 = H_local[-1] / H_GHZ[-1]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), constrained_layout=True)

    # Panel A: Local wire vs BH vs GHZ on fuzzy sphere horizons
    ax = axes[0]
    ax.loglog(
        R, H_local, "o-", color=OKABE_ORANGE, lw=2.0, ms=4.8,
        label=f"Local Wire H_loc (slope {p1['slope_H_local_vs_R']:.2f})",
    )
    ax.loglog(
        R, S_BH, "^--", color=SLATE, lw=1.6, ms=4.5,
        label="BH Bound N_p / ln 2 (slope 2.00)",
    )
    ax.loglog(
        R, H_GHZ, "s-", color=OKABE_BLUE, lw=2.0, ms=4.8,
        label=f"GHZ Wire H_GHZ (slope {p1['slope_H_GHZ_vs_R']:.2f})",
    )
    ax.annotate(
        f"N_p=1024\nH_loc/H_GHZ = {ratio_1024:.1f}x",
        xy=(R[-1], H_GHZ[-1]),
        xytext=(R[-6], H_GHZ[-1] * 1.15),
        fontsize=8.2,
        color=OKABE_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.85),
        arrowprops=dict(arrowstyle="->", color=OKABE_BLUE, lw=1.0),
    )
    ax.set_xlabel("Effective Horizon Radius R_*")
    ax.set_ylabel("SLOCC Asymptotic Price (bits)")
    ax.set_title("A. Horizon Area Law vs. GHZ Radius")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel B: Sphere mean-width deficit convergence (4 - W/R*) ~ N_p^{-1}
    ax = axes[1]
    ax.loglog(
        Np, deficit, "o-", color=OKABE_GREEN, lw=2.0, ms=5.0,
        label=f"Steiner W(S_Np) deficit (slope {p1['slope_sphere_deficit_vs_Np']:.2f})",
    )
    ref_line = deficit[0] * (Np[0] / Np) ** 1.0
    ax.loglog(Np, ref_line, ":", color=MUTED, lw=1.4, label="Reference slope -1")
    ax.text(
        0.06, 0.08,
        f"At N_p={int(Np[-1])}: W/R_* = {rows[-1]['W_over_R']:.4f}\n"
        f"Max Steiner err: {p1['max_steiner_control_err']:.1e}\n"
        f"Max Crofton err: {p1['max_crofton_control_err']:.1e}",
        transform=ax.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_xlabel("Horizon Pixel Count N_p")
    ax.set_ylabel("Sphere Deficit (4 - W / R_*)")
    ax.set_title("B. Crofton Mean-Width Convergence")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel C: Superposition overhead bound across m classical geometries
    ax = axes[2]
    m_specs = [
        ("m_2", "m = 2 geometries", OKABE_BLUE, "o-"),
        ("m_16", "m = 16", OKABE_GREEN, "s-"),
        ("m_1024", "m = 1024", OKABE_GOLD, "^-"),
        ("m_65536", "m = 65536", OKABE_PURPLE, "D-"),
    ]
    for key, label, col, fmt in m_specs:
        frac = np.array([r["overhead_fractions"][key] for r in rows], dtype=float)
        ax.loglog(Np, frac, fmt, color=col, lw=1.8, ms=4.2, label=label)
    ax.axhline(1.0, color=OKABE_ORANGE, ls="--", lw=1.4, label="Area-law saturation (1.0)")
    m2_last = rows[-1]["overhead_fractions"]["m_2"]
    ax.annotate(
        f"{100.0 * m2_last:.2f}% at N_p=1024",
        xy=(Np[-1], m2_last),
        xytext=(Np[-4], m2_last * 2.5),
        ha="center",
        fontsize=8.0,
        color=OKABE_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
        arrowprops=dict(arrowstyle="->", color=OKABE_BLUE, lw=1.0),
    )
    ax.text(
        0.04, 0.06,
        f"Submodularity: inter {submod['intersecting_violations']}/{submod['n_intersecting_trials']}\n"
        f"Disjoint k=2: {submod['disjoint_violations']}/{submod['n_disjoint_trials']} fail",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFF7EC", ec="#E0B070"),
    )
    ax.set_xlabel("Horizon Pixel Count N_p")
    ax.set_ylabel("Overhead (log2 m * H_GHZ) / H_loc")
    ax.set_title("C. Geometry-Superposition Wire Overhead")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, ncol=1)

    return _save_multi_format(fig, "fig1_horizon_mean_width_and_superposition")


def plot_fig2_free_fermion_crossing_and_rank_tradeoff(data: Dict[str, Any]) -> List[Path]:
    """Fig 2: Free-fermion Theorem 4.1 crossing exactness, shifted rank tradeoff, and asymptotics."""
    p2 = data["pillar2_free_fermion_crossing"]
    cases = p2["crossing_cases"]
    asymp = p2["fermion_asymptotics"]
    tamper_err = data["negative_tampers"]["T3_theorem41_sign_flip"]["max_int_err"]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), constrained_layout=True)

    # Panel A: Rank_T_plus vs Rank_T_minus across shift s for (H,E)=(2.5, 1.5) & (2.5, 2.5)
    ax = axes[0]
    fam1 = [c for c in cases if c["H"] == 2.5 and c["E"] == 1.5]
    fam2 = [c for c in cases if c["H"] == 2.5 and c["E"] == 2.5]
    s1 = np.array([c["s"] for c in fam1], dtype=float)
    s2 = np.array([c["s"] for c in fam2], dtype=float)
    ax.plot(s1, [c["rank_T_plus"] for c in fam1], "o-", color=OKABE_BLUE, lw=2.0, label="(2.5,1.5) rank T_+")
    ax.plot(s1, [c["rank_T_minus"] for c in fam1], "o--", color=OKABE_SKY, lw=1.8, label="(2.5,1.5) rank T_-")
    ax.plot(s2, [c["rank_T_plus"] for c in fam2], "s-", color=OKABE_ORANGE, lw=2.0, label="(2.5,2.5) rank T_+")
    ax.plot(s2, [c["rank_T_minus"] for c in fam2], "s--", color=OKABE_GOLD, lw=1.8, label="(2.5,2.5) rank T_-")
    ax.axvline(0.0, color=MUTED, ls=":", lw=1.2)
    ax.text(
        0.04, 0.04,
        f"All {len(cases)} exact (H,E,s) integer cases\n"
        f"max |LHS - RHS| = {p2['max_int_crossing_error']} (exact)\n"
        f"Sign-flip tamper T3 err = {tamper_err}",
        transform=ax.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_xlabel("Crossing Shift Parameter s")
    ax.set_ylabel("Submatrix Operator Rank")
    ax.set_title("A. Shifted Crossing Rank Exchange")
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_ylim(0.5, 21.0)
    ax.legend(loc="upper center", frameon=True, framealpha=0.92, ncol=2)

    # Panel B: Asymmetric Rank Product r_+ * r_- across s for all 3 families
    ax = axes[1]
    fam0 = [c for c in cases if c["H"] == 1.5 and c["E"] == 1.5]
    for fam, lbl, col, mk in [
        (fam0, "(H,E) = (1.5, 1.5)", OKABE_GREEN, "^-"),
        (fam1, "(H,E) = (2.5, 1.5)", OKABE_BLUE, "o-"),
        (fam2, "(H,E) = (2.5, 2.5)", OKABE_ORANGE, "s-"),
    ]:
        xs = np.array([c["s"] for c in fam], dtype=float)
        ys = np.array([c["rank_product_plus_minus"] for c in fam], dtype=float)
        ax.plot(xs, ys, mk, color=col, lw=2.0, ms=5.5, label=lbl)
    ax.axvline(0.0, color=MUTED, ls=":", lw=1.2)
    ax.text(
        0.24, 0.27,
        "Unimodular basis shift:\ndet C = +-1 for all blocks\nSymmetric s <= 0 minimizes r_+ r_-",
        transform=ax.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_xlabel("Crossing Shift Parameter s")
    ax.set_ylabel("Rank Product r_+ * r_-")
    ax.set_title("B. Bilateral Rank Cost of Shift s")
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_ylim(0.0, 215.0)
    ax.legend(loc="upper center", frameon=True, framealpha=0.92)

    # Panel C: Fermion Partition Entropy Scaling log2(D_H) / sqrt(H)
    ax = axes[2]
    Hs = np.array([a["H"] for a in asymp], dtype=float)
    vals = np.array([a["log2_D_over_sqrtH"] for a in asymp], dtype=float)
    c_exact = p2["fermion_asymptotic_constant"]
    ax.plot(Hs, vals, "o-", color=OKABE_PURPLE, lw=2.2, ms=6.0, label="log2(D_H) / sqrt(H)")
    ax.axhline(c_exact, color=SLATE, ls="--", lw=1.6, label=f"Asymptotic c = {c_exact:.4f}")
    ax.annotate(
        f"H={int(Hs[-1])}: D_H = {asymp[-1]['D_H']:.2e}\n({100.0 * asymp[-1]['ratio']:.1f}% of c)",
        xy=(Hs[-1], vals[-1]),
        xytext=(Hs[-4] - 5, vals[-1] - 0.18),
        fontsize=8.0,
        color=OKABE_PURPLE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OKABE_PURPLE, lw=1.0),
    )
    ax.set_xlabel("Half-Integer Energy Cutoff H")
    ax.set_ylabel("log2(D_H) / sqrt(H)")
    ax.set_title("C. Hardy-Ramanujan Fermion Scaling")
    ax.set_ylim(1.85, c_exact + 0.18)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    return _save_multi_format(fig, "fig2_free_fermion_crossing_and_rank_tradeoff")


def plot_fig3_cat0_curvature_and_de_sitter_obstruction(data: Dict[str, Any]) -> List[Path]:
    """Fig 3: CAT(0) separation (H^2 vs S^2/dS), fuzzy sphere S^2_N fork, and SU(2) BMN flux."""
    p3 = data["pillar3_cat0_diagnostics"]
    geo = p3["h2_vs_s2_geodesic"]
    fuzzy = p3["fuzzy_sphere_metrics"]
    bmn_rows = p3["su2_bmn_entanglement"]["rows"]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), constrained_layout=True)

    # Panel A: H^2 vs S^2 geodesic & chordal CAT(0) excess
    ax = axes[0]
    rs = np.array([g["r_or_theta"] for g in geo], dtype=float)
    ax.plot(
        rs, [g["S2_intrinsic_norm_excess"] for g in geo],
        "o-", color=OKABE_ORANGE, lw=2.0, ms=5.0, label="S^2 / dS slice (intrinsic > 0)",
    )
    ax.plot(
        rs, [g["S2_chordal_norm_excess"] for g in geo],
        "s--", color=SLATE, lw=1.6, ms=4.5, label="Flat / Chordal R^3 (excess = 0)",
    )
    ax.plot(
        rs, [g["H2_norm_excess"] for g in geo],
        "^-", color=OKABE_BLUE, lw=2.0, ms=5.0, label="H^2 / AdS slice (CAT(0) < 0)",
    )
    ax.axhline(p3["cvz_star_max_norm_excess"], color=OKABE_GREEN, ls="-.", lw=1.5,
               label=f"CVZ star tree ({p3['cvz_star_max_norm_excess']:.3f})")
    ax.axhline(p3["hamming_square_norm_excess"], color=OKABE_PURPLE, ls=":", lw=1.7,
               label=f"Hamming square (+{p3['hamming_square_norm_excess']:.1f})")
    ax.axhline(0.0, color=MUTED, lw=0.9)
    ax.set_xlabel("Geodesic Scale r or theta (rad)")
    ax.set_ylabel("Normalized CAT(0) Excess Delta")
    ax.set_title("A. CAT(0) Curvature Obstruction Map")
    ax.set_ylim(-0.45, 1.15)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel B: Fuzzy Sphere S^2_N Chordal vs Fubini-Study metric
    ax = axes[1]
    Ns = np.array([f["N"] for f in fuzzy], dtype=float)
    ax.plot(
        Ns, [f["FubiniStudy_CAT0_norm_excess"] for f in fuzzy],
        "o-", color=OKABE_ORANGE, lw=2.0, ms=5.5, label="Fubini-Study coherent metric",
    )
    ax.plot(
        Ns, [f["chord_CAT0_norm_excess"] for f in fuzzy],
        "s--", color=OKABE_BLUE, lw=1.8, ms=5.0, label="Euclidean chordal metric (0)",
    )
    ax.axhline(0.0, color=MUTED, lw=1.0, ls=":")
    ax.axvspan(1.5, 3.4, color=OKABE_ORANGE, alpha=0.08)
    ax.text(
        2.65, 0.72, "Positive curvature\n(N=2,3 > 0)",
        fontsize=8.0, color=OKABE_ORANGE, fontweight="bold",
    )
    ax.text(
        5.5, -0.22, "Large-N overlap decay:\nFS excess < 0 while chord = 0",
        fontsize=8.0, color=SLATE,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_xlabel("Fuzzy Sphere Cutoff N")
    ax.set_ylabel("Normalized CAT(0) Excess Delta")
    ax.set_title("B. Fuzzy Sphere S^2_N Metric Fork")
    ax.set_xticks(Ns)
    ax.set_ylim(-0.58, 1.12)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel C: SU(2) 3-Matrix BMN Singlet (n_cut=3) Myers Flux vs Entanglement & CVZ
    ax = axes[2]
    alphas = np.array([r["alpha"] for r in bmn_rows], dtype=float)
    S_X1 = np.array([r["S_X1"] for r in bmn_rows], dtype=float)
    abs_M3 = np.array([abs(r["M3"]) for r in bmn_rows], dtype=float)
    E_cvz = np.array([r["E_CVZ_bounded_norm"] for r in bmn_rows], dtype=float)
    max_rel = max(r["E0_rel_diff"] for r in bmn_rows)
    jump_x = S_X1[-1] / S_X1[0]

    l1 = ax.plot(alphas, S_X1, "o-", color=OKABE_BLUE, lw=2.0, ms=5.5, label="S(X_1) = I(X_1:X_2) (bits)")
    l2 = ax.plot(alphas, abs_M3, "^--", color=OKABE_GREEN, lw=1.8, ms=5.2, label="|M_3| Myers dielectric flux")
    ax.set_xlabel("Myers Flux Parameter alpha")
    ax.set_ylabel("Entanglement (bits) / |M_3|")
    ax.set_ylim(-0.05, max(abs_M3.max(), S_X1.max()) * 1.28)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l3 = ax2.plot(alphas, E_cvz, "s-", color=OKABE_PURPLE, lw=1.9, ms=5.0, label="Bounded-norm CVZ E_norm")
    ax2.set_ylabel("Bounded-Norm CVZ E", color=OKABE_PURPLE)
    ax2.tick_params(axis="y", colors=OKABE_PURPLE)
    ax2.set_ylim(2.0, 4.85)

    lines = l1 + l2 + l3
    labels = [ln.get_label() for ln in lines]
    ax.legend(lines, labels, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)
    ax.text(
        0.38, 0.44,
        f"S(X_1) jumps {jump_x:.1f}x\nED match err <= {100.0 * max_rel:.2f}%",
        transform=ax.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_title("C. SU(2) BMN Singlet Flux Entanglement")

    return _save_multi_format(fig, "fig3_cat0_curvature_and_de_sitter_obstruction")


def plot_fig4_uq_sl2_corner_cvz_and_superposition(data: Dict[str, Any]) -> List[Path]:
    """Fig 4: U_q(sl_2)_k 3-group CVZ resolution, superposition sweep, and finite-k Plucker breaking."""
    p4 = data["pillar4_cvz_and_uq_corners"]
    uq_rows = p4["uq_states_summary"]
    sweep = p4["phi_superposition_sweep"]
    t6_err = data["negative_tampers"]["T6_naive_euclidean_instead_of_Gq"]["f_col0_err"]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), constrained_layout=True)

    # Panel A: k=4 four states: CVZ 4-site (blind) vs CVZ 3-group vs min-cut bipartite S
    ax = axes[0]
    k4 = {r["state"]: r for r in uq_rows if r["level_k"] == 4}
    state_keys = ["s_channel", "j1_fusion", "t_channel", "s_plus_t_equal"]
    state_labels = ["|s>", "|j=1>", "|t>", "|s>+|t>"]
    x = np.arange(len(state_keys))
    w = 0.26

    cvz4 = [k4[k]["CVZ_4site_bal"] for k in state_keys]
    cvz3 = [k4[k]["CVZ_3grp_12_3_4"] for k in state_keys]
    mincut = [max(0.0, k4[k]["min_cut_S12_S14"]) for k in state_keys]

    ax.bar(x - w, cvz4, width=w, color=MUTED, label="4-site CVZ (blind = 1.0)")
    ax.bar(x, cvz3, width=w, color=OKABE_BLUE, label="3-group CVZ (12,3,4)")
    ax.bar(x + w, mincut, width=w, color=OKABE_ORANGE, label="min(S_12, S_14) (bits)")
    for xi, val, mc in zip(x, cvz3, mincut):
        ax.text(xi, val + 0.04, f"{val:.2f}", ha="center", va="bottom", fontsize=7.5, color=OKABE_BLUE)
        ax.text(xi + w, mc + 0.04, f"{mc:.2f}", ha="center", va="bottom", fontsize=7.5, color=OKABE_ORANGE)
    ax.set_xticks(x)
    ax.set_xticklabels(state_labels)
    ax.set_ylabel("Functional / Entropy Value")
    ax.set_ylim(0.0, 2.05)
    ax.set_title("A. U_q(sl_2)_{k=4} Corner Resolution")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel B: Superposition angle sweep cos(phi)|s> + sin(phi)|t>
    ax = axes[1]
    phis = np.array([r["phi_over_pi"] for r in sweep], dtype=float)
    ax.plot(phis, [max(0.0, r["k4_S12"]) for r in sweep], "-", color=OKABE_BLUE, lw=2.1, label="k=4 S_12")
    ax.plot(phis, [max(0.0, r["k4_S14"]) for r in sweep], "-", color=OKABE_ORANGE, lw=2.1, label="k=4 S_14")
    ax.plot(phis, [max(0.0, r["kinf_S12"]) for r in sweep], "--", color=OKABE_SKY, lw=1.6, label="k=inf S_12")
    ax.plot(phis, [max(0.0, r["kinf_S14"]) for r in sweep], "--", color=OKABE_GOLD, lw=1.6, label="k=inf S_14")
    ax.plot(phis, [r["k4_CVZ_3grp"] for r in sweep], ":", color=OKABE_GREEN, lw=2.0, label="CVZ_3grp (k=4)")
    ax.axvline(0.25, color=MUTED, ls=":", lw=1.0)
    k4_mid = sweep[8]["k4_S12"]
    kinf_mid = sweep[8]["kinf_S12"]
    ax.annotate(
        f"phi=pi/4: {k4_mid:.2f} vs {kinf_mid:.2f}",
        xy=(0.25, k4_mid),
        xytext=(0.25, 0.88),
        ha="center",
        fontsize=7.8,
        color=OKABE_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.88),
        arrowprops=dict(arrowstyle="->", color=OKABE_BLUE, lw=1.0),
    )
    ax.set_xlabel("Superposition Angle phi / pi")
    ax.set_ylabel("Entropy (bits) / 3-Group CVZ")
    ax.set_title("B. Coherent Geometry Superposition")
    ax.set_ylim(-0.05, 2.25)
    ax.legend(loc="lower center", frameon=True, framealpha=0.92, ncol=2, fontsize=7.4)

    # Panel C: Finite-k breaking of classical Plucker identity S_13 = 0 on |s> + |t>
    ax = axes[2]
    levels_order = [3, 4, 5, 6, "inf"]
    level_labels = ["k=3", "k=4", "k=5", "k=6", "k=inf"]
    st_by_k = {r["level_k"]: r for r in uq_rows if r["state"] == "s_plus_t_equal"}
    s13_vals = [max(0.0, st_by_k[lv]["S13"]) for lv in levels_order]
    s12_vals = [max(0.0, st_by_k[lv]["S12"]) for lv in levels_order]
    kx = np.arange(len(levels_order))

    ax.plot(kx, s12_vals, "o-", color=OKABE_BLUE, lw=2.1, ms=5.8, label="S_12 = S_14 (bipartite)")
    ax.plot(kx, s13_vals, "s-", color=OKABE_ORANGE, lw=2.1, ms=5.8, label="S_13 Plucker deficit")
    for xi, val in zip(kx, s13_vals):
        ax.text(xi, val + 0.06, f"{val:.3f}", ha="center", va="bottom", fontsize=7.8, color=OKABE_ORANGE)
    ax.text(
        0.04, 0.49,
        f"6j F-recoupling err <= {max(st_by_k[lv]['f_col0_err'] for lv in levels_order):.1e}\n"
        f"Tamper T6 naive Euclidean err = {t6_err:.3f}",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F7F7F7", ec="#CCCCCC"),
    )
    ax.set_xticks(kx)
    ax.set_xticklabels(level_labels)
    ax.set_xlabel("Quantum-Group Chern-Simons Level k")
    ax.set_ylabel("Entanglement Entropy on |s>+|t> (bits)")
    ax.set_ylim(-0.08, 2.25)
    ax.set_title("C. Finite-k Breaking of Classical Plucker")
    ax.legend(loc="center right", frameon=True, framealpha=0.92, fontsize=7.8)

    return _save_multi_format(fig, "fig4_uq_sl2_corner_cvz_and_superposition")


def main() -> None:
    _configure_arial_style()
    with open(DEFAULT_OUT_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    saved: List[Path] = []
    saved.extend(plot_fig1_horizon_mean_width_and_superposition(data))
    saved.extend(plot_fig2_free_fermion_crossing_and_rank_tradeoff(data))
    saved.extend(plot_fig3_cat0_curvature_and_de_sitter_obstruction(data))
    saved.extend(plot_fig4_uq_sl2_corner_cvz_and_superposition(data))
    print(f"Generated {len(saved)} figure files across {CODE_FIG_DIR} and {ART_FIG_DIR}")


if __name__ == "__main__":
    main()
