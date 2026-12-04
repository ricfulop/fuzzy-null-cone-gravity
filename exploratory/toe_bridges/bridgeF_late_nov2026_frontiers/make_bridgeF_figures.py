#!/usr/bin/env python3
"""
Generate 4 publication-grade 300-dpi Arial-only multi-panel figures for Bridge F
from results_bridgeF_late_nov2026.json, exporting PNG, PDF, and SVG to both the
code directory and the artifact directory.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Paths
FIG_SCRIPT_DIR = Path(__file__).resolve().parent
CODE_FIG_DIR = FIG_SCRIPT_DIR / "figures"
ARTIFACT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeF-late-nov2026-frontiers-2026-12-01"
)
ARTIFACT_FIG_DIR = ARTIFACT_DIR / "figures"
RESULTS_JSON = ARTIFACT_DIR / "results_bridgeF_late_nov2026.json"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_ORANGE = "#D55E00"
OI_GREEN = "#009E73"
OI_AMBER = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_CYAN = "#56B4E9"
OI_BLACK = "#1A1A1A"
OI_GRAY = "#6E6E6E"


def configure_arial() -> None:
    """Configure Matplotlib to embed strictly Arial fonts across PDF, SVG, and PNG."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",
        "axes.unicode_minus": False,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def save_both(fig: plt.Figure, stem: str) -> List[Path]:
    """Save 300-dpi PNG, PDF, and SVG to both code and artifact figure directories."""
    CODE_FIG_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_FIG_DIR.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []
    for out_dir in (CODE_FIG_DIR, ARTIFACT_FIG_DIR):
        for ext in ("png", "pdf", "svg"):
            out_path = out_dir / f"{stem}.{ext}"
            kwargs: Dict[str, Any] = {"bbox_inches": "tight", "facecolor": "white"}
            if ext == "png":
                kwargs["dpi"] = 300
            fig.savefig(out_path, **kwargs)
            written.append(out_path)
    plt.close(fig)
    return written


def make_fig1(data: Dict[str, Any]) -> List[Path]:
    """Figure 1: Mogni 1/h blowup, Silva Lambda^4 & collinear negativity, Zhuk Fresnel threshold."""
    p1 = data["pillar1_null_cone_clocks"]
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    fig.subplots_adjust(wspace=0.30, top=0.83, bottom=0.15)
    fig.suptitle(
        "Pillar 1: Null-Cone Clock Obstructions in 2611.34924 vs Finite Regulators",
        fontsize=12.5,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: Mogni Cor 3.2
    ax = axes[0]
    mrows = p1["mogni_radial_uncertainty"]
    hs = np.array([r["h"] for r in mrows])
    qs = np.array([r["q_min_focusing"] for r in mrows])
    coms = np.array([r["commutator_lower_bound"] for r in mrows])
    ax.loglog(hs, qs, "o-", color=OI_BLUE, lw=2.0, ms=6, label="q_min lower bound")
    ax.loglog(hs, coms, "s--", color=OI_ORANGE, lw=1.7, ms=5.5, label="Commutator ||[K, q]||_min")
    ax.invert_xaxis()
    ax.set_xlabel("Focusing shift step h (log scale, decreasing)")
    ax.set_ylabel("Clock uncertainty lower bound (log)")
    ax.set_title("A. Mogni Cor 3.2 Unsubtracted 1/h Blowup")
    ax.grid(True, which="both", alpha=0.22, linestyle=":")
    ax.legend(loc="upper left", frameon=False)
    slope = p1["mogni_slope_q_vs_h"]
    blow = qs[-1] / qs[0]
    ax.text(
        0.96,
        0.08,
        f"Log slope = {slope:.4f}\nBlowup (0.16->0.01) = {blow:.1f}x\nThm 6.1 packets <= 0.85 < 1",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4F8FB", edgecolor=OI_BLUE, lw=0.8),
    )

    # Panel B: Silva Lambda^4 UV divergence & collinear negativity
    ax = axes[1]
    sdiv = p1["silva_Lambda4_divergence"]
    lams = np.array([r["Lambda"] for r in sdiv])
    mu_ex = np.array([r["mu_Lambda_exact"] for r in sdiv])
    mu_as = np.array([r["mu_Lambda_asymp"] for r in sdiv])
    ax.loglog(lams, mu_ex, "o-", color=OI_GREEN, lw=2.0, ms=6, label="Exact Sachs integration")
    ax.loglog(lams, mu_as, "^--", color=OI_PURPLE, lw=1.7, ms=6, label="Asymptotic Lambda^4 law")
    ax.set_xlabel("UV cutoff Lambda")
    ax.set_ylabel("Vacuum divergence mu_Lambda (v=1)")
    ax.set_title("B. Silva UV Lambda^4 & Collinear Negativity")
    ax.grid(True, which="both", alpha=0.22, linestyle=":")
    ax.legend(loc="upper left", frameon=False)
    sb = p1["silva_bounds"]
    min_col = min(r["min_eigenvalue"] for r in p1["silva_collinear_negativity"])
    ax.text(
        0.96,
        0.08,
        f"UV slope = {p1['silva_Lambda_log_slope']:.4f}\n"
        f"QEI diff = {sb['area_shift_exact_diff']:.2f} vs 8pi*a={sb['area_shift_8pi_a']:.2f}\n"
        f"Collinear min eig = {min_col:.2f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4FBF8", edgecolor=OI_GREEN, lw=0.8),
    )

    # Panel C: Zhuk Multi-Mode Fresnel-Mehler-Hardy Threshold
    ax = axes[2]
    zt = p1["zhuk_fresnel_table"]
    style_map = {
        0.5: ("s-", OI_ORANGE, "s_cell = 0.5 (sub-Planckian)"),
        2.0: ("^--", OI_AMBER, "s_cell = 2.0 (critical)"),
        25.0: ("o-", OI_BLUE, "s_cell = 25.0 (macroscopic)"),
    }
    for sc, (fmt, col, lbl) in style_map.items():
        sub = sorted([r for r in zt if abs(r["s_cell"] - sc) < 1e-9], key=lambda x: x["K"])
        ax.plot([r["K"] for r in sub], [r["Delta_K_Fresnel"] for r in sub], fmt, color=col, lw=2.0, ms=6.2, label=lbl)
    ax.axhline(1.0, color=OI_BLACK, ls="--", lw=1.3, label="Collapse threshold Delta = 1")
    ax.set_xticks([1, 2, 4, 6])
    ax.set_ylim(0.05, 3.85)
    ax.set_xlabel("Radial sine mode truncation K")
    ax.set_ylabel("Symplectic invariant Delta_K^Fresnel")
    ax.set_title("C. Zhuk Fresnel Collapse vs Log-BT / Smooth-Gamma")
    ax.grid(True, alpha=0.22, linestyle=":")
    ax.legend(loc="upper left", frameon=False, fontsize=8.0)
    k1_25 = [r["Delta_K_Fresnel"] for r in zt if r["s_cell"] == 25.0 and r["K"] == 1][0]
    k2_25 = [r["Delta_K_Fresnel"] for r in zt if r["s_cell"] == 25.0 and r["K"] == 2][0]
    q_ba = p1["regulators_comparison"][0]["bridgeA_smooth_gamma_q_peak"]
    ax.text(
        0.97,
        0.04,
        f"s=25: K=1 ({k1_25:.3f}) -> K=2 ({k2_25:.3f})\n"
        f"Darboux res <= 6.4e-58\nBridge A Gamma peak = {q_ba:.1f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF9F0", edgecolor=OI_AMBER, lw=0.8),
    )
    return save_both(fig, "fig1_null_cone_clock_obstructions_and_regulators")


def make_fig2(data: Dict[str, Any]) -> List[Path]:
    """Figure 2: Free-cumulant K=4..8 vs MC, R-transform densities, complex-phase bypass."""
    p2 = data["pillar2_free_cumulant_bootstrap"]
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    fig.subplots_adjust(wspace=0.28, top=0.83, bottom=0.15)
    fig.suptitle(
        "Pillar 2: Positivity-Free Free-Cumulant Bootstrap (2611.38886) & Sign-Problem Bypass",
        fontsize=12.5,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: <tr X^2> across D=3..10
    ax = axes[0]
    ym = p2["ym_table"]
    ds = [r["D"] for r in ym]
    ax.plot(ds, [r["K4_tr_XX"] for r in ym], "^--", color=OI_CYAN, lw=1.6, ms=5.5, label="Free cumulant K=4")
    ax.plot(ds, [r["K6_tr_XX"] for r in ym], "s-.", color=OI_AMBER, lw=1.6, ms=5.0, label="Free cumulant K=6")
    ax.plot(ds, [r["K8_tr_XX"] for r in ym], "o-", color=OI_BLUE, lw=2.1, ms=6.2, label="Free cumulant K=8")
    ax.plot(ds, [r["Su_K8_ref"] for r in ym], "x", color=OI_BLACK, ms=7.0, mew=1.8, label="Su Table 2 reference")
    ax.plot(ds, [r["Su_MC_ref"] for r in ym], "D", color=OI_ORANGE, ms=5.2, alpha=0.85, label="Monte Carlo benchmark")
    ax.set_xticks(ds)
    ax.set_xlabel("Bosonic YM matrix dimension D")
    ax.set_ylabel("<tr(X^2)>")
    ax.set_title("A. O(D) Free-Cumulant Convergence (K=4,6,8)")
    ax.grid(True, alpha=0.22, linestyle=":")
    ax.legend(loc="upper right", frameon=False, fontsize=8.0)
    ax.text(
        0.52,
        0.46,
        f"K4 exact err <= {p2['max_k4_closed_form_err']:.1e}\n"
        f"K8 vs Su max diff = {p2['max_diff_from_Su_K8']:.1e}",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4F8FB", edgecolor=OI_BLUE, lw=0.8),
    )

    # Panel B: R-transform spectral densities
    ax = axes[1]
    dens_map = p2["single_matrix_densities"]
    d_styles = [("D_3", OI_ORANGE, "D = 3"), ("D_4", OI_GREEN, "D = 4"), ("D_6", OI_BLUE, "D = 6"), ("D_10", OI_PURPLE, "D = 10")]
    for key, col, lbl in d_styles:
        if key in dens_map:
            d_obj = dens_map[key]
            ax.plot(d_obj["xs_sample"], d_obj["rhos_sample"], "-", color=col, lw=1.9, label=f"{lbl} (min>={d_obj['min_rho']:.1e})")
    ax.axhline(0.0, color=OI_BLACK, ls=":", lw=1.0)
    ax.set_xlabel("Eigenvalue coordinate x")
    ax.set_ylabel("Spectral density rho(x)")
    ax.set_title("B. Automatic Positivity via R-Transform (K=8)")
    ax.grid(True, alpha=0.22, linestyle=":")
    ax.legend(loc="upper left", frameon=False, fontsize=7.9)

    # Panel C: Sign-problem phase collapse vs free cumulant analytic error
    ax = axes[2]
    sb = p2["complex_phase_sign_bypass"]
    phis = [r["phi_over_pi"] for r in sb]
    phases = [r["avg_phase_20_modes"] for r in sb]
    nonh = [r["hankel_nonherm_obstruction"] for r in sb]
    l1, = ax.plot(phis, phases, "o-", color=OI_ORANGE, lw=2.0, ms=6, label="MC 20-mode avg phase")
    l2, = ax.plot(phis, nonh, "s--", color=OI_PURPLE, lw=1.8, ms=5.5, label="Hankel non-Hermiticity")
    ax.axhline(0.05, color=OI_GRAY, ls=":", lw=1.2)
    ax.set_xlabel("Complex YM coupling phase phi / pi")
    ax.set_ylabel("Sign phase & Hankel obstruction")
    ax.set_title("C. Complex-Phase Bypass (D=10, K=6)")
    ax.grid(True, alpha=0.22, linestyle=":")

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    errs = [max(r["D10_K6_analytic_err"], 1e-13) for r in sb]
    l3, = ax2.semilogy(phis, errs, "^-", color=OI_BLUE, lw=1.8, ms=6, label="Free-cumulant analytic err")
    ax2.set_ylim(1e-13, 1e-6)
    ax2.set_ylabel("Holomorphic error |tr_XX - exact|")
    ax.legend([l1, l2, l3], [l1.get_label(), l2.get_label(), l3.get_label()], loc="center left", frameon=False, fontsize=7.8)
    last_s = sb[-1]
    ax.text(
        0.55,
        0.55,
        f"At phi=0.45*pi:\nPhase={last_s['avg_phase_20_modes']:.4f} (<0.05)\nAnalytic err={last_s['D10_K6_analytic_err']:.1e}",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF5F0", edgecolor=OI_ORANGE, lw=0.8),
    )
    return save_both(fig, "fig2_free_cumulant_bootstrap_and_sign_problem")


def make_fig3(data: Dict[str, Any]) -> List[Path]:
    """Figure 3: Finite von Neumann BMV complete monotonicity, S_{m,k}, and Hanner L_p."""
    p3 = data["pillar3_typeII1_bmv_and_hanner"]
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    fig.subplots_adjust(wspace=0.28, top=0.83, bottom=0.15)
    fig.suptitle(
        "Pillar 3: Finite von Neumann BMV (2611.23122) & Hanner Convexity (2611.01228v1) on Bridge A",
        fontsize=12.5,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: Complete monotonicity derivatives k=0..6
    ax = axes[0]
    cm = p3["complete_monotonicity_rows"]
    ks = list(range(7))
    cols = [OI_BLUE, OI_GREEN, OI_AMBER, OI_ORANGE]
    for row, col in zip(cm, cols):
        ax.semilogy(ks, row["derivs_0_to_6"], "o-", color=col, lw=1.8, ms=5.5, label=f"t = {row['t']:.1f}")
    ax.set_xticks(ks)
    ax.set_xlabel("Derivative order k")
    ax.set_ylabel("(-1)^k d^k phi(t) / dt^k (log)")
    ax.set_title("A. BMV Complete Monotonicity on Bridge A")
    ax.grid(True, which="both", alpha=0.22, linestyle=":")
    ax.legend(loc="upper right", frameon=False, fontsize=8.3)
    ax.text(
        0.04,
        0.07,
        f"min deriv k=0..6: {p3['min_cm_deriv_k0_to_6']:.2e} > 0\n"
        f"Laplace max err: {p3['laplace_measure_fit_max_err']:.2e}",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4F8FB", edgecolor=OI_BLUE, lw=0.8),
    )

    # Panel B: Symmetrized word sums tau(S_{m,k})
    ax = axes[1]
    words = p3["bmv_sample_words"]
    lbls = [f"S_{{{w['m']},{w['k']}}}" for w in words]
    vals = [w["tau_Smk"] for w in words]
    x_pos = np.arange(len(words))
    bars = ax.bar(x_pos, vals, color=[OI_CYAN, OI_BLUE, OI_GREEN, OI_AMBER], edgecolor=OI_BLACK, linewidth=0.8)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 0.35, f"{v:.2f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(lbls)
    ax.set_ylim(0, max(vals) * 1.18)
    ax.set_xlabel("Symmetrized word polynomial S_{m,k}(H, V)")
    ax.set_ylabel("Tracial expectation tau(S_{m,k})")
    ax.set_title("B. BMV Word Trace Positivity (m <= 7)")
    ax.grid(True, axis="y", alpha=0.22, linestyle=":")
    ax.text(
        0.04,
        0.74,
        f"min m<=7 word: {p3['min_word_trace_m1_to_7']:.2e} > 0\n"
        f"S_{{6,3}}(CAR32): {p3['klep_schweighofer_S63_CAR32']:.2e}\n"
        f"Planar err: {p3['planar_moment_expansion_err']:.2e}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4FBF8", edgecolor=OI_GREEN, lw=0.8),
    )

    # Panel C: Noncommutative L_p Hanner inequality gap
    ax = axes[2]
    hrows = p3["hanner_rows"]
    ps = [r["p"] for r in hrows]
    diffs = [r["lhs_minus_rhs"] for r in hrows]
    bar_cols = [OI_BLUE if d >= -1e-12 else OI_ORANGE for d in diffs]
    x_h = np.arange(len(ps))
    ax.bar(x_h, diffs, color=bar_cols, edgecolor=OI_BLACK, linewidth=0.8, width=0.58)
    ax.axhline(0.0, color=OI_BLACK, lw=1.2)
    ax.axvspan(-0.4, 2.0, color=OI_BLUE, alpha=0.06, label="1 <= p <= 2: LHS >= RHS")
    ax.axvspan(2.0, 4.4, color=OI_ORANGE, alpha=0.06, label="p >= 2: LHS <= RHS")
    ax.set_xticks(x_h)
    ax.set_xticklabels([f"p = {p:g}" for p in ps])
    ax.set_ylim(-2.72, 0.28)
    ax.set_xlabel("Schatten-L_p exponent p")
    ax.set_ylabel("LHS_p - RHS_p")
    ax.set_title("C. Noncommutative L_p Hanner Direction Flip")
    ax.grid(True, axis="y", alpha=0.22, linestyle=":")
    ax.legend(loc="lower left", frameon=False, fontsize=8.1)
    for x_i, dv in zip(x_h, diffs):
        va = "bottom" if dv >= 0 else "top"
        off = 0.04 if dv >= 0 else -0.06
        ax.text(x_i, dv + off, f"{dv:+.3f}" if abs(dv) > 1e-6 else "0.00", ha="center", va=va, fontsize=8.2)
    return save_both(fig, "fig3_typeII1_bmv_and_hanner_convexity")


def make_fig4(data: Dict[str, Any]) -> List[Path]:
    """Figure 4: Growing-rank 6j horizon, Anthropic modular curve, Bridge C Regime II obstruction."""
    p4 = data["pillar4_wigner6j_and_spectral_bootstrap"]
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    fig.subplots_adjust(wspace=0.29, top=0.83, bottom=0.15)
    fig.suptitle(
        "Pillar 4: Growing-Rank Wigner 6j Horizons (2611.00725v1) & Modular Spectral Curve (2611.00174v1)",
        fontsize=12.3,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: Wigner 6j N=20, 40 edge collapse & coherence horizon
    ax = axes[0]
    wh = p4["wigner_horizon_N_scaling"]
    for N_val, col, fmt in ((20, OI_BLUE, "o-"), (40, OI_GREEN, "s--")):
        sub = [r for r in wh if r["N_scale"] == N_val]
        xr = [r["ratio_jext_over_N"] for r in sub]
        yv = [max(abs(r["wigner_6j_val"]), 1e-12) for r in sub]
        ax.semilogy(xr, yv, fmt, color=col, lw=1.9, ms=5.5, label=f"|6j| at N={N_val}")
        h_ratio = (float(N_val) ** (2.0 / 3.0)) / float(N_val)
        ax.axvline(h_ratio, color=col, ls=":", lw=1.2, alpha=0.75, label=f"N^(2/3)/N={h_ratio:.3f} (N={N_val})")
    ax.set_xlabel("External spin ratio j_ext / N")
    ax.set_ylabel("|Wigner 6j| amplitude (log scale)")
    ax.set_title("A. Wigner 6j Horizon Collapse Toward j_ext/N -> 1")
    ax.grid(True, which="both", alpha=0.22, linestyle=":")
    ax.legend(loc="lower left", frameon=False, fontsize=7.6)
    ax.text(
        0.43,
        0.26,
        "Turning point V^2 < 0 -> V^2 > 0\noccurs in unequal 6j scan;\n|6j(N=20, j_ext=19)| = 2.68e-10",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4F8FB", edgecolor=OI_BLUE, lw=0.8),
    )

    # Panel B: Anthropic spinless modular curve vs live 60-digit LP
    ax = axes[1]
    pub = p4["anthropic_published_curve"]
    lp_sw = p4["modular_lp_sweep"]
    m_ord = p4["modular_order_monotonicity_c24"]
    lv = p4["anthropic_exact"]["Lambda_V_exact"]
    ax.semilogx([r["c"] for r in pub], [r["Lambda"] for r in pub], "o-", color=OI_ORANGE, lw=2.0, ms=5.8, label="Published P=inf curve (2611.00174v1)")
    ax.semilogx([r["c"] for r in lp_sw], [r["Lambda_slope"] for r in lp_sw], "s-", color=OI_BLUE, lw=1.9, ms=6.0, label="Bridge F 60-digit LP (N_deriv=31)")
    ax.scatter([24.0] * len(m_ord), [r["Lambda_slope"] for r in m_ord], marker="^", s=45, color=OI_GREEN, zorder=5, label="c=24 P-sweep (N_deriv=11,21,31)")
    ax.axhline(lv, color=OI_BLACK, ls="--", lw=1.4, label=f"Exact Lambda_V = {lv:.4f}")
    ax.set_xlabel("Central charge c (log scale)")
    ax.set_ylabel("Effective slope Lambda = c / Delta_1")
    ax.set_ylim(5.0, 9.5)
    ax.set_title("B. Anthropic Modular Bootstrap & Lambda_V")
    ax.grid(True, which="both", alpha=0.22, linestyle=":")
    ax.legend(loc="lower right", frameon=False, fontsize=7.6)

    # Panel C: Bridge C Regime II obstruction
    ax = axes[2]
    r2 = p4["bridgeC_regime2_lp_sweep"]
    ns = [r["n_max"] for r in r2]
    osc = [r["sign_oscillating_partial_wave_fraction"] for r in r2]
    pairs = [r["n_spin_pairs"] for r in r2]
    l1, = ax.plot(ns, osc, "o-", color=OI_ORANGE, lw=2.1, ms=6.2, label="P_J sign-oscillation fraction")
    ax.axhline(0.5, color=OI_GRAY, ls=":", lw=1.2)
    ax.set_xticks(ns)
    ax.set_xlabel("Massive KK/string level cutoff n_max")
    ax.set_ylabel("Oscillating partial-wave fraction")
    ax.set_ylim(0.0, 0.96)
    ax.set_title("C. Bridge C Regime II 2D Obstruction")
    ax.grid(True, alpha=0.22, linestyle=":")

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l2 = ax2.bar(ns, pairs, width=0.42, color=OI_CYAN, alpha=0.45, edgecolor=OI_BLUE, label="Allowed (n,J) pairs (J<=2n-4)")
    ax2.set_ylim(0, 34)
    ax2.set_ylabel("Number of Regime-II spin channels")
    ax.legend([l1, l2], [l1.get_label(), l2.get_label()], loc="upper left", frameon=False, fontsize=7.9)
    ax.text(
        0.03,
        0.60,
        f"n_max=8: 28 (n,J) channels\nOsc fraction = {osc[-1]:.2f} (>0.5)\n2D kernel != 1D positive exp",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF5F0", edgecolor=OI_ORANGE, lw=0.8),
    )
    return save_both(fig, "fig4_wigner6j_horizons_and_spectral_curve_bootstrap")


def main() -> None:
    configure_arial()
    with open(RESULTS_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    all_files = []
    all_files.extend(make_fig1(data))
    all_files.extend(make_fig2(data))
    all_files.extend(make_fig3(data))
    all_files.extend(make_fig4(data))
    print(f"Generated {len(all_files)} figure files in {CODE_FIG_DIR} and {ARTIFACT_FIG_DIR}.")


if __name__ == "__main__":
    main()
