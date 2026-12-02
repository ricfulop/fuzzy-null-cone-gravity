#!/usr/bin/env python3
"""Generate 300-dpi Arial-only diagnostic figures for the Bridge A and Bridge E audit."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

AUDIT_DIR = Path(
    os.environ.get(
        "BRIDGE_AE_AUDIT_DIR",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/overnight-qg-supervision-2026-12-01",
    )
)
FIG_DIR = AUDIT_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OKABE_BLUE = "#0072B2"
OKABE_ORANGE = "#D55E00"
OKABE_GREEN = "#009E73"
OKABE_PURPLE = "#CC79A7"
OKABE_SKY = "#56B4E9"
OKABE_GOLD = "#E69F00"
SLATE = "#333333"
MUTED = "#666666"


def _configure_arial_style() -> None:
    """Register system Arial fonts and enforce Arial across text and mathtext."""
    candidates = [
        "/opt/X11/share/system_fonts/Supplemental/Arial.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Italic.ttf",
        "/opt/X11/share/system_fonts/Supplemental/Arial Bold Italic.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Italic.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf",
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


def _save_multi(fig: plt.Figure, stem: str) -> List[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths: List[Path] = []
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(p, bbox_inches="tight", dpi=300)
        paths.append(p)
    plt.close(fig)
    return paths


def make_fig1_bridge_a(payload: Dict[str, Any]) -> List[Path]:
    """Build Bridge A unnormalized defect, ceiling-spectator, and GSL turnover figure."""
    c_aud = payload["bridgeA_ceiling_and_unnormalized_audit"]
    g_aud = payload["bridgeA_gsl_turnover_audit"]

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8))
    fig.subplots_adjust(wspace=0.34, top=0.86, bottom=0.14)

    # Panel (a): E_Nariai scan raw vs normalized surviving defect + survival prob
    ax = axes[0]
    scan = c_aud["normalized_lambda_nariai_scan"]
    xs = np.array([r["E_Nariai"] for r in scan], dtype=float)
    raw_d = np.array([r["reported_unnormalized_defect"] for r in scan], dtype=float)
    norm_d = np.array([r["true_normalized_surviving_defect"] for r in scan], dtype=float)
    surv = np.array([r["survival_prob"] for r in scan], dtype=float)

    ax.semilogy(xs, raw_d, "s--", color=OKABE_ORANGE, lw=1.8, ms=5.5, label="Reported unnormalized")
    ax.semilogy(xs, norm_d, "o-", color=OKABE_BLUE, lw=2.0, ms=6.0, label="Normalized surviving")
    ax.semilogy(xs, surv, "^:", color=OKABE_SKY, lw=1.5, ms=5.0, label="Survival prob")
    ax.axvline(float(c_aud["E_Nariai_16pi"]), color=SLATE, ls="-.", lw=1.0, alpha=0.7)
    ax.text(float(c_aud["E_Nariai_16pi"]) + 1.5, 2e-15, "16*pi\nNariai", fontsize=7.8, color=SLATE)
    ax.annotate(
        "E=12: raw 5.2e-11\ntrue 5.36 (1.03e11x)",
        xy=(12.0, norm_d[0]),
        xytext=(31.0, 2.0e-5),
        fontsize=7.8,
        color=OKABE_BLUE,
        arrowprops=dict(arrowstyle="->", color=OKABE_BLUE, lw=1.0),
    )
    ax.set_xlabel("Nariai ceiling E_Nariai")
    ax.set_ylabel("L2 defect norm / Survival prob")
    ax.set_ylim(1e-24, 30.0)
    ax.set_title("(a) Unnormalized projection masking")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): j_max=8 ceiling spectator audit across k_clock
    ax = axes[1]
    styles = [
        ("low_ir_2_3", "IR (2,3) w=9", OKABE_GREEN, "o-"),
        ("mid_4_6", "Mid (4,6) w=31", OKABE_SKY, "s-"),
        ("near_ceil_5_7", "Ceil (5,7) w=43", OKABE_GOLD, "^-"),
        ("near_ceil_4_8", "Ceil (4,8) w=46", OKABE_PURPLE, "D-"),
        ("at_ceil_6_7", "Ceil (6,7) w=49", OKABE_ORANGE, "v-"),
    ]
    c_spec = c_aud["ceiling_spectator_audit"]
    for key, label, col, fmt in styles:
        rows = [
            r for r in c_spec[key]["rows"]
            if r["survival_prob"] > 0.0 and r["normalized_surviving_defect_l2"] is not None
        ]
        kx = [r["k_clock"] for r in rows]
        ny = [r["normalized_surviving_defect_l2"] for r in rows]
        ax.semilogy(kx, ny, fmt, color=col, lw=1.8, ms=5.2, label=label)

    ax.annotate(
        "(6,7) k=36:\np_surv = 0",
        xy=(28.0, 53.1),
        xytext=(19.0, 350.0),
        fontsize=7.6,
        color=OKABE_ORANGE,
        arrowprops=dict(arrowstyle="->", color=OKABE_ORANGE, lw=0.9),
    )
    ax.set_xlabel("Gamma clock shape k_clock (beta=1.25)")
    ax.set_ylabel("Normalized surviving defect L2")
    ax.set_ylim(1e-10, 2000.0)
    ax.set_title("(b) j_max=8 ceiling-spectator obstruction")
    ax.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.92)

    # Panel (c): Bounded Nariai GSL upper-ceiling turnover
    ax = axes[2]
    for key, label, col, fmt in (
        ("E_Nariai_16pi", "Cap = 16*pi (50.27)", OKABE_BLUE, "o-"),
        ("E_Nariai_30", "Cap = 30.0 (tight)", OKABE_ORANGE, "s--"),
    ):
        rows = g_aud["scans"][key]
        kx = [r["k_clock"] for r in rows]
        err = [r["abs_err"] for r in rows]
        ax.semilogy(kx, err, fmt, color=col, lw=1.9, ms=5.5, label=label)

    ax.annotate(
        "16*pi min: 9.3e-4\nrebounds 52.5x",
        xy=(36.0, 9.318e-4),
        xytext=(20.0, 4.5e-4),
        fontsize=7.6,
        color=OKABE_BLUE,
        arrowprops=dict(arrowstyle="->", color=OKABE_BLUE, lw=0.9),
    )
    ax.set_xlabel("Gamma clock shape k_clock (beta=1.25)")
    ax.set_ylabel("|Delta S_II1 - Delta S_gen|")
    ax.set_ylim(2e-4, 0.14)
    ax.set_title("(c) Bounded GSL upper-ceiling turnover")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    fig.suptitle(
        "Bridge A Adversarial Audit: Unnormalized Survival Masking, Ceiling Spectators, and GSL Turnover",
        fontsize=11.2,
        fontweight="bold",
        y=0.98,
    )
    return _save_multi(fig, "fig1_bridgeA_ceiling_spectator_audit")


def make_fig2_bridge_e(payload: Dict[str, Any]) -> List[Path]:
    """Build Bridge E CP^1 Plucker minimization, BMN n_cut convergence, and Euler triangulation figure."""
    e_aud = payload["bridgeE_audit"]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(wspace=0.28, hspace=0.34, top=0.90, bottom=0.09)

    # Panel (a): CP^1 Plucker minimization across U_q(sl_2)_k
    ax = axes[0, 0]
    pl = e_aud["pillar4_plucker_global_min"]
    x_idx = np.arange(len(pl))
    x_labels = [str(r["level_k"]) for r in pl]

    ax.plot(x_idx, [r["S13_equal_minus"] for r in pl], "^:", color=MUTED, lw=1.4, ms=5.0, label="|s> - |t>")
    ax.plot(x_idx, [r["S13_q_half_plus"] for r in pl], "D--", color=OKABE_GOLD, lw=1.6, ms=5.0, label="q^{+1/2}|s> + q^{-1/2}|t>")
    ax.plot(x_idx, [r["S13_equal_plus"] for r in pl], "o-", color=OKABE_BLUE, lw=2.2, ms=6.0, label="|s> + |t> (theta=pi/4, phi=0)")
    ax.plot(x_idx, [r["S13_global_min_over_CP1"] for r in pl], "x", color=OKABE_ORANGE, ms=8.5, mew=2.0, label="Global min over CP^1")
    ax.annotate(
        "k=4 global min:\n0.6422 bits",
        xy=(1.0, pl[1]["S13_global_min_over_CP1"]),
        xytext=(2.3, 0.20),
        fontsize=8.0,
        color=OKABE_ORANGE,
        arrowprops=dict(arrowstyle="->", color=OKABE_ORANGE, lw=1.0),
    )
    ax.set_xticks(x_idx)
    ax.set_xticklabels(x_labels)
    ax.set_xlabel("Quantum group level k")
    ax.set_ylabel("Bipartite entropy S_13 (bits)")
    ax.set_ylim(-0.08, 1.82)
    ax.set_title("(a) U_q(sl_2)_k global CP^1 minimum of S_13")
    ax.legend(loc="center right", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): BMN n_cut=3 vs 4 ground-state energy convergence
    ax = axes[0, 1]
    b3 = {r["alpha"]: r for r in e_aud["pillar3_bmn_convergence"]["n_cut_3"]["rows"]}
    b4 = {r["alpha"]: r for r in e_aud["pillar3_bmn_convergence"]["n_cut_4"]["rows"]}
    alphas = [0.0, 2.0]
    x_pos = np.arange(len(alphas))
    w = 0.34
    err3 = [b3[a]["E0_rel_diff"] * 100.0 for a in alphas]
    err4 = [b4[a]["E0_rel_diff"] * 100.0 for a in alphas]
    bars3 = ax.bar(x_pos - w / 2, err3, width=w, color=OKABE_SKY, label="n_cut = 3 (45 singlets)")
    bars4 = ax.bar(x_pos + w / 2, err4, width=w, color=OKABE_BLUE, label="n_cut = 4 (159 singlets)")
    ax.set_yscale("log")
    ax.set_ylim(5e-3, 1.2)
    for bar, val in list(zip(bars3, err3)) + list(zip(bars4, err4)):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            val * 1.15,
            f"{val:.3f}%",
            ha="center",
            va="bottom",
            fontsize=8.0,
        )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["alpha = 0.0 (YM)", "alpha = 2.0 (BMN)"])
    ax.set_ylabel("E0 relative diff vs SU2ThreeMatrixED (%)")
    ax.set_title("(b) SU(2) BMN ground-energy Fock convergence")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (c): BMN entanglement entropy S(X1) and Myers flux -M3 truncation sensitivity
    ax = axes[1, 0]
    sx3 = [b3[0.0]["S_X1"], b3[2.0]["S_X1"], abs(b3[2.0]["M3"])]
    sx4 = [b4[0.0]["S_X1"], b4[2.0]["S_X1"], abs(b4[2.0]["M3"])]
    xp2 = np.arange(3)
    b_s3 = ax.bar(xp2 - w / 2, sx3, width=w, color=OKABE_GOLD, label="n_cut = 3")
    b_s4 = ax.bar(xp2 + w / 2, sx4, width=w, color=OKABE_ORANGE, label="n_cut = 4")
    for bar, val in list(zip(b_s3, sx3)) + list(zip(b_s4, sx4)):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 0.03,
            f"{val:.3f}",
            ha="center",
            va="bottom",
            fontsize=7.8,
        )
    ax.annotate("+15.5%", xy=(1 + w / 2, sx4[1] + 0.14), ha="center", fontsize=8.0, color=OKABE_ORANGE, fontweight="bold")
    ax.annotate("+19.7%", xy=(2 + w / 2, sx4[2] + 0.14), ha="center", fontsize=8.0, color=OKABE_ORANGE, fontweight="bold")
    ax.set_xticks(xp2)
    ax.set_xticklabels(["S(X1), a=0.0", "S(X1), a=2.0", "|-M3|, a=2.0"])
    ax.set_ylabel("Measured observable (bits / Tr cubic)")
    ax.set_ylim(0.0, 1.72)
    ax.set_title("(c) BMN entanglement S(X1) and flux Fock sensitivity")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (d): Pillar 1 Euler triangulation curvature factor
    ax = axes[1, 1]
    p1 = e_aud["pillar1_euler_triangulation"]
    nps = np.array([r["N_p"] for r in p1], dtype=float)
    h_meas = np.array([r["H_local_bits_per_puncture"] for r in p1], dtype=float)
    h_euler = np.array(
        [(r["euler_3Np_minus_6"] / r["N_p"]) * r["mean_edge_len_lP"] * math.log2(math.sqrt(3.0)) for r in p1],
        dtype=float,
    )
    h_asymp = np.mean([r["mean_edge_len_lP"] for r in p1[-3:]]) * 3.0 * math.log2(math.sqrt(3.0))

    ax.semilogx(nps, h_meas, "o-", color=OKABE_BLUE, lw=2.0, ms=6.0, label="Measured H_local / N_p")
    ax.semilogx(nps, h_euler, "s--", color=OKABE_ORANGE, lw=1.4, ms=4.5, label="(3 - 6/N_p) <l> log2(sqrt(3))")
    ax.axhline(h_asymp, color=OKABE_GREEN, ls=":", lw=1.5, label=f"Large-N_p asymptote ({h_asymp:.2f})")
    ax.annotate(
        "N_p=12: 2.09 bits\n(E/N_p = 2.5 Euler deficit)",
        xy=(12.0, h_meas[0]),
        xytext=(24.0, 2.13),
        fontsize=7.8,
        color=SLATE,
        arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.9),
    )
    ax.set_xlabel("Horizon punctures N_p")
    ax.set_ylabel("Wire cost H_local / N_p (bits)")
    ax.set_ylim(1.98, 2.78)
    ax.set_title("(d) Fibonacci triangulation Euler curvature")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.suptitle(
        "Bridge E Adversarial Audit: Basis-Independent Plucker Breaking, BMN Fock Convergence, and Euler Horizon Area",
        fontsize=11.0,
        fontweight="bold",
        y=0.97,
    )
    return _save_multi(fig, "fig2_bridgeE_plucker_and_bmn_audit")


def main() -> None:
    _configure_arial_style()
    audit_json = AUDIT_DIR / "bridge_a_e_audit.json"
    payload = json.loads(audit_json.read_text(encoding="utf-8"))
    out1 = make_fig1_bridge_a(payload)
    out2 = make_fig2_bridge_e(payload)
    for p in out1 + out2:
        print(f"Wrote {p}")


if __name__ == "__main__":
    main()
