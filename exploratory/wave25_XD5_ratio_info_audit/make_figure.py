"""Generate 300-dpi Arial-only publication audit figure for Wave 25 X-D5-Ratio-Info."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"

C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_SLATE = "#334155"


def _set_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.9,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 7.6,
    })


def build_figure(results: dict[str, Any]) -> tuple[Path, Path]:
    _set_arial_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xd5_ratio_info_audit.png"
    pdf_path = FIG_DIR / "xd5_ratio_info_audit.pdf"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.65), dpi=300)

    # ---------------- Panel A: T1 Sign-Rescue Separation + Iteration Cap ----------------
    p2 = results["probes"]["XD5_P2_ratio_certificate_oracle_and_adversarial"]
    ks = [int(k) for k in p2["pass_max_by_k"].keys()]
    max_p = [p2["pass_max_by_k"][str(k)] for k in ks]
    mean_p = [p2["pass_mean_by_k"][str(k)] for k in ks]
    bound_p = [k + 1 for k in ks]

    ax1.plot(ks, bound_p, color=C_VERMILION, ls="--", lw=1.8, marker="s", ms=4.5, label="Lean single-switch cap: k + 1 passes")
    ax1.plot(ks, max_p, color=C_BLUE, lw=2.1, marker="o", ms=5.5, label="Observed max passes (628 exact cases)")
    ax1.plot(ks, mean_p, color=C_TEAL, lw=1.8, ls="-.", marker="^", ms=4.8, label="Observed mean passes")
    ax1.fill_between(ks, max_p, bound_p, color=C_BLUE, alpha=0.09)

    ax1.set_title("A. T1 D5 Adjacent-Ratio DP: Pass Cap & Sign-Rescue", fontweight="bold")
    ax1.set_xlabel("Number of phase bins k")
    ax1.set_ylabel("Exact Dinkelbach passes to convergence")
    ax1.set_xticks(ks)
    ax1.set_xlim(0.7, 8.3)
    ax1.set_ylim(0.4, 10.4)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95)

    # Inset in pure-white upper-left corner showing Sign-Rescue separation: [1/7, 3/10] vs [-3/11, 5/8]
    inset = ax1.inset_axes([0.16, 0.61, 0.41, 0.30])
    inset.axvline(0.0, color=C_SLATE, ls=":", lw=1.1)
    inset.barh([1.0], [5.0 / 8.0 + 3.0 / 11.0], left=[-3.0 / 11.0], height=0.34,
               color=C_ORANGE, alpha=0.55, edgecolor=C_VERMILION, lw=1.1)
    inset.barh([0.25], [3.0 / 10.0 - 1.0 / 7.0], left=[1.0 / 7.0], height=0.34,
               color=C_BLUE, alpha=0.75, edgecolor=C_BLUE, lw=1.1)
    inset.set_yticks([0.25, 1.0])
    inset.set_yticklabels(["Ratio\n[1/7, 3/10]", "Marginal\n[-3/11, 5/8]"], fontsize=6.8)
    inset.set_xlim(-0.36, 0.72)
    inset.set_ylim(-0.15, 1.45)
    inset.set_xlabel("Certified real phase mean", fontsize=6.8, labelpad=1.5)
    inset.set_title("Sign-rescue (3 bins)", fontsize=7.4, fontweight="bold", pad=2.5)
    inset.tick_params(axis="x", labelsize=6.6)
    inset.grid(True, axis="x", alpha=0.25, lw=0.5)

    # ---------------- Panel B: T2 Sample Floors (T2 chi2/Pinsker vs 2.05x max-KL/BH) ----------------
    p3 = results["probes"]["XD5_P3_info_bound_exact_replay_and_2x_sharpening"]
    rows = p3["rows_audit"]
    moments = ["1/32", "1/256", "1/16384", "1/162755"]
    colors = [C_BLUE, C_TEAL, C_ORANGE, C_VERMILION]

    for m_str, col in zip(moments, colors):
        sub = [r for r in rows if r["moment"] == m_str]
        ws = [float(Fraction(r["cosine_width"])) for r in sub]
        n_t2 = [r["t2_n_floor_chi2_pinsker"] for r in sub]
        n_bh = [r["sharper_n_floor_maxkl_bh"] for r in sub]
        n_aff = [r["sharper_n_floor_bhattacharyya_affinity"] for r in sub]
        ax2.loglog(ws, n_t2, color=col, lw=1.8, marker="o", ms=4.2, label=f"eps={m_str} (T2 chi2/Pinsker)")
        ax2.loglog(ws, n_bh, color=col, lw=1.1, ls=":", alpha=0.85)
        ax2.loglog(ws, n_aff, color=col, lw=1.35, ls="--", marker="x", ms=4.4)

    ax2.loglog([], [], color=C_SLATE, lw=1.1, ls=":", label="Exact max-KL + BH (2.05x sharper)")
    ax2.loglog([], [], color=C_SLATE, lw=1.35, ls="--", marker="x", ms=4.4, label="Bhattacharyya affinity (4.10x sharper)")
    ax2.axhline(1e11, color=C_SLATE, ls=":", lw=1.2)
    ax2.text(1.95, 1.55e11, "10^11 draw gate", ha="right", fontsize=7.4, color=C_SLATE, fontweight="bold")

    ax2.set_title("B. T2 Info Floors: T2 vs 2.05x KL+BH vs 4.10x Affinity", fontweight="bold")
    ax2.set_xlabel("Cosine window width w")
    ax2.set_ylabel("Required conditional draws lower bound n_min")
    ax2.set_xticks([0.125, 0.25, 0.5, 1.0, 2.0])
    ax2.set_xticklabels(["1/8", "1/4", "1/2", "1", "2"])
    ax2.set_xlim(0.105, 2.35)
    ax2.set_ylim(0.8, 1.2e13)
    ax2.grid(True, which="both", alpha=0.22, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=6.7)

    fig.tight_layout(pad=1.2)
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path
