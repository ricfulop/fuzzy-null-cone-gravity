"""Publication figure generator (300 dpi, Arial-only) for Track D9(b)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def generate_figure(
    results: dict[str, Any],
    plot_pts: dict[str, list[float]],
    out_dir: Path,
    dpi: int = 300,
) -> tuple[Path, Path]:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
    })

    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "fig_iwasawa_dt_nogo.png"
    pdf_path = out_dir / "fig_iwasawa_dt_nogo.pdf"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.9), constrained_layout=True)

    # ------------------------------------------------------------------
    # Panel A: Universal Calibrated SLag Cone vs Discrete-Torsion Targets
    # ------------------------------------------------------------------
    ax1.axvspan(-0.72, -0.125, color="#f8d7da", alpha=0.55, zorder=0, label="Forbidden zone (Thm A / B)")
    ax1.axhspan(-0.18, 0.0, xmin=(0.72 - 0.125) / 1.17, xmax=1.0, color="#f8d7da", alpha=0.35, zorder=0)
    ax1.axvline(-0.125, color="#8b0000", linestyle="--", linewidth=1.2, zorder=2)
    ax1.axhline(0.0, color="#555555", linestyle=":", linewidth=1.0, zorder=2)

    ax1.scatter(
        plot_pts["su3_x"],
        plot_pts["su3_y"],
        s=9,
        alpha=0.32,
        color="#2b6cb0",
        edgecolors="none",
        zorder=3,
        label="Haar SU(3) SLags (n = 1,500 shown)",
    )
    ax1.scatter(
        plot_pts["fac_x"],
        plot_pts["fac_y"],
        s=18,
        alpha=0.72,
        marker="D",
        color="#2f855a",
        edgecolors="white",
        linewidths=0.35,
        zorder=4,
        label="Factorizable Iwasawa subalgebras",
    )

    # Extremal witness (-1/8, +1/4)
    ax1.scatter([-0.125], [0.25], s=95, marker="*", color="#1a202c", zorder=6)
    ax1.annotate(
        "U = exp(2πi/3) I3\n(-1/8, +1/4)",
        xy=(-0.125, 0.25),
        xytext=(-0.03, 0.44),
        arrowprops=dict(arrowstyle="->", color="#1a202c", lw=0.8),
        fontsize=8.0,
        fontweight="bold",
        color="#1a202c",
    )

    # k=0 Table 11 weighted positive control (-1/17, +1/17)
    ax1.scatter([-1.0 / 17.0], [1.0 / 17.0], s=65, marker="s", color="#0b5394", zorder=6)
    ax1.annotate(
        "k = 0 T6 Table 11 control\n(anisotropic rho, -1/17)",
        xy=(-1.0 / 17.0, 1.0 / 17.0),
        xytext=(0.04, -0.12),
        arrowprops=dict(arrowstyle="->", color="#0b5394", lw=0.85),
        fontsize=8.0,
        fontweight="bold",
        color="#0b5394",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#0b5394", lw=0.6, alpha=0.95),
        zorder=7,
    )

    # Excluded massless Iwasawa targets:
    # k=4 BBB f1=1: [-4, 6, 6, 6] => (-2/7, +1/7)
    # k=4 ABB f1=1: [-6, 14, 6, 6] => (-3/10, 0)
    # k=2 AAA f1=1: [-17, 15, 15, 15] => (-17/28, -1/14)
    targets = [
        (-2.0 / 7.0, 1.0 / 7.0, "k=4 BBB (f1=1)\nQ0/sum = -2/7", (-0.50, 0.27)),
        (-0.30, 0.0, "k=4 ABB (f1=1)\nQ0/sum = -3/10", (-0.53, -0.095)),
        (-17.0 / 28.0, -1.0 / 14.0, "k=2 AAA (f1=1)\nQ0/sum = -17/28", (-0.67, 0.06)),
    ]
    tx = [t[0] for t in targets]
    ty = [t[1] for t in targets]
    ax1.scatter(tx, ty, s=68, marker="X", color="#c53030", zorder=6, label="Massless Iwasawa eta=-1 targets")
    for x, y, lbl, (xtxt, ytxt) in targets:
        ax1.annotate(
            lbl,
            xy=(x, y),
            xytext=(xtxt, ytxt),
            arrowprops=dict(arrowstyle="->", color="#c53030", lw=0.85),
            fontsize=8.0,
            color="#9b2c2c",
            fontweight="bold",
        )

    ax1.set_xlim(-0.72, 0.45)
    ax1.set_ylim(-0.18, 0.62)
    ax1.set_xlabel("Exotic fraction  Q0 / (Q0 + Q1 + Q2 + Q3)")
    ax1.set_ylabel("Min pairwise margin  min_{K!=0} (Q0 + QK) / sum Q")
    ax1.set_title("A. Universal SU(3) Calibration Cone vs Discrete-Torsion Targets")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92)
    ax1.grid(alpha=0.22, linewidth=0.5)

    # ------------------------------------------------------------------
    # Panel B: Continuous Ceiling kf1 vs Quantized Minimum kf1 by Class
    # ------------------------------------------------------------------
    classes = [
        ("k=1,3\nAAA", 0.0, 1.0),
        ("k=2\nAAA/AAB+", 0.0, 2.0),
        ("k=2..4\nhalf-area", 0.0, 4.0),
        ("k=4\nABB/BAB/BBA", -2.0 / 3.0, 4.0),
        ("k=4\nBBB (tightest)", 1.0, 4.0),
    ]
    x_pos = np.arange(len(classes))
    width = 0.36
    ceil_vals = [c[1] for c in classes]
    quant_vals = [c[2] for c in classes]

    bars_c = ax2.bar(
        x_pos - width / 2,
        ceil_vals,
        width=width,
        color="#2b6cb0",
        edgecolor="#1a365d",
        linewidth=0.7,
        label="Max continuous ceiling k*f1 (Thm A & B)",
    )
    bars_q = ax2.bar(
        x_pos + width / 2,
        quant_vals,
        width=width,
        color="#c53030",
        edgecolor="#742a2a",
        linewidth=0.7,
        label="Min quantized flux k*f1 (f1 >= 1)",
    )
    ax2.axhline(0.0, color="#333333", linewidth=0.8)

    for bar, val in zip(bars_c, ceil_vals):
        ytxt = val + 0.14 if val >= 0 else val - 0.36
        ax2.text(
            bar.get_x() + bar.get_width() / 2,
            ytxt,
            f"{val:.2g}" if val != 0 else "0",
            ha="center",
            va="bottom" if val >= 0 else "top",
            fontsize=8.0,
            color="#1a365d",
            fontweight="bold",
        )
    for bar, val in zip(bars_q, quant_vals):
        ax2.text(
            bar.get_x() + bar.get_width() / 2,
            val + 0.14,
            f"{val:.0f}",
            ha="center",
            va="bottom",
            fontsize=8.0,
            color="#742a2a",
            fontweight="bold",
        )

    # Highlight 4x gap on k=4 BBB
    ax2.annotate(
        "4x quantized gap\n(ceiling 1 vs min 4)",
        xy=(4 + width / 2, 4.38),
        xytext=(2.35, 4.68),
        arrowprops=dict(arrowstyle="->", color="#742a2a", lw=0.85),
        fontsize=8.2,
        fontweight="bold",
        color="#742a2a",
    )

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([c[0] for c in classes])
    ax2.set_ylim(-1.35, 5.45)
    ax2.set_ylabel("Chern-Simons / Bianchi parameter  k * f1")
    ax2.set_title("B. Continuous Calibration Ceiling vs Minimum Flux Quantum")
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92)
    ax2.grid(axis="y", alpha=0.22, linewidth=0.5)

    fig.savefig(png_path, dpi=dpi)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path
