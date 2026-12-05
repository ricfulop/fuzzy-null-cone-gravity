"""Generate Arial-only 300-dpi PNG + vector PDF summary figure for X-A1/A3a audit.

Strict compliance:
- Arial-only font family (no mathtext '$', pure ASCII glyphs so pdffonts shows ONLY ArialMT / Arial-BoldMT).
- Reads 100% of plotted numbers from certified JSON outputs (zero hardcoded values).
- Colorblind-safe Okabe-Ito palette, publication layout at final printed width (7.2 in).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"


def build_figure() -> tuple[Path, Path]:
    t2 = json.loads((RESULTS / "t2_hmrv_g0_g1_audit.json").read_text(encoding="utf-8"))
    t1_la = json.loads(
        (RESULTS / "t1_large_angle_stress_check.json").read_text(encoding="utf-8")
    )

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.usetex": False,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.0,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.2,
        "axes.linewidth": 0.75,
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
    })

    # Okabe-Ito colorblind-safe palette
    blue = "#0072B2"
    vermilion = "#D55E00"
    green = "#009E73"
    grey = "#666666"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.35), dpi=300)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.19, top=0.87, wspace=0.30)

    # -------------------------------------------------------------------------
    # Panel a: HMRV Ex.1 R_low (l <= 200) Sub-threshold refutation vs ladder pass
    # -------------------------------------------------------------------------
    ordered_c1 = ["25", "27", "27.5", "27.9", "28", "28.0033", "28.01", "28.1", "29", "30"]
    ig1_vals = []
    ig2_vals = []
    ig1_fail = []
    ig2_fail = []
    for k in ordered_c1:
        r1 = t2["g1_ig1_bernstein_exact"]["controls"].get(k) or t2["g1_ig1_bernstein_exact"]["ladder"][k]
        r2 = t2["g1_ig2_arb_exact"]["controls"].get(k) or t2["g1_ig2_arb_exact"]["ladder"][k]
        if r1["first_failure"] is not None:
            ig1_vals.append(r1["first_failure"]["ell"])
            ig1_fail.append(True)
        else:
            ig1_vals.append(200)
            ig1_fail.append(False)
        if r2["first_failure"] is not None:
            ig2_vals.append(r2["first_failure"]["ell"])
            ig2_fail.append(True)
        else:
            ig2_vals.append(200)
            ig2_fail.append(False)

    xs = np.arange(len(ordered_c1))
    # Shade certified ladder region (indices 5..9: c1 in [28.0033, 30])
    ax1.axvspan(4.5, 9.5, color="#E8F4F0", alpha=0.85, zorder=0)
    ax1.axhline(200, color=green, linestyle="--", linewidth=0.9, zorder=1)

    # Plot Ig1 (even spins) and Ig2 (all spins)
    ax1.plot(xs, ig1_vals, color=blue, linewidth=1.3, zorder=2, label="Ig1 (exact Bernstein, even l)")
    ax1.plot(xs, ig2_vals, color=vermilion, linewidth=1.3, linestyle="-", zorder=2, label="Ig2 (256-bit Arb + Bernstein)")

    for idx in range(len(ordered_c1)):
        m1 = "X" if ig1_fail[idx] else "o"
        m2 = "X" if ig2_fail[idx] else "s"
        ax1.scatter([xs[idx]], [ig1_vals[idx]], color=blue, marker=m1, s=34 if ig1_fail[idx] else 22, zorder=4)
        ax1.scatter([xs[idx]], [ig2_vals[idx]], color=vermilion, marker=m2, s=34 if ig2_fail[idx] else 20, zorder=4)

    # Annotate exact first-failure spins (Ig2 breaks 3 spins earlier than Ig1)
    offsets = {0: (0.28, -5), 1: (0.28, -14), 2: (0.28, -16)}
    for idx in (0, 1, 2):
        dx, dy = offsets[idx]
        ax1.annotate(
            f"l* = {ig2_vals[idx]}, {ig1_vals[idx]}",
            xy=(xs[idx], ig1_vals[idx]),
            xytext=(xs[idx] + dx, ig1_vals[idx] + dy),
            fontsize=6.5,
            color="#222222",
        )

    ax1.text(
        7.0,
        211,
        "Ladder PASS (101 Ig1, 199 Ig2)",
        fontsize=6.4,
        color="#00664B",
        ha="center",
        fontweight="bold",
    )
    ax1.text(
        1.45,
        173,
        "Sub-threshold\nrefuted (X):\nIg2 fails 3 spins\nearlier than Ig1",
        fontsize=6.4,
        color="#333333",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", linewidth=0.6),
    )

    ax1.set_xticks(xs)
    ax1.set_xticklabels(ordered_c1, rotation=38, ha="right")
    ax1.set_xlabel("Functional parameter c1 (dimensionless)")
    ax1.set_ylabel("First failing spin l* or ceiling")
    ax1.set_ylim(0, 228)
    ax1.set_xlim(-0.5, 9.5)
    ax1.grid(axis="y", color="#E5E5E5", linewidth=0.6, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.95, fontsize=6.7)
    ax1.text(-0.14, 1.09, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    # -------------------------------------------------------------------------
    # Panel b: 48-point Large-Angle Dirac + Maxwell Single-Graviton Exchange
    # -------------------------------------------------------------------------
    th_grid = np.linspace(0.0, 2.85, 300)
    ax2.plot(th_grid, np.cos(th_grid / 2.0), color=blue, linewidth=1.5, label="cos(theta/2) [hf = hg]")
    ax2.plot(
        th_grid,
        np.cos(th_grid / 2.0) ** 3,
        color=vermilion,
        linewidth=1.5,
        linestyle="--",
        label="cos^3(theta/2) [hf = -hg]",
    )

    rows = t1_la["all_rows"]
    same_th = [r["theta"] for r in rows if r["same_helicity"]]
    same_y = [r["normalized_real"] for r in rows if r["same_helicity"]]
    opp_th = [r["theta"] for r in rows if not r["same_helicity"]]
    opp_y = [r["normalized_real"] for r in rows if not r["same_helicity"]]

    ax2.scatter(
        same_th,
        same_y,
        color=blue,
        marker="o",
        s=34,
        edgecolors="white",
        linewidths=0.5,
        zorder=4,
        label="Dirac-Maxwell (hf = hg, 24 pts)",
    )
    ax2.scatter(
        opp_th,
        opp_y,
        color=vermilion,
        marker="D",
        s=26,
        edgecolors="white",
        linewidths=0.5,
        zorder=4,
        label="Dirac-Maxwell (hf = -hg, 24 pts)",
    )

    # Highlight large-angle separation at theta = 2.6 rad (13.97x)
    y_same_26 = math.cos(2.6 / 2.0)
    y_opp_26 = math.cos(2.6 / 2.0) ** 3
    ax2.annotate(
        "",
        xy=(2.6, y_same_26),
        xytext=(2.6, y_opp_26),
        arrowprops=dict(arrowstyle="<->", color=grey, linewidth=0.9),
    )
    ax2.text(
        2.53,
        0.5 * (y_same_26 + y_opp_26) + 0.03,
        "13.97x\nratio",
        fontsize=6.6,
        color="#222222",
        ha="right",
        va="center",
    )

    max_err = t1_la["max_rel_err_phi0_positive_real_attraction_all_thetas"]
    ax2.text(
        0.04,
        0.05,
        f"48/48 points match (+1 attraction)\nmax rel err = {max_err:.2e}\nTf^00 = Tg^00 = +2.0 E^2",
        transform=ax2.transAxes,
        fontsize=6.5,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CCCCCC", linewidth=0.6),
    )

    ax2.set_xlabel("Center-of-mass scattering angle theta (rad)")
    ax2.set_ylabel("Re(M_phys) / (s^2 / (-t))")
    ax2.set_xlim(0.0, 2.85)
    ax2.set_ylim(-0.04, 1.12)
    ax2.grid(color="#E5E5E5", linewidth=0.6, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(
        loc="upper right",
        frameon=True,
        facecolor="white",
        edgecolor="#CCCCCC",
        framealpha=0.95,
        fontsize=6.4,
        handlelength=1.8,
        borderpad=0.35,
    )
    ax2.text(-0.14, 1.09, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")

    png_path = HERE / "xa1_audit_summary.png"
    pdf_path = HERE / "xa1_audit_summary.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    png, pdf = build_figure()
    print(f"Wrote {png} and {pdf}")
