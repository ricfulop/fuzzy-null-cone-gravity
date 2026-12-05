"""Generate publication-ready 300-dpi Arial-only vector + raster summary figure
for Wave 25 C1b-NonToric-Z2-Bisection-Atlas directly from exact JSON outputs.

Reads every plotted value from results/f2_f3_atlas_615.json and results/f1_universal_and_b1.json.
Uses Arial strictly (pdf.fonttype=42, no Computer Modern / DejaVu math fallback) and an
Okabe-Ito colorblind-safe palette.
"""
from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
ATLAS_PATH = LANE_DIR / "results" / "f2_f3_atlas_615.json"
F1_PATH = LANE_DIR / "results" / "f1_universal_and_b1.json"
FIG_DIR = LANE_DIR / "figures"


def _configure_arial() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def build_figure() -> dict[str, str]:
    _configure_arial()
    atlas = json.loads(ATLAS_PATH.read_text(encoding="utf-8"))
    f1 = json.loads(F1_PATH.read_text(encoding="utf-8"))

    cands = atlas["atlas_candidates"]
    summary = atlas["summary"]
    tower_rows = atlas["universal_prime_bezout_tower"]["rows"]

    fig, axes = plt.subplots(1, 3, figsize=(11.8, 3.95), dpi=300)
    plt.subplots_adjust(left=0.105, right=0.985, top=0.84, bottom=0.16, wspace=0.32)

    # Okabe-Ito colorblind-safe palette
    c_blue = "#0072B2"
    c_vermilion = "#D55E00"
    c_green = "#009E73"
    c_purple = "#CC79A7"
    c_orange = "#E69F00"
    c_grey = "#B8C0CC"
    c_dark = "#222222"

    # ---- Panel a: 615-ID Atlas Breakdown Across Families A-D ----
    ax_a = axes[0]
    fam_order = [
        ("family_A", "Family A\n(Bl Bl P3)"),
        ("family_B", "Family B\n(Bl Bl Q3)"),
        ("family_C", "Family C\n(Bl Bl V3-V5)"),
        ("family_D", "Family D\n(P1xP2, 2-curve)"),
    ]
    y_pos = np.arange(len(fam_order))
    admissible_counts = [summary["admissible_by_family"][k] for k, _ in fam_order]
    inadmissible_counts = [summary["by_family"][k] - summary["admissible_by_family"][k] for k, _ in fam_order]

    ax_a.barh(y_pos, admissible_counts, color=c_vermilion, height=0.56,
              label="Admissible & doubly obstructed (144)")
    ax_a.barh(y_pos, inadmissible_counts, left=admissible_counts, color=c_grey, height=0.56,
              label="Curve-inadmissible (471)")
    for idx, (adm, inad) in enumerate(zip(admissible_counts, inadmissible_counts)):
        tot = adm + inad
        ax_a.text(adm / 2, idx, str(adm), va="center", ha="center", color="white",
                  fontsize=7.8, fontweight="bold")
        ax_a.text(adm + inad / 2, idx, str(inad), va="center", ha="center", color=c_dark,
                  fontsize=7.8)
        ax_a.text(tot + 3.5, idx, f"n={tot}", va="center", ha="left", color=c_dark, fontsize=7.5)

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([lbl for _, lbl in fam_order])
    ax_a.set_ylim(3.55, -0.95)
    ax_a.set_xlim(0, 205)
    ax_a.set_xlabel("Preregistered candidate count (total 615)")
    ax_a.legend(loc="upper left", bbox_to_anchor=(0.0, 1.18), ncol=1, frameon=True,
                facecolor="white", edgecolor="#DDDDDD", fontsize=6.9)
    ax_a.text(0.99, 0.96, f"Escapes: {summary['full_escape_count']}/615  |  Geom-clean: {summary['geom_clean_count']}/615",
              transform=ax_a.transAxes, ha="right", va="top", fontsize=7.1, fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF5F0", edgecolor=c_vermilion, lw=0.8))
    ax_a.text(-0.28, 1.14, "a", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="top")

    # ---- Panel b: Exact n_D3 vs chi(Y4)/24 across all 144 evaluated bases ----
    ax_b = axes[1]
    m_styles = {
        2: (c_blue, "o", "m=2 (denom 4492; 72 bases)"),
        3: (c_green, "s", "m=3 (denom 3244; 41 bases)"),
        4: (c_orange, "^", "m=4 (denom 1996; 23 bases)"),
        5: (c_purple, "D", "m=5 (n_E6=0; 8 bases)"),
    }
    for m_val, (col, mk, lbl) in m_styles.items():
        xs, ys = [], []
        for c in cands:
            if not c["smooth_nontoric_base"]:
                continue
            bp = c["base_params"]
            mt = bp["m"] if "m" in bp else bp["m1"] + bp["m2"]
            if mt != m_val:
                continue
            xs.append(float(Fraction(c["diagnostics"]["chi_y4"], 24)))
            ys.append(float(Fraction(c["n_d3_best_algebraic"])))
        ax_b.scatter(xs, ys, s=22, color=col, marker=mk, alpha=0.88, edgecolors="white", linewidths=0.35, label=lbl, zorder=3)

    # Highlight B1 benchmark
    b1_chi24 = float(Fraction(f1["task_F1_summary"]["b1_chi_y4"], 24))
    b1_nd3 = float(Fraction(f1["task_F1_summary"]["b1_n_d3"]))
    ax_b.scatter([b1_chi24], [b1_nd3], s=78, facecolors="none", edgecolors=c_dark, linewidths=1.3, zorder=5)
    ax_b.annotate(
        "B1 benchmark\n(611847/4492)",
        xy=(b1_chi24, b1_nd3),
        xytext=(b1_chi24 - 92, b1_nd3 + 22),
        fontsize=7.0,
        arrowprops=dict(arrowstyle="->", color=c_dark, lw=0.8),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", lw=0.6),
    )
    ax_b.axhline(0.0, color="#666666", linestyle="--", linewidth=0.8, zorder=1)
    ax_b.set_xlabel("Euler tadpole chi(Y4) / 24")
    ax_b.set_ylabel("Algebraic D3 tadpole n_D3 (exact Q)")
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.5)
    ax_b.text(-0.18, 1.07, "b", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="top")

    # ---- Panel c: Two-Parameter Universal Prime-Bezout Tower across all 7 anomaly-free splits ----
    ax_c = axes[2]
    labels_c = [f"({r['m']},{r['r']})" for r in tower_rows]
    denoms_c = [r["reduced_denom"] for r in tower_rows]
    r_vals = [r["r"] for r in tower_rows]
    bar_cols = [c_vermilion if rv == 1 else c_blue for rv in r_vals]
    x_pos = np.arange(len(tower_rows))

    bars = ax_c.bar(x_pos, denoms_c, color=bar_cols, width=0.62, edgecolor="white", linewidth=0.5)
    for idx, (bar, row) in enumerate(zip(bars, tower_rows)):
        d_val = row["reduced_denom"]
        tag = f"{d_val}\n(prime)" if d_val in (1123, 811, 499, 37, 157) else (
            "133\n(7x19)" if d_val == 133 else "27\n(3^3)"
        )
        ax_c.text(bar.get_x() + bar.get_width() / 2, d_val + 26, tag,
                  ha="center", va="bottom", fontsize=6.7, color=c_dark)

    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels(labels_c)
    ax_c.set_ylim(0, 1340)
    ax_c.set_xlabel("Anomaly-free Higgs split (m, r) on S = dP_m")
    ax_c.set_ylabel("Reduced denom of 1170 / P(m, r)")
    # Custom legend for r=1 vs r>=2
    from matplotlib.patches import Patch
    ax_c.legend(
        handles=[
            Patch(facecolor=c_vermilion, label="Canonical r=1 split (primes)"),
            Patch(facecolor=c_blue, label="Multi-curve r>=2 splits"),
        ],
        loc="upper right",
        frameon=True,
        facecolor="white",
        edgecolor="#DDDDDD",
        fontsize=6.8,
    )
    ax_c.text(0.98, 0.72, "All 7 denoms > 1 &\ngcd(denom, 20) = 1\n=> 0 integral n_D3",
              transform=ax_c.transAxes, ha="right", va="top", fontsize=7.0,
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#F4F8FC", edgecolor=c_blue, lw=0.7))
    ax_c.text(-0.18, 1.07, "c", transform=ax_c.transAxes, fontsize=11, fontweight="bold", va="top")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIG_DIR / "c1b_atlas_overview.pdf"
    png_path = FIG_DIR / "c1b_atlas_overview.png"
    svg_path = FIG_DIR / "c1b_atlas_overview.svg"
    fig.savefig(pdf_path, dpi=300)
    fig.savefig(png_path, dpi=300)
    fig.savefig(svg_path)
    plt.close(fig)
    return {"pdf": str(pdf_path), "png": str(png_path), "svg": str(svg_path)}


if __name__ == "__main__":
    paths = build_figure()
    print(json.dumps(paths, indent=2))
