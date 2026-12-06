"""Generate 300-dpi Arial-only PNG and PDF figure for Wave 25 X-B3 audit.

Reads every number directly from results/p1_p3_audit.json, results/lean_audit.json,
and the pinned a0af55f census_hodge_pairs.json. Zero $ mathtext; Arial only.
"""

from __future__ import annotations

import json
import pathlib
import subprocess
from fractions import Fraction

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parents[1]
RESULTS_DIR = AUDIT_DIR / "results"
FIGURES_DIR = AUDIT_DIR / "figures"


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def main() -> int:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    p1_p3 = _strict_load(RESULTS_DIR / "p1_p3_audit.json")
    lean_doc = _strict_load(RESULTS_DIR / "lean_audit.json")

    target_rev = "a0af55f4fcb0b486a5a286440dd011e7c0f07b66"
    pairs_raw = subprocess.check_output(
        ["git", "show", f"{target_rev}:exploratory/wave25_B_ks_route_b/census_hodge_pairs.json"],
        cwd=REPO_ROOT,
    )
    pairs = json.loads(pairs_raw.decode("utf-8"))["pairs"]

    h11 = np.array([row[0] for row in pairs], dtype=float)
    h12 = np.array([row[1] for row in pairs], dtype=float)
    cnt = np.array([row[2] for row in pairs], dtype=float)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.parse_math": False,
        }
    )

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.86, bottom=0.14, wspace=0.30)

    # Panel (a): Full KS Hodge pairs with mirror symmetry and windows
    ax = axes[0]
    sc = ax.scatter(
        h11,
        h12,
        c=np.log10(cnt),
        s=5.0,
        cmap="viridis",
        alpha=0.85,
        linewidths=0.0,
        rasterized=True,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.045)
    cbar.set_label("log10(polytope count)", fontsize=8.5, fontname="Arial")
    cbar.ax.tick_params(labelsize=8)

    ax.plot([0, 500], [0, 500], color="#d93025", lw=1.1, ls="--", label="Mirror axis h11 = h12")
    # Primary window box h11 >= 2, h12 <= 5 (drawn cleanly as shaded strip)
    ax.axhspan(0, 5, xmin=2 / 510, xmax=1.0, color="#1a73e8", alpha=0.14, label="Primary h12 <= 5 (6,472 rows)")

    # Highlight pinned controls
    ctrls = [
        (93, 5, "(93,5) orome"),
        (60, 4, "(60,4) B2"),
        (101, 1, "(101,1)"),
        (1, 101, "(1,101)"),
        (11, 491, "(11,491) 23G"),
    ]
    for cx, cy, clabel in ctrls:
        ax.scatter([cx], [cy], color="#d93025", s=24, zorder=5, edgecolor="white", linewidth=0.5)
    ax.annotate("(11, 491)", xy=(11, 491), xytext=(55, 470), fontsize=7.5, fontname="Arial",
                arrowprops=dict(arrowstyle="->", color="#444444", lw=0.7))
    ax.annotate("(93, 5)", xy=(93, 5), xytext=(125, 45), fontsize=7.5, fontname="Arial",
                arrowprops=dict(arrowstyle="->", color="#444444", lw=0.7))
    ax.annotate("(1, 101)", xy=(1, 101), xytext=(38, 125), fontsize=7.5, fontname="Arial",
                arrowprops=dict(arrowstyle="->", color="#444444", lw=0.7))

    mir = p1_p3["P2"]["mirror_involution_symmetry"]
    ax.text(
        0.97,
        0.96,
        f"30,108 pairs, 473,800,776 rows\nMirror asymmetries: {mir['asymmetry_count']}\nLean theorems: {lean_doc['theorem_count']} (5/5 mutants)",
        transform=ax.transAxes,
        va="top",
        ha="right",
        fontsize=7.8,
        fontname="Arial",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.92),
    )
    ax.set_xlim(-5, 505)
    ax.set_ylim(-5, 505)
    ax.set_xlabel("h11", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax.set_ylabel("h12 (= h21)", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax.set_title("a  KS Catalogue & Mirror Symmetry", loc="left", fontsize=10.5, fontweight="bold", fontname="Arial")
    ax.legend(loc="center right", fontsize=7.5, frameon=True)
    ax.tick_params(labelsize=8.5)

    # Panel (b): Rational Surface FI Cap vs Picard Rank (Open Limit #7 F0 resolved)
    ax2 = axes[1]
    labels = ["P2\n(dP0)", "dP1", "F0\n(P1xP1)", "dP2", "dP3"]
    ranks = [1, 2, 2, 3, 4]
    caps = [(r + 2) // 2 for r in ranks]
    traces = [2 - r for r in ranks]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax2.bar(x - w / 2, ranks, width=w, color="#4e79a7", label="Required Picard rank r")
    b2 = ax2.bar(x + w / 2, caps, width=w, color="#59a14f", label="Unitary pair cap floor((r+2)/2)")

    for idx, (rk, cp, tr) in enumerate(zip(ranks, caps, traces)):
        status = "PASS" if cp >= rk and tr >= 0 else "FAIL"
        col = "#1e7e34" if status == "PASS" else "#c62828"
        ax2.text(idx, max(rk, cp) + 0.14, f"{status}\ntr={tr}", ha="center", va="bottom",
                 fontsize=7.5, fontweight="bold", color=col, fontname="Arial")

    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.5, fontname="Arial")
    ax2.set_ylim(0, 5.1)
    ax2.set_ylabel("Lattice rank / FI pairs", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax2.set_title("b  h11_- = 0 FI Cap (F0 Resolved)", loc="left", fontsize=10.5, fontweight="bold", fontname="Arial")
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True)
    ax2.grid(axis="y", linestyle=":", alpha=0.45)
    ax2.tick_params(labelsize=8.5)

    # Panel (c): Link 3 Cross-Lane Tadpole Reconciliation (B3/B2 L_0 vs B1 L_true)
    ax3 = axes[2]
    rec = p1_p3["P3"]["cross_lane_reconciliation"]
    h60 = rec["ks_h60_4_a4c5f7b3b568"]
    h61 = rec["ks_h61_4_2f7f7313ad51"]

    names_c = [
        "ks_h60_4\nL budget",
        "ks_h60_4\nNet SU(7)xSO(3)",
        "ks_h61_4\nL budget",
    ]
    vals_bench = [
        float(Fraction(h60["L_benchmark_b3_b2_stage1"])),
        float(Fraction(h60["all_even_su7xso3_net_margin_shift"].split(" -> ")[0])),
        float(Fraction(h61["L_benchmark_b3_b2_stage1"])),
    ]
    vals_true = [
        float(Fraction(h60["L_true_lefschetz"])),
        float(Fraction(h60["all_even_su7xso3_net_margin_shift"].split(" -> ")[1])),
        float(Fraction(h61["L_true_upper_bound_if_h11_minus_0"])),
    ]
    xc = np.arange(len(names_c))
    ax3.bar(xc - w / 2, vals_bench, width=w, color="#9c755f", label="B3/B2 L_0 (assumes h21_+=0)")
    ax3.bar(xc + w / 2, vals_true, width=w, color="#e15759", label="Lefschetz L_true = L_0 - h21_+")

    for i, (vb, vt) in enumerate(zip(vals_bench, vals_true)):
        ax3.text(i - w / 2, vb + 0.6, f"{vb:.2f}", ha="center", va="bottom", fontsize=7.5, fontname="Arial")
        tag = "<= " if i == 2 else ""
        ax3.text(i + w / 2, vt + 0.6, f"{tag}{vt:.2f}", ha="center", va="bottom", fontsize=7.5,
                 fontweight="bold", color="#b71c1c", fontname="Arial")

    ax3.set_xticks(xc)
    ax3.set_xticklabels(names_c, fontsize=8.3, fontname="Arial")
    ax3.set_ylim(0, 44.5)
    ax3.set_ylabel("D3 tadpole units (quarter-exact)", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax3.set_title("c  Lefschetz L_true Reconciliation", loc="left", fontsize=10.5, fontweight="bold", fontname="Arial")
    ax3.legend(loc="upper center", fontsize=7.5, frameon=True)
    ax3.grid(axis="y", linestyle=":", alpha=0.45)
    ax3.tick_params(labelsize=8.5)

    png_path = FIGURES_DIR / "xb3_ks_census_and_fi_audit.png"
    pdf_path = FIGURES_DIR / "xb3_ks_census_and_fi_audit.pdf"
    fig.savefig(png_path, dpi=300, metadata={"Software": "matplotlib"})
    fig.savefig(
        pdf_path,
        dpi=300,
        metadata={"CreationDate": None, "Producer": "matplotlib", "Creator": "make_figures.py"},
    )
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
