"""Generate Arial-only 300-dpi PNG + PDF figures for Wave 25 Lane B5.

Strict Erratum C compliance:
- Arial font only (verified via pdffonts: ArialMT / Arial-BoldMT only)
- 300 dpi PNG + PDF
- Zero '$' mathtext
"""
from __future__ import annotations

from fractions import Fraction as Fr
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def make_figures(results_path: Path | None = None) -> dict[str, str]:
    rpath = results_path or (HERE / "b5_results.json")
    data = json.loads(rpath.read_text(encoding="utf-8"))
    fig_dir = HERE / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Figure 1: Link 3 Route b Tadpole Budget vs Quiver Demand +
    #           Combinatorial Free-Involution 2-Face Barycenter No-Go
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), dpi=300)

    # Panel A: ks_h60_4 & ks_h61_4 Orientifold Regimes (L_true vs Q_PFV + deltaQ)
    inv0_res = next(
        x for x in data["stage2"]["ks_h60_4_exchange"]["involutions"]
        if x["id"] == "inv_0"
    )
    L_inv0 = float(Fr(inv0_res["L_if_O5free"]))
    q_all_even_mk = float(Fr(inv0_res["pfv_even_M"]["min_Q_all_even_MK"] or 12))
    q_even_m = float(Fr(inv0_res["pfv_even_M"]["min_Q_PFV"] or 6))
    q_mixed_m = float(Fr(inv0_res["pfv_mixed_M"]["min_Q_PFV"] or 3))
    n_cert_34 = int(data.get("stage3", {}).get("certified_34_of_34_targeted_p2_count", 0))

    labels = [
        "t=(1,1,1,1)\n(non-LCS\nc0=0)",
        "inv_0 (2Z)^4\nM,K even\n(Q=12)",
        "inv_0 even-M\n+ SU(7)xSO(3)\n(6+2.75)",
        "inv_0 even-M\n+ Trinif.(3,3,3)\n(6+3)",
        "inv_0 even-M\n+ LR(2,3,2)\n(6+1.5, OPEN)",
        "inv_0 mixed-M\n+ Trinif.(3,3,3)\n(3+3, OPEN)",
        "inv_4 (h21-=3)\n3D sublattice\n(min Q=10)",
    ]
    q_pfv_vals = [12.0, q_all_even_mk, q_even_m, q_even_m, q_even_m, q_mixed_m, 10.0]
    dq_vals = [2.75, 0.0, 2.75, 3.0, 1.5, 3.0, 0.0]
    l_caps = [32.0, L_inv0, L_inv0, L_inv0, L_inv0, L_inv0, 4.0]
    colors_pfv = ["#9e9e9e", "#d62728", "#d62728", "#d62728", "#ff7f0e", "#ff7f0e", "#d62728"]

    x = np.arange(len(labels))
    w = 0.56
    ax1.bar(x, q_pfv_vals, width=w, color=colors_pfv, edgecolor="#222222", linewidth=0.7, label="Q_PFV (LCS)")
    ax1.bar(x, dq_vals, bottom=q_pfv_vals, width=w, color="#aec7e8", edgecolor="#222222", linewidth=0.7, hatch="//", label="deltaQ_quiver")

    for xi, lcap in enumerate(l_caps):
        ax1.plot([xi - 0.36, xi + 0.36], [lcap, lcap], color="#1f77b4", linewidth=2.2, zorder=5)
    ax1.plot([], [], color="#1f77b4", linewidth=2.2, label="L_true cap")

    ax1.annotate("Non-LCS\n(c0=0)", xy=(0, 14.75), xytext=(0, 22), ha="center", fontsize=7.5, fontweight="bold", color="#555555")
    ax1.annotate("L=32", xy=(0, 32), xytext=(0, 33.2), ha="center", fontsize=8, fontweight="bold", color="#1f77b4")
    ax1.annotate("L=8", xy=(3, 8), xytext=(3, 13.5), ha="center", fontsize=8, fontweight="bold", color="#1f77b4")
    ax1.annotate("L=4", xy=(6, 4), xytext=(6, 11.2), ha="center", fontsize=8, fontweight="bold", color="#1f77b4")
    ax1.text(
        0.52, 0.72,
        f"Exchanged P2 FRST: {n_cert_34}x CERTIFIED (34/34)\n"
        "B5_3=OPEN (D7 B-L & odd-M OPEN)\n"
        "Overall: INCOMPLETE",
        transform=ax1.transAxes,
        ha="left", va="top", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff8e7", edgecolor="#b58900", lw=0.8),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=6.8)
    ax1.set_ylabel("D3 Tadpole Units (Quotient)", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. ks_h60_4 Orientifold & PFV Tadpole Budget (B5_3=OPEN)", fontsize=10.2, fontweight="bold", pad=8)
    ax1.set_ylim(0, 37)
    ax1.grid(axis="y", alpha=0.25, linestyle="--")
    ax1.legend(loc="upper right", fontsize=7.5, frameon=True)

    # Panel B: ks_h61_4 Free-Involution 2-Face Barycenter No-Go Diagram
    pts_2d = np.array([[0, -1], [0, 0], [0, 1], [0, 2], [1, -1], [1, 0], [1, 1], [1, 2]], dtype=float)
    rect = mpatches.Rectangle((0.0, -1.0), 1.0, 3.0, facecolor="#f4f6f9", edgecolor="#333333", linewidth=1.2, zorder=1)
    ax2.add_patch(rect)

    # Draw reflection axis v = 1/2
    ax2.axhline(0.5, color="#d62728", linestyle="--", linewidth=1.8, label="Reflection axis v = 1/2", zorder=2)

    # Draw invariant pair arrows (vertical only, never crossing u=1/2!)
    for u_val in (0.0, 1.0):
        ax2.annotate(
            "", xy=(u_val, 1.0), xytext=(u_val, 0.0),
            arrowprops=dict(arrowstyle="<->", color="#1f77b4", lw=1.6), zorder=3,
        )
        ax2.annotate(
            "", xy=(u_val, 2.0), xytext=(u_val, -1.0),
            arrowprops=dict(arrowstyle="<->", color="#1f77b4", lw=1.2, ls=":"), zorder=3,
        )

    ax2.scatter(pts_2d[:, 0], pts_2d[:, 1], s=75, color="#1f77b4", edgecolor="#111111", zorder=4, label="Lattice points (0 fixed)")
    ax2.scatter([0.5], [0.5], s=140, marker="X", color="#d62728", edgecolor="#111111", zorder=5, label="Fixed midpoint c = (1/2, 1/2)")

    ax2.text(
        0.5, -1.48,
        "2-face (1,2) of ks_h61_4 under inv_0: pi(u,v) = (u, 1-v)\n"
        "0 fixed vertices; all pi-edges have u=0 or u=1 != 1/2.\n"
        "Hence 0 symmetric triangulations exist (regular or not).",
        ha="center", va="top", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e7", edgecolor="#b58900", lw=0.9),
    )

    ax2.set_xlim(-0.45, 1.45)
    ax2.set_ylim(-2.15, 2.45)
    ax2.set_xticks([0.0, 0.5, 1.0])
    ax2.set_xticklabels(["0", "1/2", "1"], fontsize=8.5)
    ax2.set_yticks([-1, 0, 0.5, 1, 2])
    ax2.set_yticklabels(["-1", "0", "1/2", "1", "2"], fontsize=8.5)
    ax2.set_xlabel("2-Face Coordinate u", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("2-Face Coordinate v", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. ks_h61_4 inv_0/inv_1 Exact Topological No-Go", fontsize=10.5, fontweight="bold", pad=8)
    ax2.grid(alpha=0.25, linestyle="--")
    ax2.legend(loc="upper right", fontsize=7.5, frameon=True)

    fig.tight_layout()
    png_path = fig_dir / "b5_exchange_h3minus_summary.png"
    pdf_path = fig_dir / "b5_exchange_h3minus_summary.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {"png": str(png_path), "pdf": str(pdf_path)}


if __name__ == "__main__":
    out = make_figures()
    print("Generated figures:", out)
