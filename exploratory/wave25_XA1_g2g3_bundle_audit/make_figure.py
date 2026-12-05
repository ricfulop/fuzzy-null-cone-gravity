"""Generate 300-dpi Arial-only 2-panel publication figure for X-A1-G2G3 audit."""

from __future__ import annotations

from fractions import Fraction as Fr
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from verdict import load_json_strict

LANE_DIR = Path(__file__).resolve().parent
FIG_DIR = LANE_DIR / "figures"


def _mu_closed(c1: float, j: int) -> float:
    return 60.0 * (j - 1) * ((c1 - 84.0) * j - 84.0) / (
        (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7)
    )


def generate_figure() -> tuple[Path, Path]:
    res = load_json_strict(LANE_DIR / "results.json")
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.2,
            "legend.fontsize": 8.6,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=300)
    fig.patch.set_facecolor("white")

    # ------------------------------------------------------------------ Panel A
    js = np.arange(2, 13)
    y_2801 = np.array([abs(_mu_closed(28.01, int(j))) for j in js])
    y_30 = np.array([abs(_mu_closed(30.0, int(j))) for j in js])
    y_84 = np.array([abs(_mu_closed(84.0, int(j))) for j in js])

    ax1.semilogy(js, y_2801, "-o", color="#0B5394", lw=2.0, ms=5.0, label="c1 = 28.01 (ladder c1*, all μ_j < 0)")
    ax1.semilogy(js, y_30, "--s", color="#3D85C6", lw=1.6, ms=4.2, label="c1 = 30 (top ladder rung, all μ_j < 0)")
    ax1.semilogy(js, y_84, "-.^", color="#B45F06", lw=1.8, ms=4.8, label="c1 = 84 (exact universal boundary)")

    ax1.set_title("A. Universal Tail Lemma A & Ig2 Monotone Decay", fontweight="bold", pad=10)
    ax1.set_xlabel("Moment index j (all μ_j < 0 for c1 ≤ 84, j ≥ 2)")
    ax1.set_ylabel("Moment magnitude |μ_j(c1)|  (log scale)")
    ax1.set_xticks(js)
    ax1.set_ylim(2e-6, 1.2e-1)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color="#888888")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")

    # Clean annotation boxes inside Panel A (bottom-left empty area)
    note_a = (
        "Lean 4.36.0 Universal Theorems (Thm 05-10):\n"
        "• μ_j(c1) < 0  for all j ≥ 2  iff  c1 ≤ 84\n"
        "• Sharp flip: μ_84(85) = 0, μ_85(85) = +1.79e-10\n"
        "• |μ_(j+1)| < |μ_j|  for all j ≥ 2, c1 ≤ 84 (Ig2)\n"
        "• C_inf(296.0625): -2.183e-12 (28.0033) vs\n"
        "  +2.418e-9 (28.01), 60-digit rel diff 7.4e-17"
    )
    ax1.text(
        0.03,
        0.05,
        note_a,
        transform=ax1.transAxes,
        fontsize=8.1,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F7F9FC", "edgecolor": "#B8C7DC", "lw": 0.9},
    )

    # ------------------------------------------------------------------ Panel B
    p4 = res["P4"]
    p3 = res["P3"]
    b_lep = abs(p4["components_GeV-2"]["leptons_e_mu_tau"])
    b_pik = abs(p4["beta_SM_piK_hadronic_endpoint_GeV-2"])
    b_pert = abs(p4["beta_SM_perturbative_total_GeV-2"])
    pct_b = 100.0 * abs(p4["hadronic_box_beta_rel_width"])
    pct_b2 = 100.0 * abs(p4["hadronic_box_beta2_M4_rel_width"])

    labels = [
        "Leptons only\n(e, μ, τ)",
        "Hadronic box:\nπ±/K± sQED",
        "8471cb2 single pt:\npert. u, d, s quarks",
    ]
    vals = [b_lep, b_pik, b_pert]
    colors = ["#4A86E8", "#38761D", "#CC0000"]
    y_pos = np.arange(len(labels))

    bars = ax2.barh(y_pos, vals, height=0.52, color=colors, edgecolor="#222222", linewidth=0.8)
    ax2.axvspan(b_pik, b_pert, color="#F4CCCC", alpha=0.55, zorder=0)

    ax2.set_title("B. G3 |β_SM| Hadronic Box (XA1G-M2) & G1c b_max (M1)", fontweight="bold", pad=10)
    ax2.set_xlabel("|β_SM|  (GeV^-2; negative sign for all totals)")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.set_xlim(22.5, 28.1)
    ax2.set_ylim(-1.15, 2.55)
    ax2.grid(True, axis="x", linestyle=":", alpha=0.45, color="#888888")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for bar, v in zip(bars, vals):
        ax2.text(
            v + 0.08,
            bar.get_y() + bar.get_height() / 2,
            f"-{v:.3f}",
            va="center",
            ha="left",
            fontsize=9.2,
            fontweight="bold",
            color="#222222",
        )

    # Shaded bracket label cleanly placed between bars 1 and 2
    ax2.annotate(
        f"Omitted hadronic box:\nΔ|β| = {pct_b:.2f}%  (Δ(β^2 M^4) = {pct_b2:.2f}%)",
        xy=((b_pik + b_pert) / 2.0, 1.48),
        xytext=(23.85, 1.52),
        fontsize=8.3,
        fontweight="bold",
        color="#990000",
        ha="center",
        va="center",
        arrowprops={"arrowstyle": "->", "color": "#990000", "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF5F5", "edgecolor": "#E09999", "lw": 0.8},
    )

    # Bottom constructive G1c b_max box in clean lower region
    g1c = p3["g1c_constructive_table"]
    note_b = (
        "Omitted G1c IR-Scheme Bounds Supplied by Audit (c1 = 28.01, f_low = 0.07226):\n"
        f"• m_IR/M = H0/m_e:    neg = {g1c[0]['allowed_negativity']:.2f},   b_max = {g1c[0]['b_max_rigorous']:.3e}\n"
        f"• m_IR/M = 1e-6:       neg = {g1c[2]['allowed_negativity']:.2f},    b_max = {g1c[2]['b_max_rigorous']:.1f}  (> b_hi = 1000)\n"
        f"• m_IR/M = 1e-10:     neg = {g1c[3]['allowed_negativity']:.2f},    b_max = {g1c[3]['b_max_rigorous']:.1f}"
    )
    ax2.text(
        0.02,
        0.04,
        note_b,
        transform=ax2.transAxes,
        fontsize=7.9,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "#FFFDF2", "edgecolor": "#D6B656", "lw": 0.9},
    )

    fig.tight_layout(w_pad=2.4)
    pdf_path = FIG_DIR / "xa1_g2g3_audit.pdf"
    png_path = FIG_DIR / "xa1_g2g3_audit.png"
    fig.savefig(pdf_path, format="pdf", dpi=300, bbox_inches="tight")
    fig.savefig(png_path, format="png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf_path, png_path


if __name__ == "__main__":
    p_pdf, p_png = generate_figure()
    print(f"Wrote {p_pdf} and {p_png}")
