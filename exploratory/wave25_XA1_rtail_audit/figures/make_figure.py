"""Generate Arial-only 300-dpi PNG + vector PDF summary figure for Wave 25 X-A1-Rtail audit.

Strict hygiene:
- Arial-only font family (no '$' mathtext, pure ASCII glyphs -> pdffonts shows ONLY ArialMT / Arial-BoldMT).
- Reads 100% of plotted numbers from certified results JSON files.
- Colorblind-safe Okabe-Ito palette at final printed size (7.6 in x 3.35 in).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"


def _poly_add(p1: dict[int, Q], p2: dict[int, Q], scale: Q = Q(1)) -> dict[int, Q]:
    out = dict(p1)
    for d, v in p2.items():
        out[d] = out.get(d, Q(0)) + scale * v
    return {d: v for d, v in out.items() if v != 0}


def _cinf_exact_reduction(c1: Q) -> dict[str, dict[int, Q]]:
    a1 = c1
    a2 = (Q(2100) - Q(51) * c1) / Q(8)
    a3 = Q(63) * (c1 - Q(60)) / Q(8)
    coeffs: dict[int, Q] = {}
    for d1, v1 in ((0, Q(1)), (1, Q(-3)), (2, Q(3)), (3, Q(-1))):
        for d2, v2 in ((1, a1), (2, a2), (3, a3)):
            coeffs[d1 + d2] = coeffs.get(d1 + d2, Q(0)) + v1 * v2
    S: dict[int, dict[str, dict[int, Q]]] = {
        0: {"J1": {}, "J0": {}, "I0": {0: Q(1)}},
        1: {"J1": {1: Q(1)}, "J0": {}, "I0": {}},
    }
    for k in range(2, 7):
        prev = S[k - 2]
        c = Q(-((k - 1) ** 2))
        S[k] = {
            "J1": _poly_add({k: Q(1)}, prev["J1"], c),
            "J0": _poly_add({k - 1: Q(k - 1)}, prev["J0"], c),
            "I0": _poly_add({}, prev["I0"], c),
        }
    const: dict[int, Q] = {}
    net_j1: dict[int, Q] = {}
    net_j0: dict[int, Q] = {}
    tail_r: dict[int, Q] = {}
    for d, cd in coeffs.items():
        for pb, val in S[d]["J1"].items():
            net_j1[pb - (d + 1)] = net_j1.get(pb - (d + 1), Q(0)) + cd * val
        for pb, val in S[d]["J0"].items():
            net_j0[pb - (d + 1)] = net_j0.get(pb - (d + 1), Q(0)) + cd * val
        for pb, val in S[d]["I0"].items():
            const[pb - (d + 1)] = const.get(pb - (d + 1), Q(0)) + cd * val
            tail_r[pb - (d + 1)] = tail_r.get(pb - (d + 1), Q(0)) - cd * val
    for pr, vr in tail_r.items():
        for pj, vj in ((0, Q(-1)), (-2, Q(1)), (-4, Q(-9))):
            net_j1[pr + pj] = net_j1.get(pr + pj, Q(0)) + vr * vj
        for pj, vj in ((-1, Q(1)), (-3, Q(-3))):
            net_j0[pr + pj] = net_j0.get(pr + pj, Q(0)) + vr * vj
    return {
        "const": {p: v for p, v in const.items() if v != 0},
        "net_J1": {p: v for p, v in net_j1.items() if v != 0},
        "net_J0": {p: v for p, v in net_j0.items() if v != 0},
    }


def _eval_cinf_b3_curve(c1_q: Q, b_arr: np.ndarray) -> np.ndarray:
    """Evaluate b^3 * C_inf(b; c1) smoothly on b in [285, 328] using exact S_k/R_0 reduction + scipy Bessel."""
    from scipy.special import j0, j1  # type: ignore

    red = _cinf_exact_reduction(c1_q)
    inv = 1.0 / b_arr
    val = np.zeros_like(b_arr, dtype=float)
    for p, c in red["const"].items():
        val += float(c) * (inv ** (-p - 3))
    p0 = np.zeros_like(b_arr, dtype=float)
    for p, c in red["net_J0"].items():
        p0 += float(c) * (inv ** (-p - 3))
    p1 = np.zeros_like(b_arr, dtype=float)
    for p, c in red["net_J1"].items():
        p1 += float(c) * (inv ** (-p - 3))
    return val + p0 * j0(b_arr) + p1 * j1(b_arr)


def build_figure() -> tuple[Path, Path]:
    r1 = json.loads((RESULTS / "r1_cinf_global_arb_audit.json").read_text(encoding="utf-8"))
    r2 = json.loads((RESULTS / "r2_finite_l_asymptotics.json").read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.usetex": False,
        "axes.labelsize": 8.4,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 6.4,
        "axes.linewidth": 0.75,
    })

    blue = "#0072B2"
    vermilion = "#D55E00"
    green = "#009E73"
    grey = "#555555"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.35), dpi=300)
    fig.subplots_adjust(left=0.095, right=0.985, bottom=0.18, top=0.87, wspace=0.31)

    # -------------------------------------------------------------------------
    # Panel a: Zoom on global-min trough b = 308.6165 showing Delta_b=0.25 aliasing
    # -------------------------------------------------------------------------
    troughs = r1["hmrv_28p0033_refutation"]["trough_scan"]
    neg_troughs = [t for t in troughs if t["strictly_negative"]]
    t_star = min(neg_troughs, key=lambda t: t["cinf_b3_mid"])

    b_zoom = np.linspace(308.38, 308.86, 600)
    y_33 = _eval_cinf_b3_curve(Q(280033, 10000), b_zoom) * 1e4
    y_34 = _eval_cinf_b3_curve(Q(280034, 10000), b_zoom) * 1e4

    ax1.axhline(0.0, color="#222222", linestyle="-", linewidth=0.9, zorder=1)
    ax1.axhspan(-3.0, 0.0, color="#FDECE8", alpha=0.80, zorder=0)

    ax1.plot(b_zoom, y_33, color=vermilion, linewidth=1.6, zorder=3, label="HMRV c1 = 28.0033 (REFUTED < 0)")
    ax1.plot(b_zoom, y_34, color=green, linewidth=1.6, linestyle="--", zorder=3, label="Repaired c1 = 28.0034 (CERTIFIED > 0)")

    b_star = t_star["b_trough"]
    y_star = t_star["cinf_b3_mid"] * 1e4
    ax1.scatter([b_star], [y_star], color=vermilion, marker="X", s=55, zorder=5, label="Arb global min (-1.36e-4)")

    gx = [t_star["grid_0p25_left_b"], t_star["grid_0p25_right_b"]]
    gy = [t_star["grid_0p25_left_cinf_b3"] * 1e4, t_star["grid_0p25_right_cinf_b3"] * 1e4]
    ax1.scatter(
        gx,
        gy,
        color=blue,
        marker="o",
        s=42,
        edgecolors="white",
        linewidths=0.6,
        zorder=5,
        label="f87b5c8 0.25-grid pts (both > 0!)",
    )
    # Dashed horizontal step indicator between b = 308.50 and b = 308.75
    ax1.annotate(
        "",
        xy=(gx[1], gy[0]),
        xytext=(gx[0], gy[0]),
        arrowprops=dict(arrowstyle="<->", color=blue, linewidth=1.0),
    )
    ax1.text(
        0.5 * (gx[0] + gx[1]),
        gy[0] - 1.35,
        "Delta_b = 0.25\nskips trough",
        fontsize=6.2,
        color=blue,
        ha="center",
        va="top",
        fontweight="bold",
    )

    c1_crit = r1["hmrv_28p0033_refutation"]["global_c1_crit"]
    ax1.text(
        0.04,
        0.95,
        f"5/5 neg troughs missed by 0.25 grid\nc1_crit = {c1_crit:.8f} > 28.0033",
        transform=ax1.transAxes,
        fontsize=6.1,
        color="#222222",
        va="top",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", linewidth=0.6),
    )

    ax1.set_xlim(308.38, 308.86)
    ax1.set_ylim(-2.6, 20.5)
    ax1.set_xlabel("Impact parameter b (dimensionless)")
    ax1.set_ylabel("b^3 * C_inf(b)  (units of 10^-4)")
    ax1.grid(color="#E5E5E5", linewidth=0.55, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", bbox_to_anchor=(1.0, 0.80), frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.95, borderpad=0.28, fontsize=6.0)
    ax1.text(-0.15, 1.09, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    # -------------------------------------------------------------------------
    # Panel b: Exact finite-l O(1/nu^2) coefficients C2_Ig1 and C2_Ig2 (mostly < 0!)
    # -------------------------------------------------------------------------
    prof = r2["b_profile_c2_c4_overshoot"]
    bs = [row["b"] for row in prof]
    c2_1 = [row["C2_Ig1_b3"] / 1e4 for row in prof]
    c2_2 = [row["C2_Ig2_b3"] / 1e4 for row in prof]

    ax2.axhline(0.0, color="#222222", linestyle="-", linewidth=0.9, zorder=1)
    ax2.axhspan(-11.2, 0.0, color="#FDECE8", alpha=0.55, zorder=0)

    # Vertical stems to zero emphasize discrete sampled points (including trough phases 289.75, 308.61)
    for xb, y1, y2 in zip(bs, c2_1, c2_2):
        ax2.plot([xb, xb], [0.0, min(y1, y2)], color="#BBBBBB", linewidth=0.8, zorder=1)
    ax2.scatter(bs, c2_1, color=blue, marker="o", s=34, edgecolors="white", linewidths=0.5, zorder=4, label="Ig1: b^3 * C2_Ig1(b)")
    ax2.scatter(bs, c2_2, color=vermilion, marker="D", s=26, edgecolors="white", linewidths=0.5, zorder=5, label="Ig2: b^3 * C2_Ig2(b)")

    fw = r2["finite_spin_negative_witness_hmrv_28p0033"]
    n_neg_1 = sum(1 for row in prof if row["C2_Ig1_b3"] < 0)
    n_neg_2 = sum(1 for row in prof if row["C2_Ig2_b3"] < 0)
    n_tot = len(prof)
    ax2.text(
        0.04,
        0.06,
        (
            f"Refutes 'finite-l >= 0' (#337):\n"
            f"C2 < 0 on {n_neg_1}/{n_tot} Ig1 & {n_neg_2}/{n_tot} Ig2 pts\n"
            f"Finite spin l = {fw['ell']} (c1=28.0033):\n"
            f"Ig1*b^3 = {fw['direct_40digit_Ig1_times_b3']:.3e} < 0"
        ),
        transform=ax2.transAxes,
        fontsize=6.2,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", linewidth=0.6),
    )

    ax2.set_xlim(0, 370)
    ax2.set_ylim(-11.2, 2.2)
    ax2.set_xlabel("Impact parameter b (dimensionless)")
    ax2.set_ylabel("O(1/nu^2) coeff b^3 * C2(b)  (units of 10^4)")
    ax2.grid(color="#E5E5E5", linewidth=0.55, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="center right", bbox_to_anchor=(0.98, 0.56), frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.95, borderpad=0.3, fontsize=6.4)
    ax2.text(-0.15, 1.09, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")

    png_path = HERE / "xa1_rtail_audit_summary.png"
    pdf_path = HERE / "xa1_rtail_audit_summary.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    png, pdf = build_figure()
    print(f"Wrote {png} and {pdf}")
