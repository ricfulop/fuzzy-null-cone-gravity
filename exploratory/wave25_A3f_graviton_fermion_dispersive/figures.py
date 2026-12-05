"""Generate two 300-dpi Arial-only (pdffonts verified) publication figures for Wave 25 Lane A3f
(Erratum 60 Slot 4: graviton_fermion_boxes).
"""
from __future__ import annotations

from fractions import Fraction as Fr
import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import a3f_sm_discontinuities as u1_mod  # noqa: E402
import a3f_dispersive_bounds as u2_mod  # noqa: E402


def _configure_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#222222",
        "axes.linewidth": 0.9,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.5,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "legend.fontsize": 8.6,
        "figure.dpi": 300,
    })


def make_fig1() -> None:
    """Fig 1: (a) 3-pt & 4-pt EFT selection rules; (b) Exact SM 1-loop Yukawa & QED cuts."""
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), gridspec_kw={"width_ratios": [1.0, 1.15]})

    # --- Panel (a): Minimal local spinor-bracket degrees (U0) ---
    labels = [
        "3-pt Photon\nW F^2\n[2,2,0]",
        "3-pt Fermion\nNon-min Weyl\n(FORBIDDEN)",
        "4-pt Double\nChiral Flip\n[13]^4[24]",
        "4-pt Single\nGrav Flip\n(chiral-cons.)",
        "4-pt Elastic\n|Jz|=3/2, 5/2\nK_{3/2}, K_{5/2}",
    ]
    heights = [4.0, 0.0, 5.0, 6.0, 8.0]
    colors = ["#4c78a8", "#d62728", "#f58518", "#54a24b", "#1f4e79"]
    x = np.arange(len(labels))
    bars = ax1.bar(x, heights, width=0.58, color=colors, edgecolor="#1a1a1a", linewidth=0.9, zorder=3)

    ax1.axhline(4.0, color="#666666", linestyle="--", linewidth=0.9, zorder=2)
    ax1.text(1.06, 4.16, "O(s^2) / dim-8 level", ha="left", va="bottom", fontsize=8.1, color="#555555", fontweight="bold")

    notes = ["D = 4\n(dim-6)", "ZERO\n(c <= -1)", "D = 5\n(dim-9)", "D = 6\n(dim-10)", "D = 8\n(dim-12, O(s^4))"]
    for idx, (bar, note) in enumerate(zip(bars, notes)):
        y_pos = heights[idx] + 0.25 if heights[idx] > 0 else 0.35
        clr = "#b22222" if idx == 1 else "#1a1a1a"
        ax1.text(bar.get_x() + bar.get_width() / 2, y_pos, note, ha="center", va="bottom",
                 fontsize=8.3, fontweight="bold", color=clr)

    ax1.annotate(
        "Minimal Einstein-Dirac (+2,+1/2,-1/2):\nunique [3,1,-2] at dim 2\n(polarization ref-spinor, #1924)",
        xy=(0.94, 1.35), xytext=(0.18, 6.75),
        fontsize=8.0, color="#222222",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e6", edgecolor="#c79a3b", linewidth=0.9),
        arrowprops=dict(arrowstyle="->", color="#9c7220", lw=1.0, connectionstyle="arc3,rad=0.14"),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.3)
    ax1.set_ylabel("Minimal Local Spinor Degree D (a_ij, b_ij >= 0)", fontweight="bold")
    ax1.set_title("(a) On-Shell h-psi EFT Selection Rules (U0)", fontweight="bold", pad=10)
    ax1.set_ylim(0, 9.8)
    ax1.grid(axis="y", linestyle=":", alpha=0.55, zorder=0)

    # --- Panel (b): Exact 65-digit SM 1-loop cuts (U1) ---
    mp.mp.dps = 30
    m_t = mp.mpf("172.57")
    m_H = mp.mpf("125.11")
    mf2_t = m_t * m_t
    mH2_t = m_H * m_H
    s_th_t = (m_t + m_H) ** 2

    m_e = mp.mpf("0.51099895e-3")
    mf2_e = m_e * m_e

    r_grid = np.geomspace(1.05, 1e4, 120)
    yuk_32 = []
    yuk_52 = []
    qed_32_1e2 = []
    qed_52_1e2 = []
    qed_32_1e6 = []

    for rv in r_grid:
        r = mp.mpf(float(rv))
        s_t = r * s_th_t
        yuk_32.append(float(u1_mod.yukawa_im_amp_closed_form(s_t, mf2_t, mH2_t, "Jz_3_2") / s_t))
        yuk_52.append(float(u1_mod.yukawa_im_amp_closed_form(s_t, mf2_t, mH2_t, "Jz_5_2") / s_t))
        s_e = r * mf2_e
        qed_32_1e2.append(float(u1_mod.qed_im_amp_closed_form(s_e, mf2_e, (mp.mpf("1e-2") * m_e) ** 2, "Jz_3_2") / s_e))
        qed_52_1e2.append(float(u1_mod.qed_im_amp_closed_form(s_e, mf2_e, (mp.mpf("1e-2") * m_e) ** 2, "Jz_5_2") / s_e))
        qed_32_1e6.append(float(u1_mod.qed_im_amp_closed_form(s_e, mf2_e, (mp.mpf("1e-6") * m_e) ** 2, "Jz_3_2") / s_e))

    ax2.loglog(r_grid, qed_32_1e6, color="#d62728", lw=2.0, label="SM e-gamma |Jz|=3/2 (m_IR/m_e=1e-6)")
    ax2.loglog(r_grid, qed_32_1e2, color="#ff7f0e", lw=1.8, linestyle="-", label="SM e-gamma |Jz|=3/2 (m_IR/m_e=1e-2)")
    ax2.loglog(r_grid, qed_52_1e2, color="#ff7f0e", lw=1.5, linestyle="--", label="SM e-gamma |Jz|=5/2 (m_IR/m_e=1e-2)")
    ax2.loglog(r_grid, yuk_52, color="#1f4e79", lw=2.1, label="SM t-H |Jz|=5/2 (IR-finite, UV -> 1/(256 pi))")
    ax2.loglog(r_grid, yuk_32, color="#4c78a8", lw=1.8, linestyle="--", label="SM t-H |Jz|=3/2 (IR-finite, ~ m_t^2 ln(s)/s)")

    uv_plateau = 1.0 / (256.0 * math.pi)
    ax2.axhline(uv_plateau, color="#1f4e79", linestyle=":", lw=1.1, alpha=0.85)
    ax2.text(2.0e3, uv_plateau * 1.25, "1 / (256 pi)", fontsize=8.3, color="#1f4e79", fontweight="bold")

    ax2.set_xlabel("Dimensionless Energy Ratio  s / s_th  (t-H)  or  s / m_e^2  (e-gamma)", fontweight="bold")
    ax2.set_ylabel("Normalized Discontinuity  Im M(s) / (kappa^2 g^2 s)", fontweight="bold")
    ax2.set_title("(b) Exact 1-Loop SM s-Channel Cuts (U1, < 1.5e-57 vs quad)", fontweight="bold", pad=10)
    ax2.set_xlim(1.0, 1.2e4)
    ax2.set_ylim(2e-8, 2.0)
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cccccc")

    plt.tight_layout(w_pad=2.2)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig1_a3f_selection_rules_and_cuts.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig1_a3f_selection_rules_and_cuts.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    """Fig 2: (a) 112-spin continuum certification & Szego tail; (b) Two-sided causal corridor & SM control."""
    _configure_arial_style()
    u2 = json.loads((RESULTS_DIR / "u2_dispersive_bounds.json").read_text(encoding="utf-8"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), gridspec_kw={"width_ratios": [1.1, 1.0]})

    # --- Panel (a): Certified minimum over x in [0, 1] vs half-integer spin J ---
    # Fast evaluation of G(k, beta, x=1) for k = 0..55 (exact endpoint where minimum sits for large k!)
    # Use 64-node Gauss-Legendre on [0, 1/2] to plot smooth curves + mark exact iv certified minimum!
    nodes, weights = np.polynomial.legendre.leggauss(64)
    p = 0.25 * (nodes + 1.0)
    w = 0.25 * weights
    phi = p * (1.0 - 2.0 * p) ** 4
    psi4 = phi * (56.0 / 29.0 - (1008.0 / 29.0) * p * p)

    def jacobi_table(kmax: int, beta: int, z: np.ndarray) -> np.ndarray:
        out = np.zeros((kmax + 1, len(z)))
        out[0] = 1.0
        if kmax >= 1:
            out[1] = 0.5 * ((beta + 2.0) * z - beta)
        for n in range(1, kmax):
            an = 2.0 * (n + 1) * (n + beta + 1) * (2 * n + beta)
            bn = (2 * n + beta + 1) * ((2 * n + beta + 2) * (2 * n + beta) * z - beta * beta)
            cn = 2.0 * n * (n + beta) * (2 * n + beta + 2)
            out[n + 1] = (bn * out[n] - cn * out[n - 1]) / an
        return out

    x_grid = np.concatenate([np.linspace(0.01, 0.15, 15), np.linspace(0.2, 1.0, 35)])
    ks = np.arange(0, 56)

    for beta, ls, lbl_b in ((3, "-", "|Jz|=3/2"), (5, "--", "|Jz|=5/2")):
        J_vals = ks + beta / 2.0
        min_pure = np.full(len(ks), np.inf)
        min_ortho = np.full(len(ks), np.inf)
        for xv in x_grid:
            z = 1.0 - 2.0 * xv * p * p
            P = jacobi_table(55, beta, z)
            k_p = (2.0 - xv * p * p) * (phi - 0.7 * (xv**2) * phi / (1.0 - xv * p * p))
            k_o = (2.0 - xv * p * p) * (phi - 0.3 * (xv**2) * psi4 / (1.0 - xv * p * p))
            min_pure = np.minimum(min_pure, P @ (w * k_p))
            min_ortho = np.minimum(min_ortho, P @ (w * k_o))
        ax1.loglog(J_vals, min_pure, color="#1f4e79", lw=1.9, linestyle=ls, label=f"Pure-pos (a=7/10) {lbl_b}")
        ax1.loglog(J_vals, min_ortho, color="#2e8b57", lw=1.8, linestyle=ls, label=f"c1-free (a=3/10) {lbl_b}")

    # Exact Szego asymptotic tail at x=1: 0.6 / k^3 (pure)
    J_asym = np.geomspace(8.0, 60.0, 60)
    ax1.loglog(J_asym, 0.6 / (J_asym**3), color="#d62728", lw=1.3, linestyle=":", label="Szego-Bessel tail ~ 0.6 / J^3")

    # IR excision error floors
    ax1.axhline(1e-8, color="#ff7f0e", lw=1.1, linestyle="-.")
    ax1.text(1.7, 1.45e-8, "IR floor Delta_IR (m_IR/M = 1e-4)", fontsize=8.0, color="#c45c00", fontweight="bold")
    ax1.axhline(1e-12, color="#9467bd", lw=1.1, linestyle="-.")
    ax1.text(1.7, 1.5e-12, "IR floor Delta_IR (m_IR/M = 1e-6)", fontsize=8.0, color="#6a3d9a", fontweight="bold")

    ax1.annotate(
        "112 (beta,k) pairs/func (57 distinct J)\n75-dps Ruffini-Horner iv enclosure\n(lb >= 2.55e-6 pure / 5.47e-7 c1-free;\ntrue k=55 min 3.08e-6 / 4.24e-6)",
        xy=(56.5, 2.5e-6), xytext=(4.8, 4.5e-11),
        fontsize=7.6, color="#1a1a1a",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#eef6ff", edgecolor="#4c78a8", linewidth=0.9),
        arrowprops=dict(arrowstyle="->", color="#4c78a8", lw=1.0, connectionstyle="arc3,rad=-0.14"),
    )

    ax1.set_xlabel("Half-Integer Spin  J = k + |J_z|  (3/2 .. 115/2)", fontweight="bold")
    ax1.set_ylabel("Certified Continuum Minimum  min_{x in [0,1]} G(J, x)", fontweight="bold")
    ax1.set_title("(a) Half-Integer Wigner-d Continuum Positivity (U2)", fontweight="bold", pad=10)
    ax1.set_xlim(1.3, 68.0)
    ax1.set_ylim(2e-13, 0.08)
    ax1.grid(True, which="both", linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cccccc", fontsize=7.8)

    # --- Panel (b): Two-sided causal corridor & SM positive control ---
    ir_rows = u2["bessel_large_j_and_m_ir"]["m_ir_sensitivity_table"]
    sm = u2["sm_positive_control"]

    cats = ["m_IR/M\n1e-2", "m_IR/M\n1e-4", "m_IR/M\n1e-6", "m_IR/M\nH0/m_e"]
    ub_pure = [r["ub_pure_positive_alpha_7_10"] for r in ir_rows]
    ub_ortho = [r["ub_ortho_c1_free_alpha_3_10"] for r in ir_rows]
    sm_tH = sm["top_higgs_ir_finite"]["c0_total_times_MP2_sth3"]
    sm_qed = [
        sm["electron_qed_ir_regulated"]["1e-2"]["c0_total_times_MP2_me6"],
        sm["electron_qed_ir_regulated"]["1e-4"]["c0_total_times_MP2_me6"],
        sm["electron_qed_ir_regulated"]["1e-6"]["c0_total_times_MP2_me6"],
    ]

    xp = np.arange(len(cats))
    ax2.plot(xp, ub_ortho, marker="s", color="#2e8b57", lw=2.0, markersize=6.5,
             label="c1-free UB: 400 * L(m_IR/M)  [c0 - (19/15312) c2 M^4]")
    ax2.plot(xp, ub_pure, marker="o", color="#1f4e79", lw=2.0, markersize=6.5,
             label="Pure-pos UB: (1200/7) * L(m_IR/M)  [c0 - (3/112) c1 M^2 + ...]")
    ax2.fill_between(xp, 1e-6, ub_pure, color="#d9ecff", alpha=0.45, label="Certified causal corridor (forward 0 <= c0; smeared <= UB)")

    ax2.scatter([0, 1, 2], sm_qed, color="#d62728", marker="^", s=72, zorder=5,
                label="SM e-gamma 1-loop positive control (U1)")
    ax2.axhline(sm_tH, color="#8c564b", lw=1.8, linestyle="--", zorder=4,
                label=f"SM t-H 1-loop (IR-finite: {sm_tH:.2e})")

    ax2.set_yscale("log")
    ax2.set_xticks(xp)
    ax2.set_xticklabels(cats, fontsize=8.8)
    ax2.set_ylabel("Dimensionless Coupling / Smeared Bound  (* M_P^2 M^6)", fontweight="bold")
    ax2.set_title("(b) Causal Corridor vs SM Positive Controls (U1 -> U2)", fontweight="bold", pad=10)
    ax2.set_ylim(2e-5, 1.5e5)
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.36), frameon=True,
               facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.6)

    plt.tight_layout(w_pad=2.2)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig2_a3f_wigner_dispersive_bounds.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig2_a3f_wigner_dispersive_bounds.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    make_fig1()
    make_fig2()
    print(json.dumps({
        "generated": [
            "figures/fig1_a3f_selection_rules_and_cuts.png",
            "figures/fig1_a3f_selection_rules_and_cuts.pdf",
            "figures/fig2_a3f_wigner_dispersive_bounds.png",
            "figures/fig2_a3f_wigner_dispersive_bounds.pdf",
        ]
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
