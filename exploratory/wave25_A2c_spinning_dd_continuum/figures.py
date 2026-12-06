"""Generate publication-grade 300-dpi PNG and Arial-only PDF figures for Wave 25 Lane A2c."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

# Strict Arial-only publication styling (zero non-Arial glyphs, zero Unicode minus)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.default": "regular",
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
})

# Colorblind-safe Okabe-Ito palette
COLORS = {
    "gamma_gamma_F4": "#0072B2",  # blue
    "h_gamma_WF2": "#D55E00",     # vermilion
    "h_h_B2_R3": "#009E73",       # bluish green
    "mutated": "#CC79A7",         # reddish purple
    "tail": "#E69F00",            # orange
}
LABELS = {
    "gamma_gamma_F4": "4-photon F^4 (S=2, Y0=85, q/2k=8/5)",
    "h_gamma_WF2": "Mixed h-gamma W F^2 (S=3, Y0=110, q/2k=1)",
    "h_h_B2_R3": "4-graviton B2 R^3 (S=4, Y0=110, q/2k=1)",
}
SHORT_LABELS = {
    "gamma_gamma_F4": "gamma-gamma F^4 (S=2)",
    "h_gamma_WF2": "h-gamma W F^2 (S=3)",
    "h_h_B2_R3": "h-h B2 R^3 (S=4)",
}


def _eval_1d_blaschke_curve(Y0: float, q_ratio: float, S: int, b_vals: np.ndarray) -> np.ndarray:
    """Evaluate exact 1D large-s_parallel cubic-cusp Blaschke kernel h_S(b) on fine grid."""
    k_min = 3.0 * math.pi / Y0
    q_max = 2.0 * k_min * q_ratio
    u = np.linspace(0.0, 1.0, 1025)
    q = q_max * u
    w = (1.0 - u) ** 3
    # Trapezoidal weights (smoothly accurate to <1e-7 for visualization; certification uses 80-bit Arb)
    tw = np.ones_like(u)
    tw[0] = 0.5
    tw[-1] = 0.5
    du = 1.0 / (len(u) - 1)
    # Blaschke factor ((2k + i q)/(2k - i q))^S matching M3 e^{-i s alpha} sign convention
    z = (2.0 * k_min + 1j * q) / (2.0 * k_min - 1j * q)
    zS = z ** S
    # h_S(b) = (1 / q_max) * 2 Re int_0^{q_max} (1 - q/q_max)^3 * z^S * e^{i b q} dq
    #        = 2 Re int_0^1 (1 - u)^3 * z^S * e^{i (b q_max) u} du
    phase = np.exp(1j * np.outer(b_vals, q))
    integrand = phase * (w * zS)[None, :]
    return 2.0 * np.real(integrand @ tw) * du


def make_fig1(results: dict[str, Any]) -> None:
    """Figure 1: M2 80-bit Arb 1D Blaschke positivity + M3 Region I uniform Gershgorin onset."""
    m2 = results["stages"]["M2_HARDENED_1D_BLASCHKE_IV"]["channels"]
    m3 = results["stages"]["M3_UNIFORM_4X4_CONTINUUM_CERT"]["channels"]
    overthresh = results["stages"]["M3_UNIFORM_4X4_CONTINUUM_CERT"]["overthreshold_counterexample_audit"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), dpi=300)

    # Panel A: 1D Blaschke kernels h_S(b) + over-threshold negative mutation
    b_grid = np.linspace(-60.0, 60.0, 601)
    specs = [
        ("gamma_gamma_F4", 85.0, 1.6, 2),
        ("h_gamma_WF2", 110.0, 1.0, 3),
        ("h_h_B2_R3", 110.0, 1.0, 4),
    ]
    for ch, Y0, qr, S in specs:
        hv = _eval_1d_blaschke_curve(Y0, qr, S, b_grid)
        ax1.plot(b_grid, hv, color=COLORS[ch], lw=1.8, label=SHORT_LABELS[ch])

    # Over-threshold physics mutation: h_h_B2_R3 (S=4) pushed to q/(2k) = 2/1
    hv_mut = _eval_1d_blaschke_curve(110.0, 2.0, 4, b_grid)
    ax1.plot(
        b_grid,
        hv_mut,
        color=COLORS["mutated"],
        lw=1.4,
        ls="--",
        label="Mutation: h-h S=4 at q/2k=2 (FAILS)",
    )
    ax1.axhline(0.0, color="#333333", lw=0.9, ls=":")
    ax1.set_xlim(-60, 60)
    ax1.set_ylim(-0.08, 0.72)
    ax1.set_xlabel("Rescaled angular momentum  b = 2 m / sqrt(s_parallel)")
    ax1.set_ylabel("1D large-s Blaschke kernel  h_S(b)")
    ax1.set_title("A. M2 Pure 80-bit Arb 1D Positivity & Physics Sensitivity")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95)

    # Annotate certified compact lower bounds cleanly
    note_a = (
        "80-bit Arb certified all b in R:\n"
        f"  F^4 (S=2): b_cert={m2['gamma_gamma_F4']['b_cert_integer']}, min >= {m2['gamma_gamma_F4']['certified_compact_lower_bound']:.4f}\n"
        f"  W F^2 (S=3): b_cert={m2['h_gamma_WF2']['b_cert_integer']}, min >= {m2['h_gamma_WF2']['certified_compact_lower_bound']:.4f}\n"
        f"  B2 R^3 (S=4): b_cert={m2['h_h_B2_R3']['b_cert_integer']}, min >= {m2['h_h_B2_R3']['certified_compact_lower_bound']:.4f}\n"
        f"Mutation (b={overthresh['witness_b']}): Hhat_00 <= {overthresh['witness_Hhat_pp_00_upper']:.2e}"
    )
    ax1.text(
        0.025,
        0.97,
        note_a,
        transform=ax1.transAxes,
        va="top",
        ha="left",
        fontsize=7.4,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8F9FA", "edgecolor": "#BBBBBB", "lw": 0.7},
    )

    # Panel B: Region I uniform all-sigma Gershgorin threshold & diagonal lead vs right-endpoint C4
    chs = ["gamma_gamma_F4", "h_gamma_WF2", "h_h_B2_R3"]
    x_pos = np.arange(len(chs))
    w_bar = 0.34
    b_m2 = [m2[c]["b_cert_integer"] for c in chs]
    b_m3 = [m3[c]["region1_uniform_all_sigma_b_dom"] for c in chs]

    bars1 = ax2.bar(x_pos - w_bar / 2, b_m2, w_bar, color="#56B4E9", edgecolor="#222222", lw=0.7, label="M2 1D tail onset b_cert")
    bars2 = ax2.bar(x_pos + w_bar / 2, b_m3, w_bar, color="#E69F00", edgecolor="#222222", lw=0.7, label="M3 4x4 uniform all-sigma b_dom")
    for bar in bars1:
        h = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2, h + 11, f"{int(h)}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for bar in bars2:
        h = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2, h + 11, f"{int(h)}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(["gamma-gamma\nF^4 (S=2)", "h-gamma\nW F^2 (S=3)", "h-h\nB2 R^3 (S=4)"])
    ax2.set_ylim(0, 720)
    ax2.set_ylabel("Certified tail onset threshold  |b|")
    ax2.set_title("B. Certified Asymptotic Tail Thresholds (M2 1D vs M3 4x4)")
    ax2.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95)

    note_b = (
        "M3 Region I (all sigma in [0,1]):\n"
        "  Diag 1/b^2 cusp dominates 3x O(1/b^4)\n"
        "  off-diag (d > 0) + 2|G'''(x_max-)|.\n"
        f"  Max 2|G'''|: {m3['gamma_gamma_F4']['region1_max_right_endpoint_c4_term']:.0f} / "
        f"{m3['h_gamma_WF2']['region1_max_right_endpoint_c4_term']:.0f} / "
        f"{m3['h_h_B2_R3']['region1_max_right_endpoint_c4_term']:.0f}"
    )
    ax2.text(
        0.025,
        0.79,
        note_b,
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=7.4,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8F9FA", "edgecolor": "#BBBBBB", "lw": 0.7},
    )

    fig.tight_layout(pad=1.3)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig1_a2c_1d_arb_and_region1_tail.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_a2c_1d_arb_and_region1_tail.pdf")
    plt.close(fig)


def make_fig2(results: dict[str, Any]) -> None:
    """Figure 2: M3 2D continuum compactification cover & Filon-Hermite L1 Peano verification."""
    m3_stage = results["stages"]["M3_UNIFORM_4X4_CONTINUUM_CERT"]
    m3 = m3_stage["channels"]
    filon = m3_stage["filon_vs_simpson_audit"]
    m4 = results["stages"]["M4_CONTINUUM_SYNTHESIS"]["channels"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), dpi=300)

    # Panel A: Compactified 2D continuum domain (sigma = 1/s_parallel in [0,1], b in [-600, 600])
    # Draw Region I exterior and Region II certified rectangles for each channel
    ax1.axhspan(555, 640, color="#EFEFEF", alpha=0.9)
    ax1.axhspan(-640, -555, color="#EFEFEF", alpha=0.9)

    for idx, ch in enumerate(["h_h_B2_R3", "h_gamma_WF2", "gamma_gamma_F4"]):
        bdom = m3[ch]["region1_uniform_all_sigma_b_dom"]
        alpha_val = [0.22, 0.28, 0.35][idx]
        ax1.fill_between([0.0, 1.0], -bdom, bdom, color=COLORS[ch], alpha=alpha_val, label=f"{SHORT_LABELS[ch]}: |b|<={bdom} ({m3[ch]['region2_2d_boxes_certified']:,} boxes)")
        ax1.axhline(bdom, color=COLORS[ch], lw=1.3, ls="--")
        ax1.axhline(-bdom, color=COLORS[ch], lw=1.3, ls="--")

    # Show the 9 exact sigma-slice grid lines (sigma = k/8, k = 0..8)
    for k in range(9):
        ax1.axvline(k / 8.0, color="#444444", lw=0.65, alpha=0.45)

    ax1.text(0.5, 598, "Region I (|b| >= b_dom): Uniform All-sigma Gershgorin Tail", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#333333")
    ax1.text(0.5, -598, "Region I (|b| >= b_dom): Uniform All-sigma Gershgorin Tail", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#333333")
    ax1.text(
        0.5,
        0.0,
        "Region II: 9 sigma-slices (s_d = 0)\nConvex-Cone 2D Bilinear + Filon-Hermite (1/192)\nALL s_parallel in [1, inf), ALL m in Z CERTIFIED",
        ha="center",
        va="center",
        fontsize=8.1,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "#FFFFFF", "edgecolor": "#333333", "lw": 0.9, "alpha": 0.95},
    )

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-640, 640)
    ax1.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_xticklabels(["0\n(s=inf)", "0.25\n(s=4)", "0.50\n(s=2)", "0.75\n(s=4/3)", "1.0\n(s=1)"])
    ax1.set_xlabel("Compactified energy coordinate  sigma = 1 / s_parallel")
    ax1.set_ylabel("Rescaled angular momentum  b = 2 m / sqrt(s_parallel)")
    ax1.set_title("A. Zero-Gap 2D Continuum Cover of [1, inf) x Z (80-bit Arb)")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 0.14), frameon=True, framealpha=0.94, fontsize=7.5)

    # Panel B: Filon-Hermite vs 1024-panel Arb Simpson audit ratios + promoted B2 channel bounds
    checks = filon["checks"]
    y_idx = np.arange(len(checks))
    ratios = [c["ratio_diff_over_bound"] for c in checks]
    bar_colors = [COLORS[c["channel"]] for c in checks]
    y_labels = [
        f"{c['channel'].split('_')[0]}-{c['channel'].split('_')[1]} ({c['entry'][0]},{c['entry'][1]}) sig={c['sigma']:.2g}, b={c['b']:.3g}"
        for c in checks
    ]

    ax2.barh(y_idx, ratios, color=bar_colors, edgecolor="#222222", lw=0.6, height=0.68)
    ax2.axvline(1.0, color="#CC0000", lw=1.2, ls="--", label="Certified L1 Peano bound (ratio = 1.0)")
    ax2.axvline(0.25, color="#555555", lw=0.9, ls=":", label="Gate audit ceiling (ratio = 0.25)")
    ax2.set_yticks(y_idx)
    ax2.set_yticklabels(y_labels, fontsize=7.3)
    ax2.invert_yaxis()
    ax2.set_xlim(0.0, 1.08)
    ax2.set_xlabel("Observed |Filon - Simpson1024| / Certified L1 Peano Error (1/192)")
    ax2.set_title("B. Independent Quadrature Audit (12/12 Within Bound)")
    ax2.grid(True, axis="x", alpha=0.25, lw=0.6)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)

    note_r = (
        "Promoted B2 Bounds (B4 R^4 g0 SEPARATE):\n"
        f"  F^4:    <= {m4['gamma_gamma_F4']['abs_coeff_over_8pi_GN_Lambda2']:.2f}  (eff_log={m4['gamma_gamma_F4']['eff_log_exact_ode_green']:.4f})\n"
        f"  W F^2:  <= {m4['h_gamma_WF2']['abs_coeff_over_8pi_GN_Lambda2']:.2f}  (eff_log={m4['h_gamma_WF2']['eff_log_exact_ode_green']:.4f})\n"
        f"  B2 R^3: <= {m4['h_h_B2_R3']['abs_coeff_over_8pi_GN_Lambda2']:.2f}  (eff_log={m4['h_h_B2_R3']['eff_log_exact_ode_green']:.4f})\n"
        "  c5_sign_upgrade_ready = FALSE"
    )
    ax2.text(
        0.97,
        0.54,
        note_r,
        transform=ax2.transAxes,
        va="top",
        ha="right",
        fontsize=7.3,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8F9FA", "edgecolor": "#BBBBBB", "lw": 0.7},
    )

    fig.tight_layout(pad=1.3)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig2_a2c_region2_2d_continuum_cover.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_a2c_region2_2d_continuum_cover.pdf")
    plt.close(fig)


def main() -> None:
    results = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))
    make_fig1(results)
    make_fig2(results)
    print("Generated fig1 and fig2 (300-dpi PNG + Arial-only PDF).", flush=True)


if __name__ == "__main__":
    main()
