"""Generate 300-dpi Arial-only PNG+PDF audit summary figure for X-E Track E Triad."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "xe_trackE_triad_audit_summary.png"
PDF_PATH = FIG_DIR / "xe_trackE_triad_audit_summary.pdf"


def generate_figures() -> dict[str, str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((ROOT / "p1_thermal_audit.json").read_text(encoding="utf-8"))
    p2 = json.loads((ROOT / "p2_proton_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((ROOT / "p3_kk_envelope_audit.json").read_text(encoding="utf-8"))

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 10.5,
        }
    )

    fig, axes = plt.subplots(1, 3, figsize=(16.6, 5.0), dpi=300)
    fig.subplots_adjust(left=0.052, right=0.985, top=0.83, bottom=0.14, wspace=0.44)

    # --- Panel A: T1 Thermal Axiverse finite-T entropy sensitivity ---
    ax = axes[0]
    g_grid = np.linspace(92.0, 110.0, 300)
    d1_grid = (4.0 / 7.0) * (10.75 / g_grid) ** (4.0 / 3.0)
    g_crit = p1["finite_t_sensitivity"]["g_s_critical_for_6_scalars_at_0p17"]

    ax.axvspan(92.0, g_crit, color="#fde8e8", alpha=0.55, zorder=0)
    ax.plot(g_grid, 7.0 * d1_grid, color="#b91c1c", lw=2.0, label="n = 7 (undiluted)")
    ax.plot(g_grid, 6.0 * d1_grid, color="#1d4ed8", lw=2.2, label="n = 6 (undiluted)")
    ax.plot(g_grid, 5.0 * d1_grid, color="#0f766e", lw=1.8, linestyle="--", label="n = 5 (undiluted)")
    ax.plot(g_grid, 7.0 * (4.0 / 7.0) * (10.75 / (2.0 * g_grid)) ** (4.0 / 3.0),
            color="#6b7280", lw=1.6, linestyle=":", label="n = 7 (2x diluted)")

    ax.axhline(0.17, color="#111827", lw=1.4, linestyle="-", label="ACT P-ACT-LB (0.17)")
    ax.axhline(0.14, color="#d97706", lw=1.2, linestyle="-.", label="ACT P-ACT (0.14)")
    ax.axvline(g_crit, color="#991b1b", lw=1.1, linestyle="--")
    ax.axvline(106.75, color="#374151", lw=1.1, linestyle=":")

    ax.scatter([101.5, 106.75],
               [p1["finite_t_sensitivity"]["n6_at_g101p5_EW_crossover"],
                p1["finite_t_sensitivity"]["n6_at_ideal_106p75"]],
               color=["#dc2626", "#1d4ed8"], s=36, zorder=5)
    ax.text(92.4, 0.243, f"n = 6 flips > 0.17\nfor g_*s < {g_crit:.2f}",
            fontsize=8.2, color="#7f1d1d", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#fca5a5", alpha=0.92))
    ax.text(106.95, 0.048, "SM plateau\n106.75", fontsize=7.8, color="#374151")

    ax.set_xlim(92.0, 110.0)
    ax.set_ylim(0.03, 0.285)
    ax.set_xlabel("Decoupling bath entropy g_*s(T_d)")
    ax.set_ylabel("Delta N_eff (free-streaming real scalars)")
    ax.set_title("A. T1 Thermal Axiverse: EW-Crossover Flip", fontweight="bold", pad=8)
    ax.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.94, ncol=1)
    ax.grid(True, alpha=0.25, linewidth=0.6)

    # --- Panel B: T2 Proton Decay E1b DUNE Channel-Swap Audit ---
    ax = axes[1]
    ctrl = p2["dune_channel_swap_audit"]["live_handoff_control_misclassified"]["interval_years"]
    y_pos = [4, 3, 2, 1, 0]
    labels = [
        "Hyper-K 10y\np -> nu K+ (90% CL)",
        "True DUNE 400 kt*yr\np -> K+ nu (90% CL)",
        "Swapped in E1b:\np -> e+ pi0 (no CL)",
        "E1b frozen control\n[6.1e33, 1.0e34] yr",
        "Super-K 260 kt*yr\np -> nu K+ (90% CL)",
    ]

    ax.axvspan(ctrl[0] / 1e34, ctrl[1] / 1e34, color="#dbeafe", alpha=0.7, zorder=0)
    # Points / intervals in units of 10^34 yr
    ax.scatter([3.2], [4], color="#047857", s=70, zorder=4)
    ax.text(3.2, 4.22, "3.20 (VERIFIED)", ha="center", fontsize=8.0, color="#065f46", fontweight="bold")

    ax.scatter([1.3], [3], color="#15803d", s=75, marker="D", zorder=4)
    ax.axvline(1.3, color="#15803d", lw=1.2, linestyle="--", alpha=0.8)
    ax.text(1.42, 3.0, "1.30 (Sec. 6.1.2)\nControl is BELOW", va="center", fontsize=8.0, color="#166534", fontweight="bold")

    ax.plot([0.87, 1.10], [2, 2], color="#dc2626", lw=6.0, solid_capstyle="butt", zorder=4)
    ax.text(1.42, 2.0, "[0.87, 1.10] WRONG\nCHANNEL (Sec. 6.1.3)", va="center", fontsize=8.0, color="#991b1b", fontweight="bold")

    ax.plot([ctrl[0] / 1e34, ctrl[1] / 1e34], [1, 1], color="#1d4ed8", lw=6.0, solid_capstyle="butt", zorder=4)
    ax.text(1.42, 1.0, "[0.61, 1.00]\nFlipped by swap!", va="center", fontsize=8.0, color="#1e3a8a", fontweight="bold")

    ax.scatter([0.59], [0], color="#374151", s=70, zorder=4)
    ax.text(1.42, 0.0, "0.59 (VERIFIED)", va="center", fontsize=8.0, color="#1f2937", fontweight="bold")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlim(0.35, 3.85)
    ax.set_ylim(-0.6, 4.75)
    ax.set_xlabel("Partial lifetime tau/B (10^34 years)")
    ax.set_title("B. T2 Proton E1b: DUNE Channel Swap", fontweight="bold", pad=8)
    ax.grid(True, axis="x", alpha=0.25, linewidth=0.6)

    # --- Panel C: T3 KK Two-Shell Envelope Lee Table 11.4 One-Sided Ratio ---
    ax = axes[2]
    rows = p3["marginal_consistency_diagnosis"]["rows"]
    x_labels = [f"{r['range_um']} um" for r in rows]
    ratios = [r["drop_over_gauss_ratio"] for r in rows]
    x_idx = np.arange(len(rows))

    # Rounding-guard upper envelope on ratio = (1+0.005)^2/(1-0.005)^2 + 0.01/norm_sq
    guard_up = [((1.005 / 0.995) ** 2) + (0.01 / r["common_gaussian_drop"]) for r in rows]

    bars = ax.bar(x_idx, ratios, width=0.58, color="#2563eb", edgecolor="#1e3a8a", linewidth=0.8, zorder=3,
                  label="Tabulated / Gaussian drop")
    ax.plot(x_idx, guard_up, color="#dc2626", marker="s", markersize=4.5, lw=1.4, linestyle="--", zorder=4,
            label="Rounding-guard ceiling")
    ax.axhline(1.0, color="#111827", lw=1.2, linestyle="-", label="Exact Gaussian identity (1.0)")

    for bar, val in zip(bars, ratios):
        ax.text(bar.get_x() + bar.get_width() / 2.0, val + 0.004, f"{val:.3f}",
                ha="center", va="bottom", fontsize=7.8, color="#1e3a8a", fontweight="bold")

    pairs_info = p3["envelope_verification"]["pairs"]
    note_lines = [
        "6/6 strictly > 1 (p = 0.03125)",
        "Birge-deflated lower dchi2:",
        f"32 um: {pairs_info[0]['independent_lower']:.2f} -> {pairs_info[0]['birge_deflated_lower']:.2f}",
        f"40 um: {pairs_info[1]['independent_lower']:.2f} -> {pairs_info[1]['birge_deflated_lower']:.2f}",
        f"50 um: {pairs_info[2]['independent_lower']:.2f} -> {pairs_info[2]['birge_deflated_lower']:.2f}",
    ]
    ax.text(0.03, 0.96, "\n".join(note_lines), transform=ax.transAxes, va="top", ha="left",
            fontsize=7.6, color="#111827",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax.set_xticks(x_idx)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    ax.set_ylim(0.96, 1.22)
    ax.set_xlabel("Lee (2020) Table 11.4 Yukawa range")
    ax.set_ylabel("Ratio: (chi2_null - chi2_min) / (alpha / sigma)^2")
    ax.set_title("C. T3 KK Envelope: 6/6 One-Sided Excess", fontweight="bold", pad=8)
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, framealpha=0.94)
    ax.grid(True, axis="y", alpha=0.25, linewidth=0.6)

    fig.suptitle(
        "Wave 25 X-E Track E Triad Cross-Family Audit (T1 Thermal Axiverse, T2 Proton E1b/E1a, T3 KK Envelope)",
        fontsize=12.0,
        fontweight="bold",
        y=0.955,
    )

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)
    return {"png": str(PNG_PATH), "pdf": str(PDF_PATH)}


if __name__ == "__main__":
    out = generate_figures()
    print(f"Generated {out['png']} and {out['pdf']}")
