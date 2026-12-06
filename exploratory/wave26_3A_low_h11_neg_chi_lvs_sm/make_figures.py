"""Task 6A: Publication-Quality 300-DPI Arial-Only Figures (Wave 26 Track W26-3A).

Generates two 2-panel figures in both 300-DPI PNG and vector PDF formats:
1. figures/fig1_low_h11_ks_landscape_and_stretch.{png,pdf}
   - Panel A: Kreuzer-Skarke low-h^{1,1} (2..6) global max |chi| ceiling vs dP_n
     single-curve worldsheet-instanton stretch thresholds.
   - Panel B: Same-CY3 D3 tadpole L_cov vs |chi_hat| anti-correlation across all 5
     multi-involution CY3 families against the GHSV backreacted anti-D3 wall.
2. figures/fig2_hessian_sm_obstruction_and_link4.{png,pdf}
   - Panel A: 18-model x 5-gate joint same-CY3 audit matrix showing the empty
     intersection (8 controlled AdS, 1 standalone SM, 0 controlled dS, 0 joint).
   - Panel B: Day-0 Link 4 dark radiation Delta N_eff(Z) curves (1208.3562) vs
     the frozen Wave 25 95% CL bound Delta N_eff < 0.17.

Typography hygiene:
- Strictly Arial sans-serif, zero raw '$' mathtext strings, clean Unicode symbols.
- Colorblind-safe Okabe-Ito palette.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

from verdict import strict_json_loads

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIGURES_DIR = HERE / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_DARK = "#222222"
OI_GRAY = "#7A7A7A"
OI_LIGHT = "#F2F4F7"


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#444444",
            "axes.linewidth": 0.9,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.8,
            "figure.titlesize": 13.0,
            "figure.titleweight": "bold",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 300,
        }
    )


def make_fig1(t1: dict[str, Any], t2: dict[str, Any]) -> None:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(13.8, 6.0), constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.16, hspace=0.08, wspace=0.08)

    # ---- Panel A: KS low-h11 max |chi| vs dP_n stretch floors ----
    ks_by_h11 = t1["ks_low_h11_census"]["by_h11"]
    h11_vals = [2, 3, 4, 5, 6]
    max_abs_chi = [-int(ks_by_h11[str(h)]["min_chi"]) for h in h11_vals]
    pair_counts = [int(ks_by_h11[str(h)]["total_hodge_pairs"]) for h in h11_vals]

    ax_a.bar(
        h11_vals,
        max_abs_chi,
        width=0.56,
        color=OI_SKY,
        edgecolor=OI_BLUE,
        linewidth=1.2,
        zorder=3,
        label="KS max |χ| (all 473.8M reflexive 4-polytopes)",
    )
    for x_v, y_v, n_p in zip(h11_vals, max_abs_chi, pair_counts):
        if x_v == 2:
            # Place inside top of bar so it never collides with the dP5 dashed line at 550.3
            ax_a.text(
                x_v,
                y_v - 14,
                f"{y_v}\n({n_p} pairs)",
                ha="center",
                va="top",
                fontsize=8.4,
                color="white",
                fontweight="bold",
                zorder=5,
            )
        else:
            ax_a.text(
                x_v,
                y_v + 8,
                f"{y_v}\n({n_p} pairs)",
                ha="center",
                va="bottom",
                fontsize=8.3,
                color=OI_DARK,
                fontweight="bold",
                zorder=5,
            )

    dp_th = t1["dp_curve_stretch_thresholds_N1"]
    dp5_floor = float(dp_th["dP_5"]["abs_chi_hat_min_for_curve_vol_gt_1_N1"])
    dp6_floor = float(dp_th["dP_6"]["abs_chi_hat_min_for_curve_vol_gt_1_N1"])
    dp7_floor = float(dp_th["dP_7"]["abs_chi_hat_min_for_curve_vol_gt_1_N1"])
    dp8_floor = float(dp_th["dP_8"]["abs_chi_hat_min_for_curve_vol_gt_1_N1"])
    dp0_floor = float(dp_th["dP_0"]["abs_chi_hat_min_for_curve_vol_gt_1_N1"])

    ax_a.axhspan(dp5_floor, 670, color=OI_VERMILION, alpha=0.11, zorder=1)
    ax_a.axhline(dp5_floor, color=OI_VERMILION, linestyle="--", linewidth=1.6, zorder=4)
    ax_a.text(
        6.42,
        dp5_floor + 14,
        f"dP5..dP1 floor ≥ {dp5_floor:.1f} (0 KS hits for h¹¹ ≤ 6)",
        ha="right",
        va="bottom",
        fontsize=8.5,
        color=OI_VERMILION,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": OI_VERMILION, "alpha": 0.90, "lw": 0.7},
        zorder=6,
    )

    for floor_y, lbl, col in (
        (dp6_floor, f"dP6 (κ = 3): {dp6_floor:.1f}", OI_ORANGE),
        (dp7_floor, f"dP7 (κ = 2): {dp7_floor:.1f}", OI_PURPLE),
        (dp8_floor, f"dP8 (κ = 1): {dp8_floor:.1f}", OI_GRAY),
        (dp0_floor, f"dP0 = P² (κ = 9): {dp0_floor:.1f}", OI_GREEN),
    ):
        ax_a.axhline(floor_y, color=col, linestyle=":", linewidth=1.35, zorder=4)
        ax_a.text(
            6.40,
            floor_y + 7,
            lbl,
            ha="right",
            va="bottom",
            fontsize=8.0,
            color=col,
            fontweight="bold",
            bbox={"boxstyle": "round,pad=0.14", "fc": "white", "ec": "none", "alpha": 0.88},
            zorder=6,
        )

    # Highlight key literature benchmarks at their actual |chi_hat|
    t2_by_id = {m["model_id"]: m for m in t2["models"]}
    markers = [
        ("CKMQV12_AppA_4_214", 4.0, OI_GREEN, "o", "CKMQV12 App.A\n(|χ_hat| = 420, dP0)", (-0.82, -52)),
        ("CGLP24_4_110_antiD3", 4.0, OI_PURPLE, "s", "CGLP24\n(|χ_hat| = 192, dP7)", (-0.85, 22)),
        ("CKMQV21_4_52_ModelI", 4.0, OI_VERMILION, "D", "CKMQV21 SM\n(|χ_hat| = 56, 2×dP5)", (-0.85, 26)),
    ]
    for mid, x_m, col, mk, txt, offset in markers:
        y_m = abs(float(t2_by_id[mid]["chi_hat"]))
        ax_a.scatter([x_m], [y_m], s=58, color=col, edgecolor="white", linewidth=1.0, marker=mk, zorder=6)
        ax_a.annotate(
            txt,
            xy=(x_m, y_m),
            xytext=(x_m + offset[0], y_m + offset[1]),
            fontsize=7.8,
            color=OI_DARK,
            fontweight="bold",
            ha="center",
            arrowprops={"arrowstyle": "->", "color": col, "lw": 1.0},
            bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": col, "alpha": 0.92, "lw": 0.8},
            zorder=7,
        )

    ax_a.set_xlim(1.45, 6.5)
    ax_a.set_ylim(0, 650)
    ax_a.set_xticks(h11_vals)
    ax_a.set_xlabel("Hodge number h¹¹")
    ax_a.set_ylabel("|χ| or orientifold-shifted |χ_hat|")
    ax_a.set_title("A. KS Low-h¹¹ Ceiling vs dPn Curve-Stretch Floors (N_small = 1)")
    ax_a.grid(axis="y", linestyle="-", alpha=0.22, zorder=0)

    # ---- Panel B: Same-CY3 Tadpole L_cov vs |chi_hat| anti-correlation ----
    t1_by_id = {m["model_id"]: m for m in t1["models"]}
    # Plot all 17 LVS-capable models colored by curve-stretch pass/fail
    for m1 in t1["models"]:
        mid = m1["model_id"]
        m2 = t2_by_id[mid]
        if not m2.get("lvs_exists"):
            continue
        inv = m1["involution"]
        L_cov = float(eval(inv["l_tadpole_local_so8_cover"])) if "/" in str(inv["l_tadpole_local_so8_cover"]) else float(inv["l_tadpole_local_so8_cover"])
        abs_chi_h = abs(float(m2["chi_hat"]))
        passed = bool(m2.get("resolved_curve_stretch_pass"))
        ax_b.scatter(
            [L_cov],
            [abs_chi_h],
            s=64 if passed else 48,
            color=OI_GREEN if passed else OI_VERMILION,
            marker="o" if passed else "X",
            edgecolor="white",
            linewidth=0.8,
            zorder=5,
        )

    # Draw arrows for the 5 multi-involution same-CY3 pairs
    pairs = [
        ("P4_11169_O7_small", "P4_11169_O7_big", "P4[1,1,1,6,9]", OI_BLUE, (148, 325)),
        ("KS_6_248_p0_O7_small", "KS_6_248_p0_O7_big", "KS (6,248)", OI_PURPLE, (142, 232)),
        ("CKMQV12_AppA_4_214", "CGMPQV17_4_214", "(4,214)", OI_ORANGE, (92, 165)),
        ("KS_3_243_p2_O7_small", "KS_3_243_p2_O7_mid", "KS (3,243)", OI_SKY, (68, 438)),
        ("CCDGMS17_AppA_4_106_O7_x7", "CMV11_4_106_O7_x8", "(4,106)", OI_GRAY, (66, 98)),
    ]
    for id_lo, id_hi, lbl, col, txt_pos in pairs:
        L1 = float(t1_by_id[id_lo]["involution"]["l_tadpole_local_so8_cover"])
        C1 = abs(float(t2_by_id[id_lo]["chi_hat"]))
        L2 = float(t1_by_id[id_hi]["involution"]["l_tadpole_local_so8_cover"])
        C2 = abs(float(t2_by_id[id_hi]["chi_hat"]))
        ax_b.annotate(
            "",
            xy=(L2, C2),
            xytext=(L1, C1),
            arrowprops={"arrowstyle": "-|>", "color": col, "lw": 1.6, "alpha": 0.85, "shrinkA": 6, "shrinkB": 6},
            zorder=4,
        )
        ax_b.text(
            txt_pos[0],
            txt_pos[1],
            lbl,
            fontsize=8.3,
            color=col,
            fontweight="bold",
            ha="center",
            bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": col, "alpha": 0.88, "lw": 0.7},
            zorder=6,
        )

    # GHSV backreacted anti-D3 tadpole wall
    ax_b.axvspan(167.84, 305, color=OI_VERMILION, alpha=0.10, zorder=1)
    ax_b.axvline(167.84, color=OI_VERMILION, linestyle="--", linewidth=1.6, zorder=4)
    ax_b.text(
        173,
        472,
        "GHSV backreacted anti-D3\ntadpole floor (L_cov ≥ 167.8)",
        ha="left",
        va="top",
        fontsize=8.4,
        color=OI_VERMILION,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.20", "fc": "white", "ec": OI_VERMILION, "alpha": 0.92, "lw": 0.7},
        zorder=6,
    )

    # Max L_cov of resolved-curve-stretch models (138)
    ax_b.axvline(138.0, color=OI_GREEN, linestyle=":", linewidth=1.3, zorder=3)
    ax_b.text(
        134,
        558,
        "Max L_cov of\nstretch-pass = 138",
        ha="right",
        va="top",
        fontsize=8.0,
        color=OI_GREEN,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.14", "fc": "white", "ec": "none", "alpha": 0.85},
        zorder=6,
    )

    h_pass = plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=OI_GREEN, markersize=8, label="Clears resolved curve stretch (8 models)")
    h_fail = plt.Line2D([0], [0], marker="X", color="w", markerfacecolor=OI_VERMILION, markersize=8, label="Fails curve stretch (9 LVS models)")
    ax_b.legend(handles=[h_pass, h_fail], loc="upper right", frameon=True, framealpha=0.95)

    ax_b.set_xlim(0, 298)
    ax_b.set_ylim(0, 585)
    ax_b.set_xlabel("Covering-space D3 tadpole L_cov (local SO(8) limit)")
    ax_b.set_ylabel("Orientifold-shifted |χ_hat| = |χ + 2 ∫ O7³|")
    ax_b.set_title("B. Same-CY3 Tadpole vs |χ_hat| Anti-Correlation & GHSV Wall", pad=10)
    ax_b.grid(True, linestyle="-", alpha=0.22, zorder=0)

    ax_a.set_title("A. KS Low-h¹¹ Ceiling vs dPn Curve-Stretch Floors (N_small = 1)", pad=10)
    fig.suptitle("Wave 26 Track W26-3A: Low-h¹¹ (χ < 0) Geometric Curve-Stretch & Tadpole Obstructions", y=1.04)

    for ext in ("png", "pdf"):
        out = FIGURES_DIR / f"fig1_low_h11_ks_landscape_and_stretch.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2(t1: dict[str, Any], t2: dict[str, Any], t3: dict[str, Any], t4: dict[str, Any]) -> None:
    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(14.4, 6.6),
        gridspec_kw={"width_ratios": [1.18, 1.0]},
        constrained_layout=True,
    )
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.16, hspace=0.08, wspace=0.08)

    # ---- Panel A: 18-model x 5-gate joint audit matrix ----
    t2_by_id = {m["model_id"]: m for m in t2["models"]}
    t3_by_id = {m["model_id"]: m for m in t3["models"]}

    short_labels = {
        "P4_11169_O7_big": "P4[1,1,1,6,9] O7-big (h¹¹=2)",
        "P4_11169_O7_mid": "P4[1,1,1,6,9] O7-mid (h¹¹=2)",
        "P4_11169_O7_small": "P4[1,1,1,6,9] O7-small (h¹¹=2)",
        "P4_11226_K3": "P4[1,1,2,2,6] K3 (h¹¹=2)",
        "KS_3_243_p2_O7_mid": "KS (3,243) O7-mid (h¹¹=3)",
        "KS_3_243_p2_O7_small": "KS (3,243) O7-small (h¹¹=3)",
        "BMP07_P4_13335": "BMP07 P4[1,3,3,3,5] (h¹¹=3)",
        "CKMQV12_4_112": "CKMQV12 (4,112) dP0 (h¹¹=4)",
        "CKMQV12_AppA_4_214": "CKMQV12 App.A (4,214) (h¹¹=4)",
        "CGMPQV17_4_214": "CGMPQV17 (4,214) (h¹¹=4)",
        "CMV11_4_106_O7_x8": "CMV11 (4,106) dP7 (h¹¹=4)",
        "CCDGMS17_AppA_4_106_O7_x7": "CCDGMS17 App.A (4,106) (h¹¹=4)",
        "CGLP24_4_110_antiD3": "CGLP24 (4,110) anti-D3 (h¹¹=4)",
        "CKKMQV13_4_70_dP6": "CKKMQV13 (4,70) dP6 (h¹¹=4)",
        "CKMQV21_4_52_ModelI": "CKMQV21 (4,52) dP5 SM (h¹¹=4)",
        "KS_5_251_p2_O7_big": "KS (5,251) O7-big (h¹¹=5)",
        "KS_6_248_p0_O7_small": "KS (6,248) O7-small (h¹¹=6)",
        "KS_6_248_p0_O7_big": "KS (6,248) O7-big (h¹¹=6)",
    }

    col_labels = [
        "Curve Stretch\n(t_min > 1)",
        "Controlled AdS\nSaxion Hessian",
        "Controlled dS\nFull Hessian",
        "Exact 3-Gen SM\n(U(1)_Y, 0 Exot.)",
        "Joint Same-CY3\nAdS + SM",
    ]
    row_ids = [m["model_id"] for m in t1["models"]]
    n_rows = len(row_ids)
    n_cols = len(col_labels)

    # Encode 1 = PASS (green), 0 = FAIL (vermilion), -1 = N/A no LVS (gray)
    grid = np.zeros((n_rows, n_cols), dtype=int)
    for r, mid in enumerate(row_ids):
        m2 = t2_by_id[mid]
        m3 = t3_by_id[mid]
        if not m2.get("lvs_exists"):
            grid[r, 0] = -1
            grid[r, 1] = -1
            grid[r, 2] = -1
        else:
            grid[r, 0] = 1 if m2.get("resolved_curve_stretch_pass") else 0
            grid[r, 1] = 1 if m2.get("controlled_ads_saxion_pass") else 0
            grid[r, 2] = 1 if m2.get("controlled_ds_full_hessian_pass") else 0
        grid[r, 3] = 1 if m3.get("sm_stack_pass") else 0
        grid[r, 4] = 1 if m3.get("joint_same_cy3_ads_and_sm_pass") else 0

    color_map = {1: OI_GREEN, 0: "#E8C5B8", -1: "#D9DDE2"}
    text_map = {1: "PASS", 0: "FAIL", -1: "NO LVS"}
    txt_col_map = {1: "white", 0: "#8C2D04", -1: "#555555"}

    for r in range(n_rows):
        for c in range(n_cols):
            val = int(grid[r, c])
            rect = mpatches.Rectangle(
                (c, n_rows - 1 - r),
                1.0,
                1.0,
                facecolor=color_map[val],
                edgecolor="white",
                linewidth=1.5,
            )
            ax_a.add_patch(rect)
            ax_a.text(
                c + 0.5,
                n_rows - 1 - r + 0.5,
                text_map[val],
                ha="center",
                va="center",
                fontsize=7.6,
                fontweight="bold",
                color=txt_col_map[val],
            )

    # Highlight the sole standalone SM row (CKMQV21) with a thin dark frame
    r_sm = row_ids.index("CKMQV21_4_52_ModelI")
    hl = mpatches.Rectangle(
        (0, n_rows - 1 - r_sm),
        n_cols,
        1.0,
        facecolor="none",
        edgecolor=OI_DARK,
        linewidth=1.6,
        zorder=5,
    )
    ax_a.add_patch(hl)

    ax_a.set_xlim(0, n_cols)
    ax_a.set_ylim(0, n_rows)
    ax_a.set_xticks([c + 0.5 for c in range(n_cols)])
    ax_a.set_xticklabels(col_labels, fontsize=8.6, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks([n_rows - 1 - r + 0.5 for r in range(n_rows)])
    ax_a.set_yticklabels([short_labels[m] for m in row_ids], fontsize=8.2)
    ax_a.tick_params(length=0)
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.set_title("A. Same-CY3 Joint Audit Matrix (8 AdS, 1 SM, 0 dS, 0 Joint)", pad=28)

    # ---- Panel B: Day-0 Link 4 Dark Radiation Delta N_eff(Z) vs Wave 25 0.17 bound ----
    z_grid = np.linspace(0.85, 4.4, 300)

    def dneff_curve(z_arr: np.ndarray, n_a: int, g_rh: float) -> np.ndarray:
        kappa = (1.0 + 9.0 * n_a / 16.0) / (2.0 * z_arr * z_arr)
        return (43.0 / 7.0) * kappa * ((10.75 / g_rh) ** (1.0 / 3.0))

    y_k3_sm = dneff_curve(z_grid, 1, 427.0 / 4.0)
    y_sc_1gev = dneff_curve(z_grid, 0, 247.0 / 4.0)
    y_sc_sm = dneff_curve(z_grid, 0, 427.0 / 4.0)
    y_sc_mssm = dneff_curve(z_grid, 0, 915.0 / 4.0)

    ax_b.axhspan(0.17, 6.0, color=OI_VERMILION, alpha=0.10, zorder=1)
    ax_b.axhline(0.17, color=OI_VERMILION, linestyle="--", linewidth=1.8, zorder=4)
    ax_b.text(
        4.34,
        0.195,
        "Wave 25 Link 4 bound: ΔN_eff < 0.17 (95% CL)",
        ha="right",
        va="bottom",
        fontsize=8.4,
        color=OI_VERMILION,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": OI_VERMILION, "alpha": 0.92, "lw": 0.6},
        zorder=6,
    )

    ax_b.plot(z_grid, y_k3_sm, color=OI_PURPLE, linewidth=2.1, label="K3-fibered (n_a = 1 fiber axion, SM g* = 106.75)")
    ax_b.fill_between(z_grid, y_sc_mssm, y_sc_1gev, color=OI_BLUE, alpha=0.14, label="Swiss-cheese (n_a = 0, g* = 61.75 to 228.75)")
    ax_b.plot(z_grid, y_sc_1gev, color=OI_BLUE, linestyle=":", linewidth=1.4, label="Swiss-cheese (T_rh ≤ 1 GeV, g* = 61.75)")
    ax_b.plot(z_grid, y_sc_sm, color=OI_BLUE, linewidth=2.1, label="Swiss-cheese (SM g* = 106.75)")
    ax_b.plot(z_grid, y_sc_mssm, color=OI_SKY, linestyle="-.", linewidth=1.5, label="Swiss-cheese (full MSSM g* = 228.75)")

    # Mark canonical shift-symmetric Z = 1 points
    ax_b.axvline(1.0, color=OI_DARK, linestyle=":", linewidth=1.1, alpha=0.7)
    y_z1_sc = float(dneff_curve(np.array([1.0]), 0, 427.0 / 4.0)[0])
    y_z1_k3 = float(dneff_curve(np.array([1.0]), 1, 427.0 / 4.0)[0])
    ax_b.scatter([1.0, 1.0], [y_z1_sc, y_z1_k3], s=60, color=[OI_BLUE, OI_PURPLE], edgecolor="white", linewidth=1.0, zorder=6)
    ax_b.annotate(
        f"Shift-symmetric Z = 1:\nSwiss-cheese ΔN_eff = {y_z1_sc:.2f} (SM)\n[1.11–1.72 full band]\nEXCLUDED (6.5×–10.1×)",
        xy=(1.0, y_z1_sc),
        xytext=(1.08, 0.25),
        fontsize=8.0,
        fontweight="bold",
        color=OI_DARK,
        ha="left",
        va="bottom",
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.24", "fc": "white", "ec": OI_BLUE, "alpha": 0.95},
        zorder=7,
    )

    # Mark critical Z_min crossings for SM (n_a = 0 and n_a = 1)
    zmin_sc = math.sqrt(y_z1_sc / 0.17)
    zmin_k3 = math.sqrt(y_z1_k3 / 0.17)
    ax_b.scatter([zmin_sc, zmin_k3], [0.17, 0.17], s=55, color=[OI_GREEN, OI_PURPLE], edgecolor="white", linewidth=0.9, zorder=6)
    ax_b.annotate(
        f"Z_min = {zmin_sc:.2f}\n(SM, n_a = 0)",
        xy=(zmin_sc, 0.17),
        xytext=(2.32, 0.068),
        fontsize=8.1,
        fontweight="bold",
        color=OI_GREEN,
        ha="center",
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": OI_GREEN, "alpha": 0.92, "lw": 0.6},
        zorder=7,
    )
    ax_b.annotate(
        f"Z_min = {zmin_k3:.2f}\n(SM, n_a = 1)",
        xy=(zmin_k3, 0.17),
        xytext=(3.42, 0.052),
        fontsize=8.1,
        fontweight="bold",
        color=OI_PURPLE,
        ha="center",
        arrowprops={"arrowstyle": "->", "color": OI_PURPLE, "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": OI_PURPLE, "alpha": 0.92, "lw": 0.6},
        zorder=7,
    )

    ax_b.set_yscale("log")
    ax_b.set_xlim(0.85, 4.4)
    ax_b.set_ylim(0.045, 5.2)
    ax_b.set_xlabel("Giudice–Masiero Higgs–modulus Kähler parameter Z (n_H = 2)")
    ax_b.set_ylabel("Dark radiation ΔN_eff (from universal bulk axion m_ab = 0)")
    ax_b.set_title("B. Day-0 Link 4 Dark Radiation Exclusion vs Giudice–Masiero Z", pad=10)
    ax_b.grid(True, which="both", linestyle="-", alpha=0.20, zorder=0)
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.9)

    fig.suptitle(
        "Wave 26 Track W26-3A: Same-CY3 SM vs LVS Obstruction & Universal Bulk-Axion Dark Radiation",
        y=1.04,
    )

    for ext in ("png", "pdf"):
        out = FIGURES_DIR / f"fig2_hessian_sm_obstruction_and_link4.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _configure_arial()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    t1 = strict_json_loads((RESULTS_DIR / "t1_toric_orientifold_census.json").read_text(encoding="utf-8"))
    t2 = strict_json_loads((RESULTS_DIR / "t2_lvs_hessian_uplift.json").read_text(encoding="utf-8"))
    t3 = strict_json_loads((RESULTS_DIR / "t3_chiral_sm_audit.json").read_text(encoding="utf-8"))
    t4 = strict_json_loads((RESULTS_DIR / "t4_link4_day0_scoring.json").read_text(encoding="utf-8"))

    make_fig1(t1, t2)
    make_fig2(t1, t2, t3, t4)
    for fn in sorted(FIGURES_DIR.iterdir()):
        print(f"Generated {fn.name} ({fn.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
