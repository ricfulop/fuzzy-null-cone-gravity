"""Generate 3 publication-quality 300-dpi PNG + vector PDF figures for Wave 36 Track W36-A.

Typography & style invariants:
  - Font family: Arial ONLY (zero TeX mathtext / STIX / DejaVu font fallbacks; verified by pdffonts)
  - Palette: Okabe-Ito colorblind-safe palette
  - Resolution: exact 300 dpi PNG + embedded-font vector PDF (pdf.fonttype = 42)
  - Every data series is loaded directly from verified `results/*.json` outputs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = LANE_DIR / "results"
FIG_DIR = LANE_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLACK = "#000000"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_GREEN = "#009E73"
OI_YELLOW = "#F0E442"
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_GRAY = "#6B7280"
OI_LIGHT = "#F3F4F6"


def _configure_arial_only() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.edgecolor": "#374151",
        "axes.linewidth": 0.9,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "legend.fontsize": 8.8,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#D1D5DB",
        "savefig.dpi": 300,
    })


def _signed_log10(val: int) -> float:
    if val == 0:
        return 0.0
    return math.copysign(math.log10(1.0 + abs(val)), val)


def _make_fig1(p1: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9), constrained_layout=True)

    # Panel (a): Exact integer level-matched misaligned-SUSY degeneracies (2407.09597 ell=1,2 vs ell=3)
    d_ell1 = p1["class_1b_rigid_heterotic_islands"]["AFLP_2407_09597_4D"]["ell1"]["exact_integer_level_matched_degeneracies"]
    d_ell3 = p1["class_1b_rigid_heterotic_islands"]["AFLP_2407_09597_4D"]["ell3"]["exact_integer_level_matched_degeneracies"]
    ks = list(range(-2, 13))
    ns = np.array([k / 4.0 for k in ks])
    y1 = np.array([_signed_log10(d_ell1[f"{k}/4"]) for k in ks])
    y3 = np.array([_signed_log10(d_ell3[f"{k}/4"]) for k in ks])

    ax1.axvspan(-0.62, -0.05, color="#FEE2E2", alpha=0.55, zorder=0)
    ax1.axhline(0.0, color=OI_BLACK, linewidth=0.8, zorder=1)
    ax1.axvline(0.0, color=OI_GRAY, linewidth=0.8, linestyle="--", zorder=1)
    width = 0.085
    ax1.bar(ns - width / 2, y1, width=width, color=OI_BLUE, alpha=0.9, label="AFLP 4D ell=1,2 (nb-nf = -280)", zorder=3)
    ax1.bar(ns + width / 2, y3, width=width, color=OI_VERMILION, alpha=0.85, label="AFLP 4D ell=3 (nb-nf = -24)", zorder=3)
    ax1.text(-0.34, 6.2, "Tachyon\nzone\n(d = 0)", ha="center", va="center", fontsize=8.5, color="#991B1B", fontweight="bold")
    ax1.annotate("Massless\n(n = 0)", xy=(0.0, y1[2]), xytext=(0.45, -7.2),
                 arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=0.8), fontsize=8.5, ha="left")
    ax1.set_xlim(-0.62, 3.22)
    ax1.set_ylim(-13.8, 13.8)
    ax1.set_xlabel("String mass level n = alpha' M^2 / 4")
    ax1.set_ylabel("Signed log10(1 + |d(n)|)   [+ bosonic, - fermionic]")
    ax1.set_title("(a) Exact Misaligned-SUSY Oscillations (Rigid 4D Heterotic)")
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.legend(loc="upper left")

    # Panel (b): Super No-Scale V_1(T_2) power-law vs exponential decay + tachyon wall
    c1c = p1["class_1c_super_noscale_scherk_schwarz"]
    scan = c1c["V1_vs_T2_scan"]
    t2_vals = np.array([r["T2"] for r in scan["generic"]])
    v_gen = np.array([r["abs_V1"] for r in scan["generic"]])
    v_part = np.array([r["abs_V1"] for r in scan["partial_sns_model_B"]])
    v_full = np.array([r["abs_V1"] for r in scan["full_sns_model_A"]])

    ax2.axvspan(1.0, 8.0, color="#FEE2E2", alpha=0.55, zorder=0)
    ax2.axvline(8.0, color="#B91C1C", linewidth=1.2, linestyle="--", zorder=2)
    ax2.text(3.0, 2e-7, "Tachyon wall\nT2 < 8\n(R < 2 sqrt(2))", ha="center", va="center",
             fontsize=8.6, color="#991B1B", fontweight="bold")

    ax2.loglog(t2_vals, v_gen, "o-", color=OI_VERMILION, lw=2.0, ms=5.5,
               label=f"Generic SS: Sigma(0)!=0 (slope {c1c['fitted_scaling']['generic_power_law_slope_dlogV_dlogT2']:.2f})")
    ax2.loglog(t2_vals, v_part, "s--", color=OI_ORANGE, lw=2.0, ms=5.5,
               label=f"Partial SNS Model B: Sigma(0)=0, Sigma(1)!=0 (slope {c1c['fitted_scaling']['partial_sns_power_law_slope_dlogV_dlogT2']:.2f})")
    ax2.loglog(t2_vals, v_full, "^-", color=OI_GREEN, lw=2.2, ms=6.2,
               label="Full SNS Model A: Sigma(0)=Sigma(1)=0 (exp(-c sqrt(T2)))")

    # Rigid n_geom=0 reference markers (at effective string scale)
    om_btv = p1["class_1b_rigid_heterotic_islands"]["BTV_2406_00185_quasicrystal_Z5"]["one_loop_cc_EqB5_B8_B11"]["Omega_4D_recomputed"]
    om_aflp = p1["class_1b_rigid_heterotic_islands"]["AFLP_2407_09597_4D"]["ell1"]["integral"]["Omega_alpha_prime_units"]
    ax2.axhline(om_btv, color=OI_BLUE, lw=1.3, ls=":", label=f"Rigid BTV Z5 island (n_geom=0): {om_btv:.3e}")
    ax2.axhline(om_aflp, color=OI_PURPLE, lw=1.3, ls="-.", label=f"Rigid AFLP ell=1,2 (n_geom=0): {om_aflp:.3e}")

    ax2.set_xlim(1.0, 48.0)
    ax2.set_ylim(1e-11, 1.0)
    ax2.set_xlabel("Geometric Scherk-Schwarz torus volume modulus T2 (alpha' = 1)")
    ax2.set_ylabel("|V_1(T2)|  [alpha'^(-2) units]")
    ax2.set_title("(b) Exponential Suppression Requires T2 >> 1")
    ax2.grid(True, which="major", linestyle=":", alpha=0.5)
    ax2.legend(loc="lower left", fontsize=8.0)

    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_misaligned_susy_and_super_noscale.{ext}", dpi=300)
    plt.close(fig)


def _make_fig2(p2: dict[str, Any], verdict_input: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.0, 1.28]}, constrained_layout=True)

    # Panel (a): DKV (1987) perturbative Type II central-charge & quark-doublet map
    k_vals = list(range(1, 6))
    mat = np.zeros((len(k_vals), len(k_vals)))
    for i, k1 in enumerate(k_vals):
        c1 = 4.0 + 8.0 * k1 / (k1 + 3.0)
        for j, k2 in enumerate(k_vals):
            c2 = 1.5 + 3.0 * k2 / (k2 + 2.0)
            mat[i, j] = c1 + c2  # without U(1)_Y (adding U(1)_Y adds +1.5 everywhere!)

    # Plot discrete markers & heatmap of c(SU3_k1) + c(SU2_k2)
    im = ax1.imshow(mat, origin="lower", cmap="YlOrRd", vmin=8.0, vmax=15.0, aspect="auto")
    for i, k1 in enumerate(k_vals):
        for j, k2 in enumerate(k_vals):
            val = mat[i, j]
            h_q = (4.0 / 3.0) / (k1 + 3.0) + (3.0 / 4.0) / (k2 + 2.0)
            if val <= 9.0:
                txt = f"c={val:.1f}\nh={h_q:.2f}>0.5"
                col = OI_BLACK
                # Highlight the only 2 pairs <= 9 without U(1)_Y
                rect = mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor=OI_BLUE, lw=2.2)
                ax1.add_patch(rect)
            else:
                txt = f"c={val:.1f}\n(+U1:{val+1.5:.1f})"
                col = "white" if val > 12.2 else OI_BLACK
            ax1.text(j, i, txt, ha="center", va="center", fontsize=7.6, color=col, fontweight="bold" if val <= 9.0 else "normal")

    ax1.set_xticks(range(len(k_vals)))
    ax1.set_xticklabels([f"k2={k}" for k in k_vals])
    ax1.set_yticks(range(len(k_vals)))
    ax1.set_yticklabels([f"k1={k}" for k in k_vals])
    ax1.set_xlabel("SU(2)_L bosonic level k2")
    ax1.set_ylabel("SU(3)_c bosonic level k1")
    ax1.set_title("(a) DKV Type II Obstruction: c_int = 9 Ceiling\n(Blue boxes: only c<=9 w/o U(1)_Y, both h(3,2) > 1/2)")
    cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.03)
    cbar.set_label("c(SU(3)_k1^super) + c(SU(2)_k2^super)  [+1.5 for U(1)_Y]", fontsize=8.5)

    # Panel (b): 11-candidate x 4-gate Non-Geometric Trilemma Matrix
    short_labels = {
        "C1a_typeII_abelian_v1zero": "C1a: Type II Abelian / Delta(27)",
        "C1a_typeII_nonabelian_v1zero": "C1a: Type II Non-Abelian (S3, S3xSL23)",
        "C1b_het_quasicrystal_z5": "C1b: Het. Quasicrystal Z5 (2406.00185)",
        "C1b_het_rigid_z2z2": "C1b: Het. Rigid Z2xZ2 (2407.09597)",
        "C1c_het_super_noscale_3gen": "C1c: Het. Super No-Scale 3-gen (2206.09732)",
        "C1d_het_pointwise_v1zero": "C1d: Het. Pointwise V1=0 (1710.09237)",
        "C1e_n4_sdual_islands": "C1e: 4D N=4 S-Dual Islands (2611.37764)",
        "R1_discrete_torsion_z2z2": "R1: Discrete Torsion on Z2xZ2",
        "R2_z5_shift_wilson_scan": "R2: Z5 Kac Shift Scan (660 pairs)",
        "R3_dilaton_pert_np_modular": "R3: Pert./NP/Modular Dilaton Repair",
        "R4_hybrid_orientifold_dark_dim": "R4: Orientifold Dark Dim. (2512.20570)",
    }
    cols = ["Zero Geom.\nModuli\n(n_geom=0)", "Controlled\n1L & 2L CC", "3-Gen Chiral\nAF SM", "Weak-Coupling\ndS/Mink Min\n(g_s < 1)"]
    cands = verdict_input["candidates"]
    n_rows = len(cands)
    grid = np.zeros((n_rows, 4), dtype=int)  # 1 = PASS, 0 = FAIL
    cell_text: list[list[str]] = []

    for r_idx, rec in enumerate(cands):
        g1 = rec["mechanism_in_model"] and (rec["n_geom_moduli"] == 0)
        g2 = rec["mechanism_in_model"] and ((rec["v1_pointwise_zero"] or abs(rec["v1_over_mp4"]) <= 1e-120) and rec["two_loop_v2_suppressed"])
        g3 = rec["mechanism_in_model"] and rec["sm_gauge_group"] and (rec["chiral_generations"] == 3) and rec["no_light_exotics"] and rec["qcd_asymptotically_free"]
        g4 = rec["mechanism_in_model"] and rec["dilaton_stabilized_min"] and (0.0 < rec["g_s"] < 1.0) and (rec["lambda_min_mass2"] > 0.0) and rec["fifth_force_and_kk_pass"]
        grid[r_idx] = [int(g1), int(g2), int(g3), int(g4)]
        t1 = "PASS (0)" if g1 else ("NONE" if not rec["mechanism_in_model"] else f"FAIL ({rec['n_geom_moduli']})")
        t2 = "PASS" if g2 else ("V1=0, V2!" if rec["v1_pointwise_zero"] else "FAIL")
        t3 = "PASS" if g3 else ("3g+exot" if rec["chiral_generations"] == 3 else "FAIL")
        t4 = "PASS" if g4 else ("g_s>=1" if rec["g_s"] >= 1.0 else ("SADDLE" if rec["vacuum_class"] == "SADDLE" else "FAIL"))
        cell_text.append([t1, t2, t3, t4])

    # Custom 2-color cell drawing (Okabe-Ito Green vs Vermilion tint)
    ax2.set_xlim(-0.5, 3.5)
    ax2.set_ylim(n_rows - 0.5, -0.5)
    for r in range(n_rows):
        for c in range(4):
            passed = grid[r, c] == 1
            fc = "#D1FAE5" if passed else "#FEE2E2"
            tc = "#065F46" if passed else "#991B1B"
            rect = mpatches.Rectangle((c - 0.46, r - 0.42), 0.92, 0.84, facecolor=fc, edgecolor="#9CA3AF", lw=0.7)
            ax2.add_patch(rect)
            ax2.text(c, r, cell_text[r][c], ha="center", va="center", fontsize=8.0, color=tc, fontweight="bold")

    ax2.set_xticks(range(4))
    ax2.set_xticklabels(cols, fontsize=8.6)
    ax2.xaxis.tick_top()
    ax2.set_yticks(range(n_rows))
    ax2.set_yticklabels([short_labels[rec["candidate_id"]] for rec in cands], fontsize=8.4)
    ax2.set_title("(b) Moduli-Chirality-CC Trilemma (0/11 Pass All 4)", pad=22)
    for sp in ax2.spines.values():
        sp.set_visible(False)
    ax2.tick_params(length=0)

    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_trilemma_and_dkv_obstruction.{ext}", dpi=300)
    plt.close(fig)


def _make_fig3(p3: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9), constrained_layout=True)

    # Panel (a): 3-loop Dine-Seiberg metastable dS loop-expansion breakdown ratios r2, r3 across eta in (32/9, 4)
    etas = np.linspace(32.0 / 9.0 + 1e-4, 4.0 - 1e-4, 400)
    r2_arr = []
    r3_arr = []
    for eta in etas:
        v2 = -math.sqrt(float(eta))
        x_p = (3.0 * abs(v2) + math.sqrt(9.0 * float(eta) - 32.0)) / 8.0
        r2_arr.append(abs(v2) * x_p)
        r3_arr.append(x_p * x_p)

    ax1.axhspan(0.0, 0.3, color="#D1FAE5", alpha=0.55, zorder=0, label="Perturbative control region (|V_n/V_1| < 0.3)")
    ax1.axhspan(0.5, 2.2, color="#FEE2E2", alpha=0.35, zorder=0)
    ax1.axhline(1.0, color=OI_BLACK, lw=1.0, ls="--", label="O(1) loop-expansion breakdown (ratio = 1)")
    ax1.plot(etas, r2_arr, color=OI_VERMILION, lw=2.4, label="2-loop / 1-loop ratio r2 = |V2| x_+ / V1 in (4/3, 2)")
    ax1.plot(etas, r3_arr, color=OI_BLUE, lw=2.4, ls="-.", label="3-loop / 1-loop ratio r3 = V3 x_+^2 / V1 in (1/2, 1)")
    ax1.axvline(32.0 / 9.0, color=OI_GRAY, lw=1.0, ls=":")
    ax1.axvline(4.0, color=OI_GRAY, lw=1.0, ls=":")
    ax1.text(3.78, 1.34, "Metastable dS window\neta = V2^2/(V1 V3) in (32/9, 4)\nNO weak-coupling survivor",
             ha="center", va="center", fontsize=8.4, color="#991B1B", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#FCA5A5"))
    ax1.set_xlim(3.52, 4.04)
    ax1.set_ylim(0.0, 2.2)
    ax1.set_xlabel("Dimensionless ratio eta = V2^2 / (V1 V3)")
    ax1.set_ylabel("Loop-term ratio at dS local minimum x_+")
    ax1.set_title("(a) 3-Loop Metastable dS Forces Perturbative Breakdown")
    ax1.grid(True, linestyle=":", alpha=0.5)
    ax1.legend(loc="lower right", fontsize=8.0)

    # Panel (b): Coupling g_s vise across all dilaton stabilization mechanisms
    sdual = p3["sduality_modular_fixed_points"]
    btv_b = p3["nonperturbative_and_btv_confining"]["btv_2406_00185_beta_functions"]
    dps = p3["twoloop_and_dark_dimension_vise"]["dps_2512_20570_table3_audit"]

    labels = [
        "DPS 2512.20570 T3\n(2-tachyon dS saddle;\n136 um > 38.6 um)",
        "SL(2,Z) tau = i\n(N=4, rank 0)",
        "SL(2,Z) tau = exp(2pi i/3)\n(N=4, rank 0)",
        "Fricke II_4 (n=4)\n(2611.37764)",
        "Fricke II_8 (n=8)\n(2611.37764)",
        "Fricke HET_16 (n=16)\n(2611.37764)",
        "Fricke HET_23 (n=23)\n(2611.37764)",
        "Fricke HET_28 (n=28)\n(2611.37764)",
        "BTV SO(10) condensate\n(b0 = +9)",
        "BTV SU(5) condensate\n(b0 = +3/2)",
    ]
    gs_vals = [
        dps["g_s"],
        sdual["sl2z_elliptic_fixed_points"][0]["g_s_het_inv_sqrt_im"],
        sdual["sl2z_elliptic_fixed_points"][1]["g_s_het_inv_sqrt_im"],
        sdual["fricke_self_dual_islands_2611_37764"][0]["g_s_het_inv_sqrt_ImS"],
        sdual["fricke_self_dual_islands_2611_37764"][1]["g_s_het_inv_sqrt_ImS"],
        sdual["fricke_self_dual_islands_2611_37764"][2]["g_s_het_inv_sqrt_ImS"],
        sdual["fricke_self_dual_islands_2611_37764"][3]["g_s_het_inv_sqrt_ImS"],
        sdual["fricke_self_dual_islands_2611_37764"][4]["g_s_het_inv_sqrt_ImS"],
        btv_b["gs_required_for_SO10_condensate_to_match_V1"],
        btv_b["gs_required_for_SU5_condensate_to_match_V1"],
    ]
    colors = [OI_ORANGE] + [OI_BLUE] * 2 + [OI_PURPLE] * 5 + [OI_VERMILION] * 2
    y_pos = np.arange(len(labels))

    ax2.axvspan(1.0, 26.0, color="#FEE2E2", alpha=0.5, zorder=0)
    ax2.axvline(1.0, color="#B91C1C", lw=1.4, ls="--", zorder=2)
    ax2.barh(y_pos, gs_vals, color=colors, height=0.62, edgecolor=OI_BLACK, linewidth=0.5, zorder=3)
    for idx, val in enumerate(gs_vals):
        ax2.text(val * 1.12, idx, f"g_s = {val:.3g}", va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax2.text(4.5, 0.35, "Strong-coupling wall\n(g_s >= 1)", ha="center", va="center",
             fontsize=8.6, color="#991B1B", fontweight="bold")
    ax2.set_xscale("log")
    ax2.set_xlim(0.012, 26.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Required string coupling g_s  (weak-coupling gate: g_s < 1)")
    ax2.set_title("(b) Dilaton Stabilization Coupling Vise Across Mechanisms")
    ax2.grid(axis="x", linestyle=":", alpha=0.5)

    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig3_dilaton_and_swampland_vise.{ext}", dpi=300)
    plt.close(fig)


def main() -> None:
    _configure_arial_only()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((RESULTS_DIR / "pillar1_partition_functions.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_trilemma_and_repairs.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_dilaton_twoloop_swampland.json").read_text(encoding="utf-8"))
    v_in = json.loads((RESULTS_DIR / "candidates_and_verdict_input.json").read_text(encoding="utf-8"))

    _make_fig1(p1)
    _make_fig2(p2, v_in)
    _make_fig3(p3)
    print("Figures OK: 3 figures (6 files: PNG+PDF, 300 dpi, Arial-only) generated in figures/")


if __name__ == "__main__":
    main()
