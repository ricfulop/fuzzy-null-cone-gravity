#!/usr/bin/env python3
"""Generate Arial-only publication figures for Wave 9 Route 3 (Prongs 1 and 2).

Outputs to exploratory/wave9_causal_diamond_bootstrap_bridge/:
  - fig1_causal_diamond_on_bootstrap_island.{png,pdf,svg}
  - fig2_finite_rank_4pt_loop_convergence.{png,pdf,svg}

Strictly uses pure ASCII / Arial text (no LaTeX mathtext) so pdffonts reports
only ArialMT / Arial-BoldMT.
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
PRONG1_JSON = OUT_DIR / "prong1_regulator_bootstrap_results.json"
PRONG2_JSON = OUT_DIR / "prong2_finite_rank_loop_results.json"
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")

# Okabe-Ito colorblind-safe palette
OI_BLACK = "#000000"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_GREEN = "#009E73"
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_GRAY = "#6B7280"


def apply_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.default": "regular",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "path",
            "axes.unicode_minus": False,
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def _ascii_log_fmt(val: float, _pos: int) -> str:
    if val <= 0:
        return ""
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        e_int = int(round(exp))
        if -2 <= e_int <= 2:
            return f"{val:g}"
        return f"1e{e_int}"
    return f"{val:g}"


def _verify_pdf_arial_only(pdf_path: Path) -> List[str]:
    proc = subprocess.run([str(PDF_FONTS_BIN), str(pdf_path)], check=True, capture_output=True, text=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    fonts = [ln.split()[0] for ln in lines[2:] if ln.split()]
    non_arial = [f for f in fonts if "Arial" not in f]
    if not fonts or non_arial:
        raise AssertionError(f"Non-Arial fonts in {pdf_path}: {fonts}")
    return sorted(set(fonts))


def _save_triplet(fig: plt.Figure, stem: str) -> None:
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    fonts = _verify_pdf_arial_only(OUT_DIR / f"{stem}.pdf")
    print(f"Saved {stem}.{{png,pdf,svg}} | pdffonts={fonts}")
    plt.close(fig)


def make_fig1(p1: dict) -> None:
    apply_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.4), dpi=300)
    fig.subplots_adjust(wspace=0.26)

    bounds = p1["bootstrap_targets"]["attack1_r12_bounds"]
    ceils = p1["bootstrap_targets"]["moonshot1_uv_ceilings"]
    reg_a = p1["regulator_A_covariant_6ghost_PV"]
    reg_b = p1["regulator_B_brown_york_uq_smooth"]
    reg_c = p1["regulator_C_paper1_fuzzy_N"]

    # ---- Panel (a): (Scale Ratio, |g_0|) plane ----
    m_abs = ceils["r12_absorptive_rho1_MPl_std"]
    m_el = ceils["vs128_zero_greyzone_elastic_MPl_std_ref"]
    ax1.axvspan(0.05, m_abs, color=OI_GREEN, alpha=0.09, label="Absorptive UV allowed (M_gap <= 0.3565)")
    ax1.axvline(0.5, color="#B91C1C", linestyle="-.", linewidth=1.1, alpha=0.75, label="2 M_PV = M_Pl,std (valid EFT x >= 0.5)")
    ax1.axvline(m_el, color=OI_SKY, linestyle="--", linewidth=1.4, label="Elastic UV ceiling (0.6016 M_Pl,std)")
    ax1.axvline(1.0, color=OI_GRAY, linestyle=":", linewidth=1.2, label="M / M_Pl,std = 1")

    ax1.axhline(bounds["std_max_g0"], color=OI_GRAY, linestyle="-.", linewidth=1.1)
    ax1.axhline(bounds["pg_gap4_max_g0"], color=OI_ORANGE, linestyle=":", linewidth=1.1)
    ax1.axhline(bounds["no_j0_max_g0"], color=OI_BLACK, linestyle="--", linewidth=1.2)
    ax1.text(0.056, bounds["std_max_g0"] * 1.18, "std (34.69)", fontsize=7.4, color=OI_GRAY, fontweight="bold")
    ax1.text(0.056, bounds["pg_gap4_max_g0"] * 1.15, "pg_gap4 (9.20)", fontsize=7.4, color="#B26B00", fontweight="bold")
    ax1.text(0.056, bounds["no_j0_max_g0"] * 0.64, "no_j0 (5.55)", fontsize=7.4, color=OI_BLACK, fontweight="bold")

    # Regulator A: 6-ghost PV |g_0| (valid EFT domain x >= 0.5 solid; invalid x < 0.5 dotted; wrong-sign g_0 < 0 everywhere)
    traj_a = reg_a["trajectory"]
    xs_a = np.array([r["M_PV_over_MPl_std"] for r in traj_a])
    abs_g0_a = np.array([abs(r["g0_fixed_MPl_std_extrapolated"]) for r in traj_a])
    mask_valid = xs_a >= 0.5 - 1e-9
    mask_invalid = xs_a <= 0.5 + 1e-9
    ax1.loglog(xs_a[mask_valid], abs_g0_a[mask_valid], color=OI_VERMILION, linewidth=2.4, label="Reg A: 6-ghost PV |g_0| (valid x >= 0.5, g_0 < 0)")
    ax1.loglog(xs_a[mask_invalid], abs_g0_a[mask_invalid], color=OI_VERMILION, linewidth=1.3, linestyle=":", alpha=0.65, label="Reg A invalid M_Pl,std extrap. (2 M_PV < M_Pl,std)")
    g0_peak_valid = reg_a["max_abs_g0_on_valid_eft_domain"]
    ax1.scatter([0.5], [g0_peak_valid], color=OI_VERMILION, s=46, zorder=6, edgecolor="white")
    ax1.annotate(
        "Valid EFT max (x=0.5):\n|g_0|=1.11 < 5.55, g_0<0\na_3=-3.77e-4 != 0",
        xy=(0.5, g0_peak_valid),
        xytext=(1.35, 0.042),
        fontsize=7.1,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )

    # Regulator B: Bridge A c_eff in [1, 12] + Wave 7B Delta=16 ramp (exact same g_0 = 2*zeta(3), horizontal shift only)
    b_sweep = reg_b["c_eff_sweep_at_vs128_VS_cross"]
    xs_b = np.array([r["M_corr_P2_MPl_std"] for r in b_sweep])
    ys_b = np.array([r["g0_benchmark"] for r in b_sweep])
    xs_b_w7 = np.array([r["M_corr_P2_with_Delta16_ramp"] for r in b_sweep])
    ax1.loglog(xs_b, ys_b, color=OI_BLUE, linewidth=3.2, marker="o", markersize=5.0, label="Reg B: Bridge A c_eff in [1, 12] (imported g0=2*zeta(3))")
    ax1.loglog(xs_b_w7, ys_b, color=OI_SKY, linewidth=1.6, linestyle="--", marker="^", markersize=4.4, zorder=5, label="Reg B + Wave 7B Delta=16 (horizontal cutoff shift only)")
    m_gap_vs = 0.19487
    ax1.scatter([m_gap_vs], [2.4041138], color=OI_BLUE, s=55, marker="D", zorder=6, edgecolor="white")
    ax1.annotate(
        "M_gap=0.195\n(vs128_VS_cross)",
        xy=(m_gap_vs, 2.4041),
        xytext=(0.060, 0.38),
        fontsize=7.3,
        color=OI_BLUE,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.9},
    )
    ax1.annotate(
        "",
        xy=(xs_b[-1], ys_b[-1]),
        xytext=(m_gap_vs, 2.4041),
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 1.1, "ls": ":", "alpha": 0.75},
    )
    ax1.annotate(
        "Macro BH M_corr^P2 = 7.39\n(k_BY = 782.2, not EFT gap)",
        xy=(xs_b[-1], ys_b[-1]),
        xytext=(2.35, 0.45),
        fontsize=7.2,
        color=OI_BLUE,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.9},
    )
    r12_el = reg_b["coupling_reference_points"][-1]
    ax1.scatter([r12_el["M_corr_P2_MPl_std"]], [r12_el["g0_eft"]], color=OI_BLUE, marker="s", s=45, zorder=6)

    # Regulator C: Paper I Fuzzy N scales marked only on x-axis strip (g_0 undefined since M_3 = 0)
    n13_row = next(r for r in reg_c["trajectory"] if r["N_fuzzy"] == 13)
    n25_row = next(r for r in reg_c["trajectory"] if r["N_fuzzy"] == 25)
    for row in (n13_row, n25_row):
        ax1.plot(
            [row["E_max_saturated_MPl_std"]],
            [0.025],
            transform=ax1.get_xaxis_transform(),
            color=OI_PURPLE,
            marker="X",
            markersize=7.5,
            linestyle="none",
            zorder=7,
        )
    ax1.text(
        0.056,
        1.1e-4,
        (
            "Reg C (Paper I Fuzzy / S_FSG): x-ticks at axis base\n"
            f"E_max(N=13)={n13_row['E_max_saturated_MPl_std']:.3f}, E_max(N=25)={n25_row['E_max_saturated_MPl_std']:.3f} M_Pl,std\n"
            "M_3 = M_5 = 0 by exact U(1) (no tree pole; g_0 undefined)"
        ),
        fontsize=6.9,
        color="#7A2859",
        bbox={"boxstyle": "round,pad=0.35", "fc": "#FDF2F8", "ec": OI_PURPLE, "lw": 0.8},
    )

    ax1.set_xlim(0.052, 13.5)
    ax1.set_ylim(3e-5, 1600.0)
    ax1.xaxis.set_major_formatter(FuncFormatter(_ascii_log_fmt))
    ax1.yaxis.set_major_formatter(FuncFormatter(_ascii_log_fmt))
    ax1.set_xlabel("Scale Ratio M / M_Pl,std (log10): M_PV, M_gap (micro), M_corr^P2 (macro BH)")
    ax1.set_ylabel("|g_0| Dimensionless EFT Coupling (log10)")
    ax1.set_title("(a) Three Distinct Regulators on R=12 Bootstrap & UV Ceilings", fontweight="bold", pad=8)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.5)

    # ---- Panel (b): Regulator (C) R=8 Greyzone Spin Deficit vs Moonshot 1 Floor ----
    traj_c = [r for r in reg_c["trajectory"] if r["N_fuzzy"] <= 48]
    js = np.array([r["J_max_kinematic"] for r in traj_c], dtype=float)
    def_gn35 = np.array([max(r["GN0.35_grey_weighted_l1_deficit"], 1e-9) for r in traj_c])
    def_gn10 = np.array([max(r["GN0.10_grey_weighted_l1_deficit"], 1e-9) for r in traj_c])
    def_vs = np.array([max(r["vs_spectral_deficit_above_J_max"], 1e-9) for r in traj_c])

    ax2.axvspan(0.0, 12.0, color=OI_VERMILION, alpha=0.12, label="Moonshot 1 universal excluded (J_max <= 12)")
    ax2.axvspan(12.0, 16.0, color=OI_ORANGE, alpha=0.10, label="R=12 / lp96 Farkas excluded (J_max <= 16)")
    ax2.axvline(12.0, color=OI_VERMILION, linestyle="--", linewidth=1.3)
    ax2.axvline(16.0, color=OI_ORANGE, linestyle=":", linewidth=1.3)

    ax2.semilogy(js, def_gn35, color=OI_PURPLE, marker="o", linewidth=2.0, markersize=4.5, label="R=8 greyzone deficit (~bh_mask, cell_w, G_N=0.35)")
    ax2.semilogy(js, def_gn10, color=OI_BLUE, marker="s", linewidth=1.8, markersize=4.0, linestyle="--", label="R=8 greyzone deficit (~bh_mask, cell_w, G_N=0.10)")
    ax2.semilogy(js, def_vs, color=OI_GREEN, marker="^", linewidth=1.8, markersize=4.5, label="Type II Virasoro-Shapiro deficit (J > J_max)")

    n13_def35 = n13_row["GN0.35_grey_weighted_l1_deficit"]
    ax2.scatter([12.0], [n13_def35], color=OI_VERMILION, s=52, zorder=6)
    ax2.annotate(
        f"N=13 (J=12): {100.0 * n13_def35:.1f}% G_N=0.35 deficit",
        xy=(12.0, n13_def35),
        xytext=(13.5, 0.42),
        fontsize=7.3,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )
    ax2.text(
        19.8,
        1.5e-2,
        "R=8 greyzone max j_eff = 19.99:\n0.00% missing for J_max >= 20 (N=25)",
        fontsize=7.1,
        color="#374151",
        bbox={"boxstyle": "round,pad=0.3", "fc": "#F3F4F6", "ec": OI_GRAY, "lw": 0.7},
    )
    ax2.text(
        1.2,
        1.2e-7,
        "Paper I S_FSG extra defect:\nM_3 = M_5 = 0 (100% pole loss)",
        fontsize=7.4,
        bbox={"boxstyle": "round,pad=0.35", "fc": "#FFF7ED", "ec": OI_VERMILION, "lw": 0.8},
    )

    ax2.set_xlim(0.0, 34.0)
    ax2.set_ylim(1e-8, 2.2)
    ax2.yaxis.set_major_formatter(FuncFormatter(_ascii_log_fmt))
    ax2.set_xlabel("Paper I Fuzzy Spin Cap J_max = N - 1")
    ax2.set_ylabel("Missing Spectral Weight Fraction (J > J_max)")
    ax2.set_title("(b) Fuzzy-Resolution Spin Truncation vs Moonshot 1 Floor", fontweight="bold", pad=8)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.6)

    _save_triplet(fig, "fig1_causal_diamond_on_bootstrap_island")


def make_fig2(p2: dict) -> None:
    apply_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.4), dpi=300)
    fig.subplots_adjust(wspace=0.26)

    p2a = p2["part2A_exterior_mixed_moments"]
    p2b = p2["part2B_axial_4pt_frequency_loop"]
    rows_a = p2a["mode_scan"]
    rows_b = p2b["mode_scan"]

    ns = np.array([r["N_modes"] for r in rows_a], dtype=float)
    mid_err = np.array([r["midpoint_abs_err"] for r in rows_a])
    simp_err = np.array([r["simpson_abs_err"] for r in rows_a])
    ax_rel = np.array([r["rel_err_vs_N2048_ref"] for r in rows_b])

    # ---- Panel (a): Finite-Rank Convergence Log-Log ----
    ax1.loglog(ns, mid_err, color=OI_ORANGE, marker="s", markersize=5.0, linewidth=2.0, linestyle="--", label=f"2A Midpoint ext. moment |err| (p={p2a['midpoint_convergence_exponent']:.2f})")
    ax1.loglog(ns, simp_err, color=OI_GREEN, marker="D", markersize=5.0, linewidth=2.0, linestyle="-.", label=f"2A Simpson ext. moment |err| (p={p2a['simpson_convergence_exponent']:.2f})")
    ax1.loglog(ns, ax_rel, color=OI_BLUE, marker="o", markersize=5.5, linewidth=2.2, linestyle="-", label=f"2B Axial 4-pt (T6+P53) rel. err (p={p2b['convergence_exponent_p_N12_to_N32']:.2f})")

    ax1.scatter([32.0], [p2b["richardson_rel_err_vs_N2048"]], color=OI_VERMILION, marker="*", s=135, zorder=7, label=f"2B Richardson (16->32) rel. err ({p2b['richardson_rel_err_vs_N2048']:.2e})")
    ax1.scatter([32.0], [p2a["richardson_simpson_abs_err"]], color=OI_PURPLE, marker="*", s=115, zorder=7, label=f"2A Richardson Simpson |err| ({p2a['richardson_simpson_abs_err']:.2e})")

    ax1.annotate(
        "18x gain vs raw N=32",
        xy=(31.2, p2b["richardson_rel_err_vs_N2048"]),
        xytext=(15.5, 4.5e-5),
        fontsize=7.5,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )
    ax1.text(
        4.1,
        2.0e-8,
        (
            f"Exact identities:\n"
            f"  I_n vs mp80 quad <= {p2a['max_moment_rel_err_n_m4_to_10']:.2e}\n"
            f"  T6+P53 vs nu quad <= {p2b['max_factorized_vs_direct_nu_rel_diff']:.2e}\n"
            f"Scope: finite-rank check only"
        ),
        fontsize=7.4,
        bbox={"boxstyle": "round,pad=0.35", "fc": "#F8FAFC", "ec": OI_GRAY, "lw": 0.8},
    )

    ax1.set_xticks(ns)
    ax1.get_xaxis().set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v))}"))
    ax1.xaxis.set_minor_formatter(FuncFormatter(lambda _v, _: ""))
    ax1.yaxis.set_major_formatter(FuncFormatter(_ascii_log_fmt))
    ax1.set_xlim(3.5, 38.0)
    ax1.set_ylim(4e-9, 3.5)
    ax1.set_xlabel("Finite-Rank Basis / Mode Count N_modes (log10)")
    ax1.set_ylabel("Approximation Error vs Reference (log10)")
    ax1.set_title("(a) Finite-Rank Convergence & Richardson Extrapolation", fontweight="bold", pad=8)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.9)

    # ---- Panel (b): Gram PSD Spectrum lambda_min(G_N) > 0 ----
    lam_mp80 = np.array([r["gram_lambda_min_mp80"] for r in rows_a])
    lam_proj = np.array([r["projected_gram_lambda_min_mp80"] for r in rows_a])
    lam_kin = np.array([r["gram_kinetic_lambda_min"] for r in rows_b])

    ax2.semilogy(ns, lam_mp80, color=OI_VERMILION, marker="o", linewidth=2.2, markersize=5.2, label="Laguerre exterior Gram lambda_min(G_N) [80-digit mpmath]")
    ax2.semilogy(ns, lam_proj, color=OI_BLUE, marker="^", linewidth=2.0, linestyle="--", markersize=5.2, label="Sub-basis projection lambda_min(P^T G P), rank N->N/2 [mp80]")
    ax2.semilogy(ns, lam_kin, color=OI_GREEN, marker="s", linewidth=2.0, linestyle="-.", markersize=4.8, label="Canonical (E, B) kinetic Gram lambda_min [float64]")
    ax2.axhline(2.22e-16, color=OI_GRAY, linestyle=":", linewidth=1.4, label="IEEE float64 eps (~2.2e-16; rounds G_32 to -1.1e-16)")

    ax2.annotate(
        f"N=32 mp80: {lam_mp80[-1]:.2e} > 0\n(strict PSD, cond=8.8e20)",
        xy=(31.6, lam_mp80[-1]),
        xytext=(6.8, 3e-14),
        fontsize=7.4,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )

    ax2.set_xticks(ns)
    ax2.yaxis.set_major_formatter(FuncFormatter(_ascii_log_fmt))
    ax2.set_xlim(3.0, 34.0)
    ax2.set_ylim(1e-23, 5.0)
    ax2.set_xlabel("Finite-Rank Basis / Mode Count N_modes")
    ax2.set_ylabel("Minimum Gram Eigenvalue lambda_min (log10)")
    ax2.set_title("(b) Exact Gram Positivity & Conditioning Floor", fontweight="bold", pad=8)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.9)

    _save_triplet(fig, "fig2_finite_rank_4pt_loop_convergence")


def main() -> None:
    p1 = json.loads(PRONG1_JSON.read_text(encoding="utf-8"))
    p2 = json.loads(PRONG2_JSON.read_text(encoding="utf-8"))
    make_fig1(p1)
    make_fig2(p2)


if __name__ == "__main__":
    main()
