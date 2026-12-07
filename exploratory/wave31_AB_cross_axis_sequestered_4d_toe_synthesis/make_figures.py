"""Generate publication-grade 300-dpi PNG + Arial-only vector PDF figures for Wave 31 W31-AB."""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
import numpy as np

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_GREEN = "#009E73"
OI_YELLOW = "#F0E442"
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_CHARCOAL = "#222222"
OI_GRAY = "#666666"


def configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.2,
            "legend.fontsize": 8.8,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def make_fig1(p1: dict[str, Any]) -> tuple[Path, Path]:
    configure_arial_style()
    fig = plt.figure(figsize=(14.6, 6.9))
    gs = GridSpec(1, 2, width_ratios=[1.25, 1.0], wspace=0.38, left=0.14, right=0.97, top=0.88, bottom=0.22)

    # ---- Panel (a): Audited String Cells A1-A11 Mode 0 vs Mode 1 MUS counts ----
    ax1 = fig.add_subplot(gs[0, 0])
    audited = [c for c in p1["cells"] if c["is_audited_cell"]]
    short_labels = {
        "A1_metastable_small_h11_KKLT": "A1: Small-h11 KKLT",
        "A2_metastable_KS_PFV_KKLT_large_h11": "A2: KS PFV KKLT",
        "A3_metastable_LVS_low_h11": "A3: Low-h11 LVS",
        "A4_metastable_LVS_med_h11_Goldilocks": "A4: Med-h11 LVS",
        "A5_anticanonical_F11_NHC_Ftheory": "A5: F11+NHC F-th.",
        "A6_nontoric_C1b_Z2_Ftheory": "A6: Non-toric C1b",
        "A7_TCS_ETCS_Joyce_G2": "A7: Smooth G2",
        "A8_heterotic_CICY_and_asym_orbifold": "A8: Heterotic CICY",
        "A9_massive_IIA_DGKT_Iwasawa": "A9: Massive IIA DGKT",
        "A10_W29G_global_whitney_cy4": "A10: W29-G Whitney CY4",
        "A11_W29NS_nonsusy_10d_strings": "A11: W29-NS Non-SUSY",
    }
    noncc_notes = {
        "A1_metastable_small_h11_KKLT": "BMP07 h11- >= 5",
        "A2_metastable_KS_PFV_KKLT_large_h11": "ED3 + Qrem + BMP07",
        "A3_metastable_LVS_low_h11": "Flat axion + BMP07",
        "A4_metastable_LVS_med_h11_Goldilocks": "Hydra 0.207 + flat",
        "A5_anticanonical_F11_NHC_Ftheory": "Mod-5 + (4,6,12) + flat",
        "A6_nontoric_C1b_Z2_Ftheory": "208 > 182 + exotics",
        "A7_TCS_ETCS_Joyce_G2": "Hydra b3>=3 + codim-6",
        "A8_heterotic_CICY_and_asym_orbifold": "Unfixed bulk moduli",
        "A9_massive_IIA_DGKT_Iwasawa": "O6 sat. K_flux = 0",
        "A10_W29G_global_whitney_cy4": "CY4 TC -1097 quot",
        "A11_W29NS_nonsusy_10d_strings": "Runaway/BF + flat + dNeff",
    }

    y_pos = np.arange(len(audited))[::-1]
    m0_mus = [c["modes"]["mode0_unsequestered"]["mus_count"] for c in audited]
    m1_mus = [c["modes"]["mode1_cc_sequestered"]["mus_count"] for c in audited]
    labels = [short_labels[c["cell_id"]] for c in audited]

    h = 0.36
    ax1.barh(y_pos + h / 2, m0_mus, height=h, color=OI_VERMILION, alpha=0.88, label="Mode 0: Unsequestered (All Waves 14-30)")
    ax1.barh(y_pos - h / 2, m1_mus, height=h, color=OI_BLUE, alpha=0.92, label="Mode 1: CC-Sequestered (Non-CC Cores Only)")

    for i, c in enumerate(audited):
        xmax = max(m0_mus[i], m1_mus[i])
        ax1.text(
            xmax + 0.16,
            y_pos[i],
            noncc_notes[c["cell_id"]],
            va="center",
            ha="left",
            fontsize=8.2,
            color=OI_CHARCOAL,
        )

    ax1.axvline(0.5, color=OI_GRAY, linestyle="--", linewidth=1.0)
    ax1.text(0.55, -0.82, "All 11/11 stay >= 1 non-CC MUS (0 rescued)", fontsize=8.3, color=OI_GRAY, style="italic")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.set_xlim(0, 9.8)
    ax1.set_ylim(-1.1, len(audited) - 0.3)
    ax1.set_xlabel("Exact MARCO Minimal UNSAT Subset (MUS) Count (Z3 = HiGHS MILP)")
    ax1.set_title("(a) Audited String Cells (A1-A11): Mode 0 vs Mode 1 Ablation", fontweight="bold", pad=10)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # ---- Panel (b): Novel & W30 Cells N1-N6 (Mode 1 Status & Open Microscopic Gaps) ----
    ax2 = fig.add_subplot(gs[0, 1])
    novel = [c for c in p1["cells"] if not c["is_audited_cell"]]
    novel_labels = {
        "N1_non_anticanonical_high_tadpole_Ftheory_CY4": "N1: Non-anticanon. CY4",
        "N2_nontoric_noncomponentwise_IIB_KKLT": "N2: Non-comp. IIB AdS",
        "N3_non_TCS_low_b3_codim7_G2": "N3: Singular G2 (b3=2)",
        "N4a_W30D_minimal_flat_5um": "N4a: W30-D Flat 5 um",
        "N4b_W30D_nonminimal_dark_dim": "N4b: W30-D Non-min.",
        "N5a_asymptotic_rolling_quintessence_Strong_dS": "N5a: Strong-dS Rolling",
        "N5b_W30Q_string_quintessence_TCC": "N5b: W30-Q Rolling TCC",
        "N6_nonLagrangian_4D_continuum_UV": "N6: 4D Continuum UV",
    }
    witnesses = p1["mode1_novel_witnesses"]
    yn = np.arange(len(novel))[::-1]

    for i, c in enumerate(novel):
        cid = c["cell_id"]
        m1 = c["modes"]["mode1_cc_sequestered"]
        if m1["z3_status"] == "UNSAT":
            val = m1["mus_count"]
            ax2.barh(yn[i], val, height=0.56, color=OI_VERMILION, alpha=0.9)
            tag = f"UNSAT ({val} non-CC MUS)"
            ax2.text(val + 0.12, yn[i], tag, va="center", ha="left", fontsize=8.4, color=OI_VERMILION, fontweight="bold")
        else:
            ngaps = len(witnesses[cid]["unclosed_microscopic_gaps"])
            ax2.barh(yn[i], ngaps, height=0.56, color=OI_ORANGE, alpha=0.88, hatch="//", edgecolor="#8A5A00", linewidth=0.7)
            tag = f"HOLD ({ngaps} open gaps, 0 survivors)"
            ax2.text(ngaps + 0.12, yn[i], tag, va="center", ha="left", fontsize=8.4, color="#8A5A00", fontweight="bold")

    ax2.set_yticks(yn)
    ax2.set_yticklabels([novel_labels[c["cell_id"]] for c in novel])
    ax2.set_xlim(0, 6.2)
    ax2.set_ylim(-0.8, len(novel) - 0.3)
    ax2.set_xlabel("Non-CC MUS Count (Red) or Unclosed Microscopic Gaps (Orange)")
    ax2.set_title("(b) Novel & Waves 29-30 Corners (Mode 1 Sequestered)", fontweight="bold", pad=10)
    legend_handles = [
        Patch(facecolor=OI_VERMILION, alpha=0.9, label="Mode-1 Non-CC UNSAT (W30-D/Q)"),
        Patch(facecolor=OI_ORANGE, alpha=0.88, hatch="//", edgecolor="#8A5A00", label="Mode-1 SAT Island (HOLD_EXACT_OPEN_GAP)"),
    ]
    ax2.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle(
        "Pillar 1: CC-Sequestered Z3/MILP String Inversion Ablation (Waves 14-30, Mode 0 vs Mode 1)",
        fontsize=13.0,
        fontweight="bold",
        y=0.96,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig1_pillar1_sequestered_ablation_mus_mcs.png"
    pdf_path = FIG_DIR / "fig1_pillar1_sequestered_ablation_mus_mcs.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, metadata={"CreationDate": None})
    plt.close(fig)
    return png_path, pdf_path


def make_fig2(p2: dict[str, Any]) -> tuple[Path, Path]:
    configure_arial_style()
    fig = plt.figure(figsize=(14.8, 6.6))
    gs = GridSpec(2, 2, width_ratios=[1.15, 1.05], hspace=0.38, wspace=0.30, left=0.07, right=0.97, top=0.88, bottom=0.10)

    # ---- Panel (a): Unimodular AS (a, b) Phase Plane (spanning both rows on left) ----
    ax_ab = fig.add_subplot(gs[:, 0])
    a_grid = np.linspace(-1.4, 1.4, 560)
    b_grid = np.linspace(-1.45, 1.15, 520)
    AA, BB = np.meshgrid(a_grid, b_grid)
    UU = 1.0 - 6.0 * AA - 2.0 * BB
    denom_b = (1.0 + BB) ** 2
    denom_u = UU ** 2
    # Mask tiny strips near poles
    mask = (np.abs(1.0 + BB) > 0.015) & (np.abs(UU) > 0.025)
    TB = np.where(mask, 25.0 * (2.0 + 3.0 * BB) / np.where(mask, denom_b, 1.0), np.nan)
    FG = np.where(
        mask,
        (5.0 * (10.0 + 7.0 * BB) / np.where(mask, denom_b, 1.0) - 2.0 * (7.0 * UU + 3.0) / np.where(mask, denom_u, 1.0)) / (90.0 * math.pi),
        np.nan,
    )
    FY = np.where(
        mask,
        -(3.0 * TB + 2.0 * (7.0 * UU + 2.0) / np.where(mask, denom_u, 1.0)) / (160.0 * math.pi),
        np.nan,
    )
    ETA_PHI = np.where(
        mask,
        (TB + 2.0 * (11.0 * UU - 1.0) / np.where(mask, denom_u, 1.0)) / (40.0 * math.pi),
        np.nan,
    )

    # 1. Spin-2 Tachyon half-plane b < 0
    ax_ab.axhspan(-1.45, 0.0, color=OI_VERMILION, alpha=0.11, zorder=0)
    # 2. Tachyon-free quadrant: b >= 0 and 6a + 2b <= 0 (a <= -b/3)
    b_tf = np.linspace(0.0, 1.15, 200)
    ax_ab.fill_betweenx(b_tf, -1.4, -b_tf / 3.0, color=OI_SKY, alpha=0.22, zorder=1)
    # 3. f_y > 0 region (pale yellow-orange)
    fy_pos = np.where(mask & (FY > 0), 1.0, 0.0)
    ax_ab.contourf(AA, BB, fy_pos, levels=[0.5, 1.5], colors=[OI_ORANGE], alpha=0.35, zorder=2)
    # 4. Fig. 10 triple overlap (f_g > 0 & f_y > 0 & eta_phi > 0) in deep Okabe-Ito green
    triple = np.where(mask & (FG > 0) & (FY > 0) & (ETA_PHI > 0), 1.0, 0.0)
    ax_ab.contourf(AA, BB, triple, levels=[0.5, 1.5], colors=[OI_GREEN], alpha=0.88, zorder=3)

    # Pole lines and exact theorem boundaries
    ax_ab.axhline(-1.0, color=OI_GRAY, linestyle="--", linewidth=1.1, zorder=4)
    ax_ab.axhline(0.0, color=OI_CHARCOAL, linestyle="-", linewidth=1.5, zorder=5)
    ax_ab.axhline(-2.0 / 3.0, color=OI_VERMILION, linestyle=":", linewidth=1.3, zorder=5)
    a_pole = (1.0 - 2.0 * b_grid) / 6.0
    ax_ab.plot(a_pole, b_grid, color=OI_GRAY, linestyle="--", linewidth=1.1, zorder=4)
    a_scal = -b_grid / 3.0
    ax_ab.plot(a_scal[b_grid >= 0], b_grid[b_grid >= 0], color=OI_BLUE, linestyle="-.", linewidth=1.1, zorder=4)

    # Key benchmark points
    ax_ab.scatter([0.0], [0.0], color=OI_CHARCOAL, s=55, zorder=7, marker="o")
    ax_ab.scatter([0.3423], [0.0], color=OI_BLUE, s=75, zorder=7, marker="s")
    ax_ab.scatter([0.365], [-0.72], color="white", edgecolor=OI_CHARCOAL, s=65, zorder=7, marker="D", linewidth=1.2)

    # Clean non-overlapping annotations
    ax_ab.annotate("EH (0, 0)\nf_y < 0", xy=(0.0, 0.0), xytext=(-0.45, 0.28),
                   arrowprops=dict(arrowstyle="->", color=OI_CHARCOAL, lw=0.9), fontsize=8.6, fontweight="bold", color=OI_CHARCOAL)
    ax_ab.annotate("Eichhorn f(R)\na* = 0.342", xy=(0.3423, 0.0), xytext=(0.56, 0.25),
                   arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=0.9), fontsize=8.6, fontweight="bold", color=OI_BLUE)
    ax_ab.annotate("Fig. 10 Triple\n(0.365, -0.72)\n100% b < -2/3!", xy=(0.365, -0.72), xytext=(0.62, -0.52),
                   arrowprops=dict(arrowstyle="->", color=OI_GREEN, lw=1.0), fontsize=8.5, fontweight="bold", color="#006B4E")

    ax_ab.text(-1.32, 0.85, "Tachyon-Free Quadrant\n(b >= 0, 6a+2b <= 0)\n100% f_y < 0 (0/100,701)", fontsize=8.5, color="#004C78", fontweight="bold")
    ax_ab.text(0.45, 0.88, "b > 0: Stelle Ghost\n(f_y > 0 needs b > 17.03\n & 6a+2b > 9/7)", fontsize=8.2, color=OI_CHARCOAL)
    ax_ab.text(-1.32, -0.32, "b < 0: Spin-2 Tachyon (m2^2 = k^2/b < 0)", fontsize=8.5, color="#9E3B00", fontweight="bold")
    ax_ab.text(-1.32, -0.63, "Exact bound b = -2/3", fontsize=8.0, color=OI_VERMILION)
    ax_ab.text(-1.32, -1.08, "TT pole b = -1", fontsize=8.0, color=OI_GRAY)
    ax_ab.text(0.67, -1.33, "sigma pole 1-6a-2b=0", fontsize=8.0, color=OI_GRAY)

    ax_ab.set_xlim(-1.4, 1.4)
    ax_ab.set_ylim(-1.45, 1.15)
    ax_ab.set_xlabel("Curvature-Squared Coupling a (R^2)")
    ax_ab.set_ylabel("Ricci-Squared Coupling b (R_mn^2)")
    ax_ab.set_title("(a) Unimodular AS (a, b) Plane: Theorems U1-U3", fontweight="bold", pad=8)
    leg_a = [
        Patch(facecolor=OI_SKY, alpha=0.35, label="Tachyon-free (100% f_y < 0)"),
        Patch(facecolor=OI_ORANGE, alpha=0.45, label="f_y > 0 (all in b < -2/3 or b > 17.03)"),
        Patch(facecolor=OI_GREEN, alpha=0.88, label="f_g>0, f_y>0, f_lam>0 (100% tachyon)"),
    ]
    ax_ab.legend(handles=leg_a, loc="lower left", fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")

    # ---- Panel (b1): Top Yukawa y_t(k) Trans-Planckian Landau Poles ----
    ax_yt = fig.add_subplot(gs[0, 1])
    sub = p2["subplanckian_plot_profiles"]
    tf = p2["transplanckian_unimodular_flows"]
    diff_ref = p2["w29l_diff_invariant_comparison"]["diff_asqg_negative_lambda_ref_flow"]

    ax_yt.plot(sub["log10_GeV"], sub["measured_125p20_yt"], color=OI_CHARCOAL, lw=2.0, label="3-Loop SM (M_t -> M_Pl)")
    ax_yt.plot(tf["U1_EH_Eichhorn13_G0p876"]["plot_profile_step"]["log10_GeV"],
               tf["U1_EH_Eichhorn13_G0p876"]["plot_profile_step"]["yt"],
               color=OI_VERMILION, lw=2.0, label="Unimod. EH (G*=0.876, LP 10^21.9)")
    ax_yt.plot(tf["U2_fR_Eichhorn15_a0p3423"]["plot_profile_step"]["log10_GeV"],
               tf["U2_fR_Eichhorn15_a0p3423"]["plot_profile_step"]["yt"],
               color=OI_ORANGE, lw=2.0, linestyle="--", label="Unimod. f(R) (a*=0.342, LP 10^20.8)")
    ax_yt.plot(tf["U4_symbreak_2007_TypeI"]["plot_profile_step"]["log10_GeV"],
               tf["U4_symbreak_2007_TypeI"]["plot_profile_step"]["yt"],
               color=OI_PURPLE, lw=1.8, linestyle=":", label="Unimod. Type I (LP 10^19.9)")
    ax_yt.plot(diff_ref["profile_log10_GeV"], diff_ref["profile_yt"],
               color=OI_GREEN, lw=2.0, label="Diff-ASQG ref (Lambda* < 0, AF)")

    ax_yt.axvline(math.log10(1.22e19), color=OI_GRAY, linestyle="--", lw=1.0)
    ax_yt.axhline(math.sqrt(4.0 * math.pi), color=OI_VERMILION, linestyle=":", lw=1.0, alpha=0.7)
    ax_yt.text(18.75, 3.15, "M_Pl", fontsize=8.3, color=OI_GRAY, ha="right")
    ax_yt.text(11.3, math.sqrt(4.0 * math.pi) - 0.34, "Perturbativity wall y_t = sqrt(4 pi)", fontsize=8.0, color=OI_VERMILION)
    ax_yt.set_xlim(2.2, 23.0)
    ax_yt.set_ylim(0.0, 3.85)
    ax_yt.set_ylabel("Top Yukawa y_t(k)")
    ax_yt.set_title("(b) 3-Loop 5-Coupling SM + Unimodular AS: Top-Yukawa Landau Pole", fontweight="bold", pad=7)
    ax_yt.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax_yt.grid(True, linestyle=":", alpha=0.45)
    ax_yt.spines["top"].set_visible(False)
    ax_yt.spines["right"].set_visible(False)

    # ---- Panel (b2): Higgs Quartic lambda_H(k) & Pole Mass Prediction ----
    ax_lam = fig.add_subplot(gs[1, 1])
    ax_lam.plot(sub["log10_GeV"], sub["measured_125p20_lambda"], color=OI_BLUE, lw=2.1,
                label="Measured SM (M_H=125.20, M_t=172.57 GeV)")
    ax_lam.plot(sub["log10_GeV"], sub["critical_128p54_lambda"], color=OI_VERMILION, lw=2.0, linestyle="--",
                label="Unimod./ASQG lam(M_Pl)=0 (m_H=128.54 GeV)")
    ax_lam.axhline(0.0, color=OI_CHARCOAL, lw=0.9, linestyle="-")
    ax_lam.axvline(math.log10(1.22e19), color=OI_GRAY, lw=1.0, linestyle="--")

    zero_x = math.log10(p2["sm_3loop_benchmarks"]["w29l_requested_172p57"]["lambda_zero_crossing_GeV"])
    ax_lam.scatter([zero_x], [0.0], color=OI_BLUE, s=42, zorder=6)
    ax_lam.annotate("lam = 0 at 4.52e10 GeV", xy=(zero_x, 0.0), xytext=(zero_x - 4.8, -0.028),
                    arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=0.9), fontsize=8.3, color=OI_BLUE, fontweight="bold")
    ax_lam.text(
        13.2, 0.078,
        "PDG 2026 (M_t=172.1 +/- 0.6 GeV):\n"
        "m_H(lam=0) = 127.55 +/- 1.47 GeV\n"
        "(+1.64 sigma vs 125.13 +/- 0.11)",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC"),
    )

    ax_lam.set_xlim(2.2, 20.0)
    ax_lam.set_ylim(-0.04, 0.155)
    ax_lam.set_xlabel("RG Scale log10(k / GeV)")
    ax_lam.set_ylabel("Higgs Quartic lambda_H(k)")
    ax_lam.set_title("(c) 3-Loop SM Higgs Quartic Running & Boundary Mass", fontweight="bold", pad=7)
    ax_lam.legend(loc="upper right", fontsize=7.9, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax_lam.grid(True, linestyle=":", alpha=0.45)
    ax_lam.spines["top"].set_visible(False)
    ax_lam.spines["right"].set_visible(False)

    fig.suptitle(
        "Pillar 2 & 3: Unimodular Asymptotic Safety Obstruction Plane & 3-Loop 5-Coupling SM Flow",
        fontsize=13.0,
        fontweight="bold",
        y=0.96,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig2_pillar2_3_unimodular_as_sm_link1.png"
    pdf_path = FIG_DIR / "fig2_pillar2_3_unimodular_as_sm_link1.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, metadata={"CreationDate": None})
    plt.close(fig)
    return png_path, pdf_path


def verify_pdf_arial_only(pdf_path: Path) -> tuple[bool, list[str]]:
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.strip().splitlines()[2:]
    fonts = [line.split()[0] for line in lines if line.strip()]
    arial_only = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)
    return arial_only, fonts


def run_figures() -> dict[str, Any]:
    p1 = json.loads((RESULTS_DIR / "pillar1_z3_milp_ablation.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_unimodular_as_3loop_sm.json").read_text(encoding="utf-8"))

    f1_png, f1_pdf = make_fig1(p1)
    f2_png, f2_pdf = make_fig2(p2)

    a1, fonts1 = verify_pdf_arial_only(f1_pdf)
    a2, fonts2 = verify_pdf_arial_only(f2_pdf)

    meta = {
        "schema_version": "wave31_ab_figures_meta_v1",
        "figures_count": 2,
        "figures_300dpi": True,
        "figures_arial_only": bool(a1 and a2),
        "figures": [
            {
                "png": str(f1_png.relative_to(TRACK_DIR)),
                "pdf": str(f1_pdf.relative_to(TRACK_DIR)),
                "dpi": 300,
                "arial_only": a1,
                "pdffonts": fonts1,
            },
            {
                "png": str(f2_png.relative_to(TRACK_DIR)),
                "pdf": str(f2_pdf.relative_to(TRACK_DIR)),
                "dpi": 300,
                "arial_only": a2,
                "pdffonts": fonts2,
            },
        ],
    }
    (RESULTS_DIR / "figures_meta.json").write_text(
        json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return meta


if __name__ == "__main__":
    m = run_figures()
    print(f"Figures built: count={m['figures_count']}, arial_only={m['figures_arial_only']}")
    for f in m["figures"]:
        print(" ", f["pdf"], "->", f["pdffonts"])
