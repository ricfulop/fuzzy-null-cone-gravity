"""Publication-quality 300-dpi PNG + Arial-only vector PDF figure generator
for Wave 31 Track W31-A.

All plotted values are read directly from results/pillar1..4.json.
Uses Okabe-Ito colorblind-safe palette and strict Arial typography (verified via pdffonts).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Okabe-Ito colorblind-safe palette
OI_BLACK = "#1F2933"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_GREEN = "#009E73"
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_GRAY = "#6B7280"


def _configure_arial_style() -> None:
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
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "axes.unicode_minus": False,
            "axes.edgecolor": OI_BLACK,
            "axes.linewidth": 0.9,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.0,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def make_fig1(p1: Dict[str, Any], p2: Dict[str, Any], out_dir: Path) -> None:
    """Figure 1: (a) CC radiative & phase-transition overshoots across sequestering & UG;
    (b) 4-form membrane WGC ceiling (LPP23) & Omnia Sequestra future e-fold wall (CLP19)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # --- Panel (a): Overshoot above Lambda_obs (dex) ---
    labels = [
        "KPS16 dS->dS see-saw (QCD)",
        "KPS16 dS->dS see-saw (EW)",
        "KPSZ15 grav. loop M=1 TeV",
        "KPSZ15 grav. loop M=10 TeV",
        "UG PT pre-tuning (QCD)",
        "UG PT pre-tuning (EW 1-loop)",
        "UG PT pre-tuning (EW tree)",
        "KPS16 dS->dS see-saw (GUT)",
        "KPSZ15 grav. loop M=10^10 GeV",
        "KPSZ15 grav. loop M=GUT",
        "UG PT pre-tuning (GUT)",
        "Naive GR Planck M_P^4",
    ]
    vals = [
        p1["kps16_bubble_phase_transitions"]["dS_QCD_to_dS_today"]["log10_seesaw_Lambda_flux_over_H0sq"],
        p1["kps16_bubble_phase_transitions"]["dS_EW_to_dS_today"]["log10_seesaw_Lambda_flux_over_H0sq"],
        p1["graviton_loop_noncancellation_kp16"]["TeV_1"]["overshoot_M6_dex"],
        p1["graviton_loop_noncancellation_kp16"]["TeV_10"]["overshoot_M6_dex"],
        p2["phase_transition_pretuning_wall"]["QCD_bag_0p2GeV4"]["required_Lambda_int_pretuning_dex"],
        p2["phase_transition_pretuning_wall"]["EW_1loop_CW_top_3mt4_over_16pi2"]["required_Lambda_int_pretuning_dex"],
        p2["phase_transition_pretuning_wall"]["EW_tree_mH2v2_over_8"]["required_Lambda_int_pretuning_dex"],
        p1["kps16_bubble_phase_transitions"]["dS_GUT_to_dS_today"]["log10_seesaw_Lambda_flux_over_H0sq"],
        p1["graviton_loop_noncancellation_kp16"]["Intermediate_1e10"]["overshoot_M6_dex"],
        p1["graviton_loop_noncancellation_kp16"]["GUT_1e16"]["overshoot_M6_dex"],
        p2["phase_transition_pretuning_wall"]["GUT_1e16GeV4"]["required_Lambda_int_pretuning_dex"],
        p1["matter_loop_sequestering"]["Planck_MP"]["overshoot_vs_Lambda_obs_dex"],
    ]
    colors = [
        OI_SKY,
        OI_SKY,
        OI_VERMILION,
        OI_VERMILION,
        OI_BLUE,
        OI_BLUE,
        OI_BLUE,
        OI_SKY,
        OI_VERMILION,
        OI_VERMILION,
        OI_BLUE,
        OI_GRAY,
    ]
    y = np.arange(len(labels))
    ax1.barh(y, vals, color=colors, edgecolor=OI_BLACK, linewidth=0.6, height=0.68)
    ax1.axvline(0.0, color=OI_GREEN, linestyle="--", linewidth=1.1)
    for yi, v in zip(y, vals):
        ax1.text(v + 1.6, yi, f"+{v:.1f} dex", va="center", ha="left", fontsize=7.6, color=OI_BLACK)

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.0)
    ax1.set_xlim(0, 144)
    ax1.set_xlabel("Magnitude above observed dark energy  log10(|Delta V| / Lambda_obs)  [dex]")
    ax1.grid(axis="x", linestyle=":", alpha=0.45, color=OI_GRAY)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.text(-0.24, 1.03, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", color=OI_BLACK)

    # Manual legend patches
    from matplotlib.patches import Patch

    legend_handles = [
        Patch(facecolor=OI_VERMILION, edgecolor=OI_BLACK, label="KPSZ15 graviton loops (KP16 M^6/2M_P^2)"),
        Patch(facecolor=OI_BLUE, edgecolor=OI_BLACK, label="Unimodular PT pre-tuning (partial Lambda_int=0)"),
        Patch(facecolor=OI_SKY, edgecolor=OI_BLACK, label="KPS16 dS->dS see-saw flux (Lambda_flux/H_0^2)"),
        Patch(facecolor=OI_GRAY, edgecolor=OI_BLACK, label="GR Planck vacuum reference"),
    ]
    ax1.legend(handles=legend_handles, loc="lower right", frameon=True, framealpha=0.94, fontsize=7.3)

    # --- Panel (b): LPP23 Membrane WGC Ceiling vs N 4-Forms + CLP19 OS E-Fold Inset Box ---
    N_grid = np.logspace(0.0, 2.8, 300)
    wgc_curve = (9.0 * math.e * math.pi / (32.0 * N_grid)) ** 0.25

    ax2.axhspan(1.0, 1.45, color=OI_GREEN, alpha=0.12, label="Membrane WGC satisfied (M_P q / tau >= 1)")
    ax2.axhspan(0.0, 1.0, color=OI_VERMILION, alpha=0.09, label="Membrane WGC violated (M_P q / tau < 1)")
    ax2.axhline(1.0, color=OI_BLACK, linestyle="--", linewidth=1.0)
    ax2.plot(N_grid, wgc_curve, color=OI_BLUE, linewidth=2.0, label="LPP23 Eq. (6.29): (9 e pi / 32 N)^(1/4)")

    wgc_pts = p1["four_form_membrane_nucleation_lpp23"]["bp_membrane_wgc_ceiling"]
    pt_ns = [2, 3, 10, 50, 100, 500]
    pt_ys = [wgc_pts[f"N_{n}"]["max_MP_q_over_tau"] for n in pt_ns]
    pt_cols = [OI_GREEN if yv >= 1.0 else OI_VERMILION for yv in pt_ys]
    ax2.scatter(pt_ns, pt_ys, c=pt_cols, edgecolor=OI_BLACK, s=46, zorder=5)

    offsets = {
        2: (9, 6, "left"),
        3: (9, -3, "left"),
        10: (9, 6, "left"),
        50: (-9, -1, "right"),
        100: (9, 7, "left"),
        500: (-8, -15, "right"),
    }
    for n, yv in zip(pt_ns, pt_ys):
        dx, dy, ha = offsets[n]
        ax2.annotate(
            f"N={n}: {yv:.2f}",
            xy=(n, yv),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.6,
            ha=ha,
            color=OI_BLACK,
        )

    # Callout box for Omnia Sequestra future e-folds (CLP19)
    os_pl = p1["omnia_sequestra_uv_divergence_clp19"]["Planck_MP"]["min_future_efolds"]
    os_gut = p1["omnia_sequestra_uv_divergence_clp19"]["GUT_1e16GeV"]["min_future_efolds"]
    os_ew = p1["omnia_sequestra_phase_transition_efolds_clp19"]["EW_z1e15"]["min_future_efolds"]
    os_qcd = p1["omnia_sequestra_phase_transition_efolds_clp19"]["QCD_z1e12"]["min_future_efolds"]
    os_text = (
        "Omnia Sequestra (CLP19) Future e-Fold Floor\n"
        f"  Planck cutoff M_P:   >= {os_pl:.1f} e-folds\n"
        f"  GUT cutoff 10^16 GeV: >= {os_gut:.1f} e-folds\n"
        f"  EW transition:       >= {os_ew:.1f} e-folds\n"
        f"  QCD transition:      >= {os_qcd:.1f} e-folds\n"
        "  + unresolved +/- sqrt branch ambiguity"
    )
    ax2.text(
        0.04,
        0.06,
        os_text,
        transform=ax2.transAxes,
        fontsize=7.4,
        va="bottom",
        ha="left",
        color=OI_BLACK,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F8FAFC", "edgecolor": OI_GRAY, "linewidth": 0.8},
    )

    ax2.set_xscale("log")
    ax2.set_xlim(1.3, 950)
    ax2.set_ylim(0.0, 1.38)
    ax2.set_xlabel("Number of 4-forms  N  (Bousso-Polchinski flux landscape)")
    ax2.set_ylabel("Max allowed  M_P q / tau  for Minkowski stability")
    ax2.grid(True, which="major", linestyle=":", alpha=0.45, color=OI_GRAY)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.3)
    ax2.text(-0.14, 1.03, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", color=OI_BLACK)

    fig.tight_layout(w_pad=2.2)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"fig1_sequestering_unimodular_cc_and_uv_obstructions.{ext}", dpi=300)
    plt.close(fig)


def make_fig2(p3: Dict[str, Any], p4: Dict[str, Any], out_dir: Path) -> None:
    """Figure 2: (a) Zero-throat (Q_throat = 0) W29-G Tadpole Conjecture audit under CC oracle;
    (b) Non-CC cosmological & inflationary margins in dex (W28-B2 CMP, UG BBN, KP14/CLP19 inflation)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # --- Panel (a): Zero-Throat Q_O^quot vs Flux Moduli (W29-G under CC Oracle) ---
    geoms = [
        g
        for g in p3["w28_b2_and_w29_g_unlock_audit"]["w29_g_zero_throat_audit"]
        if g["flux_moduli_count"] > 0
    ]
    n_grid = np.logspace(0.8, 5.7, 300)
    ax1.fill_between(n_grid, n_grid / 3.0, 1e6, color=OI_GREEN, alpha=0.08)
    ax1.fill_between(n_grid, 1.0, n_grid / 3.0, color=OI_VERMILION, alpha=0.09)
    ax1.plot(n_grid, n_grid / 3.0, color=OI_VERMILION, linestyle="-", linewidth=1.6, label="Tadpole Conjecture  Q_O^quot = (1/3) n_mod")
    ax1.plot(n_grid, 0.44 * n_grid, color=OI_ORANGE, linestyle="--", linewidth=1.3, label="Refined TC  Q_O^quot = 0.44 n_mod")
    ax1.plot(n_grid, n_grid / 4.0, color=OI_GRAY, linestyle=":", linewidth=1.2, label="Whitney/CY4 slope  Q_O^quot = (1/4) n_mod")

    short_names = {
        "CMMNS26_Ex1_347_11": ("CMMNS26 (347,11)\nQ_rem=-2 no anti-D3", (8, -20, "left")),
        "KS_local_SO8_491_11": ("KS (491,11)\nJain I_Q=0", (-4, 14, "left")),
        "KS_local_SO8_11_491": ("KS (11,491)\nJain I_Q=0", (0, 14, "center")),
        "CGLP24_FI_Whitney_4_100": ("CGLP24 (-5.3)", (-10, 0, "right")),
        "CQV20_Whitney_2_132": ("CQV20 (-59.7)", (9, -12, "left")),
        "BBGL20_CP3_CY4": ("BBGL20 (-321)", (-10, 10, "right")),
        "CQSV22_Whitney_11_491": ("CQSV22 (-1097)", (9, -12, "left")),
        "TW15_M_max_252_0_303148": ("TW15 (-25197)", (-12, 14, "right")),
        "WANG20_max_h11_303148_0_252": ("WANG20 (R1)\ng_s~O(1), 0 stab/SM", (10, -5, "left")),
    }
    for g in geoms:
        gid = g["geometry_id"]
        if gid == "KS_exchange_491_11_h11m1":
            continue  # overlaps KS_local_SO8_491_11 at (11, 251) vs (11, 252)
        x = g["flux_moduli_count"]
        y = g["Q_O_quot"]
        backfire = g["tc_backfire_at_zero_throat"]
        if gid == "WANG20_max_h11_303148_0_252":
            col, marker = OI_SKY, "D"
        elif backfire:
            col, marker = OI_VERMILION, "o"
        else:
            col, marker = OI_BLUE, "s"
        ax1.scatter([x], [y], c=col, marker=marker, edgecolor=OI_BLACK, s=52, zorder=5)
        lbl, (dx, dy, ha) = short_names[gid]
        ax1.annotate(
            lbl,
            xy=(x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.9,
            ha=ha,
            color=OI_BLACK,
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(5, 8.0e5)
    ax1.set_ylim(8, 3.8e5)
    ax1.set_xlabel("Flux-stabilized moduli  h^(2,1) or h^(3,1)")
    ax1.set_ylabel("Quotient D3 tadpole  Q_O^quot = chi(Y_4) / 24")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color=OI_GRAY)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.9)
    ax1.text(-0.14, 1.03, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", color=OI_BLACK)

    # --- Panel (b): Non-CC Cosmology & Inflation Margin Audit (dex vs threshold = 0) ---
    dkmmr = p3["w28_b2_and_w29_g_unlock_audit"]["w28_b2_dkmmr21_ads_audit"]
    inf_sc = p4["inflation_vs_sequestering"]["scenarios"]
    bbn = p4["ppn_fifth_force_bbn_metastability"]["bbn"]

    bar_labels = [
        "DKMMR21 h11=113b CMP",
        "DKMMR21 h11=214 CMP",
        "DKMMR21 h11=113a CMP",
        "DKMMR21 h11=81 CMP",
        "DKMMR21 h11=51 CMP",
        "Infl. late residue (GUT, T_RH=10^15)",
        "Infl. late residue (Starobinsky)",
        "Infl. late residue (Low 10^10 GeV)",
        "Untuned UG QCD / rho_BBN (1 MeV)",
        "Untuned UG EW / rho_BBN (1 MeV)",
    ]
    # Sign convention: FAIL/VIOLATION shown as distance from 0;
    # Wait: use exact physical signed log10(quantity / threshold):
    # - For CMP: log10(m_mod / 30 TeV) < 0 => FAIL (too light)
    # - For Inflation late residue: log10(|Lambda_inf| / Lambda_obs) < 0 => PASS (suppressed far below Lambda_obs!)
    # - For Untuned UG BBN: log10(Delta V / rho_BBN) > 0 => FAIL (exceeds BBN radiation density!)
    bar_vals = [
        dkmmr[3]["cmp_deficit_dex"],
        dkmmr[4]["cmp_deficit_dex"],
        dkmmr[2]["cmp_deficit_dex"],
        dkmmr[1]["cmp_deficit_dex"],
        dkmmr[0]["cmp_deficit_dex"],
        inf_sc[0]["log10_Lambda_inf_over_Lambda_obs"],
        inf_sc[2]["log10_Lambda_inf_over_Lambda_obs"],
        inf_sc[4]["log10_Lambda_inf_over_Lambda_obs"],
        bbn["log10_untuned_ug_QCD_over_rho_BBN"],
        bbn["log10_untuned_ug_EW_over_rho_BBN"],
    ]
    bar_cols = [
        OI_VERMILION,
        OI_VERMILION,
        OI_VERMILION,
        OI_VERMILION,
        OI_VERMILION,
        OI_GREEN,
        OI_GREEN,
        OI_GREEN,
        OI_ORANGE,
        OI_ORANGE,
    ]
    y2 = np.arange(len(bar_labels))
    ax2.barh(y2, bar_vals, color=bar_cols, edgecolor=OI_BLACK, linewidth=0.6, height=0.68)
    ax2.axvline(0.0, color=OI_BLACK, linestyle="--", linewidth=1.0)

    for yi, v in zip(y2, bar_vals):
        if v < 0:
            ax2.text(v - 1.8, yi, f"{v:.1f}", va="center", ha="right", fontsize=7.5, color=OI_BLACK)
        else:
            ax2.text(v + 1.8, yi, f"+{v:.1f}", va="center", ha="left", fontsize=7.5, color=OI_BLACK)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(bar_labels, fontsize=7.8)
    ax2.set_xlim(-110, 36)
    ax2.set_xlabel("Signed ratio to physical threshold  log10(value / bound)  [dex]")
    ax2.grid(axis="x", linestyle=":", alpha=0.45, color=OI_GRAY)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    from matplotlib.patches import Patch

    leg2 = [
        Patch(facecolor=OI_VERMILION, edgecolor=OI_BLACK, label="DKMMR21 SUSY AdS fails CMP (<0 FAIL)"),
        Patch(facecolor=OI_GREEN, edgecolor=OI_BLACK, label="Sequestered infl. residue (<0 PASS)"),
        Patch(facecolor=OI_ORANGE, edgecolor=OI_BLACK, label="Untuned UG violates BBN (>0 FAIL)"),
    ]
    ax2.legend(handles=leg2, loc="upper left", frameon=True, framealpha=0.95, fontsize=7.0)
    ax2.text(-0.26, 1.03, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", color=OI_BLACK)

    fig.tight_layout(w_pad=2.2)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"fig2_string_unlock_obstructions_and_inflation_audit.{ext}", dpi=300)
    plt.close(fig)


def main() -> None:
    _configure_arial_style()
    track_dir = Path(__file__).resolve().parent
    res_dir = track_dir / "results"
    fig_dir = track_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    p1 = json.loads((res_dir / "pillar1_sequestering.json").read_text(encoding="utf-8"))
    p2 = json.loads((res_dir / "pillar2_unimodular_uv_link1.json").read_text(encoding="utf-8"))
    p3 = json.loads((res_dir / "pillar3_string_unlock.json").read_text(encoding="utf-8"))
    p4 = json.loads((res_dir / "pillar4_cosmo_ir.json").read_text(encoding="utf-8"))

    make_fig1(p1, p2, fig_dir)
    make_fig2(p3, p4, fig_dir)
    print(f"Generated 2 figures (PNG + PDF) in {fig_dir}")


if __name__ == "__main__":
    main()
