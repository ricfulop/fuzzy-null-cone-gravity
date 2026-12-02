#!/usr/bin/env python3
"""Generate Wave 11 Pillar 4 publication figures (300-dpi PNG, PDF, SVG; strictly Arial).

Reads verified JSON outputs (`module4a_results.json` and `module4b_results.json`)
and builds three colorblind-safe Okabe-Ito figures inside `figures/` with zero
`$...$` mathtext so `pdffonts` reports strictly `ArialMT` and `Arial-BoldMT`
and `pdftotext` contains zero `???` glyph substitutions.
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon
import numpy as np

from common_w11_p4 import (
    FIG_DIR,
    OKABE_ITO,
    PILLAR4_W11_DIR,
    append_decision,
    apply_arial_pub_style,
    assert_no_banned_tokens,
    save_figure_triplet,
)


def _cov_ellipse(
    ax: Any,
    w0: float,
    wa: float,
    sigma_w0: float,
    sigma_wa: float,
    rho: float,
    color: str,
    alpha_fill: float = 0.16,
    linestyle: str = "-",
    linewidth: float = 1.6,
    label: str | None = None,
    n_sigma_scale: float = 1.515,
) -> None:
    """Draw 68.3% 2D confidence ellipse parameterized by (sigma_w0, sigma_wa, rho)."""
    cov = np.array(
        [
            [sigma_w0**2, rho * sigma_w0 * sigma_wa],
            [rho * sigma_w0 * sigma_wa, sigma_wa**2],
        ],
        dtype=float,
    )
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta_deg = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
    width = 2.0 * n_sigma_scale * math.sqrt(vals[0])
    height = 2.0 * n_sigma_scale * math.sqrt(vals[1])
    fill_e = Ellipse(
        (w0, wa),
        width=width,
        height=height,
        angle=theta_deg,
        facecolor=color,
        edgecolor="none",
        alpha=alpha_fill,
        zorder=2,
    )
    edge_e = Ellipse(
        (w0, wa),
        width=width,
        height=height,
        angle=theta_deg,
        facecolor="none",
        edgecolor=color,
        linestyle=linestyle,
        linewidth=linewidth,
        label=label,
        zorder=3,
    )
    ax.add_patch(fill_e)
    ax.add_patch(edge_e)


def _verify_pdf_no_missing_glyphs(pdf_path: Path) -> None:
    """Check `pdftotext` output for `???` glyph substitution artifacts."""
    proc = subprocess.run(
        ["pdftotext", str(pdf_path), "-"],
        check=True,
        capture_output=True,
        text=True,
    )
    if "???" in proc.stdout:
        raise RuntimeError(f"Missing font glyph '???' detected by pdftotext in {pdf_path.name}")


def make_figure1_flrw_models(m4a: Dict[str, Any]) -> Dict[str, Any]:
    """Figure 1: CPL (w0, wa) trajectories for Models A/B/C + multi-survey tension breakdown."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.65))
    fig.subplots_adjust(left=0.065, right=0.98, top=0.865, bottom=0.145, wspace=0.27)

    # --- Panel A: CPL (w0, wa) plane ---
    w0_min, w0_max = -1.24, -0.52
    wa_min, wa_max = -1.95, 0.70

    poly_all = Polygon(
        [[-1.0, 0.0], [w0_max, -1.0 - w0_max], [w0_max, wa_max], [-1.0, wa_max]],
        closed=True,
        facecolor=OKABE_ITO["sky_blue"],
        alpha=0.22,
        edgecolor="none",
        label="Isolated S_dS GSL (all a: w0 >= -1, w0+wa >= -1)",
        zorder=1,
    )
    poly_z3 = Polygon(
        [[-1.0, 0.0], [w0_max, (-1.0 - w0_max) / 0.75], [w0_max, -1.0 - w0_max]],
        closed=True,
        facecolor=OKABE_ITO["bluish_green"],
        alpha=0.14,
        edgecolor="none",
        zorder=1,
    )
    ax1.add_patch(poly_all)
    ax1.add_patch(poly_z3)
    w0_line = np.linspace(-1.0, w0_max, 120)
    ax1.plot([-1.0, -1.0], [0.0, wa_max], color=OKABE_ITO["blue"], lw=1.4, ls="--", zorder=2)
    ax1.plot(w0_line, -1.0 - w0_line, color=OKABE_ITO["blue"], lw=1.4, ls="--", zorder=2)

    desi_map = {r["label"]: r for r in m4a["desi_datasets_ref"]}
    for lbl, col, ls in [
        ("DESI DR2 + CMB + Pantheon+", OKABE_ITO["orange"], "-"),
        ("DESI DR2 + CMB + DESY5", OKABE_ITO["vermilion"], "-"),
        ("DESI DR2 + CMB + Union3", OKABE_ITO["reddish_purple"], "-"),
    ]:
        r = desi_map[lbl]
        _cov_ellipse(
            ax1,
            r["w0"],
            r["wa"],
            r["sigma_w0"],
            r["sigma_wa_sym"],
            rho=-0.88,
            color=col,
            alpha_fill=0.14,
            linestyle=ls,
            linewidth=1.5,
            label=lbl.replace("DESI DR2 + CMB + ", "DR2+"),
        )
        ax1.plot([r["w0"]], [r["wa"]], marker="o", ms=4.5, color=col, zorder=5)

    # Euclid + Roman Stage-IV ellipses at DR2+DESY5 & LCDM fiducials
    s4 = m4a["stage4_forecasts_ref"][1]
    dr2_d5 = desi_map["DESI DR2 + CMB + DESY5"]
    _cov_ellipse(
        ax1,
        dr2_d5["w0"],
        dr2_d5["wa"],
        s4["sigma_w0"],
        s4["sigma_wa"],
        rho=-0.88,
        color=OKABE_ITO["black"],
        alpha_fill=0.16,
        linestyle="-",
        linewidth=1.6,
        label="Euclid+Roman+CMB (68% forecast)",
    )
    _cov_ellipse(
        ax1,
        -1.0,
        0.0,
        s4["sigma_w0"],
        s4["sigma_wa"],
        rho=-0.88,
        color=OKABE_ITO["black"],
        alpha_fill=0.10,
        linestyle=":",
        linewidth=1.3,
    )

    ax1.plot([-1.0], [0.0], marker="*", ms=12.0, color=OKABE_ITO["black"], zorder=8, label="LambdaCDM (-1, 0)")

    # Model A: Thawing moduli p = 0.5 .. 3.0
    a_w0 = [r["projected_w0_cpl"] for r in m4a["model_a_thawing_quintessence"]["p_scan"]]
    a_wa = [r["projected_wa_cpl"] for r in m4a["model_a_thawing_quintessence"]["p_scan"]]
    ax1.plot(a_w0, a_wa, "-s", color=OKABE_ITO["blue"], lw=2.0, ms=4.6, zorder=7, label="Model A: Thawing moduli (p=0.5..3)")

    # Model B: RVH curve & CMB-allowed |nu| <= 1e-3 box
    b_rows = m4a["model_b_running_vacuum"]["nu_scan"]
    b_in = [r for r in b_rows if abs(r["nu"]) <= 0.02 + 1e-12]
    ax1.plot(
        [r["projected_w0_cpl"] for r in b_in],
        [r["projected_wa_cpl"] for r in b_in],
        "--",
        color=OKABE_ITO["grey"],
        lw=1.7,
        zorder=6,
        label="Model B: RVH unrestricted |nu|<=0.02",
    )
    b_cmb = m4a["model_b_running_vacuum"]["best_within_cmb_bound_abs_nu_le_1e_3"]
    ax1.plot(
        [b_cmb["projected_w0_cpl"]],
        [b_cmb["projected_wa_cpl"]],
        marker="^",
        ms=7.0,
        color=OKABE_ITO["yellow"],
        markeredgecolor=OKABE_ITO["black"],
        zorder=9,
        label="Model B (|nu|<=1e-3 CMB/BBN bound)",
    )

    # Model C: Horizon-to-matter apparent low-z distance CPL for w0_micro=-0.88 & -0.85
    for w0m, ls_c, mk_c, lbl_c in [
        (-0.88, "-", "D", "Model C apparent BAO/SNe (w0=-0.88)"),
        (-0.85, "-.", "P", "Model C apparent BAO/SNe (w0=-0.85)"),
    ]:
        c_rows = [r for r in m4a["model_c_horizon_matter_exchange"]["scan"] if abs(r["w0_micro"] - w0m) < 1e-9]
        cw0 = [r["low_z_only_distance_cpl"]["w0_cpl"] for r in c_rows]
        cwa = [r["low_z_only_distance_cpl"]["wa_cpl"] for r in c_rows]
        ax1.plot(cw0, cwa, linestyle=ls_c, marker=mk_c, color=OKABE_ITO["bluish_green"], lw=2.1, ms=5.0, zorder=8, label=lbl_c)

    # Annotations carefully placed in clear space
    ax1.annotate(
        "Model C (w0=-0.88, beta=0.15)\nlow-z BAO+SNe: 0.55 sigma\n(apparent EoS: 0.07 sigma)",
        xy=(-0.806, -0.724),
        xytext=(-1.21, -0.90),
        fontsize=7.8,
        fontweight="bold",
        color=OKABE_ITO["bluish_green"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#F3FAF8", ec=OKABE_ITO["bluish_green"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["bluish_green"], lw=1.0),
        zorder=10,
    )
    ax1.annotate(
        "Model B pinned near (-1,0)\nunder |nu|<=1e-3 (3.88 sigma)",
        xy=(b_cmb["projected_w0_cpl"], b_cmb["projected_wa_cpl"]),
        xytext=(-1.22, 0.34),
        fontsize=7.7,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.23", fc="#FFFDF0", ec=OKABE_ITO["grey"], lw=0.7),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["grey"], lw=0.9),
        zorder=10,
    )
    ax1.annotate(
        "Model A (p=3): 2.72 sigma\n(Stage IV: 8.02 sigma)",
        xy=(a_w0[-1], a_wa[-1]),
        xytext=(-0.74, 0.25),
        fontsize=7.7,
        fontweight="bold",
        color=OKABE_ITO["blue"],
        bbox=dict(boxstyle="round,pad=0.23", fc="#F3F8FC", ec=OKABE_ITO["blue"], lw=0.7),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["blue"], lw=0.9),
        zorder=10,
    )
    ax1.text(
        -0.55,
        -1.56,
        "CMB anchor splits degeneracy:\n6.60 sigma (w_shift) / 25.4 sigma\n(fixed-Om0 CPL at (-0.85, 0.15))",
        ha="right",
        fontsize=7.3,
        color=OKABE_ITO["vermilion"],
        bbox=dict(boxstyle="round,pad=0.24", fc="#FFF7F4", ec=OKABE_ITO["vermilion"], lw=0.7),
        zorder=10,
    )

    ax1.set_title("A. CPL (w0, wa) Fit: Models A/B/C vs DESI DR2 & Stage IV", fontweight="bold", pad=10)
    ax1.set_xlabel("CPL equation-of-state w0")
    ax1.set_ylabel("CPL slope wa")
    ax1.set_xlim(w0_min, w0_max)
    ax1.set_ylim(wa_min, wa_max)
    ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.5, ncol=1)

    # --- Panel B: Multi-dataset 2D Tension Comparison ---
    rows_sum = m4a["all_desi_datasets_summary"]
    sel_labels = [
        ("DESI DR1 + CMB + DESY5", "DR1+DESY5"),
        ("DESI DR2 + CMB + Pantheon+", "DR2+Panth+"),
        ("DESI DR2 + CMB + DESY5", "DR2+DESY5"),
        ("DESI DR2 + CMB + Union3", "DR2+Union3"),
        ("Euclid + Roman HLS/SNe + CMB (fid. DESI-DR2 DESY5)", "Euclid+Roman\n(fid. DR2)"),
    ]
    row_by_name = {r["dataset"]: r for r in rows_sum}
    models = [
        ("LCDM_2d_rho_neg088_sigma", "LambdaCDM (-1, 0)", OKABE_ITO["black"]),
        ("ModelA_p3_2d_rho_neg088_sigma", "Model A (thawing p=3)", OKABE_ITO["blue"]),
        ("ModelB_nu_neg1e3_2d_rho_neg088_sigma", "Model B (RVH |nu|<=1e-3)", OKABE_ITO["grey"]),
        ("ModelC_apparent_eos_2d_rho_neg088_sigma", "Model C (apparent low-z)", OKABE_ITO["bluish_green"]),
        ("ModelC_cmb_anchored_wshift_2d_rho_neg088_sigma", "Model C (CMB-anchored w_eff)", OKABE_ITO["vermilion"]),
    ]

    x = np.arange(len(sel_labels), dtype=float)
    width = 0.16
    offsets = np.linspace(-2.0 * width, 2.0 * width, len(models))
    for (key, m_lbl, col), off in zip(models, offsets):
        vals = [float(row_by_name[full][key]) for full, _ in sel_labels]
        bars = ax2.bar(x + off, vals, width=width * 0.92, color=col, alpha=0.88, edgecolor=OKABE_ITO["black"], linewidth=0.5, label=m_lbl, zorder=4)
        for idx, (b, v) in enumerate(zip(bars, vals)):
            if idx in (2, 4) or key == "ModelC_apparent_eos_2d_rho_neg088_sigma":
                ax2.text(b.get_x() + b.get_width() / 2.0, v + 0.25, f"{v:.1f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=col, rotation=90 if v > 6.5 else 0)

    ax2.axhline(2.0, color=OKABE_ITO["sky_blue"], ls="--", lw=1.2, zorder=2, label="2 sigma threshold")
    ax2.axhline(5.0, color=OKABE_ITO["orange"], ls="-.", lw=1.2, zorder=2, label="5 sigma discovery bar")

    ax2.set_title("B. Quantitative Tension Breakdown (rho = -0.88, 2D Equiv.)", fontweight="bold", pad=10)
    ax2.set_ylabel("Gaussian tension (sigma)")
    ax2.set_xticks(x)
    ax2.set_xticklabels([short for _, short in sel_labels], fontsize=8.4)
    ax2.set_ylim(0.0, 20.4)
    ax2.grid(True, axis="y", linestyle=":", linewidth=0.5, alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.8)

    fig.suptitle(
        "Tier-A FLRW Type II_1 Cosmology: Non-Phantom Models A & B vs Interacting-Horizon Model C",
        fontsize=12.4,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig1_flrw_ii1_models_vs_desi_euclid", FIG_DIR)
    _verify_pdf_no_missing_glyphs(Path(paths["pdf"]))
    plt.close(fig)
    return paths


def make_figure2_gsl_and_growth(m4a: Dict[str, Any]) -> Dict[str, Any]:
    """Figure 2: Apparent phantom w(z) + GSL S_AH vs Stage-IV f*sigma_8 growth suppression."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.55))
    fig.subplots_adjust(left=0.065, right=0.98, top=0.865, bottom=0.14, wspace=0.26)

    # --- Panel A: Apparent EoS & Total Apparent-Horizon GSL ---
    dfc = m4a["model_c_horizon_matter_exchange"]["dense_figure_curves"]
    z = np.array([r["z"] for r in dfc], dtype=float)
    w_cpl = np.array([r["dr2_cpl_w_eff"] for r in dfc], dtype=float)
    w_tot_cpl = np.array([r["dr2_cpl_w_tot"] for r in dfc], dtype=float)
    w_de_min = np.array([r["dr2_cpl_w_de_min_S_AH"] for r in dfc], dtype=float)
    w_c10 = np.array([r["model_c_085_010_w_app"] for r in dfc], dtype=float)
    w_c15 = np.array([r["model_c_085_015_w_app"] for r in dfc], dtype=float)
    w_tot_c15 = np.array([r["model_c_085_015_w_tot"] for r in dfc], dtype=float)

    ax1.axhspan(-2.45, -1.0, color=OKABE_ITO["vermilion"], alpha=0.07, zorder=0)
    ax1.axhline(-1.0, color=OKABE_ITO["black"], ls=":", lw=1.6, zorder=2, label="Non-phantom boundary w = -1")

    ax1.plot(z, w_tot_cpl, color=OKABE_ITO["sky_blue"], ls="-.", lw=2.0, label="Total FLRW w_tot (DESI DR2+DESY5)", zorder=4)
    ax1.plot(z, w_tot_c15, color=OKABE_ITO["bluish_green"], ls="-.", lw=2.0, label="Total FLRW w_tot (Model C w0=-0.85, beta=0.15)", zorder=4)
    ax1.plot(z, w_de_min, color=OKABE_ITO["grey"], ls="--", lw=1.6, label="S_AH GSL floor w_de,min (matter-relaxed)", zorder=3)
    ax1.plot(z, w_cpl, color=OKABE_ITO["vermilion"], ls="-", lw=2.2, label="DESI DR2+DESY5 CPL w_eff (z_c=0.405)", zorder=5)
    ax1.plot(z, w_c10, color=OKABE_ITO["blue"], ls="-", lw=2.0, label="Model C w_app (w0=-0.85, beta=0.10, z_c=0.88)", zorder=5)
    ax1.plot(z, np.clip(w_c15, -3.0, 0.2), color=OKABE_ITO["orange"], ls="-", lw=2.1, label="Model C w_app (w0=-0.85, beta=0.15, z_c=0.67)", zorder=5)

    # Mark phantom crossing points z_c
    for zc, col in [(0.405, OKABE_ITO["vermilion"]), (0.67, OKABE_ITO["orange"]), (0.88, OKABE_ITO["blue"])]:
        ax1.plot([zc], [-1.0], marker="o", ms=5.8, color=col, markeredgecolor=OKABE_ITO["black"], zorder=7)

    ax1.annotate(
        "Total apparent-horizon GSL holds\nstrictly (w_tot >= -0.582 > -1;\ndS_AH/dt >= 0 everywhere)",
        xy=(0.45, -0.45),
        xytext=(0.06, -0.25),
        fontsize=7.7,
        fontweight="bold",
        color=OKABE_ITO["bluish_green"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#F3FAF8", ec=OKABE_ITO["bluish_green"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["bluish_green"], lw=1.0),
        zorder=8,
    )
    ax1.annotate(
        "Apparent DE mirage pole\n(w_app -> -inf as rho_DE,app -> 0\nat z~2.26; w0_micro=-0.85 >= -1)",
        xy=(1.58, -2.30),
        xytext=(0.12, -2.28),
        fontsize=7.7,
        color=OKABE_ITO["orange"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF9F0", ec=OKABE_ITO["orange"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["orange"], lw=1.0),
        zorder=8,
    )

    ax1.set_title("A. Apparent Phantom Crossing vs Positive Apparent-Horizon GSL", fontweight="bold", pad=10)
    ax1.set_xlabel("Redshift z")
    ax1.set_ylabel("Equation of state w(z)")
    ax1.set_xlim(0.0, 2.0)
    ax1.set_ylim(-2.45, 0.12)
    ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="center right", bbox_to_anchor=(0.985, 0.72), frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.4)

    # --- Panel B: Stage-IV Linear Structure Growth & AP D_H/D_M ---
    bms = m4a["model_c_horizon_matter_exchange"]["growth_and_ap_benchmarks"]
    bm_10 = [b for b in bms if abs(b["w0_micro"] + 0.85) < 1e-9 and abs(b["beta"] - 0.10) < 1e-9][0]
    bm_15 = [b for b in bms if abs(b["w0_micro"] + 0.85) < 1e-9 and abs(b["beta"] - 0.15) < 1e-9][0]
    zb = np.array([r["z"] for r in bm_10["observables_by_z"]], dtype=float)
    fs8_lcdm = np.array([r["fsigma8_LCDM"] for r in bm_10["observables_by_z"]], dtype=float)
    fs8_cpl = np.array([r["fsigma8_DESI_CPL"] for r in bm_10["observables_by_z"]], dtype=float)
    fs8_c10_d = np.array([r["fsigma8_ModelC_delta"] for r in bm_10["observables_by_z"]], dtype=float)
    fs8_c10_t = np.array([r["fsigma8_ModelC_theta"] for r in bm_10["observables_by_z"]], dtype=float)
    fs8_c15_d = np.array([r["fsigma8_ModelC_delta"] for r in bm_15["observables_by_z"]], dtype=float)

    ax2.plot(zb, fs8_lcdm, color=OKABE_ITO["black"], ls=":", lw=2.0, marker="o", ms=4.5, label="LambdaCDM baseline")
    ax2.plot(zb, fs8_cpl, color=OKABE_ITO["vermilion"], ls="-", lw=2.1, marker="s", ms=4.5, label="Uncoupled DESI DR2+DESY5 CPL")
    ax2.plot(zb, fs8_c10_t, color=OKABE_ITO["blue"], ls="--", lw=2.0, marker="^", ms=4.8, label="Model C (w0=-0.85, beta=0.10) f_theta*sigma_8")
    ax2.plot(zb, fs8_c10_d, color=OKABE_ITO["bluish_green"], ls="-", lw=2.1, marker="D", ms=4.8, label="Model C (w0=-0.85, beta=0.10) f_delta*sigma_8")
    ax2.plot(zb, fs8_c15_d, color=OKABE_ITO["orange"], ls="-.", lw=2.1, marker="P", ms=5.0, label="Model C (w0=-0.85, beta=0.15) f_delta*sigma_8")

    # Euclid/Roman sensitive window z in [0.5, 1.5]
    ax2.axvspan(0.5, 1.5, color=OKABE_ITO["sky_blue"], alpha=0.11, zorder=0, label="Euclid/Roman RSD + BAO window")

    ax2.annotate(
        "Growth suppression breaks dark degeneracy:\n-22.8% (f_delta*sigma_8) & -12.3% (f_theta*sigma_8)\nat z=0.5 (beta=0.10); -31.8% for beta=0.15",
        xy=(0.5, 0.3601),
        xytext=(0.74, 0.21),
        fontsize=7.8,
        fontweight="bold",
        color=OKABE_ITO["bluish_green"],
        bbox=dict(boxstyle="round,pad=0.27", fc="#F3FAF8", ec=OKABE_ITO["bluish_green"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["bluish_green"], lw=1.0),
        zorder=8,
    )
    ax2.text(
        0.04,
        0.16,
        "Geometric AP shift (D_H / D_M):\n-1.40% at z=0.9 (beta=0.10)\n-0.90% at z=0.9 (beta=0.15)",
        fontsize=7.6,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#F7F9FB", ec=OKABE_ITO["grey"], lw=0.75),
        zorder=8,
    )

    ax2.set_title("B. Euclid/Roman Linear Growth Rate f*sigma_8(z) & AP Discriminator", fontweight="bold", pad=10)
    ax2.set_xlabel("Redshift z")
    ax2.set_ylabel("Linear growth rate f*sigma_8(z)")
    ax2.set_xlim(-0.04, 2.04)
    ax2.set_ylim(0.11, 0.515)
    ax2.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.8)

    fig.suptitle(
        "Apparent-Horizon GSL Verification & Stage-IV Falsifiability of Coupled-Horizon Model C",
        fontsize=12.4,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig2_apparent_phantom_gsl_and_growth", FIG_DIR)
    _verify_pdf_no_missing_glyphs(Path(paths["pdf"]))
    plt.close(fig)
    return paths


def make_figure3_susy_sdp(m4b: Dict[str, Any]) -> Dict[str, Any]:
    """Figure 3: Isotropic SO(D) Mixed-Trace SDP + Bridge D N=8 vs Split SO(d)xSO(D-d) Resolution."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.75))
    fig.subplots_adjust(left=0.06, right=0.985, top=0.86, bottom=0.17, wspace=0.25)

    # --- Panel A: Isotropic SO(D) L=8 Mixed-Trace SDP Brackets & Bridge D N=8 ---
    iso_pts = [p for p in m4b["isotropic_soD_planar_sdp"]["points"] if p["L_max"] == 8]
    x = np.arange(len(iso_pts), dtype=float)
    labels_a = [f"D={p['D']}\nm2={p['m2']:g}" for p in iso_pts]

    for i, p in enumerate(iso_pts):
        b = p["baseline_dilation_only"]
        w = p["wave11_mixed_trace_sdp"]
        # Baseline L=8 interval
        ax1.plot([i - 0.14, i - 0.14], [b["t2_min"], b["t2_max"]], color=OKABE_ITO["grey"], lw=3.0, alpha=0.65, label="Wall 2 baseline SDP (dilation only)" if i == 0 else None, zorder=3)
        ax1.plot([i - 0.14], [b["t2_min"]], marker="v", ms=5.5, color=OKABE_ITO["grey"], zorder=4)
        # Wave 11 Mixed-Trace SDP interval
        col_w = OKABE_ITO["blue"] if p["D"] == 4 else OKABE_ITO["bluish_green"]
        lbl_w = "Wave 11 Mixed-Trace SDP (D=4 detM>=0; tr_mk2<=0 closure)" if p["D"] == 4 and p["m2"] == 0.0 else (
            "Wave 11 Mixed-Trace SDP (D=6,10 phase-quenched)" if p["D"] == 6 and p["m2"] == 0.0 else None
        )
        ax1.plot([i + 0.12, i + 0.12], [w["t2_min"], w["t2_max"]], color=col_w, lw=3.6, label=lbl_w, zorder=5)
        ax1.plot([i + 0.12], [w["t2_min"]], marker="_", ms=10.0, mew=2.2, color=col_w, zorder=6)
        ax1.plot([i + 0.12], [w["t2_max"]], marker="_", ms=10.0, mew=2.2, color=col_w, zorder=6)
        # Annotate tightening factor cleanly on massless and massive points
        if p["m2"] == 0.0:
            ax1.text(i + 0.12, w["t2_min"] * 0.42, f"{w['t2_min']:.3f}\n({p['t2_min_tightening_factor']:.0f}x)", ha="center", va="top", fontsize=6.7, fontweight="bold", color=col_w)
        else:
            ax1.text(i + 0.12, w["t2_min"] * 0.48, f"{w['t2_min']:.3f}", ha="center", va="top", fontsize=6.6, color=col_w)
        # Bridge D N=8 HMC overlay
        hmc = p["bridge_d_N8_hmc"]
        if hmc is not None:
            ax1.plot(
                [i + 0.12],
                [hmc["t2"]],
                marker="*",
                ms=10.5,
                color=OKABE_ITO["vermilion"],
                markeredgecolor=OKABE_ITO["black"],
                markeredgewidth=0.6,
                zorder=8,
                label="Bridge D N=8 HMC mean (m2 = mu0^2)" if i == 0 else None,
            )

    ax1.axvline(2.5, color="#CCCCCC", ls="--", lw=1.0, zorder=1)
    ax1.axvline(5.5, color="#CCCCCC", ls="--", lw=1.0, zorder=1)
    ax1.text(
        1.0,
        1.2e-6,
        "Gate 0 N=2 max rel err:\n2.67e-12 (0.5, 0.5)\n5.07e-13 (0.25, 0.0)\nDeg4 D=4,6,10 <= 1.501e-15",
        ha="center",
        fontsize=7.3,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#F7F9FB", ec=OKABE_ITO["grey"], lw=0.75),
    )

    ax1.set_yscale("log")
    ax1.set_title("A. Isotropic SO(D) L=8 Mixed-Trace SDP Bounds vs Bridge D N=8", fontweight="bold", pad=10)
    ax1.set_ylabel("Quadratic trace t_2 = <Tr X^2> / (D N)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels_a, fontsize=7.6)
    ax1.set_ylim(2.0e-7, 250.0)
    ax1.grid(True, axis="y", which="both", linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.7)

    # --- Panel B: Split SO(d) x SO(D-d) Anisotropy Ratio t2_E / t2_I ---
    sp_pts = [p for p in m4b["anisotropic_split_planar_sdp"]["points"] if p["L_max"] == 8]
    xb = np.arange(len(sp_pts), dtype=float)
    labels_b = []
    for p in sp_pts:
        sp_short = f"{p['D']}({p['d_ext']}+{p['d_int']})"
        labels_b.append(f"{sp_short}\nm2={p['m2']:g}")

    for i, p in enumerate(sp_pts):
        b = p["baseline_dilation_only"]
        w = p["wave11_split_mixed_trace"]
        col_s = OKABE_ITO["blue"] if p["D"] == 4 else (OKABE_ITO["bluish_green"] if p["D"] == 6 else OKABE_ITO["orange"])
        lbl_s = (
            "Wave 11 Split SDP L=8 (D=4 detM>=0; split tr_mk2<=0)"
            if p["D"] == 4 and p["m2"] == 0.0
            else (
                "Wave 11 Split SDP L=8 (D=6 phase-quenched)"
                if p["D"] == 6 and p["m2"] == 0.0
                else ("Wave 11 Split SDP L=8 (D=10 phase-quenched)" if p["D"] == 10 and p["d_ext"] == 3 and p["m2"] == 0.0 else None)
            )
        )
        r_lo, r_hi = w["t2_E_over_t2_I_min"], w["t2_E_over_t2_I_max"]
        ax2.plot([i, i], [r_lo, r_hi], color=col_s, lw=3.6, label=lbl_s, zorder=5)
        ax2.plot([i], [r_lo], marker="_", ms=8.5, mew=2.0, color=col_s, zorder=6)
        ax2.plot([i], [r_hi], marker="_", ms=8.5, mew=2.0, color=col_s, zorder=6)
        # Baseline baseline lower bound & upward DualInfeasible indicator
        ax2.plot([i - 0.16], [b["t2_E_over_t2_I_min"]], marker="^", ms=4.5, color=OKABE_ITO["grey"], label="Wall 2 baseline (upper=DualInfeasible, 24/24)" if i == 0 else None, zorder=3)
        if p["m2"] == 0.0:
            ax2.text(i, r_lo * 0.35, f"S_EE<={w['S_EE_max']:.1f}", ha="center", va="top", fontsize=6.6, fontweight="bold", color=col_s)

    for cut in (2.5, 5.5, 8.5):
        ax2.axvline(cut, color="#CCCCCC", ls="--", lw=1.0, zorder=1)

    ax2.axhline(1.0, color=OKABE_ITO["black"], ls=":", lw=1.3, zorder=2, label="Isotropic symmetry t2_E / t2_I = 1")
    ax2.text(
        5.5,
        1.8e-7,
        "Baseline Wall 2 dilation-only SDP: 24/24 DualInfeasible (unbounded upper t2_E/t2_I)\nWave 11 Split Ward + Split Score Gram: 24/24 Solved; S_EE cut 60%-78% at m2=0",
        ha="center",
        fontsize=7.3,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFFDF6", ec=OKABE_ITO["orange"], lw=0.8),
    )

    ax2.set_yscale("log")
    ax2.set_title("B. Split SO(d)xSO(D-d) Anisotropy Ratio Bounds (L=8, 24/24 Solved)", fontweight="bold", pad=10)
    ax2.set_ylabel("Anisotropy ratio t_2,E / t_2,I")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels_b, fontsize=6.7, rotation=28, ha="right")
    ax2.set_ylim(1.5e-10, 8.0e7)
    ax2.grid(True, axis="y", which="both", linestyle=":", linewidth=0.5, alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=6.5)

    fig.suptitle(
        "Breaking Wall 2 SUSY SD Non-Closure: Mixed-Trace Ward + Score Gram SDPs Without Sign Problem",
        fontsize=12.3,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig3_susy_mixed_trace_sdp_anisotropy_d4_d6_d10", FIG_DIR)
    _verify_pdf_no_missing_glyphs(Path(paths["pdf"]))
    plt.close(fig)
    return paths


def main() -> None:
    m4a = json.loads((PILLAR4_W11_DIR / "module4a_results.json").read_text(encoding="utf-8"))
    m4b = json.loads((PILLAR4_W11_DIR / "module4b_results.json").read_text(encoding="utf-8"))

    p1 = make_figure1_flrw_models(m4a)
    p2 = make_figure2_gsl_and_growth(m4a)
    p3 = make_figure3_susy_sdp(m4b)

    for pinfo in (p1, p2, p3):
        assert_no_banned_tokens(Path(pinfo["svg"]).read_text(encoding="utf-8"), context=pinfo["svg"])

    append_decision(
        phase="figures",
        decision="Generated 3 Arial-only 300-dpi PNG/PDF/SVG figure triplets for Wave 11 Pillar 4.",
        why="Visualizes Tier-A DESI/Stage-IV model fits, apparent phantom vs GSL and growth, and isotropic/split SUSY SDP resolution.",
        evidence=f"pdffonts Arial-only & pdftotext 0 missing glyphs verified on {Path(p1['pdf']).name}, {Path(p2['pdf']).name}, {Path(p3['pdf']).name}",
        result="All 9 figure files written cleanly inside figures/",
    )
    print("Generated all 3 figure triplets cleanly:")
    for pinfo in (p1, p2, p3):
        print(" ", pinfo["png"], "| fonts=", pinfo["pdf_fonts"])


if __name__ == "__main__":
    main()
