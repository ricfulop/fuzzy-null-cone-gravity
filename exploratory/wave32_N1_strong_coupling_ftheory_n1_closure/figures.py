"""Publication-quality Arial-only Okabe-Ito figures for Wave 32 Track W32-N1.

Generates 2 multi-panel 300-dpi PNG + vector PDF figures under `figures/`:
  1. `fig1_n1_cy4_landscape_and_species_vise.{png,pdf}`
     - Panel a: CY4 Master Tadpole Inequality & local-to-global embedding vise
     - Panel b: Stretched Kahler cone & unconditional species-scale energy vise
  2. `fig2_n1_uplift_glueball_and_obstruction_matrix.{png,pdf}`
     - Panel a: Junghans (2609.35985v1) T-brane warping control parameter lambda_W
     - Panel b: NHC dark-glueball / dark-radiation (Delta N_eff) wall vs Planck <= 0.17

Enforces:
  - Arial sans-serif fonts everywhere (`pdf.fonttype = 42`, Arial custom mathtext)
  - Okabe-Ito colorblind-safe palette
  - Zero `ax.set_title` / `fig.suptitle` (panel letters a, b only)
  - Live `pdffonts` verification that every embedded PDF font is Arial
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#1A1A1A"
OI_GRAY = "#666666"


def configure_matplotlib_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.cal": "Arial:italic",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def _style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=4, width=0.8)


def _load(name: str) -> dict[str, Any]:
    with (RESULTS_DIR / name).open("r", encoding="utf-8") as fh:
        return json.load(fh)


def make_fig1(p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any]) -> tuple[Path, Path]:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8), constrained_layout=True)

    # ---------- Panel a: CY4 Master Inequality & Global Embedding Vise ----------
    _style_axis(ax1)
    h31_grid = np.logspace(0.0, 5.7, 400)
    q_tc_13 = h31_grid / 3.0
    q_tc_12 = h31_grid / 2.0

    ax1.fill_between(
        h31_grid,
        1.0,
        q_tc_13,
        color=OI_VERMILION,
        alpha=0.10,
        label="Tadpole Conjecture forbidden ($Q_O < h^{3,1}/3$)",
    )
    ax1.plot(h31_grid, q_tc_13, color=OI_VERMILION, lw=1.8, label=r"TC wall: $Q_O = h^{3,1} / 3$")
    ax1.plot(h31_grid, q_tc_12, color=OI_ORANGE, lw=1.3, ls="--", label=r"TC wall: $Q_O = h^{3,1} / 2$")
    ax1.axvline(100.0, color=OI_GRAY, lw=1.1, ls=":", label=r"CMP / $\Lambda_{\rm obs}$ rough floor ($h^{3,1}\approx 100$)")

    cat = {row["id"]: row for row in p1["cy4_catalog"]}
    # Plot intermediate WANG20 endpoints as a cluster
    inter_ids = [
        "WANG20_end_1727",
        "WANG20_end_1943",
        "WANG20_end_2015",
        "WANG20_end_2249",
        "WANG20_end_2303",
        "WANG20_end_2591",
    ]
    ix = [cat[k]["h31_Y4"] for k in inter_ids]
    iy = [cat[k]["q_o_quot"] for k in inter_ids]
    ax1.scatter(ix, iy, s=42, marker="s", color=OI_SKY, edgecolor=OI_BLACK, lw=0.7, zorder=5, label="WANG20 intermediate endpoints (6)")

    # WANG20 max h11
    w20 = cat["WANG20_max_h11"]
    ax1.scatter([w20["h31_Y4"]], [w20["q_o_quot"]], s=85, marker="D", color=OI_BLUE, edgecolor=OI_BLACK, lw=0.9, zorder=6, label="WANG20 max $h^{1,1}$ (0 SM/E6/E7)")

    # TW15_M_max
    tw15 = cat["TW15_M_max"]
    ax1.scatter([tw15["h31_Y4"]], [tw15["q_o_quot"]], s=75, marker="^", color=OI_PURPLE, edgecolor=OI_BLACK, lw=0.9, zorder=6, label="TW15 $M_{\\max}$ (mirror)")

    # LT22_E6_dP4 and Li26_E7_dP6: plot total Q_O (hollow) and remaining Q_rem (filled) with connecting drop arrow
    lt22 = cat["LT22_E6_dP4"]
    li26 = cat["Li26_E7_dP6"]
    for row, color, marker, name in [
        (lt22, OI_GREEN, "o", "LT22 $E_6/dP_4$"),
        (li26, OI_VERMILION, "v", "Li26 $E_7/dP_6$"),
    ]:
        h31 = row["h31_Y4"]
        qo = row["q_o_quot"]
        qrem = row["q_rem_after_sm_quot"]
        ax1.scatter([h31], [qo], s=60, marker=marker, facecolors="white", edgecolors=color, lw=1.4, zorder=6)
        ax1.scatter([h31], [qrem], s=65, marker=marker, color=color, edgecolor=OI_BLACK, lw=0.8, zorder=7, label=f"{name} ($Q_{{\\rm rem}}$ / $Q_O$)")
        ax1.plot([h31, h31], [qrem, qo], color=color, lw=1.2, ls="-", zorder=5)

    # Clean non-overlapping callouts
    ax1.annotate(
        "WANG20 max $h^{1,1}$\n($Q_O=75{,}852$; 0 SM;\n$\\Lambda_{\\rm sp} < M_{\\rm GUT}$)",
        xy=(w20["h31_Y4"], w20["q_o_quot"]),
        xytext=(550, 32000),
        fontsize=7.8,
        color=OI_BLUE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=0.9),
    )
    ax1.annotate(
        "6 intermediate\nWANG20 endpoints\n($h^{3,1}\\leq 10$)",
        xy=(4.0, 732.0),
        xytext=(3.0, 95.0),
        fontsize=7.6,
        color=OI_BLACK,
        arrowprops=dict(arrowstyle="->", color=OI_GRAY, lw=0.8),
    )
    ax1.annotate(
        "TW15 $M_{\\max}$\n($-25{,}197$ deficit)",
        xy=(tw15["h31_Y4"], tw15["q_o_quot"]),
        xytext=(12000, 150000),
        fontsize=7.6,
        color=OI_PURPLE,
        arrowprops=dict(arrowstyle="->", color=OI_PURPLE, lw=0.8),
    )
    ax1.annotate(
        "LT22 $E_6/dP_4$\n$h^{3,1}\\geq 329$, $Q_{\\rm rem}=68$\n($y_t=0$, TC $-41.7$)",
        xy=(lt22["h31_Y4"], lt22["q_rem_after_sm_quot"]),
        xytext=(1500, 52.0),
        fontsize=7.6,
        color=OI_GREEN,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI_GREEN, lw=0.9),
    )
    ax1.annotate(
        "Li26 $E_7/dP_6$\n$h^{3,1}\\geq 175$, $Q_{\\rm rem}=13$\n(195 exotic pairs)",
        xy=(li26["h31_Y4"], li26["q_rem_after_sm_quot"]),
        xytext=(900, 4.0),
        fontsize=7.6,
        color=OI_VERMILION,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI_VERMILION, lw=0.9),
    )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.3, 6.0e5)
    ax1.set_ylim(2.0, 4.5e5)
    ax1.set_xlabel(r"Complex-structure moduli $h^{3,1}(Y_4)$")
    ax1.set_ylabel(r"Quotient D3-tadpole $Q_O^{\rm quot} = \chi(Y_4)/24$")
    ax1.grid(True, which="major", alpha=0.22, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.7)
    ax1.text(-0.12, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")

    # ---------- Panel b: Stretched Kahler Cone & Unconditional Species-Scale Vise ----------
    _style_axis(ax2)
    h11_grid = np.logspace(0.45, 5.4, 400)
    M_Pl_full = 1.2209084469810706e19
    M_P_red = 2.43536e18
    M_GUT = 2.0e16
    M_X_min = p2["proton_stability_audit"]["su5_benchmark_thresholds"]["alpha_gut_inv_24"]["yoo22_canonical_su5_M_X_min_GeV_central"]

    # Stretched cone fits (2511.20458 Fig. 4 & 2606.14575 Fig. 1)
    log10_V = 4.7 * np.log10(h11_grid) - 2.1
    V_E = 10.0 ** log10_V
    m_s_fit = M_Pl_full * (10.0 ** (-2.08 * np.log10(h11_grid) - 0.07))
    m_kk_bulk = M_P_red / (V_E ** (2.0 / 3.0))
    m_kk_loc = m_s_fit / (24.0 ** 0.25)

    ax2.plot(h11_grid, m_s_fit, color=OI_BLUE, lw=2.0, label=r"Stretched-cone $m_s(h^{1,1})$ (2511.20458)")
    ax2.plot(h11_grid, m_kk_loc, color=OI_SKY, lw=1.4, ls="--", label=r"Local GUT KK $M_{\rm KK}^{\rm loc}$ ($\tau_{\rm GUT}=24$)")
    ax2.plot(h11_grid, m_kk_bulk, color=OI_GRAY, lw=1.3, ls="-.", label=r"Bulk KK $M_{\rm KK}^{\rm bulk} = M_P \, V_E^{-2/3}$")

    # Reference horizontal thresholds
    ax2.axhline(M_GUT, color=OI_GREEN, lw=1.4, ls="-", label=r"$M_{\rm GUT} = 2\times 10^{16}$ GeV")
    ax2.axhline(M_X_min, color=OI_VERMILION, lw=1.4, ls="--", label=r"Super-K $M_X^{\min} = 4.07\times 10^{15}$ GeV")

    # Unconditional species-scale markers (independent of stretched cone!)
    sp_rows = {r["id"]: r for r in p3["species_scale_audit"]["per_model_species_scale"]}
    sp_ids = ["LT22_E6_dP4", "Li26_E7_dP6", "WANG20_end_1727", "WANG20_end_2591", "WANG20_max_h11"]
    spx = [sp_rows[k]["h11_B3"] for k in sp_ids]
    sp_geom = [sp_rows[k]["Lambda_sp_geom_GeV"] for k in sp_ids]
    sp_bos = [sp_rows[k]["Lambda_sp_bosonic_GeV"] for k in sp_ids]
    ax2.scatter(spx, sp_geom, s=62, marker="o", color=OI_ORANGE, edgecolor=OI_BLACK, lw=0.8, zorder=7, label=r"Unconditional $\Lambda_{\rm sp}^{\rm geom} = M_P (h^{1,1}+r_{\rm NHC})^{-1/2}$")
    ax2.scatter(spx, sp_bos, s=62, marker="D", color=OI_PURPLE, edgecolor=OI_BLACK, lw=0.8, zorder=7, label=r"Unconditional $\Lambda_{\rm sp}^{\rm bos} = M_P \, N_{\rm bos}^{-1/2}$")

    # Vertical exclusion walls
    ax2.axvline(63, color=OI_GREEN, lw=1.0, ls=":", alpha=0.85)
    ax2.axvline(8791, color=OI_VERMILION, lw=1.1, ls=":", alpha=0.85)
    ax2.axvspan(8791, 3.0e5, color=OI_VERMILION, alpha=0.07)

    # Clean labels with zero overlap
    ax2.text(74, 2.5e17, "GUT cap\n$h^{1,1}=63$", fontsize=7.5, color=OI_GREEN, ha="left", va="center")
    ax2.text(10500, 1.4e11, "SN1987A 95% excl.\n($h^{1,1}\\geq 8791$)", fontsize=7.5, color=OI_VERMILION, ha="left", va="center")
    ax2.annotate(
        "WANG20 unconditional\n$\\Lambda_{\\rm sp}^{\\rm geom}=3.74\\times 10^{15}$ GeV\n$\\Lambda_{\\rm sp}^{\\rm bos}=1.37\\times 10^{15}$ GeV\n(both $< M_X^{\\min} < M_{\\rm GUT}$)",
        xy=(181819, sp_rows["WANG20_max_h11"]["Lambda_sp_geom_GeV"]),
        xytext=(2400, 3.0e12),
        fontsize=7.3,
        color=OI_BLACK,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OI_PURPLE, lw=0.8, alpha=0.94),
        arrowprops=dict(arrowstyle="->", color=OI_PURPLE, lw=0.9),
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(3.0, 3.0e5)
    ax2.set_ylim(1.0e5, 2.5e18)
    ax2.set_xlabel(r"Base Kähler moduli $h^{1,1}(B_3)$")
    ax2.set_ylabel("Energy scale (GeV)")
    ax2.grid(True, which="major", alpha=0.22, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=6.9)
    ax2.text(-0.12, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")

    png_path = FIG_DIR / "fig1_n1_cy4_landscape_and_species_vise.png"
    pdf_path = FIG_DIR / "fig1_n1_cy4_landscape_and_species_vise.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def make_fig2(p1: dict[str, Any], p4: dict[str, Any]) -> tuple[Path, Path]:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8), constrained_layout=True)

    # ---------- Panel a: Junghans T-Brane LVS Warping Control Parameter lambda_W ----------
    _style_axis(ax1)
    tb_rows = p4["uplift_audit"]["t_brane_lvs_junghans_2609_35985"]["per_model_warping_lambda_W"]
    order = [
        ("WANG20_max_h11", "WANG20 max $h^{1,1}$"),
        ("TW15_M_max", "TW15 $M_{\\max}$"),
        ("WANG20_end_2591", "WANG20 end 2591"),
        ("WANG20_end_2303", "WANG20 end 2303"),
        ("WANG20_end_2249", "WANG20 end 2249"),
        ("WANG20_end_2015", "WANG20 end 2015"),
        ("WANG20_end_1943", "WANG20 end 1943"),
        ("WANG20_end_1727", "WANG20 end 1727"),
        ("LT22_E6_dP4", "LT22 $E_6/dP_4$*"),
        ("Li26_E7_dP6", "Li26 $E_7/dP_6$*"),
    ]
    by_id = {r["id"]: r for r in tb_rows}
    labels = [lbl for _, lbl in order]
    lam_200 = [by_id[k]["lambda_W_at_E8_chi200"] for k, _ in order]
    lam_960 = [by_id[k]["lambda_W_at_E8_chi960_KS_max"] for k, _ in order]

    y = np.arange(len(order))
    h = 0.36
    ax1.barh(y - h / 2, lam_200, height=h, color=OI_VERMILION, edgecolor=OI_BLACK, lw=0.6, label=r"$E_8$ ($N_c=30$), $|\hat{\chi}|=200$ ($|Q_3|_{\max}=271.6$)")
    ax1.barh(y + h / 2, lam_960, height=h, color=OI_ORANGE, edgecolor=OI_BLACK, lw=0.6, label=r"$E_8$ ($N_c=30$), KS max $|\hat{\chi}|=960$ ($|Q_3|_{\max}=458.2$)")

    ax1.axvline(1.0, color=OI_BLUE, lw=1.6, ls="--", label=r"Warping control ceiling ($\lambda_W = 1$)")
    ax1.axvspan(1.0, 1.5e3, color=OI_VERMILION, alpha=0.07)

    for idx, (v200, v960) in enumerate(zip(lam_200, lam_960)):
        ax1.text(v200 * 1.12, idx - h / 2, f"{v200:.1f}" if v200 >= 10 else f"{v200:.2f}", va="center", ha="left", fontsize=7.3, color=OI_BLACK)

    ax1.set_xscale("log")
    ax1.set_xlim(0.15, 2200.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Junghans (2609.35985) T-brane warping parameter $\lambda_W$")
    ax1.grid(True, axis="x", which="major", alpha=0.22, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.1)
    ax1.text(
        0.98,
        0.24,
        "*LT22 & Li26 fail TC\n($Q_{\\rm rem} < h^{3,1}/3$)\nbefore uplift",
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.3,
        color=OI_GRAY,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#CCCCCC", lw=0.7),
    )
    ax1.text(-0.22, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")

    # ---------- Panel b: NHC Dark Radiation (Delta N_eff) & Glueball Overclosure ----------
    _style_axis(ax2)
    nhc_rows = p1["nhc_dark_glueball_and_dneff_audit"]["per_group_audit"]
    g_labels = [
        "$SU(2)$",
        "$SU(3)$",
        "$G_2$",
        "$F_4$",
        "$E_6$",
        "$E_7$",
        "$E_8$",
        "WANG20\n(60,505)",
    ]
    unconf = [r["delta_neff_unconfined_mssm_std"] for r in nhc_rows] + [
        p1["nhc_dark_glueball_and_dneff_audit"]["wang20_democratic_unconfined_delta_neff_mssm"]
    ]
    ax_dec = [r["delta_neff_glueball_to_axion_mssm_std"] for r in nhc_rows] + [np.nan]

    x = np.arange(len(g_labels))
    w = 0.36
    ax2.bar(x[:7] - w / 2, unconf[:7], width=w, color=OI_BLUE, edgecolor=OI_BLACK, lw=0.6, label=r"Unconfined gluons ($\Delta N_{\rm eff}$, MSSM)")
    ax2.bar(x[:7] + w / 2, ax_dec[:7], width=w, color=OI_PURPLE, edgecolor=OI_BLACK, lw=0.6, label="Glueball → axion ($\\Delta N_{\\rm eff}$, MSSM)")
    ax2.bar([x[7]], [unconf[7]], width=0.52, color=OI_VERMILION, edgecolor=OI_BLACK, lw=0.7, label=r"WANG20 total NHC ($g_{\rm hid}=2.80\times 10^6$)")

    ax2.axhline(0.17, color=OI_GREEN, lw=1.6, ls="--", label=r"Planck+BAO+BBN bound ($\Delta N_{\rm eff} \leq 0.17$)")
    ax2.axhspan(0.17, 2.0e5, color=OI_VERMILION, alpha=0.06)

    for i in range(7):
        val = unconf[i]
        y_off = val * 1.45 if i == 1 else val * 1.18
        ax2.text(x[i] - w / 2, y_off, f"{val:.2f}" if val < 10 else f"{val:.0f}", ha="center", va="bottom", fontsize=6.8, color=OI_BLUE)
    ax2.text(x[7], unconf[7] * 1.22, f"{unconf[7]:.0f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=OI_VERMILION)

    ax2.annotate(
        "Democratic reheating ($\\xi_T=1$):\n$\\log_{10}(\\Omega_{\\rm gb} h^2)$ in [12.9, 24.0]\nfor every single NHC factor",
        xy=(4.0, ax_dec[4]),
        xytext=(0.15, 320.0),
        fontsize=7.4,
        color=OI_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OI_GRAY, lw=0.75, alpha=0.94),
        arrowprops=dict(arrowstyle="->", color=OI_GRAY, lw=0.8),
    )

    ax2.set_yscale("log")
    ax2.set_ylim(0.02, 1.5e5)
    ax2.set_xticks(x)
    ax2.set_xticklabels(g_labels, fontsize=8.0)
    ax2.set_ylabel(r"Dark radiation $\Delta N_{\rm eff}$ (democratic reheating)")
    ax2.grid(True, axis="y", which="major", alpha=0.22, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.0)
    ax2.text(-0.12, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")

    png_path = FIG_DIR / "fig2_n1_uplift_glueball_and_obstruction_matrix.png"
    pdf_path = FIG_DIR / "fig2_n1_uplift_glueball_and_obstruction_matrix.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def verify_pdf_arial_only(pdf_path: Path) -> dict[str, Any]:
    pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    proc = subprocess.run([pdffonts, str(pdf_path)], capture_output=True, text=True, check=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    font_names: list[str] = []
    for ln in lines[2:]:
        parts = ln.split()
        if parts:
            font_names.append(parts[0])
    non_arial = [f for f in font_names if "arial" not in f.lower()]
    if not font_names:
        raise AssertionError(f"No fonts reported by pdffonts for {pdf_path}")
    if non_arial:
        raise AssertionError(f"Non-Arial fonts found in {pdf_path.name}: {non_arial}")
    return {
        "pdf": pdf_path.name,
        "fonts": font_names,
        "arial_only_verified": True,
    }


def generate_all_figures() -> dict[str, Any]:
    configure_matplotlib_arial()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p1 = _load("pillar1_cy4_nhc_sm.json")
    p2 = _load("pillar2_yukawa_dts_proton.json")
    p3 = _load("pillar3_kahler_species_cone.json")
    p4 = _load("pillar4_uplift_and_link1.json")

    png1, pdf1 = make_fig1(p1, p2, p3)
    png2, pdf2 = make_fig2(p1, p4)

    font_audits = [verify_pdf_arial_only(pdf1), verify_pdf_arial_only(pdf2)]
    payload = {
        "figures": [
            {"png": str(png1.relative_to(ROOT)), "pdf": str(pdf1.relative_to(ROOT))},
            {"png": str(png2.relative_to(ROOT)), "pdf": str(pdf2.relative_to(ROOT))},
        ],
        "pdffonts_audit": font_audits,
        "all_arial_only": all(a["arial_only_verified"] for a in font_audits),
    }
    (RESULTS_DIR / "figures_audit.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return payload


def main() -> None:
    generate_all_figures()


if __name__ == "__main__":
    main()
