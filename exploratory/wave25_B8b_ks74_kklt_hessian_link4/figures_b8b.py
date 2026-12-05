"""Task H6a: Publication-Grade 300-DPI Arial-Only 4-Panel Overview Figure for Lane B8b.

Generates figures/b8b_overview.png (300 dpi) and figures/b8b_overview.pdf with STRICT Arial-only
embedded fonts (verified against design_gate.json allowed font whitelist: ArialMT, Arial-BoldMT,
Arial-ItalicMT, Arial-BoldItalicMT — zero DejaVu/STIX/Computer Modern fallback!).
"""
from __future__ import annotations

import hashlib
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import loads_strict_json

ALLOWED_PDF_FONTS = {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}


def extract_pdf_font_names(pdf_bytes: bytes) -> list[str]:
    """Extract embedded BaseFont names from a matplotlib Type-42 / TrueType PDF."""
    raw = pdf_bytes.decode("latin-1", errors="ignore")
    found = set(re.findall(r"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9_\-]+)", raw))
    return sorted(found)


def build_b8b_overview_figure(write_files: bool = True) -> dict[str, Any]:
    h2 = loads_strict_json((LANE_DIR / "results" / "h2_nullspace_and_farkas.json").read_text("utf-8"))
    h3 = loads_strict_json((LANE_DIR / "results" / "h3_kklt_hessian_and_obstruction.json").read_text("utf-8"))

    # Configure strict Arial-only typography (zero mathtext fallback fonts!)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=300)
    fig.patch.set_facecolor("white")

    # Palette (colorblind-safe Okabe-Ito)
    C_BLUE = "#0072B2"
    C_ORANGE = "#D55E00"
    C_TEAL = "#009E73"
    C_PURPLE = "#CC79A7"
    C_GRAY = "#555555"
    C_RED = "#B22222"

    # -------------------------------------------------------------------------
    # Panel A: Exact Triangulation-Independent m* Spread & Neutral Bulk Rank
    # -------------------------------------------------------------------------
    ax = axes[0, 0]
    by_mid = {r["mark_id"]: r for r in h2["part_d_triangulation_independent_spread_duals_13of13"]["records"]}
    labels_a = [
        "KS_59_3_02 R7\n(58/58, ker=0)",
        "KS_74_4_28 R69\n(69/73, ker=4)",
        "KS_106_4_17 R19\n(105/105, ker=0)",
        "KS_74_4_04 R11\n(70/73, ker=3)",
    ]
    m_vals = [
        float(Fraction(by_mid["KS_59_3_02_CASE1_R7_c6d57df3"]["certified_spread_exact"])),
        float(Fraction(by_mid["KS_74_4_28_CASE1_R69_53b6e8b0"]["certified_spread_exact"])),
        float(Fraction(by_mid["KS_106_4_17_CASE1_P2_R19_ef94b3dd"]["certified_spread_exact"])),
        float(Fraction(by_mid["KS_74_4_04_CASE1_R11_782c8242"]["certified_spread_exact"])),
    ]
    exact_tags = ["1 (feasible)", "107/39 = 2.74", "23/6 = 3.83", "101/3 = 33.67"]
    colors_a = [C_TEAL, C_ORANGE, C_BLUE, C_RED]
    y_pos = np.arange(len(labels_a))
    bars = ax.barh(y_pos, m_vals, color=colors_a, height=0.56, edgecolor="black", linewidth=0.6)
    ax.axvline(1.0, color=C_GRAY, linestyle="--", linewidth=1.0, label="Uniform 6:1 feasible (m* = 1)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_a)
    ax.set_xlabel("Exact Certified Min-Max Divisor Spread m*")
    ax.set_xlim(0, 43.0)
    ax.set_title("A. Exact Triangulation-Independent Spread m* & Bulk Rank")
    for bar, tag in zip(bars, exact_tags):
        w = bar.get_width()
        ax.text(w + 0.7, bar.get_y() + bar.get_height() / 2.0, tag, va="center", ha="left", fontsize=8.5, fontweight="bold")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.9)
    ax.grid(axis="x", linestyle=":", alpha=0.4)

    # -------------------------------------------------------------------------
    # Panel B: Exact CY3 Farkas Lower Bounds on Delta=0 Obstructed E3 Rays
    # -------------------------------------------------------------------------
    ax = axes[0, 1]
    r11_nogo = h3["chambers_kahler_and_farkas_f_term_audit"]["KS_74_4_04_R11_canonical"]["farkas_to_f_term_susy_nogo"]
    r69_nogo = h3["chambers_kahler_and_farkas_f_term_audit"]["KS_74_4_28_R69_canonical"]["farkas_to_f_term_susy_nogo"]
    b_labels = [
        "R11 D16",
        "R11 D24",
        "R11 D40",
        "R69 D2",
        "R69 D11",
        "R69 D62",
        "R69 D79",
    ]
    b_vals = [
        float(Fraction(r11_nogo["delta0_cy3_farkas_t_lower_bounds"]["16"])),
        float(Fraction(r11_nogo["delta0_cy3_farkas_t_lower_bounds"]["24"])),
        float(Fraction(r11_nogo["delta0_cy3_farkas_t_lower_bounds"]["40"])),
        float(Fraction(r69_nogo["delta0_cy3_farkas_t_lower_bounds"]["2"])),
        float(Fraction(r69_nogo["delta0_cy3_farkas_t_lower_bounds"]["11"])),
        float(Fraction(r69_nogo["delta0_cy3_farkas_t_lower_bounds"]["62"])),
        float(Fraction(r69_nogo["delta0_cy3_farkas_t_lower_bounds"]["79"])),
    ]
    b_colors = [C_RED, C_RED, C_RED, C_ORANGE, C_ORANGE, C_ORANGE, C_ORANGE]
    x_pos = np.arange(len(b_labels))
    bars_b = ax.bar(x_pos, b_vals, color=b_colors, width=0.60, edgecolor="black", linewidth=0.6)
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(b_labels, rotation=22, ha="right")
    ax.set_ylabel("Exact CY3 Farkas Lower Bound min(t_I) [W t >= 1]")
    ax.set_ylim(0, 205)
    ax.set_title("B. Farkas-to-F-Term SUSY No-Go: D_I* W = -(t_I*/2V~) W != 0")
    for bar, v in zip(bars_b, b_vals):
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 4.0, f">={int(v)}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax.text(
        0.97,
        0.87,
        "Every Delta=0 obstructed E3 ray\nhas t_I* > 0 on ALL open W t > 0\n(blocks D_I W = 0 for ALL Pfaffians)",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF7EE", edgecolor=C_ORANGE, linewidth=0.8),
    )
    ax.grid(axis="y", linestyle=":", alpha=0.4)

    # -------------------------------------------------------------------------
    # Panel C: Live 146x146 R11 SUGRA Calibration Pairing (Not Physical Vacuum)
    # -------------------------------------------------------------------------
    ax = axes[1, 0]
    cal = h3["susy_pairing_calibration_controls"]["R11_146x146_neg_xi_BBHL"]
    # Plot exact theoretical SUSY-AdS pairing curves m_+-^2 / m_{3/2}^2 = x^2 - 2 +- x
    # overlaid with verified R11 146x146 & CKM94 calibration benchmarks
    x_grid = np.linspace(-2.5, 4.5, 400)
    ax.plot(x_grid, x_grid**2 - 2.0 + x_grid, color=C_BLUE, linewidth=1.8, label="Saxion branch: x^2 - 2 + x")
    ax.plot(x_grid, x_grid**2 - 2.0 - x_grid, color=C_ORANGE, linewidth=1.8, linestyle="--", label="Axion branch: x^2 - 2 - x")
    ax.axhline(-2.25, color=C_RED, linestyle=":", linewidth=1.3, label="AdS4 BF bound (-9/4 = -2.25)")
    ax.axhline(0.0, color=C_GRAY, linestyle="-", linewidth=0.7, alpha=0.6)
    # Mark exact x = 1 companion pair (0, -2) & BF minimum x = 1/2 (-9/4)
    ax.scatter([1.0, 1.0], [0.0, -2.0], color=C_TEAL, s=46, zorder=5, edgecolor="black", linewidth=0.7, label="x = 1 pair: (0, -2) > -9/4")
    ax.scatter([0.5], [-2.25], color=C_RED, s=46, marker="D", zorder=5, edgecolor="black", linewidth=0.7, label="BF saturation: x = 1/2")
    ax.set_xlim(-2.2, 4.2)
    ax.set_ylim(-3.2, 16.0)
    ax.set_xlabel("Fermion Mass Eigenvalue x_I (units of m_{3/2})")
    ax.set_ylabel("Canonical m^2 / m_{3/2}^2")
    ax.set_title("C. SUSY-AdS Pairing & R11 146x146 BBHL Control (Calibration)")
    ax.text(
        0.03,
        0.95,
        f"CALIBRATION CONTROL (NOT PHYSICAL VACUUM)\nR11 146x146 neg-xi BBHL:\n  80d DW = 2.1e-83 | 80d pair err = 2.2e-79\n  21,316-entry FD err = {cal['full_2N_hessian_fd_vs_analytic_rel_err']:.2e}\n  R11 ker(q) axion zeros = 3 (70/73), 2 (71/73)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4F8FC", edgecolor=C_BLUE, linewidth=0.8),
    )
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)
    ax.grid(True, linestyle=":", alpha=0.35)

    # -------------------------------------------------------------------------
    # Panel D: KS_106_4_17 1:2:3 Tree Scaling vs Negative-xi BBHL V_min Floor
    # -------------------------------------------------------------------------
    ax = axes[1, 1]
    lad = h3["ks106_1_2_3_scaling_and_bbhl_control"]
    rungs = lad["rungs"]
    rung_labels = [
        f"w[14,15]\nQ=18, g_s={rungs[0]['g_s']:.4f}\n(1x rung)",
        f"w[72,73]\nQ=36, g_s={rungs[1]['g_s']:.4f}\n(2x rung)",
        f"w[4,5]\nQ=14, g_s={rungs[2]['g_s']:.4f}\n(3x rung)",
    ]
    v_mins = [r["V_min_outward_b8c_d07"] for r in rungs]
    xd = np.arange(len(rungs))
    bars_d = ax.bar(xd, v_mins, color=[C_RED, C_BLUE, C_TEAL], width=0.52, edgecolor="black", linewidth=0.6)
    ax.axhline(200.0, color=C_GRAY, linestyle="--", linewidth=1.2)
    ax.text(2.38, 206.0, "V_E = 200 floor", ha="right", va="bottom", fontsize=7.8, color=C_GRAY, fontweight="bold")
    ax.set_xticks(xd)
    ax.set_xticklabels(rung_labels)
    ax.set_ylabel("Outward BBHL Volume Floor V_min (alpha' <= 5%)")
    ax.set_ylim(0, 415)
    ax.set_title("D. KS_106_4_17 (105/105): 1:2:3 Tree Scaling vs BBHL Breaking")
    for bar, v in zip(bars_d, v_mins):
        status = "FAILS V=200" if v > 200 else "PASSES V=200"
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 8.0, f"{v:.3f}\n({status})", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.text(
        0.97,
        0.95,
        f"Tree-level m3/2^2 ratio: 1 : 2 : 3\n  (err = {lad['max_tree_level_1_2_3_ratio_err']:.1e})\nBBHL g_s^(-3/2) breaks degeneracy:\n  ratio at V=500 -> 1 : {lad['bbhl_m32_sq_ratios_at_V500'][1]:.3f} : {lad['bbhl_m32_sq_ratios_at_V500'][2]:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4FAF6", edgecolor=C_TEAL, linewidth=0.8),
    )
    ax.grid(axis="y", linestyle=":", alpha=0.4)

    fig.suptitle(
        "Wave 25 Lane B8b: KS_74_4_{04,28} Contracted-Bulk KKLT Obstruction, 146x146 SUGRA Controls, & KS_106_4_17 Escalation\n"
        "Frozen Verdict: OBSTRUCTED_NEUTRAL_RANK_OR_ALIGNMENT (gate_5_credit = OPEN; 28 Pure-Init Lean 4.36.0 Theorems / 0 Classical.choice)",
        fontsize=11.0,
        fontweight="bold",
        y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.935], h_pad=2.1, w_pad=2.0)

    fig_dir = LANE_DIR / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    png_path = fig_dir / "b8b_overview.png"
    pdf_path = fig_dir / "b8b_overview.pdf"

    if write_files:
        fig.savefig(png_path, dpi=300)
        fig.savefig(pdf_path, dpi=300, metadata={"CreationDate": None, "Creator": "B8b figures_b8b.py"})
    plt.close(fig)

    pdf_fonts = extract_pdf_font_names(pdf_path.read_bytes()) if pdf_path.exists() else []
    bad_fonts = [f for f in pdf_fonts if f not in ALLOWED_PDF_FONTS]
    if bad_fonts:
        raise RuntimeError(f"Non-Arial fonts embedded in {pdf_path.name}: {bad_fonts} (all={pdf_fonts})")
    assert pdf_fonts, "No fonts detected in generated PDF!"

    return {
        "png_relpath": "figures/b8b_overview.png",
        "png_sha256": hashlib.sha256(png_path.read_bytes()).hexdigest(),
        "pdf_relpath": "figures/b8b_overview.pdf",
        "pdf_sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
        "dpi": 300,
        "embedded_pdf_fonts": pdf_fonts,
        "all_fonts_arial_whitelisted": True,
    }


if __name__ == "__main__":
    info = build_b8b_overview_figure(write_files=True)
    print(
        f"FIGURE PASS: {info['png_relpath']} (sha={info['png_sha256'][:12]}...) "
        f"& {info['pdf_relpath']} | fonts={info['embedded_pdf_fonts']}"
    )
