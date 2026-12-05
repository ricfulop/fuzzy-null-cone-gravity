"""Publication-grade Arial-only 300-dpi figure for Wave 25 X-A1-Rtail-Unconditional."""
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
LANE_DIR = HERE.parent
RESULTS = LANE_DIR / "results"
OUT_PNG = HERE / "xa1_rtail_unconditional_summary.png"
OUT_PDF = HERE / "xa1_rtail_unconditional_summary.pdf"
FONT_AUDIT = RESULTS / "figure_font_audit.json"


def _configure_arial() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.linewidth": 0.9,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
    })


def _audit_pdf_fonts(pdf_path: Path) -> dict:
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.strip().splitlines()
    fonts = []
    for ln in lines[2:]:
        parts = ln.split()
        if parts:
            fonts.append(parts[0])
    stripped = [f.split("+")[-1] if "+" in f else f for f in fonts]
    arial_only = len(stripped) > 0 and all("Arial" in s for s in stripped)
    return {
        "pdf": pdf_path.name,
        "raw_fonts": fonts,
        "stripped_base_fonts": stripped,
        "arial_only_pass": arial_only,
    }


def main() -> None:
    _configure_arial()
    res = json.loads((RESULTS / "rtail_unconditional_results.json").read_text(encoding="utf-8"))
    r28 = res["ladder_rungs"]["28.01"]
    t2 = r28["T2"]
    t3 = r28["T3"]
    spots = res["t4_crosscheck"]["spotchecks"]

    bt_star_1 = t3["ig1"]["K4_jet_enclosure"]["bt_star_ub"]
    bt_star_2 = t3["ig2"]["K4_jet_enclosure"]["bt_star_ub"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=300)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.88, bottom=0.14, wspace=0.28)

    # ========================================================================
    # Panel (a): Complete Unconditional Closure of the (l, x) Quarter-Plane
    # ========================================================================
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(2, 1e5)
    ax1.set_ylim(1e-7, 1.35)

    # R_low: l in [2, 200], x in [1e-6, 1]
    ax1.add_patch(mpatches.Rectangle((2, 1e-6), 198, 1.0 - 1e-6, facecolor="#D9E2EC", edgecolor="#627D98", lw=0.8, zorder=1))
    # T1: l in [2, 200], x in [1e-7, 1e-6]
    ax1.add_patch(mpatches.Rectangle((2, 1e-7), 198, 9e-7, facecolor="#009E73", alpha=0.35, edgecolor="#007253", lw=0.8, zorder=2))
    # T2: l in [200, 1e5], x in [0.125, 1] (Ig1) & [0.075, 1] (Ig2)
    ax1.add_patch(mpatches.Rectangle((200, 0.125), 1e5 - 200, 1.0 - 0.125, facecolor="#E69F00", alpha=0.35, edgecolor="#B87A00", lw=0.8, zorder=2))
    ax1.add_patch(mpatches.Rectangle((200, 0.075), 1e5 - 200, 0.125 - 0.075, facecolor="#E69F00", alpha=0.18, edgecolor="#B87A00", lw=0.6, ls="--", zorder=2))
    # T3: l in [200, 1e5], x in [1e-7, 0.125]
    ax1.add_patch(mpatches.Rectangle((200, 1e-7), 1e5 - 200, 0.125 - 1e-7, facecolor="#56B4E9", alpha=0.28, edgecolor="#0072B2", lw=0.8, zorder=1))

    # Crossover curves b_tilde = bt_star_s => x = sin^2(bt_star / (2 nu))
    ls = np.logspace(np.log10(201), 5, 300)
    nus = ls + 0.5
    x_star_1 = np.sin(bt_star_1 / (2.0 * nus)) ** 2
    x_star_2 = np.sin(bt_star_2 / (2.0 * nus)) ** 2
    ax1.plot(ls, x_star_1, color="#0072B2", lw=1.6, ls="-", label=f"Ig1 crossover b* = {bt_star_1:.1f}", zorder=4)
    ax1.plot(ls, x_star_2, color="#D55E00", lw=1.6, ls="--", label=f"Ig2 crossover b* = {bt_star_2:.1f}", zorder=4)

    # Seam lines l = 200, x = 1/8, x = 3/40, x = 1e-6
    ax1.axvline(200, color="#102A43", lw=1.2, ls="-", zorder=5)
    ax1.axhline(1e-6, color="#007253", lw=0.9, ls=":", zorder=4)
    ax1.hlines(0.125, 200, 1e5, color="#B87A00", lw=1.1, ls="-", zorder=4)
    ax1.hlines(0.075, 200, 1e5, color="#B87A00", lw=0.9, ls="--", zorder=4)

    # Overlay T4 direct quadrature spot-checks
    sp_l1 = [s["l"] for s in spots if s["channel"] == "ig1"]
    sp_x1 = [s["x"] for s in spots if s["channel"] == "ig1"]
    sp_l2 = [s["l"] for s in spots if s["channel"] == "ig2"]
    sp_x2 = [s["x"] for s in spots if s["channel"] == "ig2"]
    ax1.scatter(sp_l1, sp_x1, s=26, color="#000000", marker="o", label="T4 Ig1 spot-checks", zorder=6)
    ax1.scatter(sp_l2, sp_x2, s=30, color="#CC79A7", marker="^", edgecolor="#000000", lw=0.5, label="T4 Ig2 spot-checks", zorder=6)

    # Region text annotations (placed cleanly with zero overlap!)
    ax1.text(14, 1.5e-3, "R_low\n(l <= 200, m <= 1000)\ncipher / swift-pyrite", fontsize=8.5, ha="center", va="center", color="#243B53", fontweight="bold")
    ax1.text(14, 3.0e-7, "T1: Exact Markov/Leibniz\n(l <= 200, m > 1000)", fontsize=7.8, ha="center", va="center", color="#004D38", fontweight="bold")
    ax1.text(5500, 0.36, "T2: 1-IBP + Bernstein (Ig1, x >= 1/8)\n4-step Jacobi + |d^l_{2,-2}| <= 1 (Ig2, x >= 3/40)", fontsize=7.8, ha="center", va="center", color="#7A4F00", fontweight="bold")
    ax1.text(
        13000, 3.5e-3,
        "T3: b_tilde + 2-term Liouville-Green\n+ 2D Arb Jet + Global C_inf & tilde_C2",
        fontsize=7.8, ha="center", va="center", color="#004973", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#56B4E9", alpha=0.88, lw=0.7),
        zorder=5,
    )

    ax1.set_xlabel("Spin l (even for Ig1; all l >= 2 for Ig2)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Mass ratio x = M^2 / m^2", fontsize=10, fontweight="bold")
    ax1.set_title("(a) Unconditional R_tail Quarter-Plane Closure (c1 = 28.01)", fontsize=10.5, fontweight="bold", pad=8)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.45, 0.02), fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)
    ax1.grid(True, which="major", alpha=0.22, lw=0.5)

    # ========================================================================
    # Panel (b): Certified Lower Envelope vs Direct Quadrature (l=202, l=201)
    # ========================================================================
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(3e-4, 1.15)
    ax2.set_ylim(1e-7, 1.5)

    # Plot T4 exact quadrature values & our certified lower bounds at l=202 (Ig1) and l=201 (Ig2)
    ig1_202 = sorted([s for s in spots if s["channel"] == "ig1" and s["l"] == 202], key=lambda s: s["x"])
    ig2_201 = sorted([s for s in spots if s["channel"] == "ig2" and s["l"] == 201], key=lambda s: s["x"])

    ax2.plot(
        [s["x"] for s in ig1_202],
        [s["exact_quadrature"] for s in ig1_202],
        color="#0072B2", lw=1.8, marker="o", ms=5.5, label="Ig1 (l=202) exact quadrature", zorder=5,
    )
    ax2.plot(
        [s["x"] for s in ig1_202],
        [s["certified_analytic_lb"] for s in ig1_202],
        color="#0072B2", lw=1.4, ls="--", marker="s", ms=4.0, label="Ig1 (l=202) certified lower bound", zorder=4,
    )
    ax2.plot(
        [s["x"] for s in ig2_201],
        [s["exact_quadrature"] for s in ig2_201],
        color="#D55E00", lw=1.8, marker="^", ms=6.0, label="Ig2 (l=201) exact quadrature", zorder=5,
    )
    ax2.plot(
        [s["x"] for s in ig2_201],
        [s["certified_analytic_lb"] for s in ig2_201],
        color="#D55E00", lw=1.4, ls=":", marker="v", ms=4.5, label="Ig2 (l=201) certified lower bound", zorder=4,
    )

    # Mark exact T3 -> T2 seam thresholds (placed cleanly in open whitespace!)
    ax2.axvline(0.125, color="#0072B2", lw=1.0, ls="-.", alpha=0.7)
    ax2.axvline(0.075, color="#D55E00", lw=1.0, ls="-.", alpha=0.7)
    ax2.text(0.145, 5.5e-5, "Ig1 seam\nx = 1/8", fontsize=8.0, color="#0072B2", fontweight="bold", ha="left", va="center")
    ax2.text(0.066, 2.5e-2, "Ig2 seam\nx = 3/40", fontsize=8.0, color="#D55E00", fontweight="bold", ha="right", va="center")

    # Summary box of all 4 certified preregistered ladder rungs
    summary_txt = (
        "Preregistered Ladder (All l, All m >= M):\n"
        "  c1 = 28.0033 : REFUTED (b = 308.61)\n"
        "  c1 = 28.01   : CERTIFIED (Ig1 & Ig2)\n"
        "  c1 = 28.1    : CERTIFIED (Ig1 & Ig2)\n"
        "  c1 = 29, 30  : CERTIFIED (Ig1 & Ig2)\n"
        "Zero uncertified gaps anywhere"
    )
    ax2.text(
        0.04, 0.04, summary_txt, transform=ax2.transAxes,
        fontsize=7.6, family="Arial", va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#F8FAFC", edgecolor="#627D98", lw=0.8),
        zorder=7,
    )

    ax2.set_xlabel("Mass ratio x = M^2 / m^2", fontsize=10, fontweight="bold")
    ax2.set_ylabel("m^4 Lambda_1[Ig1, Ig2](l, x)  (positive)", fontsize=10, fontweight="bold")
    ax2.set_title("(b) Exact Quadrature vs Certified Lower Envelope (c1 = 28.01)", fontsize=10.5, fontweight="bold", pad=8)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)
    ax2.grid(True, which="major", alpha=0.22, lw=0.5)

    fig.suptitle(
        "Wave 25 Core Link 1: Unconditional All-Spin, All-Mass R_tail Certification for HMRV Example 1",
        fontsize=11.8, fontweight="bold", y=0.97,
    )

    fig.savefig(OUT_PNG, dpi=300)
    fig.savefig(OUT_PDF, dpi=300)
    plt.close(fig)

    audit = _audit_pdf_fonts(OUT_PDF)
    FONT_AUDIT.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"WROTE {OUT_PNG.name} & {OUT_PDF.name} | arial_only_pass={audit['arial_only_pass']} fonts={audit['stripped_base_fonts']}")
    assert audit["arial_only_pass"], f"Non-Arial font detected: {audit}"


if __name__ == "__main__":
    main()
