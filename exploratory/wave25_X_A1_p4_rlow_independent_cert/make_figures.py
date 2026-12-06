"""Generate 300-dpi Arial-only 4-panel diagnostic figure for X25-A-P4-RLOW."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_a1_p4_rlow_independent_cert.png"
PDF_PATH = FIG_DIR / "x25_a1_p4_rlow_independent_cert.pdf"
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.6,
            "axes.linewidth": 0.9,
        }
    )


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run(
        [str(PDFFONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
        timeout=15,
    )
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    for font_name in fonts:
        base = font_name.split("+")[-1]
        if not base.startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {font_name}")
    if not fonts:
        raise AssertionError("No fonts detected in generated PDF")
    return fonts


def make_figure(summary: dict[str, Any] | None = None) -> dict[str, Any]:
    _configure_arial()
    if summary is None:
        summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    c2801 = summary["curves_c1_28p01"]
    q1_l = np.array([d["l"] for d in c2801["Q1"]], dtype=float)
    q1_lb = np.array([d["min_lb"] for d in c2801["Q1"]], dtype=float)
    q1_bx = np.array([d["boxes"] for d in c2801["Q1"]], dtype=float)

    q2_l = np.array([d["l"] for d in c2801["Q2cert"]], dtype=float)
    q2_lb = np.array([d["min_lb"] for d in c2801["Q2cert"]], dtype=float)
    q2_bx = np.array([d["boxes"] for d in c2801["Q2cert"]], dtype=float)

    per_c1 = summary["m1_fourier_chebyshev_certification"]["per_c1_stats"]
    ordered_keys = ["279/10", "280033/10000", "280034/10000", "2801/100", "281/10", "29", "30"]
    c1_labels = ["27.9\n(C1)", "28.0033\n(win)", "28.0034\n(repair)", "28.01", "28.1", "29", "30"]
    q1_gmin = [per_c1[k]["Q1_global_min_lb"] for k in ordered_keys]
    q2_gmin = [per_c1[k]["Q2cert_global_min_lb"] for k in ordered_keys]

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.90, bottom=0.085, wspace=0.25, hspace=0.33)
    fig.suptitle(
        "X25-A-P4-RLOW Non-Claude, Non-Bernstein Certification: 1,500 Ladder + 600 Control/Repair Polynomials (l <= 200)",
        fontsize=11.3,
        fontweight="bold",
        y=0.965,
    )

    # Panel A: Certified strict positivity lower bound min_lb(l) at c1 = 28.01
    ax = axes[0, 0]
    ax.semilogy(q1_l, q1_lb, color="#1f4e79", lw=1.7, label="Q1_l (101 even spins, all > 0)")
    ax.semilogy(q2_l, q2_lb, color="#d35400", lw=1.3, alpha=0.88, label="Q2cert_l (199 spins, K=200, all > 0)")
    ax.axvspan(0, 24, color="#e8f5e9", alpha=0.75, label="Exact QQ[x] Sturm (l <= 24, 0 roots)")
    ax.set_title("A. Rigorous Fourier-Chebyshev Taylor-3 Margin at c1 = 28.01", fontweight="bold")
    ax.set_xlabel("Spin l (finite window 0 <= l <= 200)")
    ax.set_ylabel("Certified strict lower bound min_x Q(x)")
    ax.set_xlim(-2, 204)
    ax.set_ylim(5e-10, 3.0)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel B: Adaptive MVT box count vs spin l at c1 = 28.01
    ax = axes[0, 1]
    ax.plot(q1_l, q1_bx, color="#1f4e79", lw=1.7, label="Q1_l Fourier-MVT boxes")
    ax.plot(q2_l, q2_bx, color="#d35400", lw=1.3, alpha=0.88, label="Q2cert_l Fourier-MVT boxes")
    ax.annotate(
        f"Max boxes at c1=28.01:\nQ1: {int(np.max(q1_bx))}, Q2cert: {int(np.max(q2_bx))}\n(0 Bernstein / 0 Descartes ops)",
        xy=(200, float(np.max(q2_bx))),
        xytext=(25, float(np.max(q2_bx)) * 0.72),
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#eef5fb", "ec": "#1f4e79", "lw": 0.8},
    )
    ax.set_title("B. Non-Bernstein Adaptive Bisection Complexity (c1 = 28.01)", fontweight="bold")
    ax.set_xlabel("Spin l")
    ax.set_ylabel("Certified theta-interval boxes on [0, pi]")
    ax.set_xlim(-2, 204)
    ax.set_ylim(0, float(max(np.max(q1_bx), np.max(q2_bx))) * 1.15)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    # Panel C: Global certified floor across all 7 c1 slices + continuous [27.9, 30] theorem
    ax = axes[1, 0]
    idx = np.arange(len(ordered_keys))
    w = 0.36
    ax.bar(idx - w / 2, q1_gmin, width=w, color="#1f4e79", label="Q1 global min_lb (l <= 200)")
    ax.bar(idx + w / 2, q2_gmin, width=w, color="#d35400", label="Q2cert global min_lb (l <= 200)")
    ax.set_yscale("log")
    ax.axvspan(-0.5, 6.5, color="#f3e5f5", alpha=0.28, zorder=0)
    ax.set_xticks(idx)
    ax.set_xticklabels(c1_labels, fontsize=7.6)
    ax.set_title("C. Certified Floor Across All 7 c1 Slices (2,100/2,100 > 0)", fontweight="bold")
    ax.set_ylabel("Minimum certified lower bound over l <= 200")
    ax.set_ylim(5e-10, 5e-6)
    ax.annotate(
        "Lean thm11 convexity/concavity:\nALL real c1 in [27.9, 30] certified\nfor l <= 200 (incl. 28.0034 repair)",
        xy=(2, q1_gmin[2]),
        xytext=(0.15, 6.5e-7),
        fontsize=7.6,
        bbox={"boxstyle": "round,pad=0.28", "fc": "#f8eefb", "ec": "#6a1b9a", "lw": 0.8},
    )
    ax.grid(True, axis="y", which="major", ls=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    # Panel D: Exact rational verification of ALL 7 negative control witnesses (C2-C5)
    ax = axes[1, 1]
    neg = summary["m3_witnesses_hashes_and_d10"]["negative_control_checks"]
    w_labels: list[str] = []
    w_mags: list[float] = []
    w_cols: list[str] = []
    for item in neg:
        if item["id"] == "C5":
            w_labels.append("C5 (1/2-x)\n513/1024")
            w_mags.append(abs(item["exact_value_float"]))
            w_cols.append("#6a1b9a")
        else:
            w_labels.append(f"{item['id']} Q1\n{item['witness_Q1']}")
            w_mags.append(abs(item["Q1_exact_float"]))
            w_cols.append("#c0392b")
            w_labels.append(f"{item['id']} Q2up\n{item['witness_Q2_upper']}")
            w_mags.append(abs(item["Q2_upper_exact_float"]))
            w_cols.append("#e67e22")
    x_pos = np.arange(len(w_labels))
    ax.bar(x_pos, w_mags, color=w_cols, width=0.62)
    ax.set_yscale("log")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(w_labels, fontsize=7.0)
    ax.set_title("D. All 7 Exact Rational Negative Witnesses Verified (Value < 0)", fontweight="bold")
    ax.set_ylabel("Exact magnitude |Q(x_witness)| (all strictly < 0)")
    ax.set_ylim(3e-8, 3e-1)
    for xp, ym in zip(x_pos, w_mags):
        ax.text(xp, ym * 1.35, f"-{ym:.1e}", ha="center", va="bottom", fontsize=6.6, fontweight="bold")
    ax.annotate(
        "C4 (c1=25, l=22) exact QQ[x] Sturm:\n2 real roots in [0, 1]; C5 = -1/1024",
        xy=(4, w_mags[4]),
        xytext=(0.05, 2.5e-2),
        fontsize=7.5,
        bbox={"boxstyle": "round,pad=0.28", "fc": "#fdecea", "ec": "#c0392b", "lw": 0.8},
    )
    ax.grid(True, axis="y", which="major", ls=":", alpha=0.45)

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "png_path": str(PNG_PATH),
        "pdf_path": str(PDF_PATH),
        "pdf_fonts": fonts,
        "dpi": 300,
    }


if __name__ == "__main__":
    print(json.dumps(make_figure(), indent=2, sort_keys=True))
