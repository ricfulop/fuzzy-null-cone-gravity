"""Publication-grade 300-dpi Arial-only 4-panel figure for X25-A-U2T3."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_a_u2t3_closed_form_audit.png"
PDF_PATH = FIG_DIR / "x25_a_u2t3_closed_form_audit.pdf"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run([PDFFONTS_BIN, str(pdf_path)], capture_output=True, text=True, check=True)
    fonts = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    if not fonts:
        raise AssertionError("No fonts detected in PDF")
    for f in fonts:
        if not f.split("+")[-1].startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {f}")
    return fonts


def _s_same(b: np.ndarray) -> np.ndarray:
    with mp.workdps(40):
        out = []
        for x in b:
            bv = mp.mpf(float(x))
            L = mp.log((1 + bv) / (1 - bv))
            out.append(float((1 - bv**4) / 8 * ((1 + bv**2) * L - 2 * bv)))
        return np.array(out, dtype=float)


def _s_opp(b: np.ndarray) -> np.ndarray:
    with mp.workdps(40):
        out = []
        for x in b:
            bv = mp.mpf(float(x))
            L = mp.log((1 + bv) / (1 - bv))
            val = bv * (3 * bv**4 - 28 * bv**2 + 33) / 12 + (1 - bv**2) * (bv**4 + 2 * bv**2 - 11) / 8 * L
            out.append(float(val))
        return np.array(out, dtype=float)


def make_figure() -> dict:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    qft = summary["symbolic_qft_and_closed_forms"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.3,
            "legend.fontsize": 7.6,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Exact closed-form S_same(beta), S_opp(beta), S_avg(beta) across all beta in (0, 1)
    ax = axes[0, 0]
    b_grid = np.linspace(1e-3, 0.9999, 600)
    ss = _s_same(b_grid)
    so = _s_opp(b_grid)
    sa = 0.5 * (ss + so)
    ax.plot(b_grid, so, color="#0072B2", lw=2.2, label="S_opp (|J_z|=3, D-wave -> 2/3)")
    ax.plot(b_grid, sa, color="#009E73", lw=2.0, ls="--", label="S_avg = (S_same+S_opp)/2 -> 1/3")
    ax.plot(b_grid, ss, color="#D55E00", lw=2.2, label="S_same (|J_z|=1, P-wave -> 0)")
    ax.axhline(2.0 / 3.0, color="#0072B2", lw=0.9, ls=":", alpha=0.6)
    ax.axhline(1.0 / 3.0, color="#009E73", lw=0.9, ls=":", alpha=0.6)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 0.74)
    ax.set_xlabel("Fermion velocity beta = sqrt(1 - 4 m^2 / s)")
    ax.set_ylabel("Dimensionless spectral function S(beta)")
    ax.set_title("A. Exact Analytic Closed Forms on beta in (0, 1)", fontweight="bold", loc="left")
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="upper left", frameon=True, framealpha=0.93)

    # Panel B: Threshold centrifugal barriers (P-wave beta^3 & D-wave beta^5 vs frozen linear beta^1)
    ax = axes[0, 1]
    b_th = np.logspace(-4, -0.3, 200)
    ax.loglog(b_th, _s_same(b_th), color="#D55E00", lw=2.2, label="S_same ~ (1/3) beta^3 (P-wave)")
    ax.loglog(b_th, _s_opp(b_th), color="#0072B2", lw=2.2, label="S_opp ~ (8/15) beta^5 (D-wave)")
    ax.loglog(b_th, 0.5 * b_th, color="#666666", lw=1.4, ls=":", label="Frozen gate ref: O(beta^1) [FAIL]")
    # Target points at 1e-2, 1e-3, 1e-4
    b_pts = np.array([1e-2, 1e-3, 1e-4])
    ax.scatter(b_pts, _s_same(b_pts), color="#D55E00", edgecolor="black", s=40, zorder=6)
    ax.scatter(b_pts, _s_opp(b_pts), color="#0072B2", edgecolor="black", s=40, zorder=6)
    ax.set_xlim(7e-5, 0.55)
    ax.set_ylim(1e-22, 1.0)
    ax.set_xlabel("Threshold velocity beta")
    ax.set_ylabel("Spectral function S(beta)")
    ax.set_title("B. Centrifugal-Barrier Threshold Scaling vs Frozen Rule", fontweight="bold", loc="left")
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.93)

    # Panel C: Exact rational dispersive moments M_n (highlighting n=2 crossing equality M_2^same == M_2^opp)
    ax = axes[1, 0]
    ns = np.array([1, 2, 3, 4])
    m_same = [4 / 45, 52 / 1575, 76 / 4725, 3328 / 363825]
    m_opp = [0.0, 52 / 1575, 8 / 675, 1984 / 363825]
    w = 0.35
    ax.bar(ns - w / 2, m_same, width=w, color="#D55E00", edgecolor="black", lw=0.6, label="M_n^same (|J_z|=1)")
    ax.bar(ns[1:] + w / 2, m_opp[1:], width=w, color="#0072B2", edgecolor="black", lw=0.6, label="M_n^opp (|J_z|=3)")
    ax.text(1 + w / 2, 0.008, "log\ndiv.", ha="center", va="bottom", fontsize=7.5, color="#0072B2", fontweight="bold")
    ax.annotate(
        "Exact n=2 crossing\nM_2 = 52/1575",
        xy=(2.0, 52 / 1575),
        xytext=(2.32, 0.064),
        fontsize=7.6,
        fontweight="bold",
        color="#222222",
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 0.8},
    )
    ax.text(1 - w / 2, 4 / 45 + 0.003, "4/45", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.set_xticks(ns)
    ax.set_xticklabels(["n=1\n(1/s^2)", "n=2\n(1/s^3)", "n=3\n(1/s^4)", "n=4\n(1/s^5)"])
    ax.set_ylim(0.0, 0.105)
    ax.set_ylabel("Exact moment M_n = int_0^1 2b(1-b^2)^(n-1) S(b) db")
    ax.set_title("C. Exact Rational Dispersive Moments & n=2 Sum Rule", fontweight="bold", loc="left")
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93)

    # Panel D: 60-digit exact closed-form residuals across all 67 target entries vs U2T3-F01 53-bit shift
    ax = axes[1, 1]
    t67 = qft["target_67_entries_verification"]
    f01 = qft["linear_vs_helicity_f01_probe"]
    labels = [
        "Threshold\n(18 vals)",
        "UV\n(15 vals)",
        "Exponents\n(3 vals)",
        "UV Slopes\n(3 vals)",
        "Mutations\n(24 vals)",
        "60d Quad\n(check)",
        "F01: f64\n(0.8, 0.3)",
        "F01: exact\n(0.8, 0.3)",
    ]
    vals = [
        t67["threshold_18_max_rel_err"],
        t67["uv_15_max_rel_err"],
        t67["exponents_3_max_rel_err"],
        t67["uv_slopes_3_max_rel_err"],
        max(t67["mutations_24_max_rel_err"].values()),
        max(qft["closed_forms_verified"]["max_quadrature_rel_err_60d"], 1e-58),
        f01["rel_err_vs_f64_08_03"],
        f01["rel_err_vs_exact_08_03"],
    ]
    vals = [max(v, 1e-58) for v in vals]
    colors = ["#009E73"] * 5 + ["#0072B2", "#009E73", "#D55E00"]
    x_d = np.arange(len(labels))
    ax.bar(x_d, vals, color=colors, edgecolor="black", lw=0.6, width=0.58)
    ax.axhline(1e-29, color="#009E73", lw=1.1, ls="--", label="30-digit JSON rounding floor (~1e-29)")
    ax.axhline(2.22e-16, color="#D55E00", lw=1.2, ls=":", label="Float64 machine eps (U2T3-F01)")
    ax.set_yscale("log")
    ax.set_ylim(1e-60, 1e-13)
    ax.set_xticks(x_d)
    ax.set_xticklabels(labels, fontsize=7.3, rotation=22, ha="right")
    ax.set_ylabel("Max relative error vs exact closed form")
    ax.set_title("D. 67/67 Entries <= 3.9e-30 & U2T3-F01 Import-Time Catch", fontweight="bold", loc="left")
    ax.grid(True, axis="y", which="both", ls=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.2)

    fig.suptitle(
        "X25-A-U2T3 Exact Closed-Form QFT Audit (CONFIRMED-WITH-MINOR-NOTES: 0C / 0M / 2m, 18 Lean Thms)",
        fontsize=11.8,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.962))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {"png_path": str(PNG_PATH), "pdf_path": str(PDF_PATH), "dpi": 300, "pdf_fonts": fonts}


if __name__ == "__main__":
    print(json.dumps(make_figure(), indent=2, sort_keys=True))
