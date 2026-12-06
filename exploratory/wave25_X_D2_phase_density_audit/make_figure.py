"""Generate 300-dpi Arial-only diagnostic figure for Wave 25 X25-D2 audit."""

from __future__ import annotations

import math
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from audit_verify import (
    RESULTS_PATH,
    closed_form_llr_slope,
    indep_quartic_fourier,
    load_strict_json,
)

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"


def make_figures() -> tuple[Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    res = load_strict_json(RESULTS_PATH)

    plt.rcParams["font.family"] = "Arial"
    plt.rcParams["font.sans-serif"] = ["Arial"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["axes.unicode_minus"] = False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), dpi=300)

    # Panel A: Exact continuous log-slope vs closed-form LLR roots vs quartic fit on negative_mixture
    v, mu = 8.0, 2.3
    cutoff = 8.0 * math.sqrt(v) + mu
    n_bins = math.ceil(cutoff / 0.25)
    w = cutoff / n_bins
    centers = np.array([(i + 0.5) * w for i in range(n_bins)])
    slopes = [closed_form_llr_slope(v, mu, float(c), w) for c in centers]
    _, c1, c3 = indep_quartic_fourier(slopes, w)

    phi = np.linspace(0.0, cutoff, 500)
    exact_dlog = -phi / v + (mu / v) * np.tanh(mu * phi / v)
    z = phi / cutoff
    quartic_dlog = (c1 * z + c3 * z**3) / cutoff
    llr_dlog = np.asarray(slopes) / w

    ax1.plot(phi, exact_dlog, color="#1f4e79", lw=2.2, label="Exact d(log rho)/dphi")
    ax1.scatter(
        centers[::3],
        llr_dlog[::3],
        color="#2e8b57",
        s=18,
        zorder=4,
        label="Closed-form erf LLR roots (w=0.249)",
    )
    ax1.plot(
        phi,
        quartic_dlog,
        color="#c0392b",
        lw=2.0,
        ls="--",
        label="Odd-cubic fit (quartic_phase)",
    )
    ax1.annotate(
        "Over-steepened slope near phi = 0\nflips Fourier sign (-0.0122 -> +0.0047)",
        xy=(2.8, (c1 * (2.8 / cutoff) + c3 * (2.8 / cutoff) ** 3) / cutoff),
        xytext=(5.5, -0.35),
        fontsize=8.5,
        color="#c0392b",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.0},
    )
    ax1.set_xlim(0.0, cutoff)
    ax1.set_ylim(-3.1, 0.25)
    ax1.set_xlabel("Unwrapped phase phi (rad)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Log-density slope d(log rho)/dphi", fontsize=10, fontweight="bold")
    ax1.set_title("A. Negative-mixture log-slope misspecification", fontsize=11, fontweight="bold")
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="lower left", fontsize=8.2, frameon=True)

    # Panel B: Continuum limit w -> 0 convergence of piecewise vs quartic on negative_mixture
    scan = res["negative_mixture_continuum_diagnosis"]["continuum_scan"]
    ws = [r["width"] for r in scan]
    pw_vals = [r["piecewise_estimate"] for r in scan]
    q_vals = [r["quartic_estimate"] for r in scan]
    truth = res["negative_mixture_continuum_diagnosis"]["exact_truth"]

    ax2.plot(ws, pw_vals, "o-", color="#2e8b57", lw=2.2, ms=6, label="Piecewise reconstruction (exact erf roots)")
    ax2.plot(ws, q_vals, "s--", color="#c0392b", lw=2.2, ms=6, label="Quartic reconstruction (exact erf roots)")
    ax2.axhline(truth, color="#1f4e79", lw=1.6, ls=":", label=f"Exact truth ({truth:.6f})")
    ax2.axhline(0.0, color="#7f8c8d", lw=1.0, ls="-")
    ax2.annotate(
        "Persistent wrong sign (+0.00470)\neven as window width w -> 0",
        xy=(0.10, q_vals[2]),
        xytext=(0.14, 0.0078),
        fontsize=8.5,
        color="#c0392b",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.0},
    )
    ax2.annotate(
        "O(w^2) convergence\nto exact truth",
        xy=(0.05, pw_vals[3]),
        xytext=(0.18, -0.0075),
        fontsize=8.5,
        color="#2e8b57",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#2e8b57", "lw": 1.0},
    )
    ax2.set_xlim(0.0, 0.54)
    ax2.set_ylim(-0.0155, 0.0125)
    ax2.set_xlabel("Window width w (rad)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Reconstructed average phase <cos phi>", fontsize=10, fontweight="bold")
    ax2.set_title("B. Continuum limit w -> 0 on negative_mixture", fontsize=11, fontweight="bold")
    ax2.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:+.3f}"))
    ax2.grid(True, alpha=0.28)
    ax2.legend(loc="center right", fontsize=8.0, frameon=True)

    fig.tight_layout()
    png_path = FIG_DIR / "d2_audit_quartic_bias_and_rmse.png"
    pdf_path = FIG_DIR / "d2_audit_quartic_bias_and_rmse.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p, q = make_figures()
    print(f"Wrote {p} and {q}")
