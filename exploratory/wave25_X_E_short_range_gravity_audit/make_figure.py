"""Generate publication-grade 300-dpi Arial-only PNG + PDF audit figure."""

from __future__ import annotations

import math
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"


def tail_ratios(x: float) -> tuple[float, float]:
    q = math.exp(-x)
    omq = -math.expm1(-x)
    pot = q / omq
    frc = pot + (x * q) / ((1.0 + x) * omq * omq)
    return pot, frc


def make_figures() -> tuple[Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["font.family"] = "Arial"
    plt.rcParams["font.sans-serif"] = ["Arial"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["axes.unicode_minus"] = False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=300)

    # Panel A: KK higher-mode tail ratios at r = 52 um
    r_grid = np.linspace(10.0, 55.0, 400)
    pot_vals = [100.0 * tail_ratios(52.0 / r)[0] for r in r_grid]
    frc_vals = [100.0 * tail_ratios(52.0 / r)[1] for r in r_grid]

    ax1.plot(r_grid, frc_vals, color="#1f4e79", lw=2.2, label="Radial-force tail / first shell")
    ax1.plot(r_grid, pot_vals, color="#2e8b57", lw=2.0, ls="--", label="Potential tail / first shell")

    # Key annotated radii
    markers = [
        (17.699149, 10.0, "10% diag (17.70 um)", "#c0392b", (11.2, 23.0)),
        (30.0, 37.992, "Toroidal 30 um (37.99%)", "#8e44ad", (12.0, 46.5)),
        (38.6, 62.379, "Yukawa 38.6 um (62.38%)", "#d35400", (12.0, 71.0)),
        (52.0, 104.231, "s_min 52 um (104.23%)", "#34495e", (28.5, 95.0)),
    ]
    for rx, ry, lbl, col, xytext in markers:
        ax1.scatter([rx], [ry], color=col, s=36, zorder=5)
        ax1.annotate(
            lbl,
            xy=(rx, ry),
            xytext=xytext,
            fontsize=8.5,
            color=col,
            fontweight="bold",
            arrowprops={"arrowstyle": "->", "color": col, "lw": 1.0},
        )

    ax1.axhline(10.0, color="#c0392b", lw=1.0, ls=":")
    ax1.axvline(52.0, color="#7f8c8d", lw=1.0, ls=":")
    ax1.set_xlim(10.0, 55.0)
    ax1.set_ylim(0.0, 118.0)
    ax1.set_xlabel("Flat-circle radius R (um)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Higher-mode tail / first KK shell (%)", fontsize=10, fontweight="bold")
    ax1.set_title("A. Higher KK tail at r = 52 um separation", fontsize=11, fontweight="bold")
    ax1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)}%"))
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="upper left", fontsize=8.5, frameon=True)

    # Panel B: First-shell coupling alpha_1 vs localization half-width w/R
    w_grid = np.linspace(0.0, math.pi, 400)
    alpha_lower_env = np.where(
        w_grid <= math.pi / 2.0,
        (8.0 / 3.0) * np.cos(w_grid) ** 2,
        0.0,
    )
    alpha_uniform = np.where(
        w_grid == 0.0,
        8.0 / 3.0,
        (8.0 / 3.0) * (np.sin(w_grid) / np.where(w_grid == 0.0, 1.0, w_grid)) ** 2,
    )
    w_star = math.acos(math.sqrt(3.0 / 8.0))

    ax2.plot(w_grid, alpha_uniform, color="#2e8b57", lw=2.2, label="Uniform arc profile [-w, +w]")
    ax2.plot(
        w_grid,
        alpha_lower_env,
        color="#1f4e79",
        lw=2.0,
        ls="--",
        label="Exact lower envelope on [-w, +w]",
    )
    ax2.axhline(1.0, color="#c0392b", lw=1.2, ls=":", label="Unit-strength threshold (alpha_1 = 1)")
    ax2.axvline(w_star, color="#c0392b", lw=1.1, ls="-.")
    ax2.scatter([w_star], [1.0], color="#c0392b", s=40, zorder=5)
    ax2.annotate(
        "Exact threshold w/R = 0.9117 rad\n(arccos sqrt(3/8))",
        xy=(w_star, 1.0),
        xytext=(1.55, 1.48),
        fontsize=8.5,
        color="#c0392b",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.0},
    )
    ax2.axvspan(0.0, w_star, color="#d6eaf8", alpha=0.35, label="Certified alpha_1 >= 1 zone")
    ax2.set_xlim(0.0, math.pi)
    ax2.set_ylim(-0.05, 2.85)
    ax2.set_xlabel("Compact localization half-width w/R (rad)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("First KK shell coupling alpha_1", fontsize=10, fontweight="bold")
    ax2.set_title("B. Matter-profile overlap bound on S^1", fontsize=11, fontweight="bold")
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.1f}"))
    ax2.grid(True, alpha=0.28)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True)

    fig.tight_layout()
    png_path = FIG_DIR / "kk_tail_and_overlap.png"
    pdf_path = FIG_DIR / "kk_tail_and_overlap.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    png, pdf = make_figures()
    print(f"Wrote {png} and {pdf}")
