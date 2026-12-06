"""Generate 300-dpi Arial-only diagnostic figures for X25-E-SRG-STAT and verify pdffonts."""
from __future__ import annotations

import json
import math
import pathlib
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = pathlib.Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
HANDOFF_PATH = HERE / "audit_handoff.json"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def check_pdf_fonts_arial_only(pdf_path: pathlib.Path) -> list[str]:
    proc = subprocess.run(
        [PDFFONTS_BIN, str(pdf_path)], capture_output=True, text=True, check=True
    )
    fonts = [ln.split()[0] for ln in proc.stdout.splitlines()[2:] if ln.split()]
    if not fonts:
        raise RuntimeError(f"No fonts reported by pdffonts for {pdf_path}")
    bad = [f for f in fonts if "Arial" not in f]
    if bad:
        raise RuntimeError(f"Non-Arial fonts in {pdf_path}: {bad}")
    return fonts


def generate_figures() -> dict:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))
    rows = handoff["lee_table_11_4_audit"]["rows"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.9,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.2,
            "legend.fontsize": 8.0,
        }
    )

    lams = np.array([r["lambda_um"] for r in rows])
    hw_obs = np.array([r["halfwidth_obs_sigma"] for r in rows])
    hw_pred = np.array([r["halfwidth_pred_sigma"] for r in rows])
    mu = np.array([r["alpha_star"] for r in rows])
    sig = np.array([r["sigma"] for r in rows])
    abs_a = np.array([r["abs_alpha95"] for r in rows])
    pls_a = np.array([r["plus_alpha95"] for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.2), dpi=300)

    # --- Panel A: Global-2D half-width vs first-principles sqrt(2.87 + (alpha*/sigma)^2) ---
    ax1.axvspan(72.0, 104.0, color="#fff7ed", alpha=0.85, zorder=0)
    ax1.axhline(math.sqrt(6.17), color="#64748b", lw=1.15, ls=":", label="Local 2D sqrt(6.17) = 2.484σ")
    ax1.axhline(1.959964, color="#ea580c", lw=1.30, ls="--", label="Fixed-λ 1D 95% two-sided = 1.960σ")
    ax1.axhline(1.690143, color="#7c3aed", lw=1.15, ls="-.", label="One-sided 95.45% edge = 1.690σ")
    ax1.plot(lams, hw_pred, color="#15803d", lw=2.0, zorder=3, label="Global-2D theory: sqrt(6.17 - 3.3 + (α*/σ)²)")
    ax1.scatter(lams, hw_obs, s=36, color="#1d4ed8", edgecolors="#1e3a8a", lw=0.6, zorder=4, label="Lee Table 11.4 observed (α+ - α-) / (2σ)")

    ax1.annotate(
        "Regime crossover (λ ≈ 72 μm)\nGlobal-2D ±α95 becomes\nNARROWER than 1D 95%!",
        xy=(79.0, 1.927),
        xytext=(53.0, 2.24),
        fontsize=8.1,
        fontweight="bold",
        color="#9a3412",
        bbox=dict(boxstyle="round,pad=0.26", fc="#fff7ed", ec="#ea580c", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.1),
    )
    ax1.annotate(
        "At 100 μm: obs 1.807σ\nvs pred 1.812σ (-0.32%)",
        xy=(100.0, 1.807),
        xytext=(64.0, 1.725),
        fontsize=8.0,
        color="#14532d",
        bbox=dict(boxstyle="round,pad=0.24", fc="#f0fdf4", ec="#15803d", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.0),
    )

    ax1.set_xlim(7.0, 104.0)
    ax1.set_ylim(1.60, 2.60)
    ax1.set_xlabel("Yukawa range λ [μm]")
    ax1.set_ylabel("Profile half-width (α+ - α-) / (2σ)  [in σ]")
    ax1.set_title("A. First-Principles Global-2D Budget & 1D 95% Crossover", fontweight="bold")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#cbd5e1")

    # --- Panel B: 6-construction attractive crossing zoom (34 - 47 um) ---
    lam_grid = np.linspace(34.5, 46.5, 300)
    def eval_pchip(arr):
        f = PchipInterpolator(np.log(lams), np.log(arr))
        return np.exp(f(np.log(lam_grid)))

    c_1d1s = eval_pchip(mu + 1.6448536 * sig)
    c_abs = eval_pchip(abs_a)
    c_1d2s = eval_pchip(mu + 1.9599640 * sig)
    c_pls = eval_pchip(pls_a)
    c_loc2d = eval_pchip(mu + math.sqrt(6.17) * sig)

    ax2.axvspan(38.63, 40.66, color="#fef2f2", alpha=0.85, zorder=0)
    ax2.axhline(1.0, color="#0f172a", lw=1.1, ls="--", zorder=1)
    ax2.plot(lam_grid, c_1d1s, color="#64748b", lw=1.2, ls=":", label="1D 1-sided 95% (α=1 at 38.48 μm)")
    ax2.plot(lam_grid, c_abs, color="#1d4ed8", lw=2.1, label="Lee |α95| 2σ window (38.63 μm)")
    ax2.plot(lam_grid, c_1d2s, color="#ea580c", lw=1.5, ls="--", label="1D 2-sided 95% (39.51 μm)")
    ax2.plot(lam_grid, c_pls, color="#dc2626", lw=2.1, label="Lee global-2D +α95 (40.66 μm)")
    ax2.plot(lam_grid, c_loc2d, color="#7c3aed", lw=1.2, ls="-.", label="Local 2D sqrt(6.17) (41.18 μm)")

    # Plot flip fixtures (40 um, 1.0) and (45 um, 0.6)
    ax2.scatter([40.0, 45.0], [1.0, 0.6], s=58, marker="D", color="#b91c1c", edgecolors="#ffffff", lw=0.8, zorder=6, label="Label-flip fixtures (40 μm, 1.0) & (45 μm, 0.6)")

    ax2.annotate(
        "Flip corridor\n38.63 - 40.66 μm\n(|α95| excl, +α95 open)",
        xy=(39.65, 1.00),
        xytext=(34.8, 0.56),
        fontsize=8.0,
        fontweight="bold",
        color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fef2f2", ec="#dc2626", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.0),
    )
    ax2.annotate(
        "45 μm, α = 0.6\n(|α|=0.585 vs +α=0.699)",
        xy=(45.0, 0.60),
        xytext=(41.2, 0.43),
        fontsize=7.9,
        color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.0),
    )

    ax2.set_xlim(34.5, 46.5)
    ax2.set_ylim(0.36, 1.85)
    ax2.set_xlabel("Yukawa range λ [μm]")
    ax2.set_ylabel("95% / 2σ upper bound on attractive coupling α")
    ax2.set_title("B. Six Statistical Constructions & 38.63-40.66 μm Flip Corridor", fontweight="bold")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cbd5e1")

    fig.tight_layout(pad=1.3)
    png_path = FIG_DIR / "lee_table11_4_stat_constructions.png"
    pdf_path = FIG_DIR / "lee_table11_4_stat_constructions.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)

    fonts = check_pdf_fonts_arial_only(pdf_path)
    return {
        "png": str(png_path.relative_to(HERE)),
        "pdf": str(pdf_path.relative_to(HERE)),
        "pdf_fonts": fonts,
    }


if __name__ == "__main__":
    print("Generated figures:", generate_figures())
