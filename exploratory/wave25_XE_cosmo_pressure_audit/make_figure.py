"""Generate 300-dpi Arial-only publication audit figure for Wave 25 X-E-Cosmo-Pressure."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_SLATE = "#334155"


def _set_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.9,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.0,
    })


def _pressure_curve(alpha: float, q_grid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact (1 - 3w(q), (rho - rho_massless)/rho) on a smooth grid."""
    steps = 256
    endpoint = 32.0
    step = (endpoint ** (1.0 / 6.0)) / steps
    n = np.arange(1, steps + 1, dtype=np.float64)
    u = n * step
    x = u ** 6
    coeff = np.where(n == steps, 1.0, np.where(n % 2 == 1, 4.0, 2.0))
    w = coeff * (step / 3.0) * 6.0 * (u ** 5) * np.exp(-x)
    p = x ** alpha
    ml = float(np.sum(w * p))

    deficits = np.empty_like(q_grid)
    ecorrs = np.empty_like(q_grid)
    for idx, q in enumerate(q_grid):
        E = np.hypot(p, q)
        rho = float(np.sum(w * E))
        tr = float(np.sum(w * (q * q) / E))
        deficits[idx] = tr / rho
        ecorrs[idx] = (rho - ml) / rho
    return deficits, ecorrs


def build_figure(results: dict[str, Any]) -> tuple[Path, Path]:
    _set_arial_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xe_cosmo_pressure_audit.png"
    pdf_path = FIG_DIR / "xe_cosmo_pressure_audit.pdf"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.65), dpi=300)

    # ---------------- Panel A: T1 E-cosmo (Sum m_nu vs m_lightest) ----------------
    d21 = 7.49e-5
    d31 = 2.513e-3
    d32 = 2.484e-3
    m_meV = np.linspace(0.0, 50.0, 500)
    m_eV = m_meV * 1e-3

    sum_no = m_eV + np.sqrt(m_eV**2 + d21) + np.sqrt(m_eV**2 + d31)
    sum_io = m_eV + np.sqrt(m_eV**2 + d32) + np.sqrt(m_eV**2 + d32 - d21)

    ax1.plot(m_meV, sum_no, color=C_BLUE, lw=2.1, label="Normal Ordering (NuFIT 6.0 IC24)")
    ax1.plot(m_meV, sum_io, color=C_VERMILION, lw=2.1, label="Inverted Ordering (NuFIT 6.0 IC24)")

    # Key DESI DR2 2503.14744v3 bounds
    ax1.axhline(0.053, color=C_SLATE, ls=":", lw=1.2, label="FC 95% (0.053 eV, flag only)")
    ax1.axhline(0.0642, color=C_ORANGE, ls="--", lw=1.5, label="Degenerate prior >0 (0.0642 eV, Eq. 15)")
    ax1.axhline(0.101, color=C_BLUE, ls="-.", lw=1.4, label="Phys. NO prior 95% (0.101 eV, Eq. 25)")
    ax1.axhline(0.133, color=C_VERMILION, ls="-.", lw=1.4, label="Phys. IO prior 95% (0.133 eV, Eq. 27)")
    ax1.axhline(0.163, color=C_TEAL, ls="--", lw=1.2, label="w0waCDM 95% (0.163 eV, Table II)")

    # Highlight prior-inversion gap on NO: 4.249 meV vs 22.26 meV
    ax1.axvspan(4.2491, 22.2597, color=C_BLUE, alpha=0.10, label="NO window over-killed by 0.0642 cut")
    ax1.scatter([4.2491, 22.2597], [0.0642, 0.101], color=C_BLUE, s=34, zorder=5)
    ax1.scatter([23.4883], [0.133], color=C_VERMILION, s=34, zorder=5)

    ax1.annotate(
        "4.25 meV\n(deg. prior)",
        xy=(4.25, 0.0642),
        xytext=(5.8, 0.030),
        fontsize=7.6,
        color=C_SLATE,
        arrowprops={"arrowstyle": "->", "color": C_SLATE, "lw": 0.8},
    )
    ax1.annotate(
        "22.3 meV\n(NO Eq. 25)",
        xy=(22.26, 0.101),
        xytext=(28.0, 0.076),
        fontsize=7.6,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.8},
    )
    ax1.annotate(
        "23.5 meV\n(IO Eq. 27; P=9%)",
        xy=(23.49, 0.133),
        xytext=(34.5, 0.109),
        fontsize=7.6,
        color=C_VERMILION,
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.8},
    )

    ax1.set_title("A. Link 4 E-Cosmo: DESI DR2 Degenerate vs Physical Priors", fontweight="bold")
    ax1.set_xlabel("Lightest neutrino mass m_lightest [meV]")
    ax1.set_ylabel("Sum of neutrino masses [eV]")
    ax1.set_xlim(0.0, 48.0)
    ax1.set_ylim(0.02, 0.195)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)

    # ---------------- Panel B: T2 E-axion-pressure curves & energy sandwich ----------------
    q_grid = np.linspace(0.005, 0.36, 180)
    def_rad, ecorr_rad = _pressure_curve(0.5, q_grid)
    def_mat, ecorr_mat = _pressure_curve(2.0 / 3.0, q_grid)
    def_mono = (q_grid**2) / (1.0 + q_grid**2)

    # Analytic small-q upper envelopes: (Gamma(1-alpha)/Gamma(1+alpha)) * q^2
    env_rad = (math.gamma(0.5) / math.gamma(1.5)) * (q_grid**2)
    env_mat = (math.gamma(1.0 / 3.0) / math.gamma(5.0 / 3.0)) * (q_grid**2)

    ax2.plot(q_grid, def_rad, color=C_BLUE, lw=2.1, label="Radiation era (alpha = 1/2): 1 - 3w")
    ax2.plot(q_grid, def_mat, color=C_VERMILION, lw=2.1, label="Matter era (alpha = 2/3): 1 - 3w")
    ax2.plot(q_grid, def_mono, color=C_SLATE, ls="--", lw=1.5, label="Single momentum: q^2/(1 + q^2)")
    ax2.plot(q_grid, env_rad, color=C_BLUE, ls=":", lw=1.1, alpha=0.75, label="Exact small-q bound: 2 q^2 (rad)")
    ax2.plot(q_grid, env_mat, color=C_VERMILION, ls=":", lw=1.1, alpha=0.75, label="Exact small-q bound: 2.97 q^2 (mat)")

    # Certified universal two-sided energy sandwich for matter era: [0.5*(1-3w), 1-3w]
    ax2.fill_between(
        q_grid,
        0.5 * def_mat,
        def_mat,
        color=C_TEAL,
        alpha=0.14,
        label="Lean sandwich: [0.5(1-3w), 1-3w] (mat)",
    )
    ax2.plot(q_grid, ecorr_mat, color=C_TEAL, lw=1.6, ls="-.", label="Matter energy corr. (rho - rho_0)/rho")

    ax2.axhline(0.01, color=C_ORANGE, ls="--", lw=1.0, alpha=0.9)
    ax2.axhline(0.10, color=C_ORANGE, ls="--", lw=1.0, alpha=0.9)
    ax2.text(0.352, 0.013, "1% cut", ha="right", fontsize=7.5, color=C_ORANGE, fontweight="bold")
    ax2.text(0.012, 0.104, "10% cut", ha="left", fontsize=7.5, color=C_ORANGE, fontweight="bold")

    # Plot verified 50-digit handoff cutoffs
    p4_rows = results["probes"]["XECP_P4_axion_pressure_primary_source_and_quadrature"]["rows_audit"]
    for r in p4_rows:
        col = C_BLUE if r["background"] == "radiation" else C_VERMILION
        ax2.scatter([r["target_q_cut"]], [r["eps"]], color=col, s=30, zorder=5)

    ax2.set_title("B. Link 4 E-Axion-Pressure: Cutoffs & Lean Energy Sandwich", fontweight="bold")
    ax2.set_xlabel("Mass-to-momentum ratio q = m / p_1")
    ax2.set_ylabel("Pressure deficit (1 - 3w) & rel. energy shift")
    ax2.set_xlim(0.0, 0.36)
    ax2.set_ylim(0.0, 0.20)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.1)

    fig.tight_layout(pad=1.2)
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path
