"""Publication-grade 300-dpi Arial-only 2-panel figure for Wave 25 X-U2-T1 audit."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from verdict import load_strict_json

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)


def _s_sigma_curves(r_vals: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    b = np.sqrt(1.0 - 4.0 / r_vals)
    L = np.where(b < 0.9, np.log((1.0 + b) / (1.0 - b)), np.log(((1.0 + b) ** 2) * r_vals / 4.0))
    unpol = 2.0 * math.pi * ((3.0 - b**4) * L - 2.0 * b * (2.0 - b**2))
    pp = 2.0 * math.pi * ((1.0 - b**4) * L + 2.0 * b * (1.0 + b**2))
    pm = 2.0 * math.pi * ((5.0 - b**4) * L - 2.0 * b * (5.0 - b**2))
    return unpol, pp, pm


def _angular_curves(beta: float, c: np.ndarray) -> dict[str, np.ndarray]:
    denom = (1.0 - (beta * c) ** 2) ** 2
    unpol = 4.0 * (1.0 + 2.0 * beta**2 - 2.0 * beta**4 - 2.0 * beta**2 * c**2 + 2.0 * beta**4 * c**2 - beta**4 * c**4) / denom
    pp = 8.0 * (1.0 - beta**4) / denom
    pm = 8.0 * beta**2 * (1.0 - c**2) * (2.0 - beta**2 * (1.0 - c**2)) / denom
    xx = 8.0 * beta**2 * (4.0 - 4.0 * beta**2 - 3.0 * c**2 + 4.0 * beta**2 * c**2 - beta**2 * c**4) / denom
    xy = 8.0 / (1.0 - (beta * c) ** 2)
    yy = 4.0 * unpol - 2.0 * xy - xx
    return {"unpol": unpol, "pp": pp, "pm": pm, "xx": xx, "yy": yy}


def build_figure(
    results: dict[str, Any] | None = None,
    lean_status: dict[str, Any] | None = None,
    handoff: dict[str, Any] | None = None,
) -> tuple[Path, Path]:
    if results is None:
        results = load_strict_json(ROOT / "results.json")
    if lean_status is None:
        lean_status = load_strict_json(ROOT / "lean_status.json")
    if handoff is None:
        handoff = load_strict_json(ROOT / "wave25_handoff.json")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xu2_t1_photon_control_audit.png"
    pdf_path = FIG_DIR / "xu2_t1_photon_control_audit.pdf"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4))
    fig.patch.set_facecolor("white")

    # ===================== Panel (a): Helicity Decomposition vs s/m^2 =====================
    r_grid = np.geomspace(4.02, 1.5e4, 600)
    unpol, pp, pm = _s_sigma_curves(r_grid)

    ax1.set_xscale("log")
    ax1.plot(r_grid, unpol, color="#1D4ED8", linewidth=2.4, label="Unpolarized s \u03c3_BW / \u03b1\u00b2  (Im M_avg)")
    ax1.plot(r_grid, pp, color="#0F766E", linewidth=2.0, linestyle="--", label="Same helicity (++, \u2212\u2212): J_z = 0  [O(\u03b2) \u2192 8\u03c0]")
    ax1.plot(r_grid, pm, color="#B91C1C", linewidth=2.0, linestyle="-.", label="Opposite helicity (+\u2212, \u2212+): |J_z| = 2  [O(\u03b2\u00b3) \u2192 8\u03c0 ln r]")
    ax1.axhline(8.0 * math.pi, color="#0F766E", linestyle=":", linewidth=1.1, alpha=0.65)
    ax1.text(220.0, 8.0 * math.pi + 4.0, "UV plateau 8\u03c0 = 25.133", fontsize=8.0, color="#0F766E")

    # Plot U2-T1 3 control points
    pts = results["U3_60digit_numerical_and_ward_verification"]["control_points_60d"]
    r_pts = [float(p["r_s_over_m2"]) for p in pts]
    y_pts = [float(p["s_sigma_unpol_60d"]) for p in pts]
    ax1.scatter(r_pts, y_pts, color="#F59E0B", edgecolor="#1F2937", s=78, zorder=6, label="U2-T1 targets (r = 4.5, 10, 1e4): diff < 1e-29")

    ax1.annotate(
        "r = 4.5 (\u03b2 = 1/3):\n\u03c3_++ / \u03c3_+\u2212 = 7.20\u00d7\n(s-wave J_z = 0 dominates)",
        xy=(4.5, 5.10),
        xytext=(5.5, 86.0),
        fontsize=8.0,
        color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#64748B", linewidth=0.8),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=1.0),
    )
    ax1.annotate(
        "r = 1e4:\n\u03c3_+\u2212 / \u03c3_++ = 7.21\u00d7\n(collinear ln r growth)",
        xy=(1e4, 181.3),
        xytext=(520.0, 148.0),
        fontsize=8.0,
        color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF2F2", edgecolor="#DC2626", linewidth=0.8),
        arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.0),
    )

    ax1.set_xlim(3.6, 2.0e4)
    ax1.set_ylim(-4.0, 200.0)
    ax1.set_xlabel("Dimensionless Mandelstam energy r = s / m\u00b2", fontsize=10.2, fontweight="bold")
    ax1.set_ylabel("Optical-theorem cross section s \u03c3 / \u03b1\u00b2", fontsize=10.2, fontweight="bold")
    ax1.set_title("(a) Breit\u2013Wheeler Optical Control & Exact Helicity Channels", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color="#9CA3AF")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.95)

    # ===================== Panel (b): Angular Distributions at r = 4.5 =====================
    c_grid = np.linspace(-1.0, 1.0, 400)
    ang = _angular_curves(1.0 / 3.0, c_grid)

    ax2.plot(c_grid, ang["unpol"], color="#1D4ED8", linewidth=2.4, label="Unpolarized avg |M|\u00b2 / e^4  (even in c)")
    ax2.plot(c_grid, ang["pp"], color="#0F766E", linewidth=2.0, linestyle="--", label="Helicity (++, \u2212\u2212): nonzero at c = \u00b11")
    ax2.plot(c_grid, ang["pm"], color="#B91C1C", linewidth=2.0, linestyle="-.", label="Helicity (+\u2212, \u2212+): vanishes at c = \u00b11 (|J_z|=2)")
    ax2.plot(c_grid, ang["xx"], color="#7C3AED", linewidth=1.8, linestyle=":", label="Linear (x,x) at \u03c6 = 0  [in-plane]")
    ax2.plot(c_grid, ang["yy"], color="#EA580C", linewidth=1.8, linestyle=(0, (3, 1, 1, 1)), label="Linear (y,y) at \u03c6 = 0  [out-of-plane]")

    ax2.annotate(
        "U2-F1 azimuthal asymmetry (\u03c6 = 0):\n|M_xx|\u00b2 \u2260 |M_yy|\u00b2 (Lean thm12)\n4-pair sum & (++, +\u2212) are \u03c6-invariant",
        xy=(-0.25, float(ang["xx"][150])),
        xytext=(-0.97, 5.55),
        fontsize=7.7,
        color="#4C1D95",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F5F3FF", edgecolor="#7C3AED", linewidth=0.8),
        arrowprops=dict(arrowstyle="->", color="#6D28D9", lw=1.0),
    )

    ax2.text(
        0.98,
        0.46,
        f"Verdict: {handoff['verdict']} (0C/0M/3m)\n"
        f"Weyl (+,\u2212,\u2212,\u2212) & (\u2212,+,+,+) exact diff = 0\n"
        f"Full-tensor 4-index Ward = True (4/4)\n"
        f"Lean 4.36.0: {lean_status['theorem_count']} thms, {lean_status['mutations_killed']}/{lean_status['mutations_total']} muts",
        transform=ax2.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.5,
        color="#166534",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F0FDF4", edgecolor="#16A34A", linewidth=0.9),
    )

    ax2.set_xlim(-1.03, 1.03)
    ax2.set_ylim(-0.4, 12.6)
    ax2.set_xlabel("Scattering angle cos \u03b8 (c = cos \u03b8, \u03c6 = 0)", fontsize=10.2, fontweight="bold")
    ax2.set_ylabel("Spin-summed |M(\u03b3\u03b3 \u2192 f fbar)|\u00b2 / e^4 at r = 4.5", fontsize=10.2, fontweight="bold")
    ax2.set_title("(b) Differential Helicity & Linear-Polarisation Structure (r = 4.5)", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(True, which="major", linestyle=":", alpha=0.45, color="#9CA3AF")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper center", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.95)

    fig.suptitle(
        "Wave 25 Cross-Family Link 1 Audit X-U2-T1: @swift-quasar Photon Control (2c70d74)  |  0C / 0M / 3m + 23 Lean 4.36.0 Thms",
        fontsize=11.2,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p_png, p_pdf = build_figure()
    print(f"Generated {p_png} and {p_pdf}")
