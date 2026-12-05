"""Generate 300-dpi Arial-only publication figures (PNG + PDF) for Wave 25 Lane A2b."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"


def _configure_arial() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "mathtext.default": "regular",
        "axes.linewidth": 1.0,
        "xtick.major.width": 1.0,
        "ytick.major.width": 1.0,
    })


def _plain_log_formatter(val: float, _pos: int) -> str:
    if val <= 0:
        return ""
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        e_int = int(round(exp))
        if -2 <= e_int <= 4:
            return str(int(10**e_int)) if e_int >= 0 else f"{val:g}"
        return f"1e{e_int}"
    return f"{val:g}"


def _save(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig1_spinning_dd_phase_and_cusp(results: dict[str, Any]) -> None:
    """Fig 1: Spinning DD-strip mode-by-polarization phase transition & cusp vs smooth bump."""
    _configure_arial()
    m2 = results["M2_SPINNING_DD_STRIP"]
    scan = m2["phase_transition_scan_Y0_95"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.3))

    # Left: min eigenvalue vs q_max / (2 k_min) for all 3 spinning channels on Y0=95 [3,5]
    styles = {
        "gamma_gamma": ("o-", "#1d4ed8", "4-photon gamma-gamma (S=2)"),
        "h_gamma": ("s-", "#047857", "Mixed h-gamma (S=3)"),
        "h_h_B2_R3": ("^-", "#d97706", "4-graviton h-h B2 (S=4)"),
    }
    for ch, (mk, col, lbl) in styles.items():
        pts = [r for r in scan if r["channel"] == ch]
        xs = [r["q_over_2k_min"] for r in pts]
        ys = [r["min_eig"] for r in pts]
        ax1.plot(xs, ys, mk, color=col, lw=2.0, ms=6, label=lbl)
    ax1.axhline(0.0, color="#111827", ls="--", lw=1.2)
    ax1.axvline(1.0, color="#6b7280", ls=":", lw=1.3)
    ax1.set_ylim(-0.0095, 0.0012)
    ax1.text(1.02, -0.0038, "Spin threshold\nq_max = 2 k_min\n(|alpha_inf| = pi/2)", fontsize=8.1, color="#374151", va="top")
    ax1.set_xlabel("Transfer-to-mode ratio q_max / (2 k_min)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Min Hermitian eigenvalue (both cuts)", fontsize=9.8, fontweight="bold")
    ax1.set_title("M2 Spinning DD-Strip Both-Cut PSD Transition", fontsize=10.6, fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=8.0, loc="lower left", frameon=True, framealpha=0.94)

    # Right: Smooth cubic B-spline obstruction vs Certified cubic cusp 1/b^2 tail (S=2, k=0.5, q=1.0)
    k = 0.5
    q_max = 1.0
    gx, gw = np.polynomial.legendre.leggauss(160)
    q_p = 0.5 * q_max * (gx + 1.0)
    w_p = 0.5 * q_max * gw
    b_vals = np.linspace(-30.0, 30.0, 301)

    # Cubic cusp (normalized)
    W_cusp = (2.0 / q_max) * ((1.0 - q_p / q_max) ** 3)
    B_p = ((2.0 * k + 1j * q_p) / (2.0 * k - 1j * q_p)) ** 2
    h_cusp = 2.0 * np.real(np.exp(1j * np.outer(b_vals, q_p)) @ (W_cusp * B_p * w_p))

    # Smooth cubic B-spline (normalized)
    u = q_p / q_max
    W_sm = np.where(u < 0.5, 1.0 - 6.0 * u**2 + 6.0 * u**3, 2.0 * (1.0 - u) ** 3)
    W_sm /= 2.0 * float(np.sum(W_sm * w_p))
    h_sm = 2.0 * np.real(np.exp(1j * np.outer(b_vals, q_p)) @ (W_sm * B_p * w_p))

    ax2.plot(b_vals, h_cusp, "-", color="#1d4ed8", lw=2.2, label="Cubic cusp (1-|q|/q_max)^3 (ALL b > 0)")
    ax2.plot(b_vals, h_sm, "--", color="#c94a38", lw=1.9, label="Smooth C^2 B-spline (violates positivity)")
    ax2.axhline(0.0, color="#111827", ls=":", lw=1.1)
    idx_neg = int(np.argmin(h_sm))
    ax2.annotate(
        f"Negative dip\nmin = {h_sm[idx_neg]:.4f}\nat b = {b_vals[idx_neg]:.1f}",
        xy=(b_vals[idx_neg], h_sm[idx_neg]),
        xytext=(12.5, 0.25),
        fontsize=8.0,
        color="#991b1b",
        arrowprops={"arrowstyle": "->", "color": "#991b1b", "lw": 1.1},
    )
    ax2.set_xlabel("Impact parameter b (units 1/Lambda)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Blaschke Fourier kernel h_2(b)", fontsize=9.8, fontweight="bold")
    ax2.set_title("Cusp 1/b^2 Tail vs Smooth-Bump Obstruction", fontsize=10.6, fontweight="bold")
    y_top = max(float(np.max(h_cusp)), float(np.max(h_sm))) * 1.18
    ax2.set_ylim(-0.08, y_top)
    ax2.grid(True, alpha=0.25)
    ax2.legend(fontsize=8.0, loc="upper right", frameon=True, framealpha=0.94)

    fig.tight_layout(pad=1.3)
    _save(fig, "fig1_spinning_dd_phase_and_cusp")


def make_fig2_m3_crossing_jmax_and_xmax(results: dict[str, Any]) -> None:
    """Fig 2: M3 crossing-coupled SOCP J_max coupling, x_max scaling, and unsmeared-null pitfall."""
    _configure_arial()
    m3 = results["M3_CROSSING_NONLINEAR_MHV"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.4))

    # Left: J_max scan comparing diagonal A2 vs 4-row crossing-coupled (free g2)
    js = [r["J_max"] for r in m3["J_max_scan"]]
    d_lo = [r["diagonal_a2"]["abs_g0_min"] for r in m3["J_max_scan"]]
    m_lo = [r["multirow_crossing"]["abs_g0_min"] for r in m3["J_max_scan"]]
    d_hi = [r["diagonal_a2"]["g0_max"] for r in m3["J_max_scan"]]
    m_hi = [r["multirow_crossing"]["g0_max"] for r in m3["J_max_scan"]]

    ax1.plot(js, d_lo, "o--", color="#6b7280", lw=1.8, ms=6, label="A2 diagonal |g0_min| (J_max invariant)")
    ax1.plot(js, m_lo, "s-", color="#1d4ed8", lw=2.2, ms=6, label="A2b 4-row + crossing |g0_min| (free g2)")
    ax1.plot(js, d_hi, "d--", color="#9ca3af", lw=1.5, ms=5, label="A2 diagonal g0_max")
    ax1.plot(js, m_hi, "^-", color="#047857", lw=2.0, ms=6, label="A2b 4-row + crossing g0_max")
    ax1.axhline(2.4041, color="#111827", ls=":", lw=1.3, label="reverse_T6 target (2.404)")
    ax1.set_xticks(js)
    ax1.set_ylim(0.0, 48.0)
    ax1.set_xlabel("Maximum spin cutoff J_max", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Allowed coupling boundary (tree-gravity units)", fontsize=9.8, fontweight="bold")
    ax1.set_title("M3 Multi-Spin Crossing vs Diagonal J_max Scan", fontsize=10.6, fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=7.6, loc="center", bbox_to_anchor=(0.64, 0.66), frameon=True, framealpha=0.95)

    # Right: x_max cutoff scan (log-log) showing 1/(lambda * x_max^2) scaling
    xms = [r["x_max"] for r in m3["x_max_scan"]]
    x_diag = [r["diagonal_a2"]["abs_g0_min"] for r in m3["x_max_scan"]]
    x_mult = [r["multirow_crossing"]["abs_g0_min"] for r in m3["x_max_scan"]]
    ax2.loglog(xms, x_diag, "o--", color="#374151", lw=1.8, ms=9.5, mfc="none", mew=1.8, zorder=4, label="A2 diagonal (bounded UV tail)")
    ax2.loglog(xms, x_mult, "s-", color="#d97706", lw=2.2, ms=6.0, zorder=5, label="A2b 4-row + crossing (bounded UV tail)")
    ax2.axhline(250.32, color="#c94a38", ls="--", lw=1.5, label="X21G single-row floor (250.3)")
    ax2.axhline(100.0, color="#6d28d9", ls=":", lw=1.4, label="Strong negative control (100)")
    ax2.axhline(2.4041, color="#111827", ls=":", lw=1.3, label="reverse_T6 target (2.404)")
    ax2.set_xticks(xms)
    ax2.set_xticklabels([f"{x:g}" for x in xms])
    ax2.minorticks_off()
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax2.set_xlabel("Elastic unitarity cutoff x_max = s_max / M_gap^2", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Minimum excludable |g0| at lambda = 1/800", fontsize=9.8, fontweight="bold")
    ax2.set_title("M3 Cutoff Scaling Across x_max = 4, 8, 16", fontsize=10.6, fontweight="bold")
    ax2.set_ylim(1.5, 600.0)
    ax2.grid(True, which="major", alpha=0.25)
    ax2.legend(fontsize=7.6, loc="lower left", frameon=True, framealpha=0.95)

    fig.tight_layout(pad=1.3)
    _save(fig, "fig2_m3_crossing_jmax_and_xmax")


def make_fig3_link1_channel_separated_map(results: dict[str, Any]) -> None:
    """Fig 3: Strictly channel-separated Link 1 comparison of IR-finite DD-strip and NL SOCP bounds."""
    _configure_arial()
    m2 = results["M2_SPINNING_DD_STRIP"]["certified_channels"]
    m3_abs = float(results["M3_CROSSING_NONLINEAR_MHV"]["primary_multirow_crossing"]["abs_g0_min"])

    labels = [
        "X21G linear\n(MHV g0, 1/800)",
        "A2 M4 diag\n(MHV g0, x=16)",
        "A2b M3 cross\n(MHV g0, x=16)",
        "A2 M3 DD\n(Scalar g2)",
        "A2b M2 DD\n(4-photon F^4)",
        "A2b M2 DD\n(Mixed h-gamma)",
        "A2b M2 DD\n(4-grav B2 R^3)",
    ]
    vals = [
        250.32,
        19.6763,
        m3_abs,
        24.1448,
        float(m2["gamma_gamma_F4"]["abs_g2_over_8pi_GN"]),
        float(m2["h_gamma_WF2"]["abs_g2_over_8pi_GN"]),
        float(m2["h_h_B2_R3"]["abs_g2_over_8pi_GN"]),
    ]
    colors = ["#c94a38", "#d97706", "#b45309", "#0f766e", "#1d4ed8", "#2563eb", "#4f46e5"]

    fig, ax = plt.subplots(figsize=(9.2, 4.6))
    x = np.arange(len(labels))
    bars = ax.bar(x, vals, width=0.62, color=colors, edgecolor="#111827", linewidth=0.8)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax.axhline(250.32, color="#c94a38", ls="--", lw=1.2, alpha=0.8, label="X21G linear floor (250.32 at lambda=1/800)")
    ax.axhline(2.4041, color="#111827", ls=":", lw=1.4, label="reverse_T6 target (2.404)")
    ax.axvline(2.5, color="#6b7280", ls="-.", lw=1.1)
    ax.text(1.0, 440.0, "4-Graviton MHV B4 g0\n(finite-grid SOCP)", ha="center", fontsize=8.4, fontweight="bold", color="#92400e")
    ax.text(4.5, 440.0, "AdS-Glued DD-Strip B2 Channels\n(candidate moments; 4x4 continuum OPEN)", ha="center", fontsize=8.1, fontweight="bold", color="#1e3a8a")

    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2.0, v * 1.12, f"{v:.1f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylabel("Bound / candidate moment (8pi G units)", fontsize=10, fontweight="bold")
    ax.set_title("Wave 25 A2b (PARTIAL): Channel-Separated Link 1 Landscape (Zero Conflation)", fontsize=10.6, fontweight="bold")
    ax.set_ylim(1.5, 950.0)
    ax.grid(True, axis="y", which="major", alpha=0.25)
    ax.legend(loc="center", bbox_to_anchor=(0.35, 0.59), fontsize=8.0, frameon=True, framealpha=0.95)
    fig.tight_layout(pad=1.2)
    _save(fig, "fig3_link1_channel_separated_map")


def generate_all_figures(results: dict[str, Any] | None = None) -> list[str]:
    if results is None:
        results = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))
    make_fig1_spinning_dd_phase_and_cusp(results)
    make_fig2_m3_crossing_jmax_and_xmax(results)
    make_fig3_link1_channel_separated_map(results)
    return [
        "fig1_spinning_dd_phase_and_cusp",
        "fig2_m3_crossing_jmax_and_xmax",
        "fig3_link1_channel_separated_map",
    ]


if __name__ == "__main__":
    print("Generated figures:", generate_all_figures())
