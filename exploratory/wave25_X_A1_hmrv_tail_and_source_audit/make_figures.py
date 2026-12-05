"""Generate 300-dpi Arial-only diagnostic figures for X25-A-HMRV and verify fonts with pdffonts."""
from __future__ import annotations

import json
import pathlib
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from audit_verify import c_inf_struve_and_derivs

HERE = pathlib.Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
HANDOFF_PATH = HERE / "audit_handoff.json"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def _eval_b3_cinf_fast(c1_float: float, bs: np.ndarray) -> np.ndarray:
    """Evaluate b^3 * C_inf(c1, b) cleanly at 25-digit precision on a plotting grid."""
    mp.mp.dps = 25
    c1 = mp.mpf(str(c1_float))
    vals = np.empty(len(bs), dtype=np.float64)
    for i, bval in enumerate(bs):
        bv = mp.mpf(str(float(bval)))
        cv, _, _ = c_inf_struve_and_derivs(c1, bv)
        vals[i] = float((bv ** 3) * cv)
    return vals


def check_pdf_fonts_arial_only(pdf_path: pathlib.Path) -> list[str]:
    proc = subprocess.run(
        [PDFFONTS_BIN, str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    if not fonts:
        raise RuntimeError(f"No fonts reported by pdffonts for {pdf_path}")
    bad = [f for f in fonts if "Arial" not in f]
    if bad:
        raise RuntimeError(f"Non-Arial fonts found in {pdf_path}: {bad} (all={fonts})")
    return fonts


def generate_figures() -> dict:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    handoff = json.loads(HANDOFF_PATH.read_text(encoding="utf-8"))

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
            "legend.fontsize": 8.5,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)

    # --- Panel A: Continuous curve vs step-0.25 grid near troughs k=46..52 ---
    # Sample densely near trough valleys so the zoomed y-window [-2.5, +12.5]e-4 is silky smooth
    b_dense = np.linspace(282.0, 324.0, 1400)
    y_dense = _eval_b3_cinf_fast(28.0033, b_dense) * 1e4

    b_grid = np.arange(282.0, 324.01, 0.25)
    y_grid = _eval_b3_cinf_fast(28.0033, b_grid) * 1e4

    ax1.axhspan(-3.0, 0.0, color="#fde8e8", alpha=0.85, zorder=0)
    ax1.axhline(0.0, color="#b91c1c", lw=1.25, ls="--", zorder=2, label="Positivity boundary (0)")
    ax1.plot(b_dense, y_dense, color="#1d4ed8", lw=1.35, zorder=3, label="Exact b³ C∞(28.0033, b)")
    ax1.scatter(
        b_grid,
        y_grid,
        s=26,
        facecolors="none",
        edgecolors="#d97706",
        linewidths=1.1,
        zorder=4,
        label="f87b5c8 step-0.25 grid (all > 0)",
    )

    neg_troughs = handoff["three_way_and_troughs"]["negative_troughs_at_28_0033"]
    neg_bs = [r["b_trough"] for r in neg_troughs]
    neg_ys = [r["b3_cinf_at_28_0033"] * 1e4 for r in neg_troughs]
    ax1.scatter(
        neg_bs,
        neg_ys,
        s=42,
        color="#dc2626",
        zorder=5,
        label="5 negative troughs (k = 47..51)",
    )

    # Highlight fake min at 289.75 and global true min at 308.6165 vs aliased 308.50
    ax1.annotate(
        "Fake grid min\nb = 289.75\n(+0.477e-4)",
        xy=(289.75, 0.4769),
        xytext=(282.3, 6.2),
        fontsize=8.2,
        color="#92400e",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fffbeb", ec="#d97706", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.0),
    )
    ax1.annotate(
        "Aliased grid pt\nb = 308.50\n(+7.03e-4)",
        xy=(308.50, 7.030),
        xytext=(309.5, 9.4),
        fontsize=8.1,
        color="#92400e",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fffbeb", ec="#d97706", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.0),
    )
    ax1.annotate(
        "True global min (k = 49)\nb* = 308.6165\n(-1.356e-4 < 0)",
        xy=(308.6165, -1.3558),
        xytext=(315.8, -2.58),
        fontsize=8.1,
        fontweight="bold",
        color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fef2f2", ec="#dc2626", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1),
    )

    ax1.set_xlim(281.5, 326.5)
    ax1.set_ylim(-2.95, 13.0)
    ax1.set_xlabel("Impact parameter b = 2ℓM / m")
    ax1.set_ylabel("b³ C∞(28.0033, b)  [× 10^-4]")
    ax1.set_title("A. Step-0.25 Phase Aliasing Hides All 5 Negative Troughs", fontweight="bold")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#cbd5e1")

    # --- Panel B: Required delta(b_k) across troughs k = 28..85 ---
    mp.mp.dps = 35
    ks = list(range(28, 86))
    b_troughs = []
    d_reqs = []
    c1_28 = mp.mpf(28)
    c1_29 = mp.mpf(29)
    for k in ks:
        b = 2 * mp.pi * k + mp.pi / 4
        for _ in range(8):
            A, dA, d2A = c_inf_struve_and_derivs(c1_28, b)
            C29, dC29, d2C29 = c_inf_struve_and_derivs(c1_29, b)
            B, dB, d2B = C29 - A, dC29 - dA, d2C29 - d2A
            b -= (dA * B - A * dB) / (d2A * B - A * d2B)
        A, _, _ = c_inf_struve_and_derivs(c1_28, b)
        C29, _, _ = c_inf_struve_and_derivs(c1_29, b)
        b_troughs.append(float(b))
        d_reqs.append(float(-A / (C29 - A)) * 1e3)

    b_arr = np.array(b_troughs)
    d_arr = np.array(d_reqs)
    above = d_arr > 3.30

    ax2.axhspan(3.30, 3.46, color="#fef2f2", alpha=0.70, zorder=0)
    ax2.axhline(
        3.30,
        color="#dc2626",
        lw=1.35,
        ls="--",
        zorder=2,
        label="HMRV published δ = 3.300e-3 (refuted)",
    )
    ax2.axhline(
        3.3144647,
        color="#15803d",
        lw=1.35,
        ls="-",
        zorder=2,
        label="Exact threshold δ* = 3.314465e-3",
    )
    ax2.plot(b_arr, d_arr, color="#475569", lw=1.1, zorder=3)
    ax2.scatter(
        b_arr[~above],
        d_arr[~above],
        s=24,
        color="#1d4ed8",
        zorder=4,
        label="Troughs passing δ = 3.300e-3",
    )
    ax2.scatter(
        b_arr[above],
        d_arr[above],
        s=46,
        color="#dc2626",
        edgecolors="#7f1d1d",
        linewidths=0.7,
        zorder=5,
        label="Troughs violating δ = 3.300e-3 (k = 47..51)",
    )

    ax2.annotate(
        "Global peak (k = 49, b* = 308.62)\nδ* in (3.31446, 3.31447) × 10^-3\n(rigorous interval enclosure)",
        xy=(308.62, 3.314465),
        xytext=(346.0, 3.356),
        fontsize=8.1,
        fontweight="bold",
        color="#14532d",
        bbox=dict(boxstyle="round,pad=0.26", fc="#f0fdf4", ec="#15803d", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.1),
    )

    info_box = (
        "Finite-spin witnesses (c1 = 28.0033):\n"
        "• Even ℓ=50,000 (m=324 M): m^4 Λ1[Ig1] = -1.375e-12 < 0\n"
        "• Odd  ℓ=50,001 (m=324 M): m^4 Λ1[Ig2] = -1.415e-12 < 0\n"
        "Certified positive rung 2 (c1 = 28.01): C∞ > 0 for all b ≥ 0"
    )
    ax2.text(
        0.50,
        0.04,
        info_box,
        transform=ax2.transAxes,
        ha="center",
        fontsize=7.6,
        color="#0f172a",
        verticalalignment="bottom",
        bbox=dict(boxstyle="round,pad=0.32", fc="#f8fafc", ec="#64748b", lw=0.8),
    )

    ax2.set_xlim(175.0, 535.0)
    ax2.set_ylim(2.68, 3.46)
    ax2.set_xlabel("Trough location b_k ≈ 2πk + π/4")
    ax2.set_ylabel("Required δ = c1 - 28 for C∞ ≥ 0  [× 10^-3]")
    ax2.set_title("B. Exact Trough Positivity Threshold δ*(b_k)", fontweight="bold")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.80), fontsize=7.9, frameon=True, framealpha=0.94, edgecolor="#cbd5e1")

    fig.tight_layout(pad=1.3)
    png_path = FIG_DIR / "hmrv_cinf_aliasing_and_threshold.png"
    pdf_path = FIG_DIR / "hmrv_cinf_aliasing_and_threshold.pdf"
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
    info = generate_figures()
    print("Generated figures:", info)
