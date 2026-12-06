"""Generate Arial-only 300-dpi PNG + PDF figures for wave25_XA1_link1_verifier.

Strict compliance with Erratum C:
- Arial font only (verified via pdffonts: ArialMT / Arial-BoldMT only)
- 300 dpi PNG + PDF
- Zero '$' mathtext; plain-text tick formatters on log axes
"""
from __future__ import annotations

from fractions import Fraction as Fr
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import verify_p4_bernstein as P4

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def _plain_pow10(val, _pos):
    if val <= 0:
        return "0"
    exp = int(round(np.log10(val)))
    if abs(val - 10.0 ** exp) < 1e-12 * val:
        return f"1e{exp}"
    return f"{val:.2g}"


def make_figures():
    fig_dir = HERE / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    p35 = json.loads((HERE / "p3_p5_results.json").read_text())
    p4 = json.loads((HERE / "p4_results.json").read_text())
    fd = json.loads((HERE / "finite_angle_dirac_results.json").read_text())

    # ------------------------------------------------------------------
    # Figure 1: Bernstein G1 certification & G0d Bessel asymptotics
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=300)

    # Panel A: Exact Fraction evaluation of Ig1(l=118, x) * 1e6 near x=13/512 (avoids float64 cancellation!)
    xs_frac = [Fr(k, 2000) for k in range(30, 81)]  # x in [0.015, 0.040]
    xs_f = [float(x) for x in xs_frac]
    for c1_str, ell, color, lbl, ls in (
        ("28.0033", 118, "#2166ac", "Ig1 (c1=28.0033, l=118 exact > 0)", "-"),
        ("28.1", 118, "#1b7837", "Ig1 (c1=28.1, l=118 exact > 0)", "-"),
        ("27.5", 118, "#b2182b", "Ig1 (c1=27.5, l=118 neg. ctrl)", "--"),
    ):
        c1 = Fr(c1_str)
        mu = P4.phi_moments(c1, ell + 1)
        g = P4.ig1_kernel_poly(ell)
        poly = [gk * mu[k] for k, gk in enumerate(g)]
        ys = []
        for xv in xs_frac:
            acc = Fr(0)
            for coef in reversed(poly):
                acc = acc * xv + coef
            ys.append(float(acc) * 1e6)
        ax1.plot(xs_f, ys, color=color, linestyle=ls, linewidth=1.8, label=lbl)

    ax1.axhline(0.0, color="#333333", linewidth=0.9, linestyle=":")
    ax1.scatter([13.0 / 512.0], [p4["negative_controls"]["27.5"]["explicit_witness_value"] * 1e6],
                color="#b2182b", zorder=5, s=40, label="Witness x=13/512 (-0.145e-6)")
    ax1.set_title("Exact Ig1(l=118) vs c1=27.5 Dip", fontsize=11, fontweight="bold")
    ax1.set_xlabel("x = M^2 / m^2", fontsize=10)
    ax1.set_ylabel("m^4 Lambda1[Ig1](118, x) x 1e6", fontsize=10)
    ax1.legend(frameon=True, fontsize=8, loc="upper right")
    ax1.grid(True, alpha=0.25)

    # Panel B: G0d Mellin vs p=1 oscillatory b^(-9/2) residual
    qc = p35["P3_g0d_and_ir_shift"]["quadrature_checks_c1_28_0033"]
    bs = [row["b"] for row in qc]
    res_mell = [abs(row["residual_mellin_only"]) for row in qc]
    res_osc = [abs(row["residual_with_b9_2"]) for row in qc]
    ax2.loglog(bs, res_mell, "o-", color="#d95f02", linewidth=1.8, markersize=5, label="Residual: p=0 Mellin only")
    ax2.loglog(bs, res_osc, "s-", color="#1b9e77", linewidth=1.8, markersize=5, label="Residual: Mellin + b^(-9/2) osc.")
    ax2.set_xticks(bs)
    ax2.set_xticklabels([str(b) for b in bs])
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_pow10))
    ax2.set_title("G0d J0 Transform Asymptotic Error", fontsize=11, fontweight="bold")
    ax2.set_xlabel("Impact parameter b", fontsize=10)
    ax2.set_ylabel("Absolute Quadrature Residual", fontsize=10)
    ax2.legend(frameon=True, fontsize=8, loc="upper right")
    ax2.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    p1_png = fig_dir / "xa1_bernstein_and_mellin.png"
    p1_pdf = fig_dir / "xa1_bernstein_and_mellin.pdf"
    fig.savefig(p1_png, dpi=300)
    fig.savefig(p1_pdf)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: 48-pt Finite-Angle Dirac Precision & EH Factor-16 Scale
    # ------------------------------------------------------------------
    fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=300)

    # Panel A: Finite-angle Dirac stress-tensor large-angle comparison
    sl = fd["samples_large_angle"]
    labels = ["hf+ hg+", "hf+ hg-", "hf- hg+", "hf- hg-"]
    keys0 = ["hf+hg+:th1.7:ph0.0", "hf+hg-:th1.7:ph0.0", "hf-hg+:th1.7:ph0.0", "hf-hg-:th1.7:ph0.0"]
    keys2 = ["hf+hg+:th1.7:ph2.3", "hf+hg-:th1.7:ph2.3", "hf-hg+:th1.7:ph2.3", "hf-hg-:th1.7:ph2.3"]
    errs0 = [max(abs(sl[k]["spinor_gauge_complex_ratio"][0] - 1.0) + abs(sl[k]["spinor_gauge_complex_ratio"][1]), 1e-53) for k in keys0]
    errs2 = [max(abs(sl[k]["spinor_gauge_complex_ratio"][0] - 1.0) + abs(sl[k]["spinor_gauge_complex_ratio"][1]), 1e-53) for k in keys2]
    x_pos = np.arange(len(labels))
    w = 0.35
    ax3.bar(x_pos - w / 2, errs0, width=w, color="#2166ac", label="theta=1.7, phi=0.0")
    ax3.bar(x_pos + w / 2, errs2, width=w, color="#762a83", label="theta=1.7, phi=2.3 (aligned)")
    ax3.set_yscale("log")
    ax3.set_ylim(1e-54, 1e-48)
    ax3.yaxis.set_major_formatter(FuncFormatter(_plain_pow10))
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels(labels, fontsize=9)
    ax3.set_title("Dirac Stress-Tensor Match (theta = 1.7)", fontsize=11, fontweight="bold")
    ax3.set_ylabel("|Ratio - 1| (50-digit mpmath)", fontsize=10)
    ax3.legend(frameon=True, fontsize=8, loc="upper right")
    ax3.grid(True, axis="y", alpha=0.25)

    # Panel B: HMRV Table 3 (M = m) vs Eqs. (3.60)-(3.61) (M = 2m)
    cats = ["QED g2", "QED |f2|", "sQED g2", "sQED f2"]
    vals_m = [11 / 45, 1 / 15, 2 / 45, 1 / 30]
    vals_2m = [176 / 45, 16 / 15, 32 / 45, 8 / 15]
    xp = np.arange(len(cats))
    ax4.bar(xp - w / 2, vals_m, width=w, color="#1b7837", label="Table 3 (M = m_e)")
    ax4.bar(xp + w / 2, vals_2m, width=w, color="#d95f02", label="Eqs. 3.60-3.61 (M = 2 m_e)")
    ax4.set_yscale("log")
    ax4.yaxis.set_major_formatter(FuncFormatter(_plain_pow10))
    ax4.set_xticks(xp)
    ax4.set_xticklabels(cats, fontsize=9)
    ax4.set_title("HMRV Unit Ratio (2 m_e / m_e)^4 = 16", fontsize=11, fontweight="bold")
    ax4.set_ylabel("Dimensionless Coeff (coeff * M^4 / alpha^2)", fontsize=9)
    ax4.legend(frameon=True, fontsize=8, loc="upper right")
    ax4.grid(True, axis="y", alpha=0.25)

    fig2.tight_layout()
    p2_png = fig_dir / "xa1_dirac_and_eh_units.png"
    p2_pdf = fig_dir / "xa1_dirac_and_eh_units.pdf"
    fig2.savefig(p2_png, dpi=300)
    fig2.savefig(p2_pdf)
    plt.close(fig2)
    return [str(p1_png), str(p1_pdf), str(p2_png), str(p2_pdf)]


if __name__ == "__main__":
    paths = make_figures()
    print("Generated figures:", paths)
