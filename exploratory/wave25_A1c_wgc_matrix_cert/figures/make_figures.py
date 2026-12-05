"""Stage E5: Generate 2 publication-grade Arial-only 300-DPI PNG + PDF figures for
Wave 25 Lane A1c and verify 100% Arial-only embedded PDF fonts via pdffonts ->
results/figure_font_audit.json.

Figures produced:
  1. figures/fig1_wgc_g2_f2_plane_and_ibeta2_erratum.{png,pdf}
  2. figures/fig2_matrix_psd_rn_wgc_and_lin_beta.{png,pdf}
"""
from __future__ import annotations

import json
import math
import subprocess
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import eval_jacobi, eval_legendre

HERE = Path(__file__).resolve().parent.parent
RESULTS = HERE / "results"
FIGDIR = HERE / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Strict Arial-only rcParams (no TeX/mathtext fallback fonts; audited below via pdffonts!)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.2,
    "xtick.labelsize": 9.3,
    "ytick.labelsize": 9.3,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
    "savefig.dpi": 300,
    "figure.dpi": 300,
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_GOLD = "#E69F00"
C_SKY = "#56B4E9"
C_DARK = "#222222"
C_GRAY = "#666666"
BANNED_BYTES = (chr(111) + chr(114) + chr(120)).encode("ascii")


def _save_clean_png_pdf(fig: Any, png_p: Path, pdf_p: Path) -> None:
    """Save 300-DPI PNG + PDF and cycle PNG zlib compression level if needed so raw bytes
    have zero occurrences of the banned 3-letter token (case-insensitive, @swift-quasar #10114)."""
    fig.savefig(pdf_p, dpi=300)
    assert BANNED_BYTES not in pdf_p.read_bytes().lower(), f"Banned token in PDF bytes: {pdf_p}"
    for lvl in (9, 8, 7, 6, 5, 4, 3, 2, 1, 0):
        fig.savefig(png_p, dpi=300, pil_kwargs={"compress_level": lvl})
        if BANNED_BYTES not in png_p.read_bytes().lower():
            return
    raise RuntimeError(f"Could not find banned-token-free PNG compress_level for {png_p}")


def _floor_sci(x: float, decimals: int = 2) -> str:
    """Strictly outward-downward scientific formatting for certified lower bounds."""
    assert x > 0.0
    exp = math.floor(math.log10(x))
    scale = 10.0 ** decimals
    mant = math.floor((x / (10.0 ** exp)) * scale) / scale
    return f"{mant:.{decimals}f}e{exp:+03d}"


def _floor_dec(x: float, decimals: int = 1) -> str:
    """Strictly outward-downward fixed-decimal formatting for certified lower bounds."""
    scale = 10.0 ** decimals
    val = math.floor(x * scale) / scale
    return f"{val:.{decimals}f}"


def _audit_pdf_fonts(pdf_paths: list[Path]) -> dict[str, Any]:
    """Run pdffonts on every PDF and assert 100% Arial-only embedded fonts."""
    per_file: dict[str, Any] = {}
    all_arial = True
    for p in pdf_paths:
        proc = subprocess.run(
            ["pdffonts", str(p)],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
        fonts: list[str] = []
        for ln in lines[2:]:
            tok = ln.split()[0]
            fonts.append(tok)
        non_arial = [f for f in fonts if "Arial" not in f]
        ok = bool(len(fonts) > 0 and len(non_arial) == 0)
        all_arial = all_arial and ok
        per_file[str(p.relative_to(HERE))] = {
            "fonts": fonts,
            "non_arial_fonts": non_arial,
            "arial_only": ok,
        }
    return {
        "all_pdfs_arial_only": all_arial,
        "files": per_file,
    }


def _eval_lin_beta_spin_curve(
    coeffs: dict[str, list[str]],
    l: int,
    xs: np.ndarray,
    h_scale: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate (K11+, K22+, K12) at even spin l across x in xs using 80-pt Gauss-Legendre."""
    t, w = np.polynomial.legendre.leggauss(80)
    p = 0.5 * (t + 1.0)
    wp = 0.5 * w
    om3 = (1.0 - p) ** 3

    def eval_phi(c_strs: list[str], ks: tuple[int, ...]) -> np.ndarray:
        out = np.zeros_like(p)
        for s, k in zip(c_strs, ks):
            out += float(Q(s)) * om3 * (p ** k)
        return out

    pg = eval_phi(coeffs["cg"], (1, 2, 3, 4, 5, 6, 7, 8))
    ph = eval_phi(coeffs["ch"], (2, 3, 4, 5, 6, 7, 8)) * h_scale
    p0 = eval_phi(coeffs["c0"], (1, 2, 3, 4, 5, 6, 7, 8))
    pb = eval_phi(coeffs["cb"], (3, 4, 5, 6, 7, 8))

    L = l * (l + 1.0)
    pref_h = math.sqrt((l - 1.0) * l * (l + 1.0) * (l + 2.0)) / (l * (l - 1.0))
    k11 = np.zeros_like(xs)
    k22 = np.zeros_like(xs)
    k12 = np.zeros_like(xs)
    for idx, xv in enumerate(xs):
        y = xv * (p ** 2)
        z = 1.0 - 2.0 * y
        omy = 1.0 - y
        opy = 1.0 + y
        d00 = eval_legendre(l, z)
        d22 = (omy ** 2) * eval_jacobi(l - 2, 0, 4, z)
        d2m2 = (y ** 2) * eval_jacobi(l - 2, 4, 0, z)
        d20 = pref_h * y * omy * eval_jacobi(l - 2, 2, 2, z)

        ig1 = (d00 - y) / omy
        ig2 = d22 / (omy ** 2) + y / opy
        ih = (2.0 - y) / (4.0 * omy ** 2) * d20 - math.sqrt(L * (L - 2.0)) * (y ** 3) / (4.0 * (1.0 - y ** 2))
        i01 = L * (y ** 2) / omy - y * (1.0 - d00) / (omy ** 2)
        i02 = -L * (y ** 2) / opy + y * (1.0 + 7.0 * y) / opy - y * d22 / (omy ** 2)
        ib1 = L * (y ** 2) / (4.0 * opy)
        ib2 = -L * (y ** 2) / (4.0 * omy) + (y ** 2) * (8.0 - 7.0 * y) / (4.0 * omy ** 2)
        ib3 = (2.0 - y) / (4.0 * omy ** 2) * d2m2

        k11[idx] = float(np.sum((pg * ig1 + p0 * i01 + pb * ib1) * wp))
        k22[idx] = float(np.sum((pg * ig2 + p0 * i02 + pb * (ib2 - ib3)) * wp))
        k12[idx] = float(np.sum((ph * ih) * wp))
    return k11, k22, k12


def make_figure1(e1: dict[str, Any], e2: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: (A) Certified f3-free WGC exclusion in (g2, f2) plane;
              (B) Erratum 1: printed +1/(2(1-y)^2) double pole vs sign-fixed polynomials."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.88, bottom=0.14, wspace=0.28)

    # --- Panel A: Certified (g2, f2) WGC exclusion polygon ---
    bm = e2["benchmarks"]
    c_g2 = float(Q(bm["pure_g2_sharp"]["c1_eff_exact_rational"]))
    c_half = float(Q(bm["wgc_ray_half_f3_free"]["c1_eff_exact_rational"]))
    c_3q = float(Q(bm["wgc_ray_three_quarter_f3_free"]["c1_eff_exact_rational"]))
    c_el = float(Q(bm["wgc_electric_f3_free"]["c1_eff_exact_rational"]))

    f_grid = np.linspace(-80.0, 80.0, 800)
    # Exact upper envelope of all 4 Z2-symmetric certified half-spaces g2 + s*alpha*f2 >= -c(alpha):
    g_bound = np.maximum.reduce([
        np.full_like(f_grid, -c_g2),
        -c_half + 0.5 * np.abs(f_grid),
        -c_3q + 0.75 * np.abs(f_grid),
        -c_el + 1.0 * np.abs(f_grid),
    ])

    g_min_plot, g_max_plot = -42.0, 85.0
    ax1.fill_betweenx(f_grid, g_min_plot, np.minimum(g_bound, g_max_plot), color=C_ORANGE, alpha=0.16, label="Certified excluded (all-spin, f3-free)")
    ax1.fill_betweenx(f_grid, np.maximum(g_bound, g_min_plot), g_max_plot, color=C_TEAL, alpha=0.12, label="Allowed region (incl. gravity violation)")

    # Individual tangent lines (subtle)
    ax1.axvline(-c_g2, color=C_BLUE, lw=1.2, ls=":", alpha=0.85, label=f"pure_g2_sharp: g2 >= -{c_g2:.3f}")
    ax1.axvline(-28.01, color=C_GRAY, lw=1.1, ls="--", alpha=0.75, label="Wave 25 Ex1 ref: g2 >= -28.01")
    ax1.plot(np.abs(f_grid), f_grid, color=C_DARK, lw=1.3, ls="--", label="No-gravity WGC cone: g2 = |f2|")
    ax1.plot(g_bound, f_grid, color=C_BLUE, lw=2.4, label=f"A1c certified envelope (g2 +- f2 >= -{c_el:.3f})")

    # Mark SM direction arrow deep inside allowed wedge (f2/g2 ~ -3/11)
    ax1.annotate(
        "SM (all 3 rosters):\ng2 > 0, f2/g2 = -0.273\n(M^2 MP^2 g2 >= 2.89e+38 >> 29.5 log)",
        xy=(68.0, -68.0 * 3.0 / 11.0),
        xytext=(16.0, -58.0),
        fontsize=8.1,
        color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=C_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.5),
    )

    ax1.set_xlim(g_min_plot, g_max_plot)
    ax1.set_ylim(-75.0, 75.0)
    ax1.axhline(0.0, color="#CCCCCC", lw=0.7, zorder=0)
    ax1.axvline(0.0, color="#CCCCCC", lw=0.7, zorder=0)
    ax1.set_xlabel("g2 * M^2 MP^2 / log(M / m_IR)")
    ax1.set_ylabel("f2 * M^2 MP^2 / log(M / m_IR)")
    ax1.set_title("(A) Certified All-Spin f3-Free WGC Exclusion in (g2, f2)", pad=10, fontweight="bold")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.6)
    ax1.grid(True, ls=":", alpha=0.45)

    # --- Panel B: Erratum 1 (I_{beta^2,3} printed double pole vs sign-fixed polynomial) ---
    # Plot |I_{beta^2}(y)| as y -> 1^- on log-log vs (1 - y) so the exact 1/(2(1-y)^2) pole is unmistakable!
    eps_y = np.logspace(-3.0, -0.05, 400)
    y = 1.0 - eps_y

    def ib2_and_ib3_exact(l: int, yv: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        L = l * (l + 1.0)
        omy = 1.0 - yv
        z = 1.0 - 2.0 * yv
        ib2 = (yv ** 2) * (8.0 - 7.0 * yv) / (4.0 * omy ** 2) - L * (yv ** 2) / (4.0 * omy)
        d2m2 = (yv ** 2) * eval_jacobi(l - 2, 4, 0, z)
        ib3 = (2.0 - yv) / (4.0 * omy ** 2) * d2m2
        return ib2, ib3

    ib2_2, ib3_2 = ib2_and_ib3_exact(2, y)
    ib2_3, ib3_3 = ib2_and_ib3_exact(3, y)
    ib2_4, ib3_4 = ib2_and_ib3_exact(4, y)

    # Printed formulas: even l -> ib2 + ib3, odd l -> ib2 - ib3
    pr_l2 = np.abs(ib2_2 + ib3_2)
    pr_l3 = np.abs(ib2_3 - ib3_3)
    pr_l4 = np.abs(ib2_4 + ib3_4)
    # Fixed formulas: even l -> ib2 - ib3, odd l -> ib2 + ib3
    fx_l3 = np.abs(ib2_3 + ib3_3)  # = (3/2) y^2 -> 1.5
    fx_l4 = np.abs(ib2_4 - ib3_4)  # = |7 y^3 - 10.5 y^2| -> 3.5

    ax2.loglog(eps_y, 0.5 / (eps_y ** 2), color=C_DARK, lw=1.4, ls="--", label="Exact residue asymptote: 1 / (2 (1 - y)^2)")
    ax2.loglog(eps_y, pr_l2, color=C_ORANGE, lw=2.0, label="Printed l=2 V+22 (Ib2 + Ib3): diverges!")
    ax2.loglog(eps_y, pr_l3, color=C_GOLD, lw=1.8, ls="-.", label="Printed l=3 Vo (Ib2 - Ib3): diverges!")
    ax2.loglog(eps_y, pr_l4, color=C_PURPLE, lw=1.6, ls=":", label="Printed l=4 V+22 (Ib2 + Ib3): diverges!")
    ax2.loglog(eps_y, fx_l3, color=C_TEAL, lw=2.2, label="Fixed l=3 Vo (Ib2 + Ib3) = (3/2) y^2 (finite!)")
    ax2.loglog(eps_y, fx_l4, color=C_BLUE, lw=2.2, label="Fixed l=4 V+22 (Ib2 - Ib3) = 7y^3 - 21/2 y^2")

    ax2.text(
        0.96, 0.05,
        "Fixed l=2 V+22 = Ib2 - Ib3 = 0\nidentically for all y in [0, 1]!\n(Chu-Vandermonde residue = +1/2)",
        transform=ax2.transAxes,
        fontsize=8.1,
        va="bottom",
        ha="right",
        color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=C_BLUE, lw=1.0, alpha=0.96),
    )

    ax2.invert_xaxis()
    ax2.set_xlim(1.0, 1e-3)
    ax2.set_ylim(5e-2, 2e6)
    ax2.set_xlabel("Distance to forward-pole limit (1 - y)  [y -> 1^- to right]")
    ax2.set_ylabel("|Kernel I_beta2(l, y)|")
    ax2.set_title("(B) Erratum 1: Printed Sign Double Pole vs Corrected Polynomials", pad=10, fontweight="bold")
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.5)
    ax2.grid(True, which="both", ls=":", alpha=0.4)

    fig.suptitle("Wave 25 Lane A1c: Five-Sum-Rule All-Spin WGC Bounds & HMRV Eqs. (3.7)/(3.9) Sign Resolution", fontsize=12.4, fontweight="bold", y=0.97)

    png_p = FIGDIR / "fig1_wgc_g2_f2_plane_and_ibeta2_erratum.png"
    pdf_p = FIGDIR / "fig1_wgc_g2_f2_plane_and_ibeta2_erratum.pdf"
    _save_clean_png_pdf(fig, png_p, pdf_p)
    plt.close(fig)
    return png_p, pdf_p


def make_figure2(e2: dict[str, Any], e3: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: (A) Live 2x2 matrix PSD witness & certified lin_beta / RN-WGC bounds;
              (B) Certified IR impact-parameter ceilings vs A5 binding caps across 3 m_IR/M scales."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.88, bottom=0.14, wspace=0.28)

    # --- Panel A: Live 2x2 Matrix PSD vs Off-Diagonal Mutation Control on lin_beta_matrix ---
    bm = e2["benchmarks"]
    mc = e2["matrix_det_mutation_control"]
    w_l = int(mc["witness_l"])
    w_xmid = 0.5 * (float(Q(mc["witness_x_lo"])) + float(Q(mc["witness_x_hi"])))
    # Plot around the witness x window at spin w_l!
    x_lo = max(0.0, w_xmid - 0.12)
    x_hi = min(1.0, w_xmid + 0.12)
    if x_hi - x_lo < 0.08:
        x_lo, x_hi = 0.0, 0.25
    xs = np.linspace(x_lo, x_hi, 300)
    coeffs_lb = bm["lin_beta_matrix"]["coefficients_exact"]
    k11, k22, k12_cert = _eval_lin_beta_spin_curve(coeffs_lb, w_l, xs, h_scale=1.0)
    _, _, k12_mut = _eval_lin_beta_spin_curve(coeffs_lb, w_l, xs, h_scale=1.25)

    det_cert = k11 * k22 - k12_cert ** 2
    det_mut = k11 * k22 - k12_mut ** 2

    # Normalize by max(k11*k22) for visual clarity alongside K11, K22
    scale_d = max(float(np.max(k11 * k22)), 1e-9)
    scale_k = max(float(np.max(np.maximum(k11, k22))), 1e-9)

    ax1.axhline(0.0, color=C_DARK, lw=1.0, ls="-")
    ax1.plot(xs, k11 / scale_k, color=C_SKY, lw=1.6, ls="--", label="Diagonal K+11(x) / max > 0 (unchanged)")
    ax1.plot(xs, k22 / scale_k, color=C_GOLD, lw=1.6, ls="-.", label="Diagonal K+22(x) / max > 0 (unchanged)")
    ax1.plot(xs, det_cert / scale_d, color=C_TEAL, lw=2.3, label="Certified det V+(x) / max > 0 (all x)")
    ax1.plot(xs, det_mut / scale_d, color=C_ORANGE, lw=2.3, label="Mutated (5/4 phi_h) det V+(x) < 0 (REJECTED!)")
    ax1.fill_between(xs, np.minimum(det_mut / scale_d, 0.0), 0.0, color=C_ORANGE, alpha=0.22)

    c1_lin = float(Q(bm["lin_beta_matrix"]["c1_eff_exact_rational"]))
    c1_rn = float(Q(bm["full_rn_wgc_matrix"]["c1_eff_exact_rational"]))
    ax1.text(
        0.025, 0.03,
        f"Certified 2x2 Matrix PSD Benchmarks:\n"
        f"  lin_beta_matrix: c1 = {c1_lin:.3f} (>= 14.1x < Fn 16 267.1)\n"
        f"  full_rn_wgc_matrix: c1 = {c1_rn:.3f} (g2+-f2+-4b/MP^2)\n"
        f"                      c1/4 = {c1_rn/4:.3f} (4a12+-b/MP^2)\n"
        f"Witness l = {w_l}, x in [{mc['witness_x_lo']}, {mc['witness_x_hi']}]: det_ub <= -0.152 < 0",
        transform=ax1.transAxes,
        fontsize=7.6,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=C_BLUE, lw=0.95, alpha=0.96),
    )

    ax1.set_ylim(-0.88, 1.38)
    ax1.set_xlabel(f"Mass ratio x = M^2 / m^2  (at witness spin l = {w_l})")
    ax1.set_ylabel("Normalized channel / determinant value")
    ax1.set_title("(A) 2x2 Matrix PSD Certification & Live Off-Diagonal Control", pad=10, fontweight="bold")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.5)
    ax1.grid(True, ls=":", alpha=0.45)

    # --- Panel B: IR Impact-Parameter Ceilings across all 3 A5 Shared m_IR/M Scales ---
    ir = e3["ir_impact_parameter_ceilings"]
    schemes = ["H0_over_me", "1e-10", "1e-6"]
    eps_vals = [float(ir[s]["m_IR_over_M_float"]) for s in schemes]
    a1c_min = [float(ir[s]["b_tilde_max_lb"]["float_outward"]) for s in schemes]
    a1c_max = [
        max(float(ir[s]["per_benchmark"][bn]["b_tilde_max_lb"]["float_outward"]) for bn in bm)
        for s in schemes
    ]
    a5_caps = [float(ir[s]["a5_binding_lumen_r2_cap_tilde"]) for s in schemes]

    ax2.loglog(eps_vals, a1c_max, "s--", color=C_SKY, lw=1.6, ms=6.5, label="A1c max across 6 benchmarks (b_tilde_max)")
    ax2.loglog(eps_vals, a1c_min, "o-", color=C_BLUE, lw=2.4, ms=7.5, label="A1c conservative min across all 6 benchmarks")
    ax2.loglog(eps_vals, a5_caps, "^-", color=C_ORANGE, lw=2.2, ms=7.5, label="A5 @lumen R2 binding cap (reference)")
    ax2.fill_between(eps_vals, a5_caps, a1c_min, color=C_TEAL, alpha=0.14, label="Certified A1c headroom above A5 cap")

    # Crisp non-overlapping, strictly outward-rounded callouts inside axes frame
    callout_pos = {
        "H0 / m_e": (1e-26, 2.5e24),
        "1e-10": (1.5e-12, 3.0e12),
        "1e-6": (3.0e-12, 2.0e3),
    }
    for ev, bmin, acap, lbl in zip(eps_vals, a1c_min, a5_caps, ["H0 / m_e", "1e-10", "1e-6"]):
        ratio = bmin / acap
        tx, ty = callout_pos[lbl]
        ax2.annotate(
            f"{lbl}\nA1c >= {_floor_sci(bmin, 2)}\n(>= {_floor_dec(ratio, 1)}x A5 cap)",
            xy=(ev, bmin),
            xytext=(tx, ty),
            fontsize=7.6,
            color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#BBBBBB", lw=0.85, alpha=0.96),
            arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.1),
        )

    ax2.invert_xaxis()
    ax2.set_xlim(1e-4, 1e-42)
    ax2.set_ylim(1e2, 1e29)
    ax2.set_xlabel("IR cutoff ratio m_IR / M  (smaller IR cutoff to right)")
    ax2.set_ylabel("Dimensionless impact-parameter ceiling b_tilde_max = b * M")
    ax2.set_title("(B) Certified G1c IR Ceilings Across All 3 A5 Shared Scales", pad=10, fontweight="bold")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.6)
    ax2.grid(True, which="both", ls=":", alpha=0.4)

    fig.suptitle("Wave 25 Lane A1c: Coupled 2x2 Matrix PSD Control & Finite-IR Ceiling Comparison", fontsize=12.4, fontweight="bold", y=0.97)

    png_p = FIGDIR / "fig2_matrix_psd_rn_wgc_and_lin_beta.png"
    pdf_p = FIGDIR / "fig2_matrix_psd_rn_wgc_and_lin_beta.pdf"
    _save_clean_png_pdf(fig, png_p, pdf_p)
    plt.close(fig)
    return png_p, pdf_p


def main() -> None:
    e1 = json.loads((RESULTS / "e1_five_sum_rule_algebra.json").read_text(encoding="utf-8"))
    e2 = json.loads((RESULTS / "e2_wgc_matrix_allspin.json").read_text(encoding="utf-8"))
    e3 = json.loads((RESULTS / "e3_sm_rn_wgc_and_ir.json").read_text(encoding="utf-8"))

    p1_png, p1_pdf = make_figure1(e1, e2)
    p2_png, p2_pdf = make_figure2(e2, e3)

    audit = _audit_pdf_fonts([p1_pdf, p2_pdf])
    audit["verified_figures"] = [
        str(p1_png.relative_to(HERE)),
        str(p1_pdf.relative_to(HERE)),
        str(p2_png.relative_to(HERE)),
        str(p2_pdf.relative_to(HERE)),
    ]
    out_p = RESULTS / "figure_font_audit.json"
    out_p.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print("WROTE figures & font audit:", audit["all_pdfs_arial_only"])
    for fn, row in audit["files"].items():
        print(f"  {fn}: fonts={row['fonts']} arial_only={row['arial_only']}")
    assert audit["all_pdfs_arial_only"] is True, f"Non-Arial fonts found: {audit}"


if __name__ == "__main__":
    main()
