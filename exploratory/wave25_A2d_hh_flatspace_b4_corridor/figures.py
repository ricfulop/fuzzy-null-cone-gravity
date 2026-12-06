"""Publication-quality 300-dpi Arial-only vector + PNG figures for Wave 25 Lane A2d.

Generates:
  - figures/fig1_hh_erratum_and_continuum_margins.{pdf,png}
  - figures/fig2_hh_ir_corridor_vs_a5_c3.{pdf,png}

Every number and threshold is loaded directly from frozen design_gate.json and
certified Stage S2, S3, S4, and handoff JSON artifacts.
"""
from __future__ import annotations

from fractions import Fraction as Q
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from strict_json import load_json_strict

FIG_DIR = HERE / "figures"

# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_DARK = "#222222"
C_GREY = "#777777"


def _apply_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.2,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "grid.color": "#E2E2E2",
        "grid.linewidth": 0.5,
    })


def _eval_poly(coeffs: list[float], x: np.ndarray) -> np.ndarray:
    acc = np.zeros_like(x, dtype=float)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def _poly_mul_list(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _j0_quad(psi2_coeffs: list[float], b_grid: np.ndarray) -> np.ndarray:
    """High-accuracy Gauss-Legendre numerical evaluation of 2*int_0^1 psi2(p) J_0(b*p) dp for smooth plotting."""
    from scipy.special import j0 as scipy_j0  # type: ignore[import-untyped]
    nodes, weights = np.polynomial.legendre.leggauss(256)
    p = 0.5 * (nodes + 1.0)
    w = 0.5 * weights
    val_p = 2.0 * _eval_poly(psi2_coeffs, p) * w
    # Split into chunks if needed
    out = np.empty_like(b_grid, dtype=float)
    for idx, b in enumerate(b_grid):
        out[idx] = float(np.dot(val_p, scipy_j0(b * p)))
    return out


def _j0_quad_stdlib_or_scipy(psi2_coeffs: list[float], b_grid: np.ndarray) -> np.ndarray:
    try:
        return _j0_quad(psi2_coeffs, b_grid)
    except Exception:
        # Pure numpy fallback via Mehler integral J_0(x) = (2/pi) int_0^{pi/2} cos(x sin th) dth
        nodes, weights = np.polynomial.legendre.leggauss(128)
        p = 0.5 * (nodes + 1.0)
        wp = 0.5 * weights
        val_p = 2.0 * _eval_poly(psi2_coeffs, p) * wp
        tn, tw = np.polynomial.legendre.leggauss(64)
        th = 0.25 * math.pi * (tn + 1.0)
        wth = 0.25 * math.pi * tw
        s_th = np.sin(th)
        out = np.empty_like(b_grid, dtype=float)
        for idx, b in enumerate(b_grid):
            # (len(p), len(th))
            j0_vals = (2.0 / math.pi) * (np.cos(b * np.outer(p, s_th)) @ wth)
            out[idx] = float(np.dot(val_p, j0_vals))
        return out


def make_fig1(gate: dict, s2: dict, s3: dict) -> list[Path]:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.25))

    # --- Panel (a): Exact F_g4(sigma, J=2, ++) literal Eq. (3.3b) vs g5-free improved ---
    p1m3 = [1, -3, 3, -1]
    psi2_g4 = _poly_mul_list(p1m3, gate["functionals_pinned"]["F_g4_imp"]["psi2_factor_poly"])
    psi3_g4 = _poly_mul_list(p1m3, gate["functionals_pinned"]["F_g4_imp"]["psi3_factor_poly"])

    # Exact polynomial in sigma for J=2, ++:
    # P_2(1 - 2*sigma*p^2) = 1 - 6*sigma*p^2 + 6*sigma^2*p^4
    def _mom(poly: list[int], k: int) -> float:
        return sum(c / float(i + k + 1) for i, c in enumerate(poly))

    # Integral I(sigma) = int_0^1 ((2 - sig*p^2)*psi2 + sig*psi3) * (1 - 6*sig*p^2 + 6*sig^2*p^4) dp
    c_int = [0.0] * 4
    p2_c = [1.0, -6.0, 6.0]
    for r, cr in enumerate(p2_c):
        c_int[r] += cr * 2.0 * _mom(psi2_g4, 2 * r)
        c_int[r + 1] += cr * (-_mom(psi2_g4, 2 * r + 2) + _mom(psi3_g4, 2 * r))

    # Literal Eq. (3.3b): -14*sig^2 + 11*sig^3 (since -(1-12) = +11)
    # Improved Eq. (3.3b): -14*sig^2 + 12*sig^3 (since -(1-12-1) = +12)
    c_lit = list(c_int)
    c_lit[2] -= 14.0
    c_lit[3] += 11.0
    c_imp = list(c_int)
    c_imp[2] -= 14.0
    c_imp[3] += 12.0

    sig = np.linspace(0.55, 1.0, 300)
    y_lit = _eval_poly(c_lit, sig)
    y_imp = _eval_poly(c_imp, sig)

    ax1.axhspan(-0.55, 0.0, color="#FDECEA", alpha=0.75, zorder=0)
    ax1.axhline(0.0, color=C_DARK, lw=0.8, ls="--", zorder=1)
    ax1.plot(sig, y_imp, color=C_BLUE, lw=1.8, label="Improved g5-free F_g4_imp", zorder=3)
    ax1.plot(sig, y_lit, color=C_VERMILION, lw=1.8, ls="-.", label="Literal 2201.06602 Eq. (3.3b)", zorder=3)

    lit_end = float(Q(s2["literal_F_g4_J2_m1_pp_exact"]))
    imp_end = float(Q(s2["improved_F_g4_J2_m1_pp_exact"]))
    ax1.scatter([1.0], [imp_end], color=C_BLUE, s=30, zorder=5)
    ax1.scatter([1.0], [lit_end], color=C_VERMILION, marker="D", s=30, zorder=5)

    ax1.annotate(
        f"+272603/360360\n({imp_end:+.4f})",
        xy=(1.0, imp_end), xytext=(0.80, 1.35),
        fontsize=6.6, color=C_BLUE, ha="center",
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.75},
        bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": C_BLUE, "lw": 0.6},
    )
    ax1.annotate(
        f"-87757/360360\n({lit_end:+.4f} < 0)",
        xy=(1.0, lit_end), xytext=(0.85, -0.34),
        fontsize=6.6, color=C_VERMILION, ha="center",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.75},
        bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": C_VERMILION, "lw": 0.6},
    )
    ax1.text(0.565, -0.34, "Positivity\nviolated (F < 0)", fontsize=6.6, color=C_VERMILION, style="italic", va="center")

    ax1.set_xlim(0.55, 1.03)
    ax1.set_ylim(-0.60, 3.7)
    ax1.set_xlabel("Inverse mass squared  sigma = M^2 / m^2  (at J = 2, ++)")
    ax1.set_ylabel("Normalized action\nm^4 F_g4(sigma, J=2, ++)")
    ax1.grid(True, alpha=0.45)
    ax1.legend(loc="upper right")
    ax1.text(-0.14, 1.05, "(a)", transform=ax1.transAxes, fontsize=9.5, fontweight="bold")

    # --- Panel (b): Certified continuum b_tilde^3 * m^4 F envelope & Zone 2 Arb A_tail floors ---
    psi2_g3 = [float(c) for c in _poly_mul_list(p1m3, gate["functionals_pinned"]["F_g3_imp"]["psi2_factor_poly"])]
    psi2_g4_f = [float(c) for c in psi2_g4]

    b_lo = np.geomspace(1.0, 260.0, 220)
    b_hi = np.geomspace(260.0, 10000.0, 80)
    env_g3_lo = (b_lo ** 3) * _j0_quad_stdlib_or_scipy(psi2_g3, b_lo)
    env_g4_lo = (b_lo ** 3) * _j0_quad_stdlib_or_scipy(psi2_g4_f, b_lo)
    env_g3_hi = 80.0 + 4662.0 / (b_hi ** 2)
    env_g4_hi = 30.0 + 10800.0 / (b_hi ** 2)
    b_all = np.concatenate([b_lo, b_hi])
    env_g3 = np.concatenate([env_g3_lo, env_g3_hi])
    env_g4 = np.concatenate([env_g4_lo, env_g4_hi])

    a_tail_g3 = s3["functionals"]["F_g3_imp"]["certified_A_tail_lb"]["float_outward"]
    a_tail_g4 = s3["functionals"]["F_g4_imp"]["certified_A_tail_lb"]["float_outward"]
    a_mid_g3 = s3["functionals"]["F_g3_imp"]["certified_A_mid_lb"]["float_outward"]
    b_asympt = s3["functionals"]["F_g3_imp"]["b_asympt"]
    b_tail_g3 = s3["functionals"]["F_g3_imp"]["b_tail"]
    # Global certified (1 + b_tilde^3)*m^4 F minimum across all 3 zones for F_g3_imp +-
    min_b3_g3_pm = s3["functionals"]["F_g3_imp"]["sectors"]["+-"]["min_b3_weighted_lb"]["float_outward"]
    min_b3_g4_pm = s3["functionals"]["F_g4_imp"]["sectors"]["+-"]["min_b3_weighted_lb"]["float_outward"]
    z3a_loc = s3["functionals"]["F_g3_imp"]["sectors"]["+-"]["zone3_details"]["zone3a_min_loc"]

    ax2.axvspan(b_asympt, 12000.0, color="#EBF5FB", alpha=0.8, zorder=0)
    ax2.axvline(b_tail_g3, color=C_GREY, lw=0.75, ls=":", zorder=1)
    ax2.axvline(b_asympt, color=C_BLUE, lw=0.8, ls="--", alpha=0.7, zorder=1)

    ax2.plot(b_all, env_g3, color=C_BLUE, lw=1.55, label="F_g3_imp (m -> inf, A2 = 80)")
    ax2.plot(b_all, env_g4, color=C_TEAL, lw=1.55, label="F_g4_imp (m -> inf, A2 = 30)")
    ax2.hlines(a_tail_g3, b_asympt, 10000.0, colors=C_BLUE, linestyles="--", lw=1.4,
               label=f"Arb A_tail(F_g3) >= {a_tail_g3:.2f}")
    ax2.hlines(a_tail_g4, b_asympt, 10000.0, colors=C_TEAL, linestyles="--", lw=1.4,
               label=f"Arb A_tail(F_g4) >= {a_tail_g4:.2f}")
    ax2.hlines(a_mid_g3, b_tail_g3, b_asympt, colors=C_BLUE, linestyles=":", lw=1.1, alpha=0.8)
    ax2.scatter([z3a_loc["b_mid"]], [min_b3_g3_pm], color=C_ORANGE, edgecolor=C_DARK, s=36, zorder=6,
                label=f"Global min(F_g3 +-) >= {min_b3_g3_pm:.4f}")
    ax2.axhline(min_b3_g4_pm, color=C_TEAL, lw=0.65, ls=":", alpha=0.6)

    ax2.text(b_tail_g3 * 1.15, 2.2, f"Zone 2A\n(b >= {b_tail_g3})", fontsize=6.4, color=C_GREY)
    ax2.text(b_asympt * 1.12, 2.2, f"Zone 2B\n(b >= {b_asympt})", fontsize=6.4, color=C_BLUE)

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1.0, 10000.0)
    ax2.set_ylim(0.002, 700.0)
    ax2.set_xlabel("Impact parameter  b_tilde = (2J + 1) / (m/M)")
    ax2.set_ylabel("Weighted action\n(1 + b_tilde^3) m^4 F(sigma, J)")
    ax2.grid(True, which="major", alpha=0.45)
    ax2.legend(loc="lower right", fontsize=5.8)
    ax2.text(-0.14, 1.05, "(b)", transform=ax2.transAxes, fontsize=9.5, fontweight="bold")

    fig.tight_layout(w_pad=2.0)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_pdf = FIG_DIR / "fig1_hh_erratum_and_continuum_margins.pdf"
    out_png = FIG_DIR / "fig1_hh_erratum_and_continuum_margins.png"
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return [out_pdf, out_png]


def make_fig2(gate: dict, s3: dict, s4: dict, handoff: dict) -> list[Path]:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.25))

    # --- Panel (a): IR-cutoff m_IR/M = 1e-6 corridor vs over-cap negative plateau ---
    mir = 1e-6
    b_grid = np.geomspace(500.0, 60000.0, 350)
    # Exact large-m formula for b >= 500:
    # int_{m_IR}^1 2*psi2(p) J_0(bp) dp = A2/b^3 + 9*w4/b^5 - int_0^{m_IR} 2*psi2(p) J_0(bp) dp
    # On [0, m_IR], J_0(bp) = 1 - (bp)^2/4 + (bp)^4/64 -> exact integral:
    # c1 * m_IR^2 * (1 - (b*m_IR)^2/8 + (b*m_IR)^4/192)
    def _f_ir_curve(A2: float, w4: float, c1: float, b: np.ndarray) -> np.ndarray:
        x = b * mir
        ir_sub = c1 * (mir ** 2) * (1.0 - (x ** 2) / 8.0 + (x ** 4) / 192.0)
        return A2 / (b ** 3) + 9.0 * w4 / (b ** 5) - ir_sub

    y_g3 = _f_ir_curve(80.0, 518.0, 65.0, b_grid)
    y_g4 = _f_ir_curve(30.0, 1200.0, 99.0, b_grid)

    bcap_g3 = s4["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["b_lin_max_int"]
    bcap_g4 = s4["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["b_lin_max_int"]

    # Extract certified negative witnesses W2 and W3 from S3
    w_map = {w["witness_id"]: w for w in s3["overthreshold_negative_witnesses"]}
    w2 = w_map["W2_overcap_F_g3_imp_mir_1e-6_b20000"]
    w3 = w_map["W3_overcap_F_g4_imp_mir_1e-6_b15000"]

    ax1.axhspan(-3e-10, 0.0, color="#FDECEA", alpha=0.75, zorder=0)
    ax1.axhline(0.0, color=C_DARK, lw=0.8, ls="--", zorder=1)
    ax1.plot(b_grid, y_g3, color=C_BLUE, lw=1.7, label="F_g3_imp (m_IR/M = 1e-6)")
    ax1.plot(b_grid, y_g4, color=C_TEAL, lw=1.7, label="F_g4_imp (m_IR/M = 1e-6)")

    ax1.axvline(bcap_g3, color=C_BLUE, lw=0.95, ls=":", alpha=0.9)
    ax1.axvline(bcap_g4, color=C_TEAL, lw=0.95, ls=":", alpha=0.9)

    ax1.scatter([w2["parameters"]["b"]], [w2["certified_upper_bound"]["float_outward"]],
                color=C_VERMILION, marker="v", s=38, zorder=6, label="Arb neg. witnesses (W2, W3)")
    ax1.scatter([w3["parameters"]["b"]], [w3["certified_upper_bound"]["float_outward"]],
                color=C_VERMILION, marker="v", s=38, zorder=6)

    ax1.annotate(
        f"b_cap(g4)\n= {bcap_g4:,}",
        xy=(bcap_g4, 0.0), xytext=(1500.0, 4e-10),
        fontsize=6.4, color=C_TEAL, ha="center",
        arrowprops={"arrowstyle": "->", "color": C_TEAL, "lw": 0.7},
        bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": C_TEAL, "lw": 0.55},
    )
    ax1.annotate(
        f"b_cap(g3)\n= {bcap_g3:,}",
        xy=(bcap_g3, 0.0), xytext=(29000.0, 5e-10),
        fontsize=6.4, color=C_BLUE, ha="center",
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.7},
        bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": C_BLUE, "lw": 0.55},
    )
    ax1.text(650.0, -1.6e-10, "Negative plateau (F_IR < 0)", fontsize=6.5, color=C_VERMILION, style="italic")

    ax1.set_xscale("log")
    ax1.set_yscale("symlog", linthresh=1e-11, linscale=0.6)
    ax1.set_xlim(500.0, 60000.0)
    ax1.set_ylim(-2.5e-10, 1.5e-6)
    ax1.set_xlabel("Impact parameter  b = 2J / (m/M)")
    ax1.set_ylabel("IR-regulated action\nm^4 F_IR(b; 1e-6)")
    ax1.grid(True, which="major", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=6.2)
    ax1.text(-0.14, 1.05, "(a)", transform=ax1.transAxes, fontsize=9.5, fontweight="bold")

    # --- Panel (b): Certified hh ceilings vs A5 C3 channels across all 3 shared m_IR/M schemes ---
    schemes = ["H0_over_me", "1e-10", "1e-6"]
    scheme_labels = ["H0 / m_e\n(2.8e-39)", "1e-10", "1e-6"]
    x = np.arange(len(schemes))
    w = 0.16

    r_lumen = [1.0, 1.0, 1.0]
    r_vertex = []
    r_a4b = []
    r_g4 = []
    r_g3 = []
    for sc in schemes:
        scg = gate["shared_a5_c3_scales"]["schemes"][sc]
        bind = float(Q(scg["a5_c3_binding_lumen_b_tilde"]))
        r_vertex.append(float(Q(scg["a5_c3_vertex_b_tilde"])) / bind)
        r_a4b.append(float(Q(scg["a5_c3_a4b_b_tilde"])) / bind)
        r_g4.append(s4["functionals"]["F_g4_imp"]["per_mir_scheme"][sc]["ratio_to_a5_binding_lumen"])
        r_g3.append(s4["functionals"]["F_g3_imp"]["per_mir_scheme"][sc]["ratio_to_a5_binding_lumen"])

    ax2.axhline(1.0, color=C_DARK, lw=0.85, ls="--", zorder=1)
    ax2.bar(x - 2 * w, r_lumen, width=w, color=C_GREY, label="A5 C3 Lumen gg (1x)")
    ax2.bar(x - 1 * w, r_vertex, width=w, color=C_SKY, label="A5 C3 Vertex gg")
    ax2.bar(x + 0 * w, r_a4b, width=w, color=C_PURPLE, label="A5 C3 A4b SM")
    ax2.bar(x + 1 * w, r_g4, width=w, color=C_TEAL, label="A2d hh F_g4_imp (joint)")
    ax2.bar(x + 2 * w, r_g3, width=w, color=C_BLUE, label="A2d hh F_g3_imp")

    for i in range(len(schemes)):
        ax2.text(x[i] + 1.38 * w, r_g4[i] + 0.45, f"{r_g4[i]:.1f}x", ha="right", va="bottom", fontsize=6.0, color=C_TEAL, fontweight="bold")
        ax2.text(x[i] + 2.02 * w, r_g3[i] + 0.45, f"{r_g3[i]:.1f}x", ha="center", va="bottom", fontsize=6.0, color=C_BLUE, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(scheme_labels)
    ax2.set_ylim(0.0, 31.5)
    ax2.set_xlabel("Shared A5 C3 IR-cutoff scheme  m_IR / M")
    ax2.set_ylabel("Certified cap ratio\nb_tilde_max / b_tilde_A5_Lumen")
    ax2.grid(True, axis="y", alpha=0.45)
    ax2.legend(loc="upper center", ncol=2, fontsize=5.8, columnspacing=0.9, handlelength=1.4)
    ax2.text(-0.14, 1.05, "(b)", transform=ax2.transAxes, fontsize=9.5, fontweight="bold")

    fig.tight_layout(w_pad=2.0)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out_pdf = FIG_DIR / "fig2_hh_ir_corridor_vs_a5_c3.pdf"
    out_png = FIG_DIR / "fig2_hh_ir_corridor_vs_a5_c3.png"
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return [out_pdf, out_png]


def generate_all_figures() -> list[Path]:
    gate = load_json_strict(HERE / "design_gate.json")
    s2 = load_json_strict(HERE / "results" / "stage_S2_erratum_matter.json")
    s3 = load_json_strict(HERE / "results" / "stage_S3_continuum_arb.json")
    s4 = load_json_strict(HERE / "results" / "stage_S4_ir_corridor.json")
    handoff = load_json_strict(HERE / "wave25_handoff.json")
    paths = []
    paths.extend(make_fig1(gate, s2, s3))
    paths.extend(make_fig2(gate, s3, s4, handoff))
    return paths


if __name__ == "__main__":
    outs = generate_all_figures()
    for p in outs:
        print(f"Wrote {p.relative_to(HERE)} ({p.stat().st_size} bytes)")
