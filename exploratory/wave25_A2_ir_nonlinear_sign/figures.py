"""Generate 300-dpi Arial-only publication figures (PNG + PDF) for Wave 25 Lane A2.

Strict compliance with Erratum C:
- Arial font only (verified via /opt/homebrew/bin/pdffonts: ArialMT / Arial-BoldMT only).
- Zero dollar-sign mathtext; plain-text axis labels and plain-text log tick formatters.
- 300-dpi PNG plus vector PDF saved under figures/.
"""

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
            if e_int >= 0:
                return str(int(10**e_int))
            return f"{val:g}"
        return f"1e{e_int}"
    return f"{val:g}"


def _save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig1_method_comparison(results: dict[str, Any]) -> None:
    """Fig 1: Minimum excludable |g0| vs coupling lambda across Erratum-41 and Wave 25 A2 methods."""
    _configure_arial()
    m2 = results["M2_STRIPPED_IR"]
    m3 = results["M3_DD_STRIP"]
    m4 = results["M4_NONLINEAR_SDP"]

    lam_grid = np.geomspace(1e-6, 1e-2, 120)
    x21g_single = 0.3129 / lam_grid
    x21g_joint = 1.094 / lam_grid

    a0_sc = float(m2["scalar_best_certified_a0"])
    a0_pub = 65.7
    ln_me = 5.0
    sc_opt = a0_sc * ln_me * np.maximum(1.0 - (4.0 / math.pi) * lam_grid * ln_me, 0.0)
    sc_pub = a0_pub * ln_me * np.maximum(1.0 - (4.0 / math.pi) * lam_grid * ln_me, 0.0)

    dd_pub = float(m3["published_benchmark_reproduction"]["abs_g2_tree_equiv_bound"])
    dd_opt = (
        float(m3["optimized_dd_strip"]["abs_g2_tree_equiv_bound"])
        if m3.get("optimized_dd_strip")
        else dd_pub
    )

    fig, ax = plt.subplots(figsize=(7.6, 4.9))
    ax.loglog(lam_grid, x21g_joint, "--", color="#8c1d18", lw=2.0, label="X21G joint Parseval floor (1.094 / lambda)")
    ax.loglog(lam_grid, x21g_single, "-", color="#c94a38", lw=2.0, label="X21G single-row floor (0.3129 / lambda)")
    ax.loglog(lam_grid, sc_pub, ":", color="#6b7280", lw=1.8, label=f"2512.13780 unopt. scalar (a0=65.7, ln(M/E)=5)")
    ax.loglog(lam_grid, sc_opt, "-", color="#1d4ed8", lw=2.4, label=f"M2 opt. IR-stripped scalar (a0={a0_sc:.2f}, ln(M/E)=5)")
    ax.axhline(dd_pub, color="#047857", ls="-.", lw=2.0, label=f"M3 Dong DD-strip bench (|g2|/(8pi G) = {dd_pub:.1f})")
    ax.axhline(dd_opt, color="#0f766e", ls="-", lw=2.2, label=f"M3 opt. DD-strip (|g2|/(8pi G) = {dd_opt:.1f})")

    # Reference controls
    ax.axhline(100.0, color="#6d28d9", ls=":", lw=1.3, label="Strong negative control (|g0| = 100)")
    ax.axhline(2.4041, color="#111827", ls="--", lw=1.3, label="reverse_T6 control (|g0| = 2.404)")
    ax.axvline(1.0 / 800.0, color="#9ca3af", ls=":", lw=1.1)
    ax.text(1.0 / 800.0 * 1.12, 1.5, "lambda = 1/800", fontsize=8.5, color="#374151")

    # Overlay M4 nonlinear SOCP lambda points inside [1e-6, 1e-2]
    m4_lams = []
    m4_vals = []
    for row in m4["lambda_scan_rows"]:
        if row["lambda"] <= 0.015 and row["nonlinear_with_born"].get("ok"):
            m4_lams.append(row["lambda"])
            m4_vals.append(row["nonlinear_with_born"]["abs_g0_min"])
    if m4_lams:
        ax.loglog(
            m4_lams,
            m4_vals,
            "s",
            color="#d97706",
            ms=6.5,
            label="M4 nonlinear SOCP (zero-transfer IR-safe row)",
        )

    ax.set_xlabel("Gravitational coupling lambda = G * M_gap^2", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Minimum excludable |g0| (tree-gravity units)", fontsize=10.5, fontweight="bold")
    ax.set_title("Wave 25 A2: Escaping the Erratum-41 O(1/lambda) Parseval Floor", fontsize=11.5, fontweight="bold")
    ax.xaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax.yaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax.set_ylim(0.5, 5e6)
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)
    _save_fig(fig, "fig1_parseval_escape_vs_lambda")


def make_fig2_stripped_convergence_and_tail(results: dict[str, Any]) -> None:
    """Fig 2: M2 optimal a0 convergence across basis degree K and certified large-b Hankel tail."""
    _configure_arial()
    m2 = results["M2_STRIPPED_IR"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3))

    # Left: convergence of a0 vs basis degree K
    sc_degs = [r["degree"] for r in m2["scalar_sweep_elim"] if r.get("success")]
    sc_a0 = [r["a0_optimal"] for r in m2["scalar_sweep_elim"] if r.get("success")]
    mhv_degs = [r["degree"] for r in m2["mhv_sweep_elim_g2"] if r.get("success")]
    mhv_a0 = [r["a0_optimal"] for r in m2["mhv_sweep_elim_g2"] if r.get("success")]

    ax1.plot(sc_degs, sc_a0, "o-", color="#1d4ed8", lw=2.0, ms=6, label="Scalar+GR stu-sym (c31=0)")
    ax1.plot(mhv_degs, mhv_a0, "s-", color="#047857", lw=2.0, ms=6, label="4-graviton MHV B4 (g2=0)")
    ax1.axhline(65.7, color="#c94a38", ls="--", lw=1.6, label="2512.13780 Eq. (7.5) unopt. (65.7)")
    ax1.set_xlabel("Polynomial basis degree K", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Optimal a0 = psi'(0) (units M = 1)", fontsize=10, fontweight="bold")
    ax1.set_title("M2 Functional Convergence vs Degree", fontsize=10.8, fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=8.2, loc="center right", frameon=True, framealpha=0.92)

    # Right: b^3 * H_psi(b) for best scalar functional showing analytic 1/b^3 positivity tail
    best_sc = min(
        (r for r in m2["scalar_sweep_elim"] if r.get("success")),
        key=lambda r: r["a0_optimal"],
    )
    coeffs = np.array(best_sc["coeffs"], dtype=float)
    q_max = float(best_sc["q_max"])
    p_edge = int(best_sc["edge_power"])
    gl_x, gl_w = np.polynomial.legendre.leggauss(128)
    q_gl = 0.5 * q_max * (gl_x + 1.0)
    w_gl = 0.5 * q_max * gl_w
    u_gl = q_gl / q_max
    poly_gl = np.zeros_like(u_gl)
    for k, ck in enumerate(coeffs):
        poly_gl += ck * (u_gl**k)
    psi_gl = q_gl * ((1.0 - u_gl) ** p_edge) * poly_gl

    from scipy.special import j0
    b_vals = np.linspace(1.0, 120.0, 300)
    H_vals = (w_gl * psi_gl) @ j0(np.outer(q_gl, b_vals))
    lead = float(best_sc["tail_certificate"]["lead_b3_coeff"])

    ax2.plot(b_vals, (b_vals**3) * H_vals, "-", color="#1d4ed8", lw=2.0, label="b^3 * H_psi(b)")
    ax2.axhline(lead, color="#047857", ls="--", lw=1.5, label=f"Analytic limit -f'(0) = {lead:.2f}")
    ax2.axhline(0.0, color="#111827", ls=":", lw=1.1)
    ax2.set_xlabel("Impact parameter b (units 1/M)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Scaled Hankel response b^3 * H_psi(b)", fontsize=10, fontweight="bold")
    ax2.set_title("Certified Large-b Tail Positivity", fontsize=10.8, fontweight="bold")
    ax2.grid(True, alpha=0.25)
    ax2.legend(fontsize=8.2, loc="best")

    fig.tight_layout()
    _save_fig(fig, "fig2_m2_convergence_and_hankel_tail")


def make_fig3_nonlinear_unitarity_asymmetry(results: dict[str, Any]) -> None:
    """Fig 3: M4 nonlinear elastic unitarity breaking of Erratum-41 reflection symmetry."""
    _configure_arial()
    m4 = results["M4_NONLINEAR_SDP"]
    rows = m4["lambda_scan_rows"]

    lams_lin = [r["lambda"] for r in rows if r["linear_box"]["ok"]]
    lin_asym = [max(r["linear_box"]["reflection_asymmetry_rel"], 1e-13) for r in rows if r["linear_box"]["ok"]]
    lams_nb = [r["lambda"] for r in rows if r["nonlinear_no_born"]["ok"]]
    nl_nb_asym = [max(r["nonlinear_no_born"]["reflection_asymmetry_rel"], 1e-13) for r in rows if r["nonlinear_no_born"]["ok"]]
    lams_wb = [r["lambda"] for r in rows if r["nonlinear_with_born"]["ok"]]
    nl_wb_asym = [max(r["nonlinear_with_born"]["reflection_asymmetry_rel"], 1e-13) for r in rows if r["nonlinear_with_born"]["ok"]]

    lams_sh = [r["lambda"] for r in rows if r["shrink_factor_abs_g0_min_vs_linear"] is not None]
    shrink = [r["shrink_factor_abs_g0_min_vs_linear"] for r in rows if r["shrink_factor_abs_g0_min_vs_linear"] is not None]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3))

    ax1.loglog(lams_lin, lin_asym, "o--", color="#6b7280", lw=1.8, ms=6, label="Linear box (Erratum 41 symmetric)")
    ax1.loglog(lams_nb, nl_nb_asym, "s-", color="#2563eb", lw=2.0, ms=6, label="Nonlinear disk + Cauchy-PV (B_Born=0)")
    ax1.loglog(lams_wb, nl_wb_asym, "^-", color="#d97706", lw=2.2, ms=6.5, label="Nonlinear disk + Cauchy-PV + Born (G>0)")
    ax1.set_xlabel("Coupling lambda = G * M_gap^2", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Reflection asymmetry |g_min + g_max| / scale", fontsize=10, fontweight="bold")
    ax1.set_title("M4 Reflection-Symmetry Breaking", fontsize=10.8, fontweight="bold")
    ax1.xaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_formatter))
    ax1.grid(True, which="major", alpha=0.25)
    ax1.legend(fontsize=7.8, loc="best")

    ax2.semilogx(lams_sh, shrink, "D-", color="#047857", lw=2.2, ms=6.5, label="|g0_min(linear)| / |g0_min(nonlinear+Born)|")
    ax2.axhline(1.0, color="#6b7280", ls="--", lw=1.2)
    ax2.set_xlabel("Coupling lambda = G * M_gap^2", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Bound tightening factor vs linear box", fontsize=10, fontweight="bold")
    ax2.set_title("M4 Quantitative Tightening on Zero-Transfer Row", fontsize=10.8, fontweight="bold")
    ax2.set_xticks(lams_sh)
    ax2.set_xticklabels([f"{x:g}" for x in lams_sh])
    ax2.minorticks_off()
    ax2.grid(True, which="major", alpha=0.25)
    ax2.legend(fontsize=8.2, loc="best")

    fig.tight_layout()
    _save_fig(fig, "fig3_m4_nonlinear_asymmetry_and_tightening")


def generate_all_figures(results: dict[str, Any] | None = None) -> list[str]:
    if results is None:
        results = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))
    make_fig1_method_comparison(results)
    make_fig2_stripped_convergence_and_tail(results)
    make_fig3_nonlinear_unitarity_asymmetry(results)
    return [
        "fig1_parseval_escape_vs_lambda",
        "fig2_m2_convergence_and_hankel_tail",
        "fig3_m4_nonlinear_asymmetry_and_tightening",
    ]


if __name__ == "__main__":
    stems = generate_all_figures()
    print(f"Generated figures: {stems}")
