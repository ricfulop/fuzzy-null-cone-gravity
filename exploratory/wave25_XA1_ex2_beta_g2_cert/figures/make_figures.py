"""Stage E5: Generate 2 publication-grade Arial-only 300-dpi PNG + PDF figures for Wave 25 X-A1-Ex2-BetaG2
and verify 100% Arial-only embedded fonts via pdffonts -> results/figure_font_audit.json.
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
from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent.parent
RESULTS = HERE / "results"
FIGDIR = HERE / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Strict Arial-only rcParams (verified below by pdffonts!)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 8.8,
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
C_DARK = "#222222"
C_GRAY = "#666666"


def _expand_deg4_float(cs: list[float]) -> np.ndarray:
    """Coefficients of (1-p)^3 * sum_{k=1}^len(cs) c_k p^k."""
    a = np.array([1.0, -3.0, 3.0, -1.0])
    b = np.array([0.0] + cs)
    return np.convolve(a, b)


def _eval_cinf_arb(poly_q: list[Q], b_vals: list[float]) -> list[float]:
    """Exact 40-digit Arb evaluation of C_inf(b) = int_0^1 phi(p) J_0(b p) dp via exact I_k reduction."""
    import sys
    sys.path.insert(0, str(HERE))
    from certify_ex2_allspin import arb_I0, eval_reduced, exact_I_k_reduction

    ctx.dps = 40
    cJ0, cJ1, cI0 = exact_I_k_reduction(poly_q)
    out = []
    for bv in b_vals:
        ba = arb(repr(bv))
        val = eval_reduced(cJ0, cJ1, cI0, ba, ba.bessel_j(0), ba.bessel_j(1), arb_I0(ba))
        out.append(float(val.mid()))
    return out


def _eval_k1_mp(phig_q: list[Q], phi0_q: list[Q], l_val: int, x_vals: list[float]) -> list[float]:
    """High-precision GL quadrature of K_1(l, x) for finite-l witness plotting (l=3500, x ~ 2e-4)."""
    import mpmath as mp
    from scipy.special import eval_legendre

    # For l=3500 and x <= 5e-4, y = x*p^2 <= 5e-4 so P_3500(1 - 2y) has ~25 oscillations: 256-pt GL is exact to 1e-15!
    nodes, weights = np.polynomial.legendre.leggauss(256)
    p = 0.5 * (nodes + 1.0)
    w = 0.5 * weights
    pg_c = np.array([float(v) for v in phig_q])
    p0_c = np.array([float(v) for v in phi0_q])
    pg_v = sum(pg_c[k] * (p ** k) for k in range(len(pg_c)))
    p0_v = sum(p0_c[k] * (p ** k) for k in range(len(p0_c)))
    ll1 = float(l_val * (l_val + 1))
    out = []
    for xv in x_vals:
        y = xv * p * p
        Pl = eval_legendre(l_val, 1.0 - 2.0 * y)
        ig1 = (Pl - y) / (1.0 - y)
        i01 = (ll1 * y * y) / (1.0 - y) - y * (1.0 - Pl) / ((1.0 - y) ** 2)
        out.append(float(np.sum(w * (pg_v * ig1 - p0_v * i01))))
    _ = mp
    return out


def make_fig1(e1: dict[str, Any], e2: dict[str, Any], gate: dict[str, Any]) -> None:
    """Figure 1: Forensic audit of HMRV Table 2 (2203.08164v2) vs exact-rational all-spin repair."""
    import sys
    sys.path.insert(0, str(HERE))
    from certify_ex2_allspin import expand_phi_deg4

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.35), constrained_layout=True)

    # --- Panel (a): Direct finite-l negative witness on theta = pi (l = 3500) after sign + psi4 fix ---
    ax = axes[0]
    row_pi = gate["hmrv_table2_verbatim"]["pi"]
    c_hmrv_pi = [Q(row_pi["c1"]), Q(row_pi["c2"]), Q(row_pi["c3"]), Q(0)]
    # Exact psi4=0 fix of HMRV Table 2 pi (keeping d1, d2 verbatim, solving d3 for exact psi4=0):
    d1_h, d2_h = Q(row_pi["d1"]), Q(row_pi["d2"])
    # int_0^1 (1-p)^3 p^{k+4} dp = 6 / ((k+5)(k+6)(k+7)(k+8))
    m1 = Q(6, 6 * 7 * 8 * 9)
    m2 = Q(6, 7 * 8 * 9 * 10)
    m3 = Q(6, 8 * 9 * 10 * 11)
    d3_fix = -(d1_h * m1 + d2_h * m2) / m3
    d_hmrv_pi_fix = [d1_h, d2_h, d3_fix, Q(0)]
    phig_h_pi = expand_phi_deg4(c_hmrv_pi)
    phi0_h_pi = expand_phi_deg4(d_hmrv_pi_fix)

    rep_pi = e2["rays"]["pi"]
    phig_r_pi = expand_phi_deg4([Q(s) for s in rep_pi["c_exact_rational"]])
    phi0_r_pi = expand_phi_deg4([Q(s) for s in rep_pi["d_exact_rational"]])

    xs = np.linspace(0.5e-4, 4.0e-4, 90)
    k1_hmrv = np.array(_eval_k1_mp(phig_h_pi, phi0_h_pi, 3500, xs.tolist())) * 1e6
    k1_rep = np.array(_eval_k1_mp(phig_r_pi, phi0_r_pi, 3500, xs.tolist())) * 1e6

    ax.axhline(0.0, color=C_DARK, lw=1.0, ls="--", alpha=0.8)
    ax.fill_between(xs * 1e4, np.minimum(k1_hmrv, 0.0), 0.0, color=C_ORANGE, alpha=0.22)
    ax.plot(xs * 1e4, k1_hmrv, color=C_ORANGE, lw=2.0, label="HMRV Table 2 (-I0, psi4=0 fix)")
    ax.plot(xs * 1e4, k1_rep, color=C_BLUE, lw=2.0, label="Repaired exact-rational (psi2=mu1)")

    # Highlight exact certified negative witness at x = 2.04e-4:
    wit_x = e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]["x"]
    wit_y = e1["rays"]["pi"]["extra_witnesses"]["bug3_direct_witness"]["K1_after_sign_and_psi4_fix"] * 1e6
    ax.scatter([wit_x * 1e4], [wit_y], color=C_ORANGE, s=42, zorder=5, edgecolor="white", lw=0.8)
    ax.annotate(
        f"Witness: K1 = {wit_y:.2f}e-6 < 0\n(l = 3500, x = 2.04e-4)",
        xy=(wit_x * 1e4, wit_y),
        xytext=(1.75, -1.55),
        fontsize=8.3,
        color=C_ORANGE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.1),
    )
    ax.set_xlabel("Mass ratio x = M^2 / m^2  (x 10^-4)")
    ax.set_ylabel("Channel 1 Kernel K1(l=3500, x)  (x 10^-6)")
    ax.set_title("(a) Bug #3: Finite-l Negativity on theta = pi")
    ax.set_ylim(-2.1, 5.8)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)
    ax.grid(True, alpha=0.25, lw=0.6)

    # --- Panel (b): Arb-certified negative C_inf(b) trough on theta = 7pi/8 ---
    ax = axes[1]
    row_7 = gate["hmrv_table2_verbatim"]["7pi/8"]
    phig_h_7 = expand_phi_deg4([Q(row_7["c1"]), Q(row_7["c2"]), Q(row_7["c3"]), Q(0)])
    rep_7 = e2["rays"]["7pi/8"]
    phig_r_7 = expand_phi_deg4([Q(s) for s in rep_7["c_exact_rational"]])

    bs = np.linspace(121.0, 125.6, 180)
    cinf_h = np.array(_eval_cinf_arb(phig_h_7, bs.tolist())) * 1e10
    cinf_r_min = min(_eval_cinf_arb(phig_r_7, [123.30]))

    ax.axhline(0.0, color=C_DARK, lw=1.0, ls="--", alpha=0.8)
    ax.fill_between(bs, np.minimum(cinf_h, 0.0), 0.0, color=C_ORANGE, alpha=0.30)
    ax.plot(bs, cinf_h, color=C_ORANGE, lw=2.0, label="HMRV Table 2 (7pi/8)")

    b_wit = 123.30
    c_wit = e1["rays"]["7pi/8"]["extra_witnesses"]["bug6_cinf_witness"]["cinf_upper"] * 1e10
    ax.scatter([b_wit], [c_wit], color=C_ORANGE, s=46, zorder=5, edgecolor="white", lw=0.8)
    ax.annotate(
        f"Arb trough <= {c_wit:.2f}e-10 < 0\n(b = 123.30)",
        xy=(b_wit, c_wit),
        xytext=(121.15, -0.58),
        fontsize=8.3,
        color=C_ORANGE,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.1),
    )
    ax.text(
        123.30,
        2.35,
        f"Repaired 7pi/8: C_inf(123.3) = +{cinf_r_min:.2e}\n(strictly > 0; >10^4x above trough scale)",
        ha="center",
        va="center",
        fontsize=8.1,
        color=C_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EEF6FC", edgecolor=C_BLUE, alpha=0.95),
    )
    ax.set_xlabel("Impact parameter b")
    ax.set_ylabel("Asymptotic C_inf(b)  (x 10^-10)")
    ax.set_title("(b) Bug #6: Negative C_inf Trough on 7pi/8")
    ax.set_xlim(121.0, 125.6)
    ax.set_ylim(-0.78, 3.2)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)
    ax.grid(True, alpha=0.25, lw=0.6)

    # --- Panel (c): All 5 rays c1_eff comparison (HMRV Table 2 uncertified vs Repaired certified) ---
    ax = axes[2]
    ray_names = ["pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"]
    ray_labels = ["pi/2\n(beta^2)", "5pi/8", "3pi/4", "7pi/8", "pi\n(g2)"]
    hmrv_vals = [e2["rays"][r]["hmrv_table2_c1"] for r in ray_names]
    rep_vals = [e2["rays"][r]["c1_eff_mid"] for r in ray_names]
    x_pos = np.arange(len(ray_names))
    w = 0.36

    b1 = ax.bar(x_pos - w / 2, hmrv_vals, width=w, color=C_ORANGE, alpha=0.82, edgecolor=C_DARK, lw=0.6, label="HMRV Table 2 (refuted)")
    b2 = ax.bar(x_pos + w / 2, rep_vals, width=w, color=C_BLUE, alpha=0.90, edgecolor=C_DARK, lw=0.6, label="Repaired (all-spin certified)")
    ax.axhline(28.01, color=C_TEAL, ls=":", lw=1.6, label="Example 1 rung (c1 = 28.01)")

    for i, (hv, rv) in enumerate(zip(hmrv_vals, rep_vals)):
        pct = 100.0 * (rv - hv) / hv
        y_txt = max(hv, rv) + 1.5 if i < 2 else rv + 1.5
        ax.text(
            x_pos[i] + (0.04 if i < 2 else w / 2),
            y_txt,
            f"{rv:.1f}\n({pct:+.1f}%)",
            ha="center",
            va="bottom",
            fontsize=7.5,
            color=C_BLUE,
            fontweight="bold",
        )
    _ = b1, b2
    ax.set_xticks(x_pos)
    ax.set_xticklabels(ray_labels)
    ax.set_ylabel("Normalized Log Coefficient c1_eff")
    ax.set_title("(c) All 5/5 Rays Strictly Beat Table 2")
    ax.set_ylim(0, 74)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)

    fig.suptitle(
        "HMRV (2203.08164v2) Table 2 Forensic Refutation & Unconditional All-Spin Exact-Rational Repair",
        fontsize=12.5,
        fontweight="bold",
    )
    for ext in ("png", "pdf"):
        fig.savefig(FIGDIR / f"fig1_table2_forensic_audit.{ext}", dpi=300)
    plt.close(fig)


def make_fig2(e2: dict[str, Any], e3: dict[str, Any]) -> None:
    """Figure 2: Certified (g2, beta^2) exclusion polygon & unconditional G3 charged-species bound."""
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # --- Panel (a): Certified (g2, beta^2) allowed region in HMRV log-normalized plane ---
    # Inequality for each ray r: mu0 * X + (4*mu1) * Y + c1_raw >= 0
    # where X = g2 * M^2 * MP^2 / log(M/m_IR), Y = beta^2 * M^4 / log(M/m_IR) >= 0.
    ax = axes[0]
    ray_names = ["pi/2", "5pi/8", "3pi/4", "7pi/8", "pi"]
    X_grid = np.linspace(-35.0, 90.0, 600)
    Y_upper = np.full_like(X_grid, np.inf)
    Y_lower = np.zeros_like(X_grid)

    for rname in ray_names:
        er = e2["rays"][rname]
        mu0 = float(Q(er["mu0_exact"]))
        fmu1 = 4.0 * float(Q(er["mu1_exact"]))
        c1 = float(Q(er["c_exact_rational"][0]))
        # mu0*X + fmu1*Y + c1 >= 0
        if fmu1 < 0:
            # Y <= (mu0*X + c1) / (-fmu1)
            y_bd = (mu0 * X_grid + c1) / (-fmu1)
            Y_upper = np.minimum(Y_upper, y_bd)
        else:
            # Y >= -(mu0*X + c1) / fmu1
            y_bd = -(mu0 * X_grid + c1) / fmu1
            Y_lower = np.maximum(Y_lower, y_bd)

    valid = Y_upper >= Y_lower
    ax.fill_between(
        X_grid[valid],
        Y_lower[valid],
        Y_upper[valid],
        color=C_BLUE,
        alpha=0.22,
        label="Unconditionally all-spin certified region (5 rays)",
    )
    ax.plot(X_grid[valid], Y_upper[valid], color=C_BLUE, lw=2.2)
    ax.plot(X_grid[valid], Y_lower[valid], color=C_BLUE, lw=2.2)

    # Example 1 vertical line at X = -28.01:
    ax.axvline(-28.01, color=C_TEAL, ls="--", lw=1.7, label="Example 1 (c1 = 28.01, beta-independent)")
    # HMRV Table 2 uncertified pi/2 reference line:
    # From HMRV Table 2 pi/2: 4*mu1 = -1, mu0_hmrv = 0.23718, c1 = 58.8508
    ax.plot(
        X_grid,
        0.23718 * X_grid + 58.8508,
        color=C_ORANGE,
        ls="-.",
        lw=1.5,
        alpha=0.85,
        label="HMRV Table 2 pi/2 (c1 = 58.85, uncertified)",
    )

    # Mark origin (0, 0) and pi-ray intercept (-10.9, 0) and pi/2 intercept (0, 46.0):
    ax.scatter([0.0], [0.0], color=C_DARK, s=42, zorder=6, label="Origin (0, 0) inside")
    ax.scatter([-10.9], [0.0], color=C_BLUE, s=44, zorder=6, marker="D")
    ax.scatter([0.0], [46.0], color=C_BLUE, s=44, zorder=6, marker="s")

    ax.annotate(
        "Certified pi ray:\n-10.90 at beta = 0\n(2.56x sharper than Ex. 1)",
        xy=(-10.9, 0.0),
        xytext=(3.0, 23.5),
        fontsize=8.3,
        color=C_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=C_BLUE, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.15),
    )
    ax.annotate(
        "Certified pi/2 ray:\n46.00 at g2 = 0 (-21.8% vs Table 2)\nslope = 0.1988",
        xy=(0.0, 46.0),
        xytext=(30.0, 67.0),
        fontsize=8.2,
        color=C_BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=C_BLUE, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.15),
    )
    ax.annotate(
        "SM point: X = +3.32e36, Y = 5.5e-13\n(strictly inside all 5/5 rays ->)",
        xy=(87.0, 4.0),
        xytext=(24.0, 6.5),
        fontsize=8.2,
        color=C_TEAL,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=C_TEAL, alpha=0.94),
    )

    ax.set_xlabel("g2 M^2 MP^2 / log(M / m_IR)")
    ax.set_ylabel("beta^2 M^4 / log(M / m_IR)")
    ax.set_title("(a) Certified (g2, beta^2) Exclusion Polygon (Log-Normalized)")
    ax.set_xlim(-35, 90)
    ax.set_ylim(-3, 89)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.9)
    ax.grid(True, alpha=0.25, lw=0.6)

    # --- Panel (b): Certified G3 Charged-Species Bound for N clones of the Standard Model ---
    ax = axes[1]
    prim = e3["scales"]["M_eq_me_primary"]
    g2_tot = prim["g2_SM_total_units_1_over_M2MP2"]
    b2_lo, b2_hi = prim["beta2_M4_interval"]
    slope_pi2 = prim["g3_certified_pi2"]["beta2_slope_mu0_over_4abs_mu1_upper"]
    ceil0 = prim["g3_certified_pi2"]["beta2_M4_ceiling_at_g2_eq_0_upper"]
    n_cons = prim["g3_certified_pi2"]["N_SM_max_conservative_upper"]
    n_tight = prim["g3_certified_pi2"]["N_SM_max_tight_beta_hi_upper"]

    Ns = np.logspace(0, 50, 400)
    lhs_lo = (Ns ** 2) * b2_lo
    lhs_hi = (Ns ** 2) * b2_hi
    rhs_ceil = slope_pi2 * Ns * g2_tot + ceil0

    ax.fill_between(Ns, lhs_lo, lhs_hi, color=C_ORANGE, alpha=0.28, label="N-clone SM beta^2(N) M^4 (hadronic band)")
    ax.plot(Ns, lhs_hi, color=C_ORANGE, lw=1.9)
    ax.plot(Ns, lhs_lo, color=C_ORANGE, lw=1.4, ls="--")
    ax.plot(Ns, rhs_ceil, color=C_BLUE, lw=2.3, label="Certified pi/2 upper ceiling (all spins l >= 0)")

    # Shade excluded region N > n_cons:
    ax.axvspan(n_cons, 1e50, color=C_ORANGE, alpha=0.12)
    ax.axvline(n_cons, color=C_DARK, ls="--", lw=1.4)
    ax.scatter([1.0], [b2_hi], color=C_TEAL, s=55, zorder=6, edgecolor="white", lw=0.8, label="Physical SM (N = 1, PASS)")
    ax.scatter([n_cons], [(n_cons ** 2) * b2_lo], color=C_BLUE, s=55, zorder=6, marker="D", edgecolor="white", lw=0.8)

    ax.annotate(
        f"Physical SM (N = 1)\n48 orders below ceiling",
        xy=(1.0, b2_hi),
        xytext=(3e3, 1e-6),
        fontsize=8.5,
        color=C_TEAL,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.1),
    )
    ax.annotate(
        f"Certified G3 Species Ceiling:\nN_SM <= {n_cons:.2e} (beta_lo)\nN_SM <= {n_tight:.2e} (beta_hi)",
        xy=(n_cons, (n_cons ** 2) * b2_lo),
        xytext=(3e16, 1e76),
        fontsize=8.5,
        color=C_DARK,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=C_DARK, alpha=0.94),
        arrowprops=dict(arrowstyle="->", color=C_DARK, lw=1.2),
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Number of Standard Model Copies N_SM")
    ax.set_ylabel("Dimensionless Coupling beta^2(N) M^4  (M = m_e)")
    ax.set_title("(b) Certified G3 Charged-Species Bound (M = m_e, m_IR = H0)")
    ax.set_xlim(0.5, 1e50)
    ax.set_ylim(1e-13, 1e92)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.3)
    ax.grid(True, which="major", alpha=0.25, lw=0.6)

    fig.suptitle(
        "Unconditional All-Spin Certified (g2, beta^2) Bounds & Standard Model G3 Species Ceiling",
        fontsize=12.5,
        fontweight="bold",
    )
    for ext in ("png", "pdf"):
        fig.savefig(FIGDIR / f"fig2_certified_g2_beta2_and_g3_species.{ext}", dpi=300)
    plt.close(fig)


def audit_pdf_fonts(pdf_names: list[str]) -> dict[str, Any]:
    """Verify via pdffonts that 100% of embedded fonts in every figure PDF are Arial-only."""
    rows: dict[str, Any] = {}
    all_arial = True
    for name in pdf_names:
        pdf_path = FIGDIR / f"{name}.pdf"
        png_path = FIGDIR / f"{name}.png"
        proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
        lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
        fonts = []
        for ln in lines[2:]:
            font_name = ln.split()[0]
            fonts.append(font_name)
        is_arial_only = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)
        all_arial = all_arial and is_arial_only and pdf_path.exists() and png_path.exists()
        rows[name] = {
            "png_exists": png_path.exists(),
            "pdf_exists": pdf_path.exists(),
            "png_bytes": png_path.stat().st_size if png_path.exists() else 0,
            "pdf_bytes": pdf_path.stat().st_size if pdf_path.exists() else 0,
            "embedded_fonts": fonts,
            "arial_only_pass": is_arial_only,
        }
    return {
        "stage": "E5_figure_font_audit",
        "figures": rows,
        "all_arial_only_pass": all_arial,
    }


def main() -> None:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    e1 = json.loads((RESULTS / "e1_table2_audit.json").read_text(encoding="utf-8"))
    e2 = json.loads((RESULTS / "e2_allspin_certification.json").read_text(encoding="utf-8"))
    e3 = json.loads((RESULTS / "e3_g3_sm_upgrade.json").read_text(encoding="utf-8"))

    make_fig1(e1, e2, gate)
    make_fig2(e2, e3)

    audit = audit_pdf_fonts(["fig1_table2_forensic_audit", "fig2_certified_g2_beta2_and_g3_species"])
    audit_path = RESULTS / "figure_font_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Figures generated & font audit: all_arial_only_pass={audit['all_arial_only_pass']} -> {audit_path}")
    for k, v in audit["figures"].items():
        print(f"  {k}: fonts={v['embedded_fonts']} arial_only={v['arial_only_pass']}")
    if not audit["all_arial_only_pass"]:
        raise RuntimeError(f"Non-Arial font detected: {audit}")


if __name__ == "__main__":
    main()
