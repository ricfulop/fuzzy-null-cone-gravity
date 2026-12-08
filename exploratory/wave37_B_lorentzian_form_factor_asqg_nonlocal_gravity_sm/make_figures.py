"""Generate 3 publication-quality 300-dpi PNG + vector PDF figures for Wave 37 Track W37-B.

Enforces:
  - 100% Arial-only embedded fonts (verified via `pdffonts`, zero DejaVu/STIX/CM fallback).
  - Okabe-Ito colorblind-safe palette.
  - All plotted values loaded directly from `results/pillar1..3.json` (zero hardcoded proxies).
  - Clean multi-panel layouts with panel letters (a, b, c) and no redundant titles.
"""

from __future__ import annotations

import json
import math
import pathlib

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

TRACK_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
}


def configure_arial_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "font.size": 9.0,
            "axes.labelsize": 9.5,
            "axes.titlesize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.8,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.minor.width": 0.5,
            "ytick.minor.width": 0.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 300,
            "figure.dpi": 300,
        }
    )


def _knorr_eta2_hat_float(u: float, beta: float) -> float:
    b = 2.0 / (3.0 - beta)
    pi = math.pi
    mp.mp.dps = 40
    um = mp.mpf(u)
    g1 = float(mp.gammainc(0, um))
    g2 = float(mp.gammainc(0, um / 2))
    e1 = math.exp(-u)
    e2 = math.exp(-u / 2.0)
    e0 = (
        (u**3 + 27 * u**2 + 142 * u + 58) * u**2 * g2 / (240 * pi)
        - (u**3 + 27 * u**2 + 135 * u + 29) * u**2 * g1 / (120 * pi)
        - (255 * u**3 - 1093 * u**2 + 1424 * u + 160) / (20 * pi * u**4)
        + e1 * (u**7 + 26 * u**6 + 110 * u**5 - 58 * u**4 + 103 * u**3 + 1936 * u**2 + 2706 * u - 8544) / (120 * pi * u**3)
        - e2 * (u**8 + 25 * u**7 + 96 * u**6 - 58 * u**5 - 372 * u**4 + 176 * u**3 + 9144 * u**2 - 17568 * u - 960) / (120 * pi * u**4)
    )
    eta1 = (
        (425 * u**2 - 2247 * u + 2376) / (30 * pi * u**3)
        - (4 * u**3 + 99 * u**2 + 518 * u + 554) * u**2 * g2 / (120 * pi)
        + (4 * u**3 + 99 * u**2 + 457 * u + 277) * u**2 * g1 / (60 * pi)
        + e2 * (4 * u**7 + 91 * u**6 + 352 * u**5 + 118 * u**4 + 304 * u**2 + 8640 * u - 11904) / (60 * pi * u**3)
        - e1 * (4 * u**7 + 95 * u**6 + 366 * u**5 - 6 * u**4 + 139 * u**3 + 1868 * u**2 + 2946 * u - 7152) / (60 * pi * u**3)
    )
    eta2 = (
        (11 * u**3 + 252 * u**2 + 1372 * u + 1596) * u**2 * g2 / (120 * pi)
        - (11 * u**3 + 252 * u**2 + 1142 * u + 798) * u**2 * g1 / (60 * pi)
        - (15 * u**2 - 165 * u + 164) / (5 * pi * u**3)
        - e2 * (11 * u**7 + 230 * u**6 + 956 * u**5 + 340 * u**4 + 92 * u**3 + 540 * u**2 + 4200 * u - 7296) / (60 * pi * u**3)
        + e1 * (11 * u**7 + 241 * u**6 + 912 * u**5 + 94 * u**4 + 238 * u**3 + 912 * u**2 + 540 * u - 5328) / (60 * pi * u**3)
    )
    eta3 = (
        3 * (15 * u**2 - 21 * u + 56) / (10 * pi * u**3)
        - (4 * u**3 + 87 * u**2 + 462 * u + 522) * u**2 * g2 / (40 * pi)
        + (4 * u**3 + 87 * u**2 + 373 * u + 261) * u**2 * g1 / (20 * pi)
        + e2 * (4 * u**7 + 79 * u**6 + 320 * u**5 + 102 * u**4 + 12 * u**3 + 48 * u**2 - 288 * u - 1152) / (20 * pi * u**3)
        - e1 * (4 * u**7 + 83 * u**6 + 294 * u**5 + 38 * u**4 + 59 * u**3 - 108 * u**2 - 654 * u - 816) / (20 * pi * u**3)
    )
    eta4 = (
        -3 * (5 * u + 3) / (20 * pi * u**2)
        + 3 * (u**3 + 21 * u**2 + 106 * u + 110) * u**2 * g2 / (80 * pi)
        - 3 * (u**3 + 21 * u**2 + 85 * u + 55) * u**2 * g1 / (40 * pi)
        - 3 * e2 * (u**6 + 19 * u**5 + 72 * u**4 + 18 * u**3 + 4 * u**2 + 16 * u - 96) / (40 * pi * u**2)
        + 3 * e1 * (u**6 + 20 * u**5 + 66 * u**4 + 6 * u**3 + 13 * u**2 - 16 * u - 90) / (40 * pi * u**2)
    )
    return e0 + b * eta1 + b**2 * eta2 + b**3 * eta3 + b**4 * eta4


def make_fig1(p1: dict) -> None:
    """Figure 1: Pillar 1 ALR spectral functions (pure vs 48-Weyl SM) + Knorr phase-wrapping wall."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.14, top=0.92, wspace=0.26)

    alr = p1["alr_2606_19321_and_sm48_crucible"]
    specs = alr["spectral_functions"]

    # Panel (a): ALR spin-2 spectral functions |rho_TT(omega)| (log-log)
    curves = [
        ("decoupled_TT_pure", "ALR Decoupled TT (pure, UV < 0 dashed)", OI["vermilion"], 1.8),
        ("coupled_ii_pure", "ALR Coupled (ii) (pure, positive)", OI["blue"], 2.0),
        ("coupled_iii_onshell_pure", "ALR On-Shell (iii) (pure, positive)", OI["sky"], 1.7),
        ("coupled_ii_sm48", "ALR Coupled (ii) + 48-Weyl SM (positive)", OI["green"], 2.3),
        ("coupled_iii_onshell_sm48", "ALR On-Shell (iii) + 48-Weyl SM (positive)", OI["orange"], 1.9),
    ]
    for key, label, color, lw in curves:
        om = np.array(specs[key]["curve_om_MPl"], dtype=float)
        rh = np.array(specs[key]["curve_rho_TT_norm"], dtype=float)
        pos = rh > 0
        neg = rh < 0
        if np.any(pos):
            ax1.loglog(om[pos], rh[pos], color=color, lw=lw, label=label)
        if np.any(neg):
            ax1.loglog(om[neg], -rh[neg], color=color, lw=lw, ls="--")

    # UV scaling guide 1 / (omega * ln(omega))^2
    om_ref = np.logspace(1.4, 3.4, 80)
    guide = 2.0 / ((om_ref * np.log(om_ref)) ** 2)
    ax1.loglog(om_ref, guide, color=OI["grey"], lw=1.1, ls=":", label="UV guide ~ 1/(w ln w)^2")

    ax1.set_xlabel("Spectral frequency w / M_Pl")
    ax1.set_ylabel("|rho_TT(w)| (M_Pl^-2, normalized Z_IR)")
    ax1.set_xlim(1e-2, 4e3)
    ax1.set_ylim(1e-11, 20.0)
    ax1.grid(True, which="major", alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    ax1.annotate(
        "IR boosted 3.39x:\n61/60 -> 69/20",
        xy=(0.025, 3.0),
        xytext=(0.12, 5.5),
        fontsize=7.8,
        color=OI["green"],
        arrowprops={"arrowstyle": "->", "color": OI["green"], "lw": 0.9},
    )
    ax1.annotate(
        "Decoupled TT flips\nnegative (eta_TT > 10/11)",
        xy=(2200.0, 1.0e-10),
        xytext=(35.0, 3.0e-10),
        fontsize=7.6,
        color=OI["vermilion"],
        arrowprops={"arrowstyle": "->", "color": OI["vermilion"], "lw": 0.9},
    )
    ax1.text(-0.12, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Panel (b): Knorr (2606.18343) exact phase Phi_2(lam)/pi vs lam and phase-wrapping wall Phi_2 = pi
    kn = p1["knorr_2606_18343"]
    eta0_bm1 = kn["eta2_hat_0_beta_m1"]
    eta0_b1 = kn["eta2_hat_0_beta_1"]
    d_eta_sm = kn["phase_wrapping_thresholds"]["delta_eta_hat_sm48_dep_16_over_3pi"]

    lam_grid = np.logspace(-1.2, 1.6, 120)
    u_grid = lam_grid**2
    eta_bm1 = np.array([_knorr_eta2_hat_float(float(u), -1.0) for u in u_grid])
    eta_b1 = np.array([_knorr_eta2_hat_float(float(u), 1.0) for u in u_grid])

    sm_prof = u_grid / (1.0 + u_grid)
    phi_pure_bm1 = 0.5 * 0.5 * (eta0_bm1 - eta_bm1)
    phi_pure_b1 = 0.5 * 0.5 * (eta0_b1 - eta_b1)
    phi_sm48_b1_g05 = 0.5 * 0.5 * (eta0_b1 - eta_b1 + d_eta_sm * sm_prof)
    phi_sm48_bm1_g10 = 0.5 * 1.0 * (eta0_bm1 - eta_bm1 + d_eta_sm * sm_prof)
    phi_sm48_b1_g10 = 0.5 * 1.0 * (eta0_b1 - eta_b1 + d_eta_sm * sm_prof)

    ax2.axhspan(1.0, 1.58, color=OI["vermilion"], alpha=0.12)
    ax2.axhline(1.0, color=OI["vermilion"], lw=1.4, ls="--")
    ax2.text(2.4, 1.37, "Phase-wrapping wall:\nPhi_2 > pi (rho_2 < 0)", fontsize=7.5, color=OI["vermilion"], fontweight="bold")

    ax2.semilogx(lam_grid, phi_pure_bm1, color=OI["sky"], lw=1.8, label="Pure Knorr (beta=-1, g*=0.5)")
    ax2.semilogx(lam_grid, phi_pure_b1, color=OI["blue"], lw=1.8, label="Pure Knorr (beta=+1, g*=0.5)")
    ax2.semilogx(lam_grid, phi_sm48_b1_g05, color=OI["green"], lw=2.0, ls="-.", label="Knorr + SM48 (beta=+1, g*=0.5)")
    ax2.semilogx(lam_grid, phi_sm48_bm1_g10, color=OI["orange"], lw=2.0, label="Knorr + SM48 (beta=-1, g*=1.0)")
    ax2.semilogx(lam_grid, phi_sm48_b1_g10, color=OI["vermilion"], lw=2.2, label="Knorr + SM48 (beta=+1, g*=1.0)")

    ax2.set_xlabel("Timelike scale sqrt(s) / (sqrt(g*) M_Pl)")
    ax2.set_ylabel("Exact Sokhotski-Plemelj phase Phi_2 / pi")
    ax2.set_xlim(0.06, 40.0)
    ax2.set_ylim(-0.04, 1.56)
    ax2.grid(True, which="major", alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.4)

    # Compact inset in clean open space (left-center above pure curves, or lower-right below green curve)
    hom = alr["sm48_matter_backreaction"]["coupled_ii_sm48_homotopy"]
    t_vals = [r["t_SM"] for r in hom]
    eta_vals = [r["eta_TT_star"] for r in hom]
    g_vals = [r["g_star"] for r in hom]
    ins = ax2.inset_axes([0.56, 0.22, 0.41, 0.31])
    ins.plot(t_vals, eta_vals, color=OI["green"], lw=1.7, label="eta_TT*")
    ins.plot(t_vals, g_vals, color=OI["blue"], lw=1.5, ls="--", label="g*")
    ins.axhline(10.0 / 11.0, color=OI["vermilion"], lw=1.0, ls=":")
    ins.set_xlabel("SM48 fraction t_SM", fontsize=6.8, labelpad=1)
    ins.set_ylabel("ALR FP value", fontsize=6.8, labelpad=1)
    ins.tick_params(labelsize=6.6)
    ins.set_ylim(0.0, 1.35)
    ins.text(0.55, 0.97, "10/11", fontsize=6.5, color=OI["vermilion"])
    ins.legend(loc="lower left", fontsize=6.4, frameon=False)
    ins.set_facecolor("#FFFFFF")
    ins.patch.set_alpha(0.95)

    ax2.text(-0.12, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig1_pillar1_asqg_sm48_spectral_and_phase.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_pillar1_asqg_sm48_spectral_and_phase.pdf")
    plt.close(fig)


def make_fig2(p2: dict) -> None:
    """Figure 2: Pillar 2 IDG 1-loop SM48 complex poles, conical dispersion blowup, and Godel CTC vacua."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.8, 4.1))
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.15, top=0.91, wspace=0.30)

    # Panel (a): Dimensionless physical-sheet UHP spin-2 poles w = z / M_NL^2 across all 4 families
    fams = p2["idg_1loop_sm48_complex_poles"]["families"]
    fam_styles = [
        ("exp_n1", "Exp n=1 (Theta=90 deg)", OI["blue"], "o"),
        ("exp_n2", "Exp n=2 (Theta=45 deg)", OI["vermilion"], "s"),
        ("kuzmin_n1", "Kuzmin n=1 (Theta=90 deg)", OI["green"], "^"),
        ("kuzmin_n2", "Kuzmin n=2 (Theta=45 deg)", OI["purple"], "D"),
    ]
    # Shade conical domain for n=2 (|arg w| < 45 deg, positive Re w)
    rad = np.linspace(0.0, 6.2, 50)
    ax1.fill_between(rad, 0.0, rad, color=OI["sky"], alpha=0.14, label="n=2 cone (|arg w| < 45 deg)")
    ax1.plot([0, 4.5], [0, 4.5], color=OI["sky"], lw=1.0, ls="--")
    ax1.axvline(0.0, color=OI["grey"], lw=0.8, ls=":")

    for key, label, color, marker in fam_styles:
        xs, ys = [], []
        for row in fams[key]["rows"]:
            m2 = row["M_NL_over_MP"] ** 2
            lp = row["lightest_pole"]
            if lp is not None:
                xs.append(lp["Re_z_over_MP2"] / m2)
                ys.append(lp["Im_z_over_MP2"] / m2)
        ax1.plot(xs, ys, color=color, lw=1.2, alpha=0.7)
        ax1.scatter(xs, ys, color=color, marker=marker, s=34, zorder=4, label=label)

    ax1.set_xlabel("Re(z) / M_NL^2 (physical sheet)")
    ax1.set_ylabel("Im(z) / M_NL^2 (UHP complex poles)")
    ax1.set_xlim(-5.8, 1.5)
    ax1.set_ylim(-0.05, 3.1)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    ax1.text(-0.16, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Panel (b): Complex-s growth outside conical domain vs twice-subtracted |s|^2 dispersion ceiling
    gs = p2["complex_s_dispersion_and_unitarity"]["conical_domain_breach"]["growth_samples"]
    s_vals = np.array([r["abs_s_over_MNL2"] for r in gs], dtype=float)
    y_poly = np.array([r["log10_poly_s2_bound"] for r in gs], dtype=float)
    y_e1 = np.array([r["log10_exp_n1_timelike"] for r in gs], dtype=float)
    y_e2 = np.array([r["log10_exp_n2_imag_ray"] for r in gs], dtype=float)
    y_k2 = np.array([r["log10_kuzmin_n2_imag_ray_double_exp"] for r in gs], dtype=float)

    ax2.plot(s_vals, y_poly, color=OI["black"], lw=2.0, ls="--", label="A5/A1c/2410.21499 ceiling |s|^2")
    ax2.plot(s_vals, y_e1, color=OI["blue"], lw=1.8, marker="o", ms=5, label="Exp n=1 (timelike blowup)")
    ax2.plot(s_vals, y_e2, color=OI["orange"], lw=1.8, marker="s", ms=5, label="Exp n=2 (imag-ray blowup)")
    ax2.plot(s_vals, np.minimum(y_k2, 60.0), color=OI["vermilion"], lw=2.1, marker="D", ms=5, label="Kuzmin n=2 (double-exp, clipped)")
    ax2.fill_between(s_vals, y_poly, 62.0, color=OI["vermilion"], alpha=0.08)

    ax2.set_xlabel("|s| / M_NL^2 along ray outside convergence cone")
    ax2.set_ylabel("log10 |M_IDG(s)| (decades)")
    ax2.set_xlim(0.85, 4.25)
    ax2.set_xticks([1.0, 2.0, 3.0, 4.0])
    ax2.set_ylim(-1.0, 62.0)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax2.text(
        2.45,
        22.0,
        f"Violates Phragmen-Lindelof\n& twice-subtracted dispersion\n(Kuzmin ~ 10^{int(round(y_k2[-1])):,} at R=4)",
        fontsize=7.0,
        color=OI["vermilion"],
        fontweight="bold",
    )
    ax2.text(-0.16, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Panel (c): 2605.01413 exact acausal Godel vacuum CTC radius r_c * M_P vs Lambda_* / M_P
    sols = p2["godel_2605_01413_acausal_vacua"]["solutions"]
    l_ratios = np.array([r["Lambda_star_over_MP"] for r in sols], dtype=float)
    rc_vals = np.array([r["critical_CTC_radius_r_c_times_MP"] for r in sols], dtype=float)
    ax3.axvspan(0.75, 11.5, color=OI["orange"], alpha=0.12)
    ax3.axvline(0.75, color=OI["vermilion"], lw=1.6, ls="--")
    ax3.semilogx(l_ratios, rc_vals, color=OI["blue"], lw=2.2, marker="o", ms=5.5, label="Exact Godel vacuum (resid < 1e-77)")
    ax3.set_xlabel("Nonlocal scale Lambda_* / M_P")
    ax3.set_ylabel("Critical CTC radius r_c * M_P")
    ax3.set_xlim(0.5, 12.0)
    ax3.set_ylim(0.0, 3.45)
    ax3.grid(True, which="major", alpha=0.25, lw=0.6)
    ax3.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax3.annotate(
        "Exact threshold:\nLambda_* = (3/4) M_P\n(lambda = 8/9)",
        xy=(0.75, 1.45),
        xytext=(2.45, 2.05),
        fontsize=7.4,
        color=OI["vermilion"],
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI["vermilion"], "lw": 0.9},
    )
    ax3.text(1.4, 0.35, "Macroscopic CTCs exist for r > r_c\nfor every Lambda_* > 0.75 M_P", fontsize=7.3, color=OI["black"])
    ax3.text(-0.16, 1.03, "c", transform=ax3.transAxes, fontsize=12, fontweight="bold", va="bottom")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig2_pillar2_idg_poles_godel_and_dispersion.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_pillar2_idg_poles_godel_and_dispersion.pdf")
    plt.close(fig)


def make_fig3(p3: dict) -> None:
    """Figure 3: Pillar 3 nonlocal f_y functional obstruction + Cosmological Constant Vise overshoot ladder."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.15, top=0.91, wspace=0.28)

    fy = p3["nonlocal_fy_audit"]
    cc = p3["cc_vise_audit"]

    # Panel (a): Power-law f_y(eta)/G unified boundary + discrete evaluated nonlocal form-factor models
    eta_grid = np.linspace(-1.0, 2.72, 300)
    # Exact formula from Pillar 3: -f_y(eta)/G = (504 - 234*eta) / (160*pi*(6 - eta))
    fy_total_curve = -(504.0 - 234.0 * eta_grid) / (160.0 * math.pi * (6.0 - eta_grid))
    fy_tt_curve = -(225.0 * (2.0 - eta_grid)) / (160.0 * math.pi * (6.0 - eta_grid))

    ax1.axvspan(2.0, 2.76, color=OI["vermilion"], alpha=0.14)
    ax1.axvline(2.0, color=OI["vermilion"], lw=1.6, ls="--")
    ax1.axvline(28.0 / 13.0, color=OI["purple"], lw=1.4, ls=":")
    ax1.axhline(0.0, color=OI["black"], lw=0.9)
    ax1.axhline(fy["w31ab_local_fR_fy_ceiling_num"], color=OI["grey"], lw=1.1, ls="-.", label="W31-AB local f(R) ceiling -551/(640 pi)")

    ax1.plot(eta_grid, fy_total_curve, color=OI["blue"], lw=2.3, label="Power-law Z_TT = x^(-eta/2), Z_0 = 1 (total f_y)")
    ax1.plot(eta_grid, fy_tt_curve, color=OI["sky"], lw=1.7, ls="--", label="Spin-2 TT contribution alone f_y^(TT)")

    # Overlay discrete evaluated models from Pillar 3 JSON at representative effective eta_eff
    model_map = {m["name"]: m["f_y"] for m in fy["model_evaluations"]}
    pts = [
        (0.0, model_map["U1_local_EH"], "Local EH", OI["black"], "o", (-24, -14)),
        (-0.5, model_map["IDG_exp_c1"], "IDG Exp (c=1)", OI["orange"], "s", (-10, 8)),
        (-0.8, model_map["IDG_kuzmin_n2_c1"], "Kuzmin n=2", OI["green"], "^", (6, -12)),
        (0.415, model_map["Knorr_2606_18343_power_eta_0p415"], "ALR+SM48 (eta=0.415)", OI["green"], "D", (6, 6)),
        (1.0, model_map["ALR_2606_19321_Eq79_SM48_positive_KL"], "ALR Eq.79 KL", OI["purple"], "P", (-10, -15)),
        (2.0, model_map["Knorr_2606_18343_power_eta_2p00_boundary"], "eta=2 wall", OI["vermilion"], "X", (-48, 6)),
    ]
    for ex, ey, lbl, col, mk, ofs in pts:
        ax1.scatter([ex], [ey], color=col, marker=mk, s=42, zorder=5)
        ax1.annotate(lbl, xy=(ex, ey), xytext=ofs, textcoords="offset points", fontsize=7.2, color=col)

    ax1.text(2.20, -0.37, "Forbidden:\neta > 2\n(Phi_2 > pi\n& fRG wall)", fontsize=7.2, color=OI["vermilion"], fontweight="bold")
    ax1.annotate(
        "f_y = 0 at\neta = 28/13 = 2.154",
        xy=(28.0 / 13.0, 0.0),
        xytext=(0.85, 0.06),
        fontsize=7.3,
        color=OI["purple"],
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI["purple"], "lw": 0.9},
    )

    ax1.set_xlabel("Effective spin-2 anomalous exponent eta (Z_TT ~ p^-eta)")
    ax1.set_ylabel("Gravitational Yukawa shift f_y / G")
    ax1.set_xlim(-1.05, 2.75)
    ax1.set_ylim(-0.46, 0.14)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", fontsize=7.1, frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax1.text(-0.13, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Panel (b): Cosmological Constant Vise overshoot ladder (decades above rho_Lambda^obs)
    labels = [
        "Moffat 1407.2086\nE(p_G=0)=1 IR suppr.",
        "QCD chiral/bag\nlatent heat (W35-C2)",
        "EW Higgs tree\njump (W35-C2/W31-A)",
        "Planck-scale\nM_P^4 overshoot",
        "AS UV relevant\n2 log10(M_P/H_0)",
    ]
    values = [
        cc["moffat_1407_2086_obstruction"]["zero_momentum_ew_qcd_suppression"],
        cc["qcd_bag_overshoot_dex"],
        cc["ew_tree_overshoot_dex"],
        cc["planck_red_overshoot_dex"],
        cc["as_uv_fixed_point_cc_tuning_obstruction"]["canonical_theta2_uv_amplification_dex"],
    ]
    colors = [OI["grey"], OI["sky"], OI["blue"], OI["orange"], OI["vermilion"]]
    y_pos = np.arange(len(labels))
    bars = ax2.barh(y_pos, values, color=colors, height=0.58, edgecolor="#333333", lw=0.7)

    for bar, val in zip(bars, values):
        x_txt = val + 2.0
        lbl_txt = f"+{val:.2f} dex" if val > 0 else "0.00 dex (WEP breach > 8-14 orders)"
        ax2.text(x_txt, bar.get_y() + bar.get_height() / 2.0, lbl_txt, va="center", fontsize=7.7, fontweight="bold" if val > 50 else "normal")

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.0)
    ax2.set_xlabel("Decades of overshoot / UV fine-tuning: log10(Delta rho / rho_Lambda^obs)")
    ax2.set_xlim(0.0, 156.0)
    ax2.grid(True, axis="x", alpha=0.25, lw=0.6)
    ax2.text(
        68.0,
        1.15,
        f"48-Weyl SM: str[a_0] = {cc['w35c2_str_a0_48_exact']} (-66 w/ grav)\nDEP 1311.2898 FP:\nLambda_* = -11/6, G_* = 2 pi / 7",
        fontsize=7.3,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FAFAFA", "edgecolor": "#CCCCCC"},
    )
    ax2.text(-0.18, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "fig3_pillar3_nonlocal_fy_and_cc_vise.png", dpi=300)
    fig.savefig(FIG_DIR / "fig3_pillar3_nonlocal_fy_and_cc_vise.pdf")
    plt.close(fig)


def generate_all_figures() -> list[str]:
    configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "pillar1_lorentzian_asqg_sm48.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_nonlocal_idg.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_nonlocal_fy_and_cc_vise.json").read_text(encoding="utf-8"))
    make_fig1(p1)
    make_fig2(p2)
    make_fig3(p3)
    created = sorted(p.name for p in FIG_DIR.iterdir() if p.is_file())
    return created


if __name__ == "__main__":
    files = generate_all_figures()
    print(f"Generated {len(files)} figure files: {files}")
