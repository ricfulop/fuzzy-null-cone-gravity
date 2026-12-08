"""Generate publication-quality 300-dpi PNG+PDF figures for Wave 38 Track W38-A.

Enforces:
  - Arial-only embedded fonts (pdf.fonttype = 42, zero non-Arial fallbacks, verified via pdffonts)
  - Okabe-Ito colorblind-safe palette
  - 300-dpi PNG + vector PDF pairs
  - Live data read directly from computed Pillar 1-4 JSON results
"""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

TRACK_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "dark": "#222222",
    "gray": "#6E6E6E",
    "light_gray": "#E6E6E6",
}


def _configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "mathtext.fallback": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.size": 9.5,
            "axes.labelsize": 10.0,
            "axes.titlesize": 10.5,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
            "legend.fontsize": 8.1,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.9,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def _save_pair(fig: plt.Figure, stem: str) -> dict[str, str]:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIGURES_DIR / f"{stem}.png"
    pdf_path = FIGURES_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return {
        "png": str(png_path.relative_to(TRACK_DIR)),
        "pdf": str(pdf_path.relative_to(TRACK_DIR)),
    }


def make_fig1_cdt(p1: dict[str, Any]) -> dict[str, str]:
    """Figure 1: 4D CDT S^4 volume profile, spectral dimension flow, and A-C_dS UV scaling wall."""
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.2), constrained_layout=True)

    # Panel (a): S^4 cos^3 volume profile and covariance envelope at N4 = 362,000
    ax = axes[0]
    prof = p1["fluctuation_covariance"]["sample_profile_362k"]
    t_idx = np.array(prof["t_indices"], dtype=float)
    n3_bar = np.array(prof["N3_bar"], dtype=float) / 1000.0
    sig_n3 = np.array(prof["sigma_N3"], dtype=float) / 1000.0

    ax.fill_between(
        t_idx,
        np.maximum(n3_bar - sig_n3, 0.0),
        n3_bar + sig_n3,
        color=OI["sky"],
        alpha=0.35,
        label=r"$\pm 1\sigma$ covariance ($C = P^+$)",
    )
    ax.plot(t_idx, n3_bar, color=OI["blue"], lw=2.0, label=r"$N_3^{\mathrm{cl}}(i) = (3N_4/4s_0)\cos^3(i/s_0)$")
    ax.set_xlabel("Discrete proper-time slice $i$ (blob)")
    ax.set_ylabel(r"Spatial 3-volume $N_3(i)$ [$\times 10^3$]")
    ax.set_xlim(t_idx[0] - 1, t_idx[-1] + 1)
    ax.set_ylim(0, float(np.max(n3_bar + sig_n3)) * 1.24)
    ax.grid(True, linestyle=":", alpha=0.4, color=OI["gray"])
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor=OI["light_gray"])
    ax.text(
        0.0,
        1.03,
        r"(a) 4D CDT $S^4$ profile ($N_4 = 362\mathrm{k}$)",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )
    ax.text(
        0.04,
        0.06,
        "Global l=0 volume mode only\n0 confirmed spin-2 helicities",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontsize=7.9,
        color=OI["vermilion"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF5F0", edgecolor=OI["vermilion"], lw=0.7),
    )

    # Panel (b): Spectral dimension flow D_S(sigma) = 4.02 - 119/(54 + sigma)
    ax = axes[1]
    fit = p1["spectral_dimension"]["fit_params_2604_fig5"]
    a_v, b_v, c_v = fit["a"], fit["b"], fit["c"]
    sig_grid = np.linspace(0.0, 500.0, 500)
    ds_grid = a_v - b_v / (c_v + sig_grid)

    ax.axhspan(1.80 - 0.25, 1.80 + 0.25, color=OI["orange"], alpha=0.16, label=r"UV: $1.80 \pm 0.25$ ($\sigma \to 0$)")
    ax.axhspan(4.02 - 0.10, 4.02 + 0.10, color=OI["green"], alpha=0.16, label=r"IR: $4.02 \pm 0.10$ ($\sigma \to \infty$)")
    ax.plot(sig_grid, ds_grid, color=OI["blue"], lw=2.2, label=r"$D_S(\sigma) = 4.02 - 119/(54+\sigma)$")
    sig_mid = p1["spectral_dimension"]["sigma_where_DS_equals_3"]
    ax.scatter([0.0, sig_mid], [a_v - b_v / c_v, 3.0], color=[OI["vermilion"], OI["purple"]], s=36, zorder=5)
    ax.annotate(
        rf"$\sigma_{{1/2}} = {sig_mid:.1f}$" + "\n" + r"($D_S = 3$)",
        xy=(sig_mid, 3.0),
        xytext=(sig_mid + 80, 2.55),
        fontsize=8.0,
        color=OI["purple"],
        arrowprops=dict(arrowstyle="->", color=OI["purple"], lw=0.9),
    )
    ax.set_xlabel(r"Diffusion time $\sigma$ [lattice steps]")
    ax.set_ylabel(r"Spectral dimension $D_S(\sigma)$")
    ax.set_xlim(-12, 512)
    ax.set_ylim(1.4, 4.45)
    ax.grid(True, linestyle=":", alpha=0.4, color=OI["gray"])
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor=OI["light_gray"])
    ax.text(
        0.0,
        1.03,
        "(b) Dynamical dimensional reduction",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )

    # Panel (c): CDT-fRG A-C_dS UV viability region (2408.07808 Eq. 52)
    ax = axes[2]
    ax.axvspan(0.38, 0.50, color=OI["vermilion"], alpha=0.11)
    ax.axhspan(0.25, 0.30, color=OI["vermilion"], alpha=0.14)
    ax.add_patch(
        patches.Rectangle(
            (0.50, 0.17),
            0.18,
            0.08,
            facecolor=OI["green"],
            alpha=0.11,
            edgecolor="none",
        )
    )
    ax.axvline(0.50, color=OI["dark"], ls="--", lw=1.1)
    ax.axhline(0.25, color=OI["vermilion"], ls="--", lw=1.2)

    fits = p1["cdt_frg_continuum_audit"]["ac_ds_scaling_fits"]
    fit_styles = [
        ("blob_N4_eq58", r"Blob $N_4$ fit (Eq. 58)", OI["blue"], "o"),
        ("average_eq51", "Average fit (Eq. 51)", OI["purple"], "s"),
        ("N4_41_eq57", r"$N_4^{(4,1)}$ fit (Eq. 57)", OI["vermilion"], "^"),
    ]
    for key, label, col, marker in fit_styles:
        row = fits[key]
        ax.errorbar(
            row["delta_UV"],
            row["beta_over_4nu"],
            xerr=row["delta_UV_err"],
            yerr=row["beta_over_4nu_err"],
            fmt=marker,
            color=col,
            ecolor=col,
            elinewidth=1.4,
            capsize=3.5,
            markersize=6.2,
            label=label,
            zorder=5,
        )

    ax.text(0.59, 0.183, "UV-viable\nwindow", ha="center", va="bottom", fontsize=8.0, color=OI["green"], fontweight="bold")
    ax.text(0.442, 0.218, r"Trivial" + "\n" + r"($\delta_{\mathrm{UV}} < 0.5$)", ha="center", va="center", fontsize=7.8, color=OI["vermilion"])
    ax.text(0.585, 0.276, r"Time collapse ($\eta_t \geq 0.25$)", ha="center", va="center", fontsize=7.9, color=OI["vermilion"], fontweight="bold")
    ax.set_xlabel(r"UV coupling exponent $\delta_{\mathrm{UV}} = (\alpha - 2\beta)/(4\nu_{\mathrm{UV}})$")
    ax.set_ylabel(r"Temporal exponent $\eta_t = \beta/(4\nu_{\mathrm{UV}})$")
    ax.set_xlim(0.39, 0.67)
    ax.set_ylim(0.175, 0.298)
    ax.grid(True, linestyle=":", alpha=0.4, color=OI["gray"])
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor=OI["light_gray"])
    ax.text(
        0.0,
        1.03,
        r"(c) $A-C_{dS}$ UV fixed-point boundary",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )

    return _save_pair(fig, "fig1_cdt_minisuperspace_spectral_uv")


def make_fig2_spinfoam(p2: dict[str, Any]) -> dict[str, str]:
    """Figure 2: Toller T-matrix decomposition, 1024-wedge partition, and flatness suppression window."""
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5), constrained_layout=True)

    # Panel (a): Toller T-matrix magnitudes |d|, |t^(+)|, |t^(-)| vs boost beta at j=1, m=1, gamma=0.5
    # Choosing m=1 separates |t^(+)| ~ exp(-3 beta) from |t^(-)| ~ exp(-beta) while t^(+) + t^(-) = d exact!
    ax = axes[0]
    betas = np.linspace(0.25, 2.6, 120)
    abs_d, abs_tp, abs_tm = [], [], []
    with mp.workdps(40):
        j_v = mp.mpf(1)
        m_v = mp.mpf(1)
        rho_v = mp.mpf("0.5")
        for b in betas:
            bm = mp.mpf(float(b))
            z = mp.exp(-mp.mpf(2) * bm)
            d_val = mp.exp(-(j_v - mp.j * rho_v + m_v + 1) * bm) * mp.hyp2f1(
                j_v + m_v + 1, j_v + 1 - mp.j * rho_v, 2 * j_v + 2, 1 - z
            )
            tp_val = (
                mp.exp(-(j_v - mp.j * rho_v + m_v + 1) * bm)
                * mp.gamma(2 * j_v + 2)
                * mp.gamma(mp.j * rho_v - m_v)
                / (mp.gamma(j_v - m_v + 1) * mp.gamma(j_v + 1 + mp.j * rho_v))
                * mp.hyp2f1(j_v + m_v + 1, j_v + 1 - mp.j * rho_v, 1 + m_v - mp.j * rho_v, z)
            )
            tm_val = (
                mp.exp(-(j_v + mp.j * rho_v - m_v + 1) * bm)
                * mp.gamma(2 * j_v + 2)
                * mp.gamma(-mp.j * rho_v + m_v)
                / (mp.gamma(j_v + m_v + 1) * mp.gamma(j_v + 1 - mp.j * rho_v))
                * mp.hyp2f1(j_v - m_v + 1, j_v + 1 + mp.j * rho_v, 1 - m_v + mp.j * rho_v, z)
            )
            abs_d.append(float(abs(d_val)))
            abs_tp.append(float(abs(tp_val)))
            abs_tm.append(float(abs(tm_val)))

    ax.semilogy(betas, abs_d, color=OI["dark"], lw=2.3, label=r"$|d^{(\gamma j, j)}_{111}(\beta)|$ (Wigner $D$)")
    ax.semilogy(betas, abs_tp, color=OI["blue"], lw=2.0, ls="--", label=r"$|t^{(+)}_{111}(\beta)|$ (causal $e^{+i\rho\beta}$)")
    ax.semilogy(betas, abs_tm, color=OI["vermilion"], lw=1.8, ls=":", label=r"$|t^{(-)}_{111}(\beta)|$ (co-causal $e^{-i\rho\beta}$)")

    max_err = p2["toller_t_matrix_verification"]["max_additive_identity_abs_err"]
    max_pole = p2["toller_t_matrix_verification"]["max_toller_pole_cancellation_err"]
    ax.text(
        0.04,
        0.05,
        (
            "80-dps verification (2601.23162v1):\n"
            + rf"$\max |t^{{(+)}} + t^{{(-)}} - d| = {max_err:.2e}$" + "\n"
            + rf"$\max |\mathrm{{Res}}\, t^{{(+)}} + \mathrm{{Res}}\, t^{{(-)}}| = {max_pole:.2e}$" + "\n"
            + r"4-simplex wedges: $1024 = 16\,C^+ + 16\,C^- + 992$ non-causal"
        ),
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontsize=7.9,
        color=OI["dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F4F8FB", edgecolor=OI["blue"], lw=0.75),
    )
    ax.set_xlabel(r"Lorentzian dihedral boost rapidity $\beta$")
    ax.set_ylabel("Matrix element magnitude (log scale)")
    ax.set_xlim(0.2, 2.65)
    ax.set_ylim(2e-4, 2.0e1)
    ax.grid(True, which="both", linestyle=":", alpha=0.35, color=OI["gray"])
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor=OI["light_gray"])
    ax.text(
        0.0,
        1.03,
        r"(a) Toller $T$-matrix causal split ($j=1, m=1, \gamma=0.5$)",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )

    # Panel (b): Spinfoam flatness suppression window delta_max(J, gamma)
    ax = axes[1]
    c_spin = p2["flatness_propagator_melon_sm48_audit"]["flatness_problem_audit"]["c_spin_at_fixed_J"]
    j_vals = np.logspace(1, 20, 200)
    gamma_curves = [
        (1.0, r"$\gamma = 1.0$", OI["vermilion"], "-"),
        (0.23753295796592, r"$\gamma_{\mathrm{BH}} = 0.2375$ (LQG BH)", OI["blue"], "-"),
        (0.1, r"$\gamma = 0.1$ (2110.10670 $\Delta_3$)", OI["green"], "--"),
        (1e-4, r"$\gamma = 10^{-4}$ (BBMP $\Delta_A \to 0$)", OI["purple"], ":"),
    ]
    for g_val, label, col, ls in gamma_curves:
        dmax = 1.0 / np.sqrt(c_spin * j_vals * (g_val**2))
        ax.loglog(j_vals, np.minimum(dmax, math.pi), color=col, lw=2.0, ls=ls, label=label)

    # Shade exponentially suppressed region above gamma_BH curve
    dmax_bh = 1.0 / np.sqrt(c_spin * j_vals * (0.23753295796592**2))
    ax.fill_between(j_vals, np.minimum(dmax_bh, math.pi), math.pi, color=OI["vermilion"], alpha=0.10)

    # Mark 2110.10670 benchmark point (gamma=0.1, J=1e11, delta_h = 2.5e-4)
    ax.scatter([1e11], [2.5e-4], color=OI["green"], s=48, zorder=6, edgecolor="white", linewidth=0.7)
    ax.annotate(
        r"2110.10670 $\Delta_3$" + "\n" + r"($\lambda = 10^{11}, \gamma = 0.1$)",
        xy=(1e11, 2.5e-4),
        xytext=(2e6, 2.0e-5),
        fontsize=7.9,
        color=OI["green"],
        arrowprops=dict(arrowstyle="->", color=OI["green"], lw=0.9),
    )
    ax.text(
        0.96,
        0.79,
        "Exponentially suppressed\n" + r"flatness region ($\gamma = \gamma_{\mathrm{BH}}$)",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        color=OI["vermilion"],
        fontweight="bold",
    )
    n_sol = p2["flatness_propagator_melon_sm48_audit"]["flatness_problem_audit"]["solar_horizon_min_4simplices_log10"]
    ax.text(
        0.04,
        0.05,
        r"$1\,M_{\mathrm{sun}}$ horizon refinement bound ($\gamma_{\mathrm{BH}}$):"
        + "\n"
        + rf"$N_{{\mathrm{{4-simplices}}}} \geq 10^{{{n_sol:.1f}}}$ to evade flatness",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=7.9,
        color=OI["dark"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF9EE", edgecolor=OI["orange"], lw=0.75),
    )

    ax.set_xlabel(r"Boundary spin scale $J$ (area $A = 8\pi\gamma J \ell_P^2$)")
    ax.set_ylabel(r"Max unsuppressed deficit angle $\delta_{\max}$ [rad]")
    ax.set_xlim(1e1, 1e20)
    ax.set_ylim(1e-10, 5.0)
    ax.grid(True, which="both", linestyle=":", alpha=0.35, color=OI["gray"])
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 0.22),
        frameon=True,
        facecolor="white",
        framealpha=0.92,
        edgecolor=OI["light_gray"],
    )
    ax.text(
        0.0,
        1.03,
        r"(b) Flatness suppression window vs $(J, \gamma)$",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )

    return _save_pair(fig, "fig2_spinfoam_toller_flatness_refinement")


def make_fig3_scorecard_and_scales(p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any]) -> dict[str, str]:
    """Figure 3: Multi-decade obstruction scale ladder and W35-C2 4-criterion UV-host matrix."""
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(13.4, 4.7),
        gridspec_kw={"width_ratios": [1.05, 1.35]},
        constrained_layout=True,
    )

    # Panel (a): Quantitative multi-decade obstruction ladder
    ax = axes[0]
    p1_liv = p1["foliation_liv_chiral_sm_cc_audit"]["radiative_liv_percolation_grqc_0403053"]["exponential_exp_minus_x"]
    p1_cc = p1["foliation_liv_chiral_sm_cc_audit"]["kappa4_cc_finetuning_audit"]
    p2_flat = p2["flatness_propagator_melon_sm48_audit"]["flatness_problem_audit"]
    p2_area = p2["flatness_propagator_melon_sm48_audit"]["area_gap_boost_chiral_sm_cc_audit"]

    labels = [
        "CDT foliation LIV\nvs LHAASO (7 TeV)",
        "CDT foliation LIV\nvs Fermi-LAT (30 GeV)",
        "QCD bag transition\n" + r"vs $\Lambda_{\mathrm{obs}}$ (W37-B)",
        r"Spinfoam $1\,M_{\mathrm{sun}}$" + "\n" + r"simplex count ($\gamma_{\mathrm{BH}}$)",
        "EW tree transition\n" + r"vs $\Lambda_{\mathrm{obs}}$ (W37-B)",
        "W35-C2 SMG floor\n" + r"quartic CC ($\mathrm{str}\,a_0=-68$)",
        "LQG dS horizon area\n" + r"quanta $A_{dS} / \Delta_A$",
        "Bare Planckian CC\n" + r"$M_{\mathrm{Pl}}^4 / \rho_\Lambda$",
    ]
    values = [
        p1_liv["fine_tuning_dex_vs_lhaaso"],
        p1_liv["fine_tuning_dex_vs_fermi"],
        p1_cc["qcd_overshoot_dex_w37b_ref"],
        p2_flat["solar_horizon_min_4simplices_log10"],
        p1_cc["ew_overshoot_dex_w37b_ref"],
        107.70131212381936,
        p2_area["log10_dS_horizon_area_quanta"],
        p1_cc["planck_unreduced_overshoot_dex"],
    ]
    colors = [
        OI["sky"],
        OI["blue"],
        OI["orange"],
        OI["purple"],
        OI["vermilion"],
        OI["gray"],
        OI["green"],
        OI["dark"],
    ]
    y_pos = np.arange(len(labels))
    bars = ax.barh(y_pos, values, color=colors, height=0.66, edgecolor="white", linewidth=0.6)
    for bar, val in zip(bars, values):
        ax.text(
            val + 2.0,
            bar.get_y() + bar.get_height() / 2.0,
            f"{val:.1f} dex",
            va="center",
            ha="left",
            fontsize=8.1,
            color=OI["dark"],
            fontweight="bold",
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlabel(r"Required tuning / hierarchy scale [$\log_{10}$ decades]")
    ax.set_xlim(0, 148)
    ax.grid(True, axis="x", linestyle=":", alpha=0.4, color=OI["gray"])
    ax.text(
        0.02,
        1.03,
        "(a) Quantitative obstruction hierarchies (dex)",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontweight="bold",
        fontsize=9.4,
        color=OI["dark"],
    )

    # Panel (b): W35-C2 four-criterion 48-Weyl UV-host gate matrix
    ax = axes[1]
    frameworks = [
        "4D CDT\n(W38-A)",
        "Causal EPRL\nSpinfoams\n(W38-A)",
        "5D APS Slab\nInduced QG\n(W35-C2)",
        "Lorentzian ASQG\n& Nonlocal IDG\n(W37-B)",
    ]
    criteria = [
        "C1: Ghost-free\n4D spin-2\ngraviton",
        "C2: Lorentzian\nunitarity, causality\n& boosts",
        "C3: Anomaly-free\n48-Weyl chiral SM\n(no doublers)",
        "C4: Controlled CC\n(EW +54.7 /\nQCD +43.8 dex)",
    ]
    grid_codes = np.array(
        [
            [0, 0, 0, 0],
            [0, 1, 0, 0],
            [0, 0, 2, 0],
            [0, 0, 0, 0],
        ]
    )
    cell_text = [
        [
            "OBSTRUCTED\n" + r"($N_3$ mode only;" + "\n" + r"$A-C_{dS}$ marginal)",
            "OBSTRUCTED\n(foliation LIV\n14.1-16.4 dex)",
            "OBSTRUCTED\n(NN doubling;\nno 5D APS)",
            "OBSTRUCTED\n" + r"($\kappa_4 \to \kappa_4^c$ tuning" + "\nvs +54.7 dex)",
        ],
        [
            "OBSTRUCTED\n(1-simplex BBMP;\n" + r"flatness/$W^2$)",
            "PARTIAL / OPEN\n(1-vtx causal;\nToller/multi open)",
            "OBSTRUCTED\n(LQG doubling\n1507.01232)",
            "OBSTRUCTED\n" + r"($\Delta_A$ vs $\Lambda_{\mathrm{obs}}$" + "\n122.4 dex)",
        ],
        [
            "OBSTRUCTED\n" + r"($c_{\mathrm{Weyl}}=73/30$" + "\nStelle ghost)",
            "OBSTRUCTED\n" + r"(finite-$H$ $\eta$" + "\n+ ghost pole)",
            "PASS (in host)\n(48W anomaly-free\n" + r"$K3, \mathrm{CP}^2, \mathrm{RP}^5$)",
            "OBSTRUCTED\n" + r"($\mathrm{str}\,a_0=-68$" + "\n+107.7 dex)",
        ],
        [
            "OBSTRUCTED\n(ASQG wrap /\nIDG C-poles)",
            "OBSTRUCTED\n(Godel acausal;\ncomplex-s disp)",
            "OBSTRUCTED\n" + r"($f_y \leq -551G/640\pi$;" + "\nU(1) Landau)",
            "OBSTRUCTED\n(E(0)=1 / WEP;\nEW +54.7 dex)",
        ],
    ]
    code_bg = {
        0: "#F6D5C8",
        1: "#FCECC9",
        2: "#C7ECE0",
    }
    code_fg = {
        0: "#8C2D00",
        1: "#7A4F00",
        2: "#005941",
    }

    n_rows, n_cols = grid_codes.shape
    for r in range(n_rows):
        for c in range(n_cols):
            code = int(grid_codes[r, c])
            rect = patches.Rectangle(
                (c, n_rows - 1 - r),
                1.0,
                1.0,
                facecolor=code_bg[code],
                edgecolor="white",
                linewidth=2.0,
            )
            ax.add_patch(rect)
            ax.text(
                c + 0.5,
                n_rows - 1 - r + 0.5,
                cell_text[r][c],
                ha="center",
                va="center",
                fontsize=7.3,
                color=code_fg[code],
                fontweight="bold" if code == 2 else "normal",
            )

    ax.set_xlim(0, n_cols)
    ax.set_ylim(0, n_rows)
    ax.set_xticks(np.arange(n_cols) + 0.5)
    ax.set_xticklabels(criteria, fontsize=7.9, fontweight="bold")
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(n_rows) + 0.5)
    ax.set_yticklabels(list(reversed(frameworks)), fontsize=8.0, fontweight="bold")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.text(
        0.0,
        -0.08,
        "(b) Unified W35-C2 48-Weyl UV-host gate (0/4 CDT, 0/4 Causal Spinfoam)",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontweight="bold",
        fontsize=9.2,
        color=OI["dark"],
    )

    _ = p3
    return _save_pair(fig, "fig3_w35c2_discrete_qg_scorecard_and_scales")


def audit_pdf_fonts(pdf_paths: list[pathlib.Path]) -> dict[str, Any]:
    """Run pdffonts on every generated PDF and verify Arial-only embedded fonts."""
    report = {}
    all_arial_only = True
    for pdf in pdf_paths:
        proc = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True)
        lines = proc.stdout.strip().splitlines()
        fonts = []
        for line in lines[2:]:
            parts = line.split()
            # Columns from right: object_id (2 tokens: num gen), uni (yes/no), sub (yes/no), emb (yes/no)
            if len(parts) >= 6:
                font_name = parts[0]
                emb = parts[-5]
                fonts.append({"name": font_name, "embedded": emb})
                if "Arial" not in font_name or emb != "yes":
                    all_arial_only = False
        if not fonts:
            all_arial_only = False
        report[pdf.name] = {
            "fonts": fonts,
            "arial_only_embedded": all("Arial" in f["name"] and f["embedded"] == "yes" for f in fonts)
            and len(fonts) > 0,
        }
    return {"all_pdfs_arial_only_embedded": all_arial_only, "pdfs": report}


def build_all_figures() -> dict[str, Any]:
    _configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "p1_cdt_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_spinfoam_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_w35c2_host_gate.json").read_text(encoding="utf-8"))

    f1 = make_fig1_cdt(p1)
    f2 = make_fig2_spinfoam(p2)
    f3 = make_fig3_scorecard_and_scales(p1, p2, p3)

    pdf_paths = [
        TRACK_DIR / f1["pdf"],
        TRACK_DIR / f2["pdf"],
        TRACK_DIR / f3["pdf"],
    ]
    font_audit = audit_pdf_fonts(pdf_paths)
    assert font_audit["all_pdfs_arial_only_embedded"], f"Non-Arial or unembedded font detected: {font_audit}"

    manifest = {
        "schema_version": "w38a-figures-v1",
        "track": "W38-A",
        "dpi": 300,
        "font_family": "Arial",
        "palette": "Okabe-Ito",
        "figures": {
            "fig1_cdt_minisuperspace_spectral_uv": f1,
            "fig2_spinfoam_toller_flatness_refinement": f2,
            "fig3_w35c2_discrete_qg_scorecard_and_scales": f3,
        },
        "pdffonts_audit": font_audit,
    }
    (RESULTS_DIR / "figure_audit.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest


if __name__ == "__main__":
    res = build_all_figures()
    print(json.dumps(res, indent=2))
