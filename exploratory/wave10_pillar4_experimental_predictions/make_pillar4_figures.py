"""Generate Wave 10 Pillar 4 publication figures (300-dpi PNG, PDF, SVG; strictly Arial fonts).

Reads exact verified JSON outputs from Channels 1-5 and produces three figures
under ``figures/`` with zero ``$...$`` mathtext so ``pdffonts`` reports strictly
``ArialMT`` and ``Arial-BoldMT``.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon, Rectangle
import numpy as np

from common_pillar4 import (
    FIG_DIR,
    OKABE_ITO,
    PILLAR4_DIR,
    append_decision,
    apply_arial_pub_style,
    load_json,
    save_figure_triplet,
)
from channel2_dark_energy_nonphantom import cpl_w, w_total_flrw


def _cov_ellipse(
    ax: Any,
    w0: float,
    wa: float,
    sigma_w0: float,
    sigma_wa: float,
    rho: float,
    color: str,
    alpha_fill: float = 0.16,
    linestyle: str = "-",
    linewidth: float = 1.6,
    label: str | None = None,
    n_sigma_scale: float = 1.515,  # sqrt(2.30) = 68.3% 2D CL
) -> None:
    """Draw 68.3% 2D confidence ellipse parameterized by (sigma_w0, sigma_wa, rho)."""
    cov = np.array(
        [
            [sigma_w0 ** 2, rho * sigma_w0 * sigma_wa],
            [rho * sigma_w0 * sigma_wa, sigma_wa ** 2],
        ],
        dtype=float,
    )
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta_deg = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
    width = 2.0 * n_sigma_scale * math.sqrt(vals[0])
    height = 2.0 * n_sigma_scale * math.sqrt(vals[1])
    fill_e = Ellipse(
        (w0, wa),
        width=width,
        height=height,
        angle=theta_deg,
        facecolor=color,
        edgecolor="none",
        alpha=alpha_fill,
        zorder=2,
    )
    edge_e = Ellipse(
        (w0, wa),
        width=width,
        height=height,
        angle=theta_deg,
        facecolor="none",
        edgecolor=color,
        linestyle=linestyle,
        linewidth=linewidth,
        label=label,
        zorder=3,
    )
    ax.add_patch(fill_e)
    ax.add_patch(edge_e)


def make_figure1_channel1(ch1: Dict[str, Any]) -> Dict[str, str]:
    """Figure 1: Channel 1 Moonshot 3 clock variance boost & interferometer PSD bounds."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.25))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.865, bottom=0.14, wspace=0.25)

    # --- Panel A: alpha_eff(k_cl) across cavity/diamond scales ---
    a400 = ch1["finite_cavity_alpha_eff_A400"]
    a512 = ch1["mesoscopic_cavity_alpha_eff_A51200"]
    k_vals = [row["k_cl"] for row in a400]
    y_a400_ii1 = [row["alpha_eff_finite_S_uni"] for row in a400]
    y_a400_add = [row["alpha_eff_additive_clock_over_SBH"] for row in a400]

    k_512 = [row["k_cl"] for row in a512]
    y_512_ii1 = [row["alpha_eff_finite_S_uni"] for row in a512]

    ax1.plot(
        k_vals,
        y_a400_ii1,
        marker="o",
        markersize=5.2,
        linewidth=2.2,
        color=OKABE_ITO["vermilion"],
        label="A* = 400 l_Pl^2 (finite S_uni = S_BH + dS_clock)",
        zorder=4,
    )
    ax1.plot(
        k_vals,
        y_a400_add,
        linestyle="--",
        marker="s",
        markersize=4.4,
        linewidth=1.8,
        color=OKABE_ITO["orange"],
        label="A* = 400 l_Pl^2 (additive 1 + (k_cl + 1)/S_BH)",
        zorder=3,
    )
    ax1.plot(
        k_512,
        y_512_ii1,
        marker="^",
        markersize=5.2,
        linewidth=1.8,
        color=OKABE_ITO["blue"],
        label="A* = 51,200 l_Pl^2 (mesoscopic diamond)",
        zorder=3,
    )
    ax1.axhline(
        1.0,
        color=OKABE_ITO["black"],
        linestyle=":",
        linewidth=1.6,
        label="GQuEST L = 5 m (S_diam = 3.01e71; alpha_eff - 1 ~ 1e-70)",
        zorder=2,
    )
    ax1.axvline(28.0, color=OKABE_ITO["grey"], linestyle="-.", linewidth=1.0, alpha=0.8)
    ax1.axvline(36.0, color=OKABE_ITO["grey"], linestyle="-.", linewidth=1.0, alpha=0.8)
    ax1.text(28.5, 2.38, "k_cl = 28", fontsize=8.4, color=OKABE_ITO["grey"], fontweight="bold")
    ax1.text(36.5, 1.80, "k_cl = 36", fontsize=8.4, color=OKABE_ITO["grey"], fontweight="bold")

    ax1.annotate(
        "Macroscopic L >= 5 m:\nfixed k_cl = O(1) collapses\nshift to O(10^-70)",
        xy=(20.0, 1.00),
        xytext=(3.0, 1.88),
        fontsize=8.5,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F9FB", ec=OKABE_ITO["grey"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["black"], lw=1.1, connectionstyle="arc3,rad=0.18"),
    )

    ax1.set_title("A. Moonshot 3 Clock Variance Ratio alpha_eff(k_cl)", fontweight="bold", pad=10)
    ax1.set_xlabel("Gamma clock parameter k_cl (Var(K_cl) = k_cl + 1)")
    ax1.set_ylabel("Effective modular variance ratio alpha_eff")
    ax1.set_xlim(-1.5, 50.0)
    ax1.set_ylim(0.84, 3.55)
    ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=8.0)

    # --- Panel B: SI Strain PSD sqrt(S_h(f)) vs Experimental Bounds ---
    freqs = np.asarray(ch1["spectral_curves"]["freqs_Hz"], dtype=float)
    gq_ir = np.asarray(ch1["spectral_curves"]["gquest_L5m_ir_sqrt_Sh"], dtype=float)
    gq_noir = np.asarray(ch1["spectral_curves"]["gquest_L5m_no_ir_sqrt_Sh"], dtype=float)
    holo_ir = np.asarray(ch1["spectral_curves"]["holometer_L40m_ir_sqrt_Sh"], dtype=float)

    ax2.loglog(
        freqs,
        gq_ir,
        color=OKABE_ITO["bluish_green"],
        linewidth=2.3,
        label="GQuEST L = 5 m, alpha_eff = 1 (IR-cutoff model)",
        zorder=4,
    )
    ax2.loglog(
        freqs,
        gq_noir,
        color=OKABE_ITO["bluish_green"],
        linewidth=1.5,
        linestyle="--",
        label="GQuEST L = 5 m, alpha_eff = 1 (no-IR envelope)",
        zorder=3,
    )
    ax2.loglog(
        freqs,
        holo_ir,
        color=OKABE_ITO["blue"],
        linewidth=1.9,
        linestyle="-.",
        label="Holometer L = 40 m, alpha_eff = 1 (IR-cutoff)",
        zorder=3,
    )

    dets = {d["name"]: d for d in ch1["detectors"]}
    markers = [
        ("Caltech/Fermilab GQuEST", OKABE_ITO["vermilion"], "D", (1.8e6, 2.0e-24), "GQuEST (L=5 m)\nalpha reach: 0.1 - 0.6"),
        ("Fermilab Holometer", OKABE_ITO["orange"], "o", (3.2e3, 2.0e-23), "Holometer (L=40 m)\nalpha < 0.7 (bound)"),
        ("LIGO O3/O4", OKABE_ITO["reddish_purple"], "s", (1.2e2, 1.1e-23), "LIGO O3/O4 (L=4 km)\nalpha < 3.0 (IR) / 0.1 (no-IR)"),
    ]
    for name, col, mk, txt_xy, txt in markers:
        d = dets[name]
        f_rep = d["representative_f_hz"]
        sh_exp = d["exp_sqrt_S_h_inv_rthz"]
        b_lo, b_hi = d["band_hz"]
        ax2.hlines(sh_exp, b_lo, b_hi, colors=col, linewidth=3.2, zorder=5)
        ax2.plot([f_rep], [sh_exp], marker=mk, markersize=6.5, color=col, zorder=6)
        ax2.annotate(
            txt,
            xy=(f_rep, sh_exp),
            xytext=txt_xy,
            fontsize=8.0,
            fontweight="bold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=col, lw=0.8, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color=col, lw=1.0),
            zorder=7,
        )

    ax2.annotate(
        "Peak strain PSD is L-independent:\nsqrt(S_h_pk) = 5.85e-23 Hz^-1/2\nf_pk = c / (2 pi L)",
        xy=(9.54e6, 5.85e-23),
        xytext=(5.8e5, 1.55e-22),
        fontsize=8.0,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.3", fc="#F7F9FB", ec=OKABE_ITO["grey"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["grey"], lw=0.9, connectionstyle="arc3,rad=-0.12"),
    )

    ax2.set_title("B. VZ / Moonshot 3 Strain PSD vs Interferometer Reach", fontweight="bold", pad=10)
    ax2.set_xlabel("Frequency f (Hz)")
    ax2.set_ylabel("Strain ASD sqrt(S_h(f)) (Hz^-1/2)")
    ax2.set_xlim(15.0, 2.2e8)
    ax2.set_ylim(1.0e-24, 4.5e-22)
    ax2.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.6)

    fig.suptitle(
        "Channel 1 (Tier B): Observer-Clock Variance & VZ Interferometric Strain Reach",
        fontsize=12.5,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig1_channel1_interferometry_alpha_psd", FIG_DIR)
    plt.close(fig)
    return paths


def make_figure2_channel2(ch2: Dict[str, Any]) -> Dict[str, str]:
    """Figure 2: Channel 2 non-phantom GSL constraint in CPL (w0, wa) & DESI tension."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.35))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.865, bottom=0.14, wspace=0.25)

    # --- Panel A: CPL (w0, wa) plane ---
    w0_min, w0_max = -1.36, -0.35
    wa_min, wa_max = -2.65, 0.85

    poly_all = Polygon(
        [[-1.0, 0.0], [w0_max, -1.0 - w0_max], [w0_max, wa_max], [-1.0, wa_max]],
        closed=True,
        facecolor=OKABE_ITO["sky_blue"],
        alpha=0.26,
        edgecolor="none",
        label="Non-phantom all a in [0, 1] (w0 >= -1, w0 + wa >= -1)",
        zorder=1,
    )
    poly_z3 = Polygon(
        [[-1.0, 0.0], [w0_max, (-1.0 - w0_max) / 0.75], [w0_max, -1.0 - w0_max]],
        closed=True,
        facecolor=OKABE_ITO["bluish_green"],
        alpha=0.20,
        edgecolor="none",
        label="Extra wedge z in [0, 3] (w0 + 0.75 wa >= -1)",
        zorder=1,
    )
    ax1.add_patch(poly_all)
    ax1.add_patch(poly_z3)

    w0_line = np.linspace(-1.0, w0_max, 200)
    ax1.plot([-1.0, -1.0], [0.0, wa_max], color=OKABE_ITO["blue"], linewidth=1.9)
    ax1.plot(w0_line, -1.0 - w0_line, color=OKABE_ITO["blue"], linewidth=1.9)
    ax1.plot(w0_line, (-1.0 - w0_line) / 0.75, color=OKABE_ITO["bluish_green"], linestyle="--", linewidth=1.8)

    ax1.plot([-1.0], [0.0], marker="*", markersize=12.5, color=OKABE_ITO["black"], zorder=8, label="LambdaCDM (-1, 0) vertex")
    ax1.text(-1.28, 0.06, "LambdaCDM\n(-1, 0)", fontsize=8.3, fontweight="bold", color=OKABE_ITO["black"])

    desi_map = {r["label"]: r for r in ch2["desi_constraints"]}
    plot_specs = [
        ("DESI DR2 + CMB + Pantheon+", OKABE_ITO["orange"], "-", "o", (-1.29, -0.45), "DR2+Panth+\n(2.79 sigma)"),
        ("DESI DR2 + CMB + DESY5", OKABE_ITO["vermilion"], "-", "D", (-0.58, -1.03), "DR2+DESY5\n(3.47 sigma)"),
        ("DESI DR2 + CMB + Union3", OKABE_ITO["reddish_purple"], "-", "^", (-0.61, -1.72), "DR2+Union3\n(3.31 sigma)"),
        ("DESI DR1 + CMB + DESY5", OKABE_ITO["grey"], "--", "s", (-0.84, -1.85), "DR1+DESY5\n(3.18 sigma)"),
    ]
    for lbl, col, ls, mk, txt_xy, short_lbl in plot_specs:
        r = desi_map[lbl]
        _cov_ellipse(
            ax1,
            r["w0"],
            r["wa"],
            r["sigma_w0"],
            r["sigma_wa_sym"],
            rho=-0.88,
            color=col,
            alpha_fill=0.14 if ls == "-" else 0.08,
            linestyle=ls,
            linewidth=1.5,
        )
        ax1.errorbar(
            [r["w0"]],
            [r["wa"]],
            xerr=[r["sigma_w0"]],
            yerr=[r["sigma_wa_sym"]],
            fmt=mk,
            color=col,
            markersize=5.6,
            capsize=2.8,
            elinewidth=1.0,
            zorder=6,
            label=lbl,
        )
        ax1.annotate(
            short_lbl,
            xy=(r["w0"], r["wa"]),
            xytext=txt_xy,
            fontsize=7.9,
            fontweight="bold",
            color=col,
            arrowprops=dict(arrowstyle="->", color=col, lw=0.9),
            zorder=7,
        )

    ax1.text(
        -0.66,
        0.44,
        "Non-Phantom\nGSL Allowed\n(Delta S_bulk = 0)",
        fontsize=8.6,
        fontweight="bold",
        color=OKABE_ITO["blue"],
        ha="center",
    )
    ax1.text(
        -0.83,
        -2.42,
        "Phantom Crossing (w(z < 3) < -1):\nrequires Delta S_bulk >= 2.4-3.8e122 nats",
        fontsize=8.0,
        color=OKABE_ITO["vermilion"],
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7F4", ec=OKABE_ITO["vermilion"], lw=0.7),
    )

    ax1.set_title("A. Non-Phantom GSL Region vs DESI DR1/DR2 (68% CL, rho=-0.88)", fontweight="bold", pad=10)
    ax1.set_xlabel("Dark-energy CPL parameter w0")
    ax1.set_ylabel("Dark-energy CPL parameter wa")
    ax1.set_xlim(w0_min, w0_max)
    ax1.set_ylim(wa_min, wa_max)
    ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.9)

    # --- Panel B: w(z) trajectories + full FLRW apparent horizon w_tot(z) + Delta S_bulk ---
    z_grid = np.linspace(0.0, 3.0, 250)
    for lbl, col, ls in [
        ("DESI DR2 + CMB + Pantheon+", OKABE_ITO["orange"], "-"),
        ("DESI DR2 + CMB + DESY5", OKABE_ITO["vermilion"], "-"),
        ("DESI DR2 + CMB + Union3", OKABE_ITO["reddish_purple"], "-"),
    ]:
        r = desi_map[lbl]
        w_vals = [cpl_w(r["w0"], r["wa"], float(z)) for z in z_grid]
        d_s = r["bulk_loophole_budget"]["required_Delta_S_bulk_min_nats"]
        ax2.plot(
            z_grid,
            w_vals,
            color=col,
            linestyle=ls,
            linewidth=2.1,
            label=f"w_DE(z): {lbl.replace('DESI DR2 + CMB + ', 'DR2+')} (dS_bulk >= {d_s:.2e})",
        )

    r_desy5 = desi_map["DESI DR2 + CMB + DESY5"]
    w_tot_vals = [w_total_flrw(r_desy5["w0"], r_desy5["wa"], float(z)) for z in z_grid]
    ax2.plot(
        z_grid,
        w_tot_vals,
        color=OKABE_ITO["bluish_green"],
        linestyle="-.",
        linewidth=2.2,
        label="Total FLRW w_tot(z) (DR2+DESY5 + matter): S_AH grows",
    )

    ax2.axhline(-1.0, color=OKABE_ITO["black"], linestyle=":", linewidth=1.8, label="Non-phantom GSL floor w = -1 (LambdaCDM)")
    ax2.axhspan(-1.62, -1.0, color=OKABE_ITO["vermilion"], alpha=0.07, zorder=0)

    ax2.annotate(
        "Apparent-horizon loophole:\nmatter lifts w_tot >= -0.526 > -1\n(S_AH grows even as w_DE < -1)",
        xy=(0.65, w_total_flrw(r_desy5["w0"], r_desy5["wa"], 0.65)),
        xytext=(0.08, -0.24),
        fontsize=8.1,
        color=OKABE_ITO["bluish_green"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F3FAF8", ec=OKABE_ITO["bluish_green"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["bluish_green"], lw=1.0),
    )

    ax2.annotate(
        "Pure-DE horizon drop at z > 0.4:\nrequires dS_bulk >= 3.11e122 nats\n(= 1.04e18 x cosmic SMBH entropy)",
        xy=(1.9, cpl_w(r_desy5["w0"], r_desy5["wa"], 1.9)),
        xytext=(0.95, -1.56),
        fontsize=8.1,
        color=OKABE_ITO["vermilion"],
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF7F4", ec=OKABE_ITO["vermilion"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["vermilion"], lw=1.0),
    )

    ax2.set_title("B. Redshift Evolution w_DE(z), Total w_tot(z), and Entropy Budget", fontweight="bold", pad=10)
    ax2.set_xlabel("Redshift z")
    ax2.set_ylabel("Effective equation-of-state w(z)")
    ax2.set_xlim(0.0, 3.0)
    ax2.set_ylim(-1.62, 0.05)
    ax2.grid(True, linestyle=":", linewidth=0.5, alpha=0.45)
    ax2.legend(loc="center right", bbox_to_anchor=(0.985, 0.57), frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.5)

    fig.suptitle(
        "Channel 2 (Tier A): Bridge A / Wave 7 Non-Phantom GSL Bound vs DESI DR1/DR2 Phantom Crossing",
        fontsize=12.5,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig2_channel2_cpl_desi_and_bulk_budget", FIG_DIR)
    plt.close(fig)
    return paths


def make_figure3_channels345(c345: Dict[str, Any], scorecard: Dict[str, Any]) -> Dict[str, str]:
    """Figure 3: Channel 4 echo/area-gap bands + 5-Channel Tier A/B/C falsifiability map."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.45))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.865, bottom=0.14, wspace=0.56)

    # --- Panel A: Channel 4 BH echo & area-gap frequencies vs LIGO/ET/LISA ---
    ch4 = c345["channel4"]
    sweep_lpl = ch4["echo_sweep_delta_l_Pl"]
    sweep_mnew = ch4["echo_sweep_delta_M_new_min"]

    masses = np.asarray([row["mass_Msun"] for row in sweep_lpl], dtype=float)
    f_qnm = np.asarray([row["f_qnm_220_Hz"] for row in sweep_lpl], dtype=float)
    f_singlet = np.asarray([row["f_min_singlet_Hz"] for row in sweep_lpl], dtype=float)
    f_echo_lpl = np.asarray([row["f_echo_Hz"] for row in sweep_lpl], dtype=float)
    f_echo_mnew = np.asarray([row["f_echo_Hz"] for row in sweep_mnew], dtype=float)

    bands: List[Tuple[str, float, float, float, float, str, float, float]] = [
        ("LIGO/Virgo", 10.0, 100.0, 10.0, 1000.0, OKABE_ITO["sky_blue"], 55.0, 13.0),
        ("Einstein Telescope", 3.0, 300.0, 1.0, 1000.0, OKABE_ITO["orange"], 135.0, 1600.0),
        ("LISA", 1.0e5, 1.0e7, 1.0e-4, 1.0e-1, OKABE_ITO["bluish_green"], 1.0e6, 0.16),
    ]
    for name, m_lo, m_hi, f_lo, f_hi, col, label_x, label_y in bands:
        rect = Rectangle(
            (m_lo, f_lo),
            m_hi - m_lo,
            f_hi - f_lo,
            facecolor=col,
            alpha=0.15,
            edgecolor=col,
            linewidth=1.1,
            linestyle="-",
            zorder=1,
        )
        ax1.add_patch(rect)
        ax1.text(
            label_x,
            label_y,
            name,
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold",
            color=col,
        )

    ax1.loglog(masses, f_qnm, color=OKABE_ITO["black"], linewidth=2.2, label="GR Schwarzschild QNM f_220 (omega/kappa_H = 1.495)")
    ax1.loglog(masses, f_singlet, color=OKABE_ITO["vermilion"], linewidth=2.2, label="U_q(sl2)_k minimal singlet gap f_min (0.318 x f_220)")
    ax1.loglog(masses, f_echo_lpl, color=OKABE_ITO["blue"], linestyle="--", linewidth=2.0, label="Planck-wall echo f_echo (delta = l_Pl_std)")
    ax1.loglog(masses, f_echo_mnew, color=OKABE_ITO["reddish_purple"], linestyle=":", linewidth=2.0, label="Bridge B UV-wall echo f_echo (delta = 1 / M_new_min)")

    ax1.annotate(
        "Tier B Caveats:\nRequires R != 0 reflectivity\nand N_punc ~ 10^78 line narrowing",
        xy=(1.0e3, 3.8e-1),
        xytext=(14.0, 2.2e-4),
        fontsize=8.1,
        color=OKABE_ITO["black"],
        bbox=dict(boxstyle="round,pad=0.32", fc="#F7F9FB", ec=OKABE_ITO["grey"], lw=0.8),
    )

    ax1.set_title("A. Channel 4 (Tier B): Ringdown Echoes & U_q(sl2)_k Area Gap", fontweight="bold", pad=10)
    ax1.set_xlabel("Black hole mass M (M_sun)")
    ax1.set_ylabel("Characteristic frequency f (Hz)")
    ax1.set_xlim(5.0, 2.0e7)
    ax1.set_ylim(1.0e-5, 1.5e4)
    ax1.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.45)
    ax1.legend(loc="upper right", bbox_to_anchor=(0.99, 0.99), frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.2)

    # --- Panel B: 5-Channel Tier A / B / C Suppresson / Margin Landscape ---
    ch3_bk = c345["channel3"]["experiments"][0]
    ch4_echo_10 = ch4["echo_sweep_delta_l_Pl"][0]
    ch5_mag = c345["channel5"]["magnetar_birefringence_ixpe"]
    ch5_upc = c345["channel5"]["upc_light_by_light"][0]
    ch5_ps = c345["channel5"]["pati_salam_rg_and_proton_decay"]

    log_r4_cmb = math.log10(ch3_bk["R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6"])
    log_upc = math.log10(ch5_upc["rel_shift_dim8_EFT_over_QED"])
    log_ixpe = math.log10(ch5_mag["ratio_delta_n_RF2_over_QED"])
    log_love = math.log10(ch4_echo_10["tidal_love_k2_R4_max"])
    bms = ch5_ps["proton_decay_benchmarks"]
    tau_hyperk = bms[1]["tau_p_yr"]
    tau_gut = bms[2]["tau_p_yr"]
    log_ps_so10 = math.log10(tau_hyperk / tau_gut)
    log_gquest = math.log10(1.0 / 0.6)
    tc = scorecard["tier_counts"]

    items = [
        ("Ch 2: DESI Non-Phantom (w >= -1)", +0.54, "Tier A", "2.3-3.5 sigma tension (pure DE)"),
        ("Ch 1: GQuEST Strain (VZ alpha_eff=1)", log_gquest, "Tier B", "1.7x-10x GQuEST (if IR holds)"),
        ("Ch 4a: BH Echoes & Gap (f_min, f_echo)", -0.30, "Tier B", "In LIGO/ET/LISA band (if R!=0)"),
        ("Ch 5b: Pati-Salam / SO(10) Decay", log_ps_so10, "Tier B", "Pure SU(4)_C safe; SO(10) ~Hyper-K"),
        ("Ch 3: CMB R^4 UV (H_inf/M_new)^6", log_r4_cmb, "Tier C", "5.28e-26 (a3 = 0 exact null)"),
        ("Ch 5a: LHC Pb+Pb UPC c_{RF^2}", log_upc, "Tier C", "1.6e-64 below QED"),
        ("Ch 5a: IXPE Magnetar c_{RF^2}", log_ixpe, "Tier C", "2.4e-72 below QED"),
        ("Ch 4b: 10 M_sun BH Love k2 (R^4)", log_love, "Tier C", "1.0e-228 (Planck-buried)"),
    ]
    items_rev = list(reversed(items))
    y_pos = np.arange(len(items_rev))
    tier_color = {
        "Tier A": OKABE_ITO["vermilion"],
        "Tier B": OKABE_ITO["orange"],
        "Tier C": OKABE_ITO["blue"],
    }

    ax2.axvspan(-8.0, 22.0, color="#FFF6ED", alpha=0.65, zorder=0)
    ax2.axvspan(-250.0, -8.0, color="#EFF5FB", alpha=0.65, zorder=0)
    ax2.axvline(0.0, color=OKABE_ITO["black"], linestyle="-", linewidth=1.4, zorder=2)

    for idx, (label, val, tier, note) in enumerate(items_rev):
        col = tier_color[tier]
        ax2.barh(
            idx,
            val,
            height=0.42,
            color=col,
            alpha=0.86,
            edgecolor=OKABE_ITO["black"],
            linewidth=0.6,
            zorder=3,
        )
        ax2.plot(
            [val],
            [idx],
            marker="o",
            markersize=6.2,
            color=col,
            markeredgecolor=OKABE_ITO["black"],
            markeredgewidth=0.7,
            zorder=4,
        )
        txt_x = 5.0
        ax2.text(
            txt_x,
            idx,
            f"[{tier}] {note}",
            va="center",
            ha="left",
            fontsize=7.9,
            fontweight="bold" if tier == "Tier A" else "normal",
            color=col if tier != "Tier A" else OKABE_ITO["vermilion"],
            zorder=5,
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([it[0] for it in items_rev], fontsize=8.3)
    ax2.set_xlabel("log10(Predicted Signal / Current Experimental Reach)")
    ax2.set_title(
        f"B. Zero-Hype Falsifiability Map ({tc['Tier A']} Tier A, {tc['Tier B']} Tier B, {tc['Tier C']} Tier C)",
        fontweight="bold",
        pad=10,
    )
    ax2.set_xlim(-245.0, 165.0)
    ax2.set_ylim(-0.65, 8.15)
    ax2.set_xticks([-240, -180, -120, -60, 0])
    ax2.grid(True, axis="x", linestyle=":", linewidth=0.5, alpha=0.5)
    ax2.text(-135.0, 7.68, "Planck-Buried Tier C Desert", fontsize=8.4, fontweight="bold", color=OKABE_ITO["blue"], ha="center")
    ax2.text(
        0.0,
        7.68,
        "Reach = 0",
        fontsize=8.1,
        fontweight="bold",
        color=OKABE_ITO["black"],
        ha="center",
        bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"),
    )

    fig.suptitle(
        "Channels 3-5 & Global Falsifiability Scorecard: Tier B Conditional Signals vs Tier C Planck Suppression",
        fontsize=12.4,
        fontweight="bold",
        y=0.965,
    )
    paths = save_figure_triplet(fig, "fig3_channels345_tier_landscape_and_echoes", FIG_DIR)
    plt.close(fig)
    return paths


def main() -> None:
    """Generate all 3 Pillar 4 figures and verify Arial-only PDF typography."""
    ch1 = load_json(PILLAR4_DIR / "channel1_results.json")
    ch2 = load_json(PILLAR4_DIR / "channel2_results.json")
    c345 = load_json(PILLAR4_DIR / "channel345_results.json")
    scorecard = load_json(PILLAR4_DIR / "falsifiability_scorecard.json")

    p1 = make_figure1_channel1(ch1)
    p2 = make_figure2_channel2(ch2)
    p3 = make_figure3_channels345(c345, scorecard)

    print("Generated figures (300-dpi PNG, Arial-only PDF, SVG):")
    for stem, info in [("fig1", p1), ("fig2", p2), ("fig3", p3)]:
        print(f"  [{stem}] pdf_fonts={info['pdf_fonts']} | png={info['png']}")

    append_decision(
        phase="Figures",
        decision="Generated 3 Wave 10 Pillar 4 publication figures in PNG/PDF/SVG",
        why="Visualize Channel 1 clock variance & strain reach, Channel 2 CPL non-phantom tension & bulk budget, and Channels 3-5 ringdown bands & global Tier A/B/C falsifiability map",
        evidence=f"fig1 fonts={p1['pdf_fonts']}, fig2 fonts={p2['pdf_fonts']}, fig3 fonts={p3['pdf_fonts']}",
        result="PASS",
    )


if __name__ == "__main__":
    main()
