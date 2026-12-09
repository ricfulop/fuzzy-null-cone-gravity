"""Generate publication-quality Arial-only PDF + 300 dpi PNG figures for Wave 48 Track 3.

All figures use one embedded Arial family (pdf.fonttype = 42), built at final printed
width (7.25 in), colorblind-safe Okabe-Ito-derived palette, zero titles inside axes
(panel letters a, b, c only; captions live in report.md), deterministic PDF metadata,
and 300 dpi PNG previews.
"""
from __future__ import annotations

import io
import math
import os
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

from pillar_m1 import (
    BR_H_INV_MAX,
    OMEGA_DM_TARGET,
    lz2024_sigma_si_limit_cm2,
    singlet_sigma_si_cm2,
    xenonnt_sigma_si_limit_cm2,
)

BLUE = "#196281"
GREEN = "#297454"
ORANGE = "#c25b19"
PURPLE = "#7d4b82"
RED = "#b0323a"
GREY = "#54606a"
LIGHT_GREY = "#dce1e5"


def _configure_arial() -> None:
    mac_font = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font = os.environ.get("W48_ARIAL") or (str(mac_font) if mac_font.is_file() else None)
    if font is None:
        font = next(
            (p for p in sorted(fm.findSystemFonts()) if Path(p).name.lower() == "arial.ttf"),
            None,
        )
    if font is None:
        raise RuntimeError("Arial regular TTF font is required for Arial-only PDF output")
    fm.fontManager.addfont(font)
    assert fm.FontProperties(fname=font).get_name() == "Arial"
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial",
        "mathtext.bf": "Arial",
        "font.size": 8.0,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "axes.unicode_minus": False,
        "savefig.dpi": 300,
    })


def _panel_tag(ax, tag: str, x: float = -0.11, y: float = 1.06) -> None:
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=9.0, fontweight="bold", va="bottom", ha="left")


def _render_fig1_m1(m1: dict[str, Any]) -> dict[str, bytes]:
    """Figure 1: Pillar M1 axion misalignment/isocurvature, singlet Boltzmann/LZ, and 2(Q+D) BBN decay."""
    fig = plt.figure(figsize=(7.25, 6.80))
    gs = fig.add_gridspec(
        2, 2, height_ratios=(1.08, 1.00), hspace=0.40, wspace=0.30,
        left=0.100, right=0.975, bottom=0.075, top=0.955,
    )
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # --- Panel (a): Lattice-QCD axion misalignment + post-inflationary N_DW=1 vs pre-inf isocurvature ---
    ax_d = m1["axion_misalignment"]
    fa = np.array(ax_d["f_a_vals"], dtype=float)
    th = np.array(ax_d["theta_vals"], dtype=float)
    om = np.array(ax_d["omega_grid_rounded"], dtype=float)
    FA, TH = np.meshgrid(fa, th, indexing="ij")

    # Shade post-inflationary PQ regime for H_inf = 1.50e13 GeV (f_a < H_inf/(2 pi) = 2.39e12 GeV)
    fa_pq_boundary = 1.50e13 / (2.0 * math.pi)
    ax1.axvspan(fa[0], fa_pq_boundary, facecolor=GREEN, alpha=0.08)
    ax1.axvspan(fa_pq_boundary, fa[-1], facecolor=RED, alpha=0.08)
    ax1.axvline(fa_pq_boundary, color=PURPLE, lw=0.9, ls="-.")

    # Contours of Omega_a h^2 = 0.012, 0.12 (Planck), 1.2
    cs = ax1.contour(FA, TH, om, levels=[0.012, 0.12, 1.2], colors=[BLUE, GREEN, ORANGE],
                     linestyles=["--", "-", ":"], linewidths=[0.95, 1.55, 0.95])
    ax1.clabel(cs, fmt={0.012: "0.012", 0.12: "0.12", 1.2: "1.2"}, fontsize=6.6, inline=True)

    # Mark post-inflationary N_DW=1 pure-misalignment & xi_str=2 solutions
    fa_post1 = ax_d["post_inf_fa_xi1_GeV"]
    fa_post2 = ax_d["post_inf_fa_xi2_GeV"]
    ax1.axvline(fa_post1, color=GREEN, lw=1.0, ls="-", alpha=0.75)
    ax1.axvline(fa_post2, color=GREEN, lw=0.8, ls=":", alpha=0.75)
    ax1.annotate(
        "Post-inf $N_{\\rm DW}=1$\n($f_a = 2.2\\times 10^{11}$ GeV)",
        xy=(fa_post1, 1.85), xytext=(2.4e9, 2.55),
        arrowprops={"arrowstyle": "->", "lw": 0.7, "color": GREEN},
        fontsize=6.5, color=GREEN, backgroundcolor="white",
    )
    ax1.text(fa_pq_boundary * 1.45, 2.55, "Pre-inf PQ\n($\\beta_{\\rm iso} > 0.038$\nat $H_{\\rm inf}=1.5\\times 10^{13}$)",
             fontsize=6.2, color=RED, ha="left", va="center")
    ax1.set_xscale("log")
    ax1.set_xlim(1.0e9, 1.0e14)
    ax1.set_ylim(0.05, 3.05)
    ax1.set_xlabel(r"Axion decay constant $f_a$ (GeV)")
    ax1.set_ylabel(r"Initial misalignment $\theta_i$ (rad)")
    ax1.xaxis.set_major_locator(mticker.FixedLocator([1e9, 1e10, 1e11, 1e12, 1e13, 1e14]))
    ax1.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax1.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax1, "a", x=-0.16, y=1.03)

    # --- Panel (b): Real singlet S Boltzmann relic curve vs LZ 2024, XENONnT, h->SS, and W47 S(1e7) ---
    sb = m1["singlet_boltzmann"]
    ms_arr = np.array(sb["m_S_vals"], dtype=float)
    lhs_arr = np.array(sb["lambda_HS_vals"], dtype=float)
    om_s = np.array(sb["omega_grid_rounded"], dtype=float)
    MS, LHS = np.meshgrid(ms_arr, lhs_arr, indexing="ij")

    # Compute LZ 2024 and XENONnT max allowed lambda_HS(m_S) for 100% DM (f_S = 1)
    lz_lam = np.array([
        math.sqrt(lz2024_sigma_si_limit_cm2(float(m)) / singlet_sigma_si_cm2(float(m), 1.0))
        for m in ms_arr
    ])
    xe_lam = np.array([
        math.sqrt(xenonnt_sigma_si_limit_cm2(float(m)) / singlet_sigma_si_cm2(float(m), 1.0))
        for m in ms_arr
    ])
    ax2.fill_between(ms_arr, np.minimum(lz_lam, 2.0), 2.0, facecolor=RED, alpha=0.10)
    ax2.plot(ms_arr, lz_lam, color=RED, lw=1.1, ls="-", label="LZ 2024 (100% DM)")
    ax2.plot(ms_arr, xe_lam, color=ORANGE, lw=0.85, ls="--", label="XENONnT")
    # Omega_S h^2 = 0.12 contour
    ax2.contour(MS, LHS, om_s, levels=[OMEGA_DM_TARGET], colors=[BLUE], linewidths=[1.45])
    ax2.plot([], [], color=BLUE, lw=1.45, label=r"$Z_2$-singlet $\Omega_S h^2 = 0.12$")
    # Mark Higgs invisible boundary m_S = m_h/2
    ax2.axvline(62.6, color=GREY, lw=0.7, ls=":")
    # Mark Wave 47 VEV-bearing S(1e7) benchmark (decays in 1.65e-29 s)
    ax2.plot(1.0e7, 0.08944, "s", color=GREEN, ms=5.0, zorder=6)
    ax2.annotate(
        "W47 $S(10^7)$:\nVEV $\\tau = 1.7\\times 10^{-29}$ s\n($Z_2$ overcloses $2.5\\times 10^9$)",
        xy=(1.0e7, 0.08944), xytext=(2.0e4, 0.00045),
        arrowprops={"arrowstyle": "->", "lw": 0.7, "color": GREEN},
        fontsize=6.2, color=GREEN, backgroundcolor="white",
    )
    # Mark surviving Z2 Higgs-resonance point
    ax2.plot(62.0, 5.55e-4, "o", color=BLUE, ms=4.2, zorder=6)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(40.0, 2.0e7)
    ax2.set_ylim(1.0e-4, 1.3)
    ax2.set_xlabel(r"Singlet mass $m_S$ (GeV)")
    ax2.set_ylabel(r"Portal coupling $\lambda_{HS}$")
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=6.2)
    ax2.xaxis.set_major_locator(mticker.FixedLocator([1e2, 1e3, 1e4, 1e5, 1e6, 1e7]))
    ax2.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax2, "b", x=-0.16, y=1.03)

    # --- Panel (c): 2(Q+D) BBN-safe decay lifetime vs mixing Yukawa y_mix ---
    vl1 = m1["vl_2qd_bbn_decay"]["C1a_N1"]
    vl2 = m1["vl_2qd_bbn_decay"]["C1a_N2"]
    y_grid = np.geomspace(1.0e-17, 0.8, 200)
    hbar = 6.582119569e-25
    tau_Q_n1 = hbar / ((y_grid ** 2) * vl1["M_VL_GeV"] / (32.0 * math.pi))
    tau_D_n1 = hbar / ((y_grid ** 2) * vl1["M_VL_GeV"] / (16.0 * math.pi))
    tau_Q_n2 = hbar / ((y_grid ** 2) * vl2["M_VL_GeV"] / (32.0 * math.pi))

    # Shade excluded BBN (tau > 0.1 s) and +2 sigma Higgs instability (y > 0.40) regions
    ax3.axhspan(0.1, 1.0e4, facecolor=RED, alpha=0.10)
    ax3.axvspan(0.40, 1.0, facecolor=PURPLE, alpha=0.14)
    ax3.axvspan(vl2["y_min_Q_bbn_0p1s"], 0.40, facecolor=GREEN, alpha=0.07)

    ax3.plot(y_grid, tau_Q_n1, color=GREEN, lw=1.45, label=r"C1a-N1 $Q$ ($M_{\rm VL} = 3.40\times 10^9$ GeV)")
    ax3.plot(y_grid, tau_D_n1, color=GREEN, lw=0.95, ls="--", label=r"C1a-N1 $D$ ($\Gamma_D = 2\Gamma_Q$)")
    ax3.plot(y_grid, tau_Q_n2, color=ORANGE, lw=1.35, ls="-.", label=r"C1a-N2 $Q$ ($M_{\rm VL} = 8.98\times 10^8$ GeV)")
    ax3.axhline(0.1, color=RED, lw=0.95, ls=":")
    ax3.axvline(0.40, color=PURPLE, lw=0.95, ls="-.")

    # Mark dim-5 PQ fallback point
    ax3.plot(vl1["dim5_pq_fallback_y_eff"], vl1["dim5_pq_fallback_tau_D_s"], "D", color=BLUE, ms=4.5, zorder=6,
             label=r"Dim-5 PQ fallback ($f_a/M_P = 4.1\times 10^{-8}$)")
    ax3.text(3.0e-6, 3.0e-9, "14.7–15.0 decade BBN + FCNC + $+2\\sigma\\; m_t$ stability-safe window",
             fontsize=7.0, color=GREEN, ha="center", va="center", fontweight="bold", backgroundcolor="white")
    ax3.text(1.0e-8, 2.5, r"BBN excluded ($\tau > 0.1$ s)", fontsize=6.8, color=RED, ha="center", va="bottom")
    ax3.text(0.28, 1.0e-18, r"$+2\sigma\;\lambda_H < 0$" + "\n($y > 0.40$)", fontsize=6.4, color=PURPLE, ha="right", va="center")

    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(1.0e-17, 1.0)
    ax3.set_ylim(1.0e-35, 1.0e3)
    ax3.set_xlabel(r"Vector-like to SM quark mixing Yukawa $y_{\rm mix}$")
    ax3.set_ylabel(r"Decay lifetime $\tau$ (s)")
    ax3.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="none", ncol=2, fontsize=6.6)
    ax3.xaxis.set_major_locator(mticker.FixedLocator([1e-16, 1e-12, 1e-8, 1e-4, 1e0]))
    ax3.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax3.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax3, "c", x=-0.08, y=1.03)

    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: s.getvalue() for ext, s in streams.items()}


def _render_fig2_m2(m2: dict[str, Any]) -> dict[str, bytes]:
    """Figure 2: Pillar M2 unitarity vs tightened species ceiling, Mukhanov-Sasaki (n_s, r), and live W26-1R2."""
    n1 = m2["architectures"]["C1a_N1_unbroken_Z3lep"]
    n2 = m2["architectures"]["C1a_N2_broken_Z3lep_flavon"]

    fig = plt.figure(figsize=(7.25, 6.80))
    gs = fig.add_gridspec(
        2, 2, height_ratios=(1.08, 1.00), hspace=0.40, wspace=0.30,
        left=0.105, right=0.975, bottom=0.075, top=0.955,
    )
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # --- Panel (a): Perturbative unitarity cutoff Lambda_uni vs lambda_S and tightened species ceiling ---
    curve = n1["dense_scan"]["singlet_valley_curve_by_lambdaS"]
    ls_arr = np.array([r["lambda_S_init"] for r in curve], dtype=float)
    luni_arr = np.array([r["Lambda_uni_GeV"] for r in curve], dtype=float)
    hinf_arr = np.array([r["H_inf_GeV"] for r in curve], dtype=float)
    ceil_n1 = n1["ceiling_100p5_GeV"]
    mu_n1 = n1["M_U_GeV"]

    ax1.axhspan(ceil_n1, 1.0e18, facecolor=GREEN, alpha=0.09)
    ax1.plot(ls_arr, luni_arr, color=GREEN, lw=1.6, marker="o", ms=3.0, label=r"Singlet valley $\Lambda_{\rm uni} = M_P/\xi_S$")
    ax1.plot(ls_arr, hinf_arr, color=BLUE, lw=1.1, ls="--", label=r"Hubble scale $H_{\rm inf}$")
    ax1.axhline(ceil_n1, color=PURPLE, lw=1.0, ls="-.", label=r"C1a-N1 species ceiling ($3.99\times 10^{16}$)")
    ax1.axhline(mu_n1, color=ORANGE, lw=0.85, ls=":", label=r"C1a-N1 $M_U$ ($1.45\times 10^{16}$)")

    # Mark Higgs-only failure point and unitarity-safe singlet benchmark
    bh = n1["benchmarks"]["higgs_only_w47"]
    bu = n1["benchmarks"]["singlet_valley_unitarity_safe"]
    ax1.plot(0.04, bh["Lambda_uni_GeV"], "X", color=RED, ms=6.5, zorder=6, label="Higgs-only ($\\Lambda_{\\rm uni}=2.32\\times 10^{14}$)")
    ax1.plot(bu["lambda_S_init"], bu["Lambda_uni_GeV"], "*", color="black", ms=7.5, zorder=7, label="Safe bench ($\\lambda_S=5\\times 10^{-7}$)")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(6.0e-9, 0.08)
    ax1.set_ylim(4.0e12, 1.5e18)
    ax1.set_xlabel(r"Singlet self-quartic $\lambda_S(M_S)$ ($\Delta\lambda_H = 0.05$ fixed)")
    ax1.set_ylabel("Energy scale (GeV)")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="none", fontsize=5.7, labelspacing=0.22)
    ax1.xaxis.set_major_locator(mticker.FixedLocator([1e-8, 1e-6, 1e-4, 1e-2]))
    ax1.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax1.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax1, "a", x=-0.17, y=1.03)

    # --- Panel (b): Exact 2-field Mukhanov-Sasaki (n_s, r) vs Planck 2018 + BICEP/Keck ---
    # Planck 1-sigma & 2-sigma vertical bands for n_s = 0.9649 +/- 0.0042, BICEP/Keck r < 0.036
    ax2.axvspan(0.9649 - 0.0084, 0.9649 + 0.0084, facecolor=BLUE, alpha=0.08, label=r"Planck $2\sigma\; n_s$")
    ax2.axvspan(0.9649 - 0.0042, 0.9649 + 0.0042, facecolor=BLUE, alpha=0.16, label=r"Planck $1\sigma\; n_s$")
    ax2.axhspan(0.036, 0.050, facecolor=RED, alpha=0.12)
    ax2.axhline(0.036, color=RED, lw=0.95, ls="--", label="BICEP/Keck $r < 0.036$")

    # Plot N_* = 50, 55, 60 Mukhanov-Sasaki trajectories for C1a-N1 safe singlet, C1a-N2 safe singlet, Higgs-only
    for label, b_rec, col, mk, offset in (
        ("C1a-N1 safe singlet (MS)", n1["benchmarks"]["singlet_valley_unitarity_safe"], GREEN, "o", 0.0),
        ("C1a-N2 safe singlet (MS)", n2["benchmarks"]["singlet_valley_unitarity_safe"], ORANGE, "s", 0.00012),
        ("Higgs-only W47 (MS, $\\Lambda_{\\rm uni}$ fail)", n1["benchmarks"]["higgs_only_w47"], RED, "^", -0.00012),
    ):
        ns_pts = [b_rec["observables_by_Nstar"][k]["mukhanov_sasaki"]["n_s_ms"] for k in ("50", "55", "60")]
        r_pts = [b_rec["observables_by_Nstar"][k]["mukhanov_sasaki"]["r_ms"] + offset for k in ("50", "55", "60")]
        ax2.plot(ns_pts, r_pts, color=col, lw=1.25, marker=mk, ms=4.5, label=label)

    ax2.annotate("N* = 50", xy=(0.96149, 0.0044), xytext=(0.9565, 0.0105),
                 arrowprops={"arrowstyle": "->", "lw": 0.65, "color": GREY}, fontsize=6.6, color=GREY)
    ax2.annotate("N* = 55", xy=(0.96490, 0.0038), xytext=(0.9636, 0.0130),
                 arrowprops={"arrowstyle": "->", "lw": 0.65, "color": GREY}, fontsize=6.6, color=GREY)
    ax2.annotate("N* = 60", xy=(0.96775, 0.0032), xytext=(0.9690, 0.0105),
                 arrowprops={"arrowstyle": "->", "lw": 0.65, "color": GREY}, fontsize=6.6, color=GREY)

    ax2.set_xlim(0.955, 0.975)
    ax2.set_ylim(0.0, 0.044)
    ax2.set_xlabel(r"Scalar spectral index $n_s$ (Mukhanov-Sasaki)")
    ax2.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=5.8, labelspacing=0.22)
    _panel_tag(ax2, "b", x=-0.17, y=1.03)

    # --- Panel (c): Live W26-1R2 coupled & single-channel margins across all 8 inflation benchmarks ---
    bench_order = (
        ("singlet_valley_unitarity_safe", "Singlet safe\n($\\lambda_S=5\\times 10^{-7}$)"),
        ("higgs_only_w47", "Higgs-only\n(W47 $\\lambda_S=0.04$)"),
        ("singlet_w47_lS0p04", "Singlet\n(W47 $\\lambda_S=0.04$)"),
        ("twofield_turn_to_singlet", "2-field turn\n(W47 $\\lambda_S=0.04$)"),
    )
    xs = np.arange(len(bench_order))
    w = 0.34
    n1_cm = [n1["benchmarks"][k]["w261r2_live_at_min_Luni_MU"]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"] for k, _ in bench_order]
    n2_cm = [n2["benchmarks"][k]["w261r2_live_at_min_Luni_MU"]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_coupled_margin"] for k, _ in bench_order]
    n1_sm = [n1["benchmarks"][k]["w261r2_live_at_min_Luni_MU"]["by_uv_baseline"]["mech_b_sm48_pole_free"]["min_single_margin"] for k, _ in bench_order]

    ax3.bar(xs - w / 2, n1_cm, width=w, color=GREEN, alpha=0.85, label=r"C1a-N1 live W26-1R2 coupled min margin (strict $c_{hh}=c_{R^2}=0$)")
    ax3.bar(xs + w / 2, n2_cm, width=w, color=ORANGE, alpha=0.85, label=r"C1a-N2 live W26-1R2 coupled min margin (strict $c_{hh}=c_{R^2}=0$)")
    ax3.scatter(xs, n1_sm, marker="_", s=240, color=BLUE, linewidths=2.2, zorder=5,
                label="Single-channel min margin (all dual-unit rel diff $\\leq 4.2\\times 10^{-15}$)")

    for i, (v1, v2) in enumerate(zip(n1_cm, n2_cm)):
        tag = "PASS\n($\\Lambda_{\\rm uni}>\\Lambda_{\\rm sp}$)" if i == 0 else "ADMISSIBLE\n($\\Lambda_{\\rm uni}<\\Lambda_{\\rm sp}$)"
        col_t = GREEN if i == 0 else GREY
        ax3.text(i, max(v1, v2) * 1.25, tag, ha="center", va="bottom", fontsize=6.4, color=col_t)

    ax3.set_yscale("log")
    ax3.set_ylim(50.0, 2.2e6)
    ax3.set_xticks(xs)
    ax3.set_xticklabels([lbl for _, lbl in bench_order], fontsize=7.0)
    ax3.set_ylabel("Live W26-1R2 margin (> 0 ADMISSIBLE)")
    ax3.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="none", fontsize=6.3, labelspacing=0.22)
    ax3.text(0.985, 0.94, "5/5 live negative controls rejected", transform=ax3.transAxes,
             ha="right", va="top", fontsize=6.6, color=PURPLE, backgroundcolor="white")
    _panel_tag(ax3, "c", x=-0.08, y=1.03)

    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: s.getvalue() for ext, s in streams.items()}


def _render_fig3_m3(m3: dict[str, Any]) -> dict[str, bytes]:
    """Figure 3: Pillar M3 19-decade vacuum-energy obstruction budget and Str(M^0) staircase."""
    n1 = m3["C1a_N1_w47_lS0p04"]
    n2 = m3["C1a_N2_w47_lS0p04"]
    rho_obs = n1["totals"]["rho_Lambda_obs_GeV4"]

    fig = plt.figure(figsize=(7.25, 6.20))
    gs = fig.add_gridspec(
        2, 1, height_ratios=(1.25, 0.95), hspace=0.40,
        left=0.105, right=0.975, bottom=0.085, top=0.960,
    )
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    # --- Panel (a): 19-decade radiative & SSB vacuum-energy jumps log10(|Delta rho| / rho_Lambda) ---
    # Plot C1a-N1 modeled rungs + UV cutoffs (M_U, Lambda_species, M_P)
    n1_scales = [r["scale_GeV"] for r in n1["rungs"]] + [1.447e16, 3.994e16, 2.435e18]
    n1_digs = [r["tuning_digits_log10"] for r in n1["rungs"]] + [
        n1["totals"]["uv_MU_tuning_digits"],
        n1["totals"]["uv_species_tuning_digits"],
        n1["totals"]["uv_MP_tuning_digits"],
    ]
    n1_2l_scales = [r["scale_GeV"] for r in n1["rungs"] if abs(r["delta_rho_2loop_GeV4"]) > 0.0]
    n1_2l_digs = [math.log10(abs(r["delta_rho_2loop_GeV4"]) / rho_obs) for r in n1["rungs"] if abs(r["delta_rho_2loop_GeV4"]) > 0.0]

    n2_scales = [r["scale_GeV"] for r in n2["rungs"]] + [3.311e16, 4.023e16, 2.435e18]
    n2_digs = [r["tuning_digits_log10"] for r in n2["rungs"]] + [
        n2["totals"]["uv_MU_tuning_digits"],
        n2["totals"]["uv_species_tuning_digits"],
        n2["totals"]["uv_MP_tuning_digits"],
    ]

    ax1.plot(n1_scales, n1_digs, color=GREEN, lw=1.55, marker="o", ms=4.5, label=r"C1a-N1 ($W=410$): tree + 1-loop CW + UV quartic")
    ax1.plot(n2_scales, n2_digs, color=ORANGE, lw=1.25, ls="--", marker="s", ms=3.8, label=r"C1a-N2 ($W=404$): tree + 1-loop CW + UV quartic")
    ax1.plot(n1_2l_scales, n1_2l_digs, color=BLUE, lw=1.0, ls=":", marker="^", ms=4.0, label=r"C1a-N1 exact 2-loop $|\Delta\rho^{(2)}|/\rho_\Lambda$")
    ax1.axhline(0.0, color=RED, lw=0.95, ls="--", label=r"Observed $\rho_\Lambda = 2.51\times 10^{-47}\;\mathrm{GeV}^4$ (0 digits)")

    # Key rung annotations cleanly placed without overlap
    for sc, dg, txt, dy in (
        (0.15, 43.8, "QCD\n43.8", 8.0),
        (172.6, 54.8, "EW\n54.8", 8.0),
        (1.0e7, 74.8, "$S(10^7)$\n74.8", 8.0),
        (3.40e9, 84.0, "$2(Q{+}D)$\n84.0", 8.0),
        (3.0e12, 94.5, "$\\Phi_2 / N_3$\n94.5", 8.0),
        (3.99e16, 112.3, "$\\Lambda_{\\rm sp}$\n112.3", -18.0),
        (2.435e18, 119.5, "$M_P$\n119.5", -18.0),
    ):
        ax1.annotate(
            txt, xy=(sc, dg), xytext=(sc, dg + dy),
            ha="center", va="bottom" if dy > 0 else "top", fontsize=6.3, color=GREY,
            arrowprops={"arrowstyle": "-", "lw": 0.55, "color": GREY},
        )

    ax1.set_xscale("log")
    ax1.set_xlim(0.05, 8.0e18)
    ax1.set_ylim(-6.0, 128.0)
    ax1.set_ylabel(r"Vacuum-energy overshoot $\log_{10}(|\Delta\rho_{\rm vac}| / \rho_\Lambda)$")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="none", fontsize=6.5)
    ax1.xaxis.set_major_locator(mticker.FixedLocator([1e0, 1e3, 1e6, 1e9, 1e12, 1e15, 1e18]))
    ax1.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax1.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax1, "a", x=-0.09, y=1.03)

    # --- Panel (b): Exact integer supertrace Str(M^0) = n_B - n_F staircase ---
    n1_x = [0.15] + [r["scale_GeV"] for r in n1["rungs"][1:]] + [2.435e18]
    n1_s0 = [n1["rungs"][0]["Str_M0"]] + [r["Str_M0"] for r in n1["rungs"][1:]] + [n1["Str_M0_uv"]]
    n2_x = [0.15] + [r["scale_GeV"] for r in n2["rungs"][1:]] + [2.435e18]
    n2_s0 = [n2["rungs"][0]["Str_M0"]] + [r["Str_M0"] for r in n2["rungs"][1:]] + [n2["Str_M0_uv"]]

    ax2.step(n1_x, n1_s0, where="post", color=GREEN, lw=1.6, label=r"C1a-N1 ($W=410$): $\mathrm{Str}(M^0) = -68 \to -130$")
    ax2.step(n2_x, n2_s0, where="post", color=ORANGE, lw=1.35, ls="--", label=r"C1a-N2 ($W=404$): $\mathrm{Str}(M^0) = -62 \to -136$")
    ax2.axhline(0.0, color=RED, lw=0.95, ls=":", label=r"Quartic-divergence cancellation $\mathrm{Str}(M^0) = 0$ (never attained)")
    ax2.fill_between([0.05, 8.0e18], -160.0, 0.0, facecolor=RED, alpha=0.04)

    ax2.annotate("2(Q+D) adds $-72$ fermionic dof", xy=(8.98e8, -104), xytext=(5.0e5, -112),
                 ha="center", va="center",
                 arrowprops={"arrowstyle": "->", "lw": 0.75, "color": GREY}, fontsize=6.7, color=GREY)
    ax2.text(3.0e15, -66.0, "Strict obstruction:\n$\\mathrm{Str}(M^0) \\leq -61$\nat all 19 decades",
             fontsize=6.8, color=RED, ha="center", va="center", backgroundcolor="white")

    ax2.set_xscale("log")
    ax2.set_xlim(0.05, 8.0e18)
    ax2.set_ylim(-158.0, 18.0)
    ax2.set_xlabel(r"Threshold / renormalization scale $\mu$ (GeV)")
    ax2.set_ylabel(r"Supertrace $\mathrm{Str}(M^0) = n_B - n_F$")
    ax2.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, facecolor="white", framealpha=0.95, edgecolor="none", fontsize=6.5)
    ax2.xaxis.set_major_locator(mticker.FixedLocator([1e0, 1e3, 1e6, 1e9, 1e12, 1e15, 1e18]))
    ax2.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    _panel_tag(ax2, "b", x=-0.09, y=1.03)

    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: s.getvalue() for ext, s in streams.items()}


def render_all(m1: dict[str, Any], m2: dict[str, Any], m3: dict[str, Any]) -> dict[str, bytes]:
    _configure_arial()
    f1 = _render_fig1_m1(m1)
    f2 = _render_fig2_m2(m2)
    f3 = _render_fig3_m3(m3)
    return {
        "figures/fig1_m1_dm_isocurvature_bbn.pdf": f1["pdf"],
        "figures/fig1_m1_dm_isocurvature_bbn.png": f1["png"],
        "figures/fig2_m2_inflation_unitarity_w261r2.pdf": f2["pdf"],
        "figures/fig2_m2_inflation_unitarity_w261r2.png": f2["png"],
        "figures/fig3_m3_vacuum_energy_19decades.pdf": f3["pdf"],
        "figures/fig3_m3_vacuum_energy_19decades.png": f3["png"],
    }
