#!/usr/bin/env python3
"""Generate publication vector figures for Paper II unified additions (2026-11-29).

Reads verified JSON artifacts from `verification/unified_20261129/` and renders
PDF + SVG pairs at exact TEXT = 5.5 in width using `orx_figstyle`.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VERIF_UNIFIED = ROOT / "verification" / "unified_20261129"
sys.path.insert(0, str(HERE))

from orx_figstyle import BASELINE, MUTED, PALETTE, TEXT, figure_grid, panel_labels, save, use_style


def load_unified(name: str) -> dict:
    return json.loads((VERIF_UNIFIED / name).read_text(encoding="utf-8"))


def make_fig4_cavity_compactness_and_scaling(
    d_b1: dict, d_a3: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 4: (a) 24D B1-GPU Brown-York compactness across 2,612 rays;
    (b) A3 H6 dual-Gram max leakage scaling (IR-regular vs P2 vs Bessel);
    (c) A3 linear Dirichlet-Bessel radial scaling vs Laguerre;
    (d) A3 narrow-wavepacket sigma=0.10 2->2 KLT convergence vs TT mode count."""
    use_style()
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.86)
    ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel (a): B1-GPU 24D extremals and random-ray quantiles (lambda_BY vs lambda_crit)
    vf = d_b1["validation_fine"]["rays"]
    exts = d_b1["campaign4_fine_extremals"]["extremals"]
    c1 = d_b1["campaign1_10D_random"]
    c2 = d_b1["campaign2_24D_random"]

    cats = [
        "E2_m0 (-) [orbit]",
        "10D multi-mode",
        "24D multi-mode",
        "B2 / E2_m0 (+)",
        "Pure j=3 (max)",
        "24D random (p95)",
        "24D random (p50)",
    ]
    lam_by = [
        exts["ext_24D_max_BY"]["lam_BY_fine"],
        exts["ext_10D_multimode_max_BY"]["lam_BY_fine"],
        exts["ext_24D_multimode_max_BY"]["lam_BY_fine"],
        max(abs(vf["B+"]["lam_BY"]), abs(vf["E+"]["lam_BY"])),
        exts["ext_pure_j3_max_BY"]["lam_BY_fine"],
        c2["lam_BY_stats"]["p95"],
        c2["lam_BY_stats"]["p50"],
    ]
    lam_cr = [
        exts["ext_24D_max_BY"]["lam_crit_fine"],
        exts["ext_10D_multimode_max_BY"]["lam_crit_fine"],
        exts["ext_24D_multimode_max_BY"]["lam_crit_fine"],
        max(abs(vf["B+"]["lam_crit"]), abs(vf["E+"]["lam_crit"])),
        exts["ext_pure_j3_max_BY"]["lam_crit_fine"],
        c2["lam_crit_stats"]["p95"],
        c2["lam_crit_stats"]["p50"],
    ]
    y = np.arange(len(cats))
    for yi, lb, lc in zip(y, lam_by, lam_cr):
        ax1.plot([lb, lc], [yi, yi], color=MUTED, linewidth=1.8, zorder=1)
    ax1.scatter(lam_by, y, color=PALETTE["blue"], marker="o", s=22, zorder=3, label=r"$\lambda_{\rm BY}$ ($H_{\rm BY}=16\pi$)")
    ax1.scatter(lam_cr, y, color=PALETTE["red"], marker="s", s=20, zorder=3, label=r"$\lambda_{\rm crit}$ ($\mu_1=0$)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(cats, fontsize=6.0)
    ax1.invert_yaxis()
    ax1.set_xlim(0.5, 6.2)
    ax1.set_xlabel(r"Ray amplitude $\lambda$")
    ax1.text(
        0.96,
        0.07,
        "0 / 2,612 rays escape\n(10D, 24D & 6 H100 opts)",
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.0,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#CFCFCF", "linewidth": 0.5, "pad": 2.2},
    )
    ax1.legend(loc="lower right", bbox_to_anchor=(0.98, 0.28), fontsize=5.8, handletextpad=0.3)

    # Panel (b): A3(a) H6 dual-Gram max leakage across {E2_pure, B2_pure, mixed_E2_B2} at N=7
    probes = d_a3["part_a3a_h6_leakage"]["probes"]
    p_names = ("E2_pure", "B2_pure", "mixed_E2_B2")
    ks = [r["K"] for r in probes["E2_pure"]["ir_regular"] if r["N"] == 7]
    max_p2, max_ir, max_bes = [], [], []
    for k_val in ks:
        max_p2.append(max(
            next(r["leakage_ratio"] for r in probes[pn]["paper2_p2"] if r["N"] == 7 and r["K"] == k_val)
            for pn in p_names
        ))
        max_ir.append(max(
            next(r["leakage_ratio"] for r in probes[pn]["ir_regular"] if r["N"] == 7 and r["K"] == k_val)
            for pn in p_names
        ))
        max_bes.append(max(
            next(r["leakage_ratio_cavity"] for r in probes[pn]["dirichlet_bessel"]["R=8.0"]["rows"] if r["N"] == 7 and r["K"] == k_val)
            for pn in p_names
        ))
    # Clamp tiny underflow zeros only if <= 1e-12 for log scale display? Avoid clipping: plot nonzero points!
    ir_ks = [k for k, v in zip(ks, max_ir) if v > 1e-12]
    ir_vals = [100.0 * v for v in max_ir if v > 1e-12]
    ax2.loglog(ks, [100.0 * v for v in max_p2], "s--", color=PALETTE["red"], ms=3.5, label=r"Paper II $P^2$ Laguerre")
    ax2.loglog(ks, [100.0 * v for v in max_bes], "^:", color=PALETTE["green"], ms=3.6, label=r"Dirichlet Bessel ($R=8$)")
    ax2.loglog(ir_ks, ir_vals, "o-", color=PALETTE["blue"], ms=3.6, label="IR-regular Laguerre")
    ax2.axhline(1.0, color=BASELINE, ls="--", lw=0.8)
    ax2.axhline(0.1, color=BASELINE, ls=":", lw=0.8)
    ax2.text(1.1, 1.18, "1%", fontsize=6.0, color=BASELINE)
    ax2.text(1.1, 0.12, "0.1%", fontsize=6.0, color=BASELINE)
    ax2.set_xlabel(r"Radial cutoff $K$ ($N=7$ angular closure)")
    ax2.set_ylabel(r"Max $H_6$ dual-Gram leakage (%)")
    ax2.set_ylim(3e-6, 150.0)
    ax2.legend(loc="lower left", fontsize=5.8, handletextpad=0.35)

    # Panel (c): A3(b1) Linear radial scaling (E2_displacement)
    ch = d_a3["part_a3b1_linear_radial_scaling"]["channels"]["E2_displacement"]
    cav_T = np.array([r["T_free"] for r in ch["cavity_bessel_rows"]], dtype=float)
    cav_K = np.array([r["K_min_1e2"] for r in ch["cavity_bessel_rows"]], dtype=float)
    lag_T = np.array([r["T_free"] for r in ch["laguerre_rows"]], dtype=float)
    lag_K = np.array([r["K_min_1e2"] for r in ch["laguerre_rows"]], dtype=float)
    ax3.plot(lag_T, lag_K, "s--", color=PALETTE["orange"], ms=3.8, label=r"Whole-space Laguerre ($T^{1.41}$)")
    ax3.plot(cav_T, cav_K, "o-", color=PALETTE["blue"], ms=3.8, label=r"Cavity Bessel ($1.45 R, R^2=0.9994$)")
    ax3.annotate(
        r"4.14$\times$ fewer" + "\n" + r"modes ($T=20$)",
        xy=(20.0, 36.5),
        xytext=(21.8, 76.0),
        fontsize=6.0,
        ha="center",
        arrowprops={"arrowstyle": "->", "color": PALETTE["blue"], "lw": 0.8},
    )
    ax3.set_xlabel(r"Free propagation horizon $T_{\rm free}$")
    ax3.set_ylabel(r"Minimum radial modes $K_{\min}$ ($10^{-2}$ err)")
    ax3.set_xlim(2.5, 27.5)
    ax3.set_ylim(0, 160)
    ax3.legend(loc="upper left", fontsize=5.8, handletextpad=0.35)

    # Panel (d): A3(b2) Narrow wavepacket sigma=0.10 2->2 KLT convergence
    s01 = d_a3["part_a3b2_wavepacket_klt"]["by_sigma"]["sigma=0.10"]
    ir30 = [r for r in s01["ir_regular_laguerre"]["rows"] if r["N"] == 30]
    bes30 = [r for r in s01["dirichlet_bessel_cavity"]["rows"] if r["N"] == 30]
    bes36 = [r for r in s01["dirichlet_bessel_cavity"]["rows"] if r["N"] == 36]
    ax4.loglog(
        [r["total_tt_modes"] for r in ir30],
        [100.0 * r["mhv_rel_err_vs_wp_cont"] for r in ir30],
        "s--",
        color=PALETTE["orange"],
        ms=3.6,
        label=r"IR-Laguerre ($N=30, K\leq 48$)",
    )
    ax4.loglog(
        [r["total_tt_modes"] for r in bes30],
        [100.0 * r["mhv_rel_err_vs_wp_cont"] for r in bes30],
        "o-",
        color=PALETTE["blue"],
        ms=3.6,
        label=r"Bessel cavity ($R=40, N=30$)",
    )
    ax4.loglog(
        [r["total_tt_modes"] for r in bes36],
        [100.0 * r["mhv_rel_err_vs_wp_cont"] for r in bes36],
        "^:",
        color=PALETTE["green"],
        ms=3.6,
        label=r"Bessel cavity ($R=40, N=36$)",
    )
    ax4.axhline(1.0, color=BASELINE, ls="--", lw=0.8)
    ax4.text(3.7e3, 1.15, "1% threshold", fontsize=6.0, color=BASELINE)
    ax4.scatter([57344], [0.6196], color=PALETTE["red"], s=34, zorder=5)
    ax4.text(
        5200,
        9.0,
        r"$(N=30,K=32)$" + "\n0.620% (57k TT)",
        fontsize=5.8,
        ha="left",
        va="bottom",
    )
    ax4.annotate(
        "",
        xy=(57344, 0.65),
        xytext=(1.25e4, 8.2),
        arrowprops={"arrowstyle": "->", "color": PALETTE["red"], "lw": 0.8},
    )
    ax4.set_xlabel(r"Physical TT modes $M_{\rm tot} = 2K(N^2-4)$")
    ax4.set_ylabel(r"MHV 2$\to$2 error vs WP cont. (%)")
    ax4.set_ylim(0.06, 130.0)
    ax4.legend(loc="lower left", fontsize=5.6, handletextpad=0.35)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig4_preview.png", dpi=220, facecolor="white")
    save(fig, str(HERE / "fig4_cavity_compactness_and_scaling"))
    plt.close(fig)


def make_fig5_oneloop_and_matter_ep(
    d_ol: dict, d_ep: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 5: (a) ADM 1-loop MHV crossed t-channel Dunbar-Norridge EFT cuts;
    (b) All-plus 4D 3-ghost PV BDDK scalar-box control vs 3D-cutoff anomaly;
    (c) Route C P_N scattering & dual Ward residuals vs j_ext/N Planck threshold;
    (d) Tangent-patch Moyal EP & Ward scaling vs Route C exact EP (j < N/2)."""
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=TEXT, ratio=0.84)
    ax1, ax2, ax3, ax4 = axes.flat

    # Panel (a): Crossed t-channel (-+-+) Dunbar-Norridge non-box EFT cut scan
    t_rows = d_ol["mhv_channel"]["eft_scattering_angle_scan"]["t_channel_dunbar_norridge_eft_cut_scan"]
    thetas = [r["theta_t_channel"] for r in t_rows]
    ax1.plot(
        thetas,
        [r["dunbar_norridge_full_im"] for r in t_rows],
        "-",
        color=BASELINE,
        lw=1.3,
        label=r"Full Dunbar–Norridge ($A_1,A_2$)",
    )
    ax1.plot(
        thetas,
        [r["adm_t_cut_im"] for r in t_rows],
        "o",
        color=PALETTE["blue"],
        ms=4.2,
        label=r"Paper II ADM $t$-cut ($0.32$–$1.31\%$)",
    )
    ax1.plot(
        thetas,
        [r["box_plus_ir_only_im"] for r in t_rows],
        "s--",
        color=PALETTE["red"],
        ms=3.5,
        label=r"Drop non-box EFT ($+7.7$–$55.3\%$)",
    )
    ax1.set_xlabel(r"Crossed $t$-channel angle $\theta_t$ [rad]")
    ax1.set_ylabel(r"$\mathrm{Im}(M_4^{(1)} / M_4^{\rm tree})$")
    ax1.set_ylim(0.20, 0.56)
    ax1.legend(loc="lower right", fontsize=5.3, handletextpad=0.35)

    # Panel (b): All-plus (++++) 4D 3-ghost PV BDDK scalar-box control vs M_PV
    pv_rows = d_ol["all_plus_channel"]["pauli_villars_4d_restoration"]["pv_scan"]
    mpv = np.array([r["M_pv"] for r in pv_rows], dtype=float)
    err_dir = [r["rel_err_direct_4d_vs_dimreg"] for r in pv_rows]
    err_smp = [r["rel_err_simplex_vs_dimreg"] for r in pv_rows]
    ax2.loglog(mpv, err_dir, "o-", color=PALETTE["blue"], ms=3.8, label="4D TOPT PV (BDDK control)")
    ax2.loglog(mpv, err_smp, "^:", color=PALETTE["green"], ms=3.6, label="4D simplex cubature")
    ax2.loglog(mpv, 0.430769 / (mpv**2), "--", color=BASELINE, lw=0.9, label=r"Analytic $0.431/M_{\rm PV}^2$")
    ax2.text(
        0.96,
        0.93,
        r"3D $H_3+H_4$ cutoffs:" "\n" r"$728\times$ / $2.6\times 10^5\times$ miss",
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=5.4,
        bbox={"facecolor": "#FBECEC", "edgecolor": "#D5A8A8", "linewidth": 0.5, "pad": 2.0},
    )
    ax2.set_xlabel(r"Pauli–Villars regulator scale $M_{\rm PV}$")
    ax2.set_ylabel(r"Rel. err. vs. continuum $\mathcal{M}_4^{(1)}(++++)$")
    ax2.set_ylim(3e-5, 8e-2)
    ax2.legend(loc="lower left", fontsize=5.2, handletextpad=0.35)

    # Panel (c): Route C P_N scattering & dual Ward residuals vs j_ext/N
    rc_rows = d_ep["part4_finite_n_moyal_vs_route_c"]["route_c_scattering_and_ward_scan"]
    jn = [r["j_ext_over_N"] for r in rc_rows]
    floor = 5e-19
    ax3.semilogy(
        jn,
        [max(floor, r["err_gammah"]) for r in rc_rows],
        "o-",
        color=PALETTE["blue"],
        ms=3.6,
        label=r"$\gamma h$ scattering err.",
    )
    ax3.semilogy(
        jn,
        [max(floor, r["err_phi4"]) for r in rc_rows],
        "s--",
        color=PALETTE["green"],
        ms=3.2,
        label=r"$\phi^4$ scattering err.",
    )
    ax3.semilogy(
        jn,
        [max(floor, r["ward_diffeo_gh_rel"]) for r in rc_rows],
        "^:",
        color=PALETTE["purple"],
        ms=3.2,
        label=r"Diffeo Ward ($\gamma h$)",
    )
    ax3.semilogy(
        jn,
        [max(floor, r["ward_u1_lorenz_gh_rel"]) for r in rc_rows],
        "d-.",
        color=PALETTE["orange"],
        ms=3.0,
        label=r"$U(1)$ Ward ($\gamma h$)",
    )
    ax3.axvline(0.5, color=BASELINE, ls="--", lw=0.9)
    ax3.text(0.515, 3e-10, r"Cap $j_{\rm ext}=N/2$", fontsize=5.3, color=BASELINE, ha="left")
    ax3.set_xlabel(r"External angular-momentum ratio $j_{\rm ext}/N$")
    ax3.set_ylabel("Relative scattering / Ward residual")
    ax3.set_ylim(3e-19, 1e3)
    ax3.legend(loc="upper left", fontsize=5.0, handletextpad=0.3)

    # Panel (d): Tangent-patch Moyal vs symmetric Moyal vs Route C exact EP (j < N/2)
    m_rows = [r for r in d_ep["part4_finite_n_moyal_vs_route_c"]["tangent_patch_moyal_scan"] if r["theta_patch"] > 0]
    th_p = [r["theta_patch"] for r in m_rows]
    ax4.loglog(
        th_p,
        [r["onesided"]["err_gammah"] for r in m_rows],
        "o-",
        color=PALETTE["red"],
        ms=3.5,
        label=r"1-sided Moyal $\gamma h$ ($O(\theta)$)",
    )
    ax4.loglog(
        th_p,
        [r["onesided"]["species_ep_ratio_shift_gh_over_ph"] for r in m_rows],
        "s--",
        color=PALETTE["orange"],
        ms=3.3,
        label=r"1-sided EP ratio shift",
    )
    ax4.loglog(
        th_p,
        [r["sym"]["err_gammah"] for r in m_rows],
        "^:",
        color=PALETTE["blue"],
        ms=3.5,
        label=r"Sym. Moyal $\gamma h$ ($O(\theta^2)$)",
    )
    ax4.loglog(
        th_p,
        [r["sym"]["ward_diffeo_ph_rel"] for r in m_rows],
        "d-.",
        color=PALETTE["purple"],
        ms=3.2,
        label=r"Sym. diffeo Ward ($\phi h$)",
    )
    ep_rc = d_ep["part4_finite_n_moyal_vs_route_c"]["route_c_weinberg_ep_err_j0p45N"]
    ax4.axhline(ep_rc, color=PALETTE["green"], ls="--", lw=1.0)
    ax4.text(
        0.0011,
        ep_rc * 2.5,
        rf"Route C $P_N$ EP ($j<N/2$): {ep_rc:.2e}",
        fontsize=5.2,
        color=PALETTE["green"],
        ha="left",
    )
    ax4.set_xlabel(r"Noncommutativity angle $\theta_{\rm patch}$")
    ax4.set_ylabel("EP / scattering / Ward error")
    ax4.set_ylim(2e-13, 8.0)
    ax4.legend(loc="lower right", bbox_to_anchor=(0.99, 0.16), fontsize=5.0, handletextpad=0.3)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig5_preview.png", dpi=220, facecolor="white")
    save(fig, str(HERE / "fig5_oneloop_and_matter_ep"))
    plt.close(fig)


def make_fig6_unified_bulk_corner_gluing(
    d_tc: dict, d_md: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 6: (a) Track C extensive 5-hel KLT convergence; (b) 3-diamond CG & Y-junction scaling;
    (c) Vaidya-quadrupole collapse vs linearized escape tamper; (d) Corner vs bulk entropy vs S_BH."""
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=TEXT, ratio=0.82)
    ax1, ax2, ax3, ax4 = axes.flat

    # Panel (a): Track C 5-helicity KLT & residual components vs A_*/lP^2
    sw = d_tc["part2i_einstein_limit"]["area_scaling_sweep_5hel"]
    areas_tc = [r["A_over_lP2"] for r in sw]
    ax1.loglog(
        areas_tc,
        [r["max_5hel_KLT_rel_err"] for r in sw],
        "o-",
        color=PALETTE["blue"],
        ms=3.5,
        label=r"5-hel max KLT err ($A_*^{-1.001}$)",
    )
    ax1.loglog(
        areas_tc,
        [r["mmpp_inertia_O_lP2_over_A"] for r in sw],
        "s--",
        color=PALETTE["orange"],
        ms=3.2,
        label=r"Corner inertia $O(\ell_P^2/A_*)$",
    )
    ax1.loglog(
        areas_tc,
        [r["mmpp_bch_quantum_O_hbar_over_A"] for r in sw],
        "^:",
        color=PALETTE["green"],
        ms=3.2,
        label=r"BCH quantum $O(\hbar/A_*)$",
    )
    ax1.loglog(
        areas_tc,
        [r["mmpp_uq_curvature_err"] for r in sw],
        "d-.",
        color=PALETTE["purple"],
        ms=3.0,
        label=r"$U_q$ curvature ($A_*^{-1.99}$)",
    )
    ax1.set_xlabel(r"Diamond boundary area $A_*/\ell_P^2$")
    ax1.set_ylabel("Relative KLT / bulk error")
    ax1.set_ylim(1e-10, 3e-3)
    ax1.legend(loc="upper right", fontsize=5.3, handletextpad=0.35)

    # Panel (b): 3-diamond sequential CG + 4-diamond Y-junction gap vs fixed O(1)
    cg_ext = d_md["part_a2_3diamond_associativity"]["coarse_grained_extensive_sweep"]
    yj = d_md["part_a3_subdivision_and_yjunction"]["y_junction_extensive_vs_fixed_O1"]
    ax2.loglog(
        [r["A_over_lP2"] for r in yj],
        [r["fixed_O1_gap_rel_err"] for r in yj],
        "s--",
        color=PALETTE["red"],
        ms=3.4,
        label=r"Y-junction fixed $O(1)$ $\gamma_\eta$",
    )
    ax2.loglog(
        [r["A_over_lP2"] for r in yj],
        [r["extensive_gap_rel_err"] for r in yj],
        "o-",
        color=PALETTE["blue"],
        ms=3.5,
        label=r"Y-junction extensive ($A_*^{-1.01}$)",
    )
    ax2.loglog(
        [r["A_over_lP2"] for r in cg_ext],
        [r["T_eff_rel_diff"] for r in cg_ext],
        "^:",
        color=PALETTE["green"],
        ms=3.5,
        label=r"3-diamond CG assoc. ($A_*^{-3.47}$)",
    )
    ax2.set_xlabel(r"Boundary area $A_*/\ell_P^2$")
    ax2.set_ylabel(r"Gluing / gap rel. error")
    ax2.set_ylim(1e-12, 1.0)
    ax2.legend(loc="lower left", fontsize=5.3, handletextpad=0.35)

    # Panel (c): Time-symmetric (K_ij = 0) collapse E_BY^NL vs linearized escape tamper
    steps = d_md["part_b2_vaidya_collapse"]["supercritical_collapse"]["steps"]
    v_vals = [r["v"] for r in steps]
    eby_nl = [r["E_BY"] for r in steps]
    eby_lin = [r["E_BY_linearized"] for r in steps]
    ah_frac = [r["A_AH_over_A_star"] if r["has_AH"] else np.nan for r in steps]
    ax3.semilogy(v_vals, eby_lin, "s--", color=PALETTE["red"], ms=3.3, label=r"Linearized $E_{\rm BY}^{\rm lin}$ (tamper)")
    ax3.semilogy(v_vals, eby_nl, "o-", color=PALETTE["blue"], ms=3.5, label=r"Nonlinear $E_{\rm BY}^{\rm NL}$ ($K_{ij}=0$)")
    ax3.semilogy(v_vals, ah_frac, "^-", color=PALETTE["green"], ms=3.6, label=r"Minimal horizon $A_{\rm AH}/A_*$")
    ax3.axhline(1.0, color=BASELINE, ls="--", lw=0.8)
    ax3.axvline(0.715, color=MUTED, ls=":", lw=0.8)
    ax3.text(0.07, 1.25, r"Cavity ceiling $R_*/G$", fontsize=5.6, color=BASELINE)
    ax3.text(0.735, 0.0020, "AH onset\n$v=0.715$", fontsize=5.5, color=MUTED, ha="left")
    ax3.set_xlabel(r"Collapse parameter $v$")
    ax3.set_ylabel(r"$E_{\rm BY}/(R_*/G)$ or $A_{\rm AH}/A_*$")
    ax3.set_ylim(0.001, 18.0)
    ax3.legend(loc="lower right", bbox_to_anchor=(0.99, 0.22), fontsize=5.3, handletextpad=0.35)

    # Panel (d): Corner entropy vs S_BH vs bulk-only 3D radiation
    ent = d_md["part_b3_corner_entropy"]["area_scaling_table"]
    a_ent = [r["A_over_lP2"] for r in ent]
    ax4.loglog(a_ent, [r["S_BH_derived"] for r in ent], "--", color=BASELINE, lw=1.1, label=r"$S_{\rm BH} = A/(4G\hbar)$")
    ax4.loglog(
        a_ent,
        [r["Uq_k4_TrackC_S_verlinde"] for r in ent],
        "o-",
        color=PALETTE["blue"],
        ms=3.5,
        label=r"Track C $U_q(k=4)$ ($A^{1.004}$)",
    )
    ax4.loglog(
        a_ent,
        [r["SU2_singlet_catalan_S"] for r in ent],
        "^:",
        color=PALETTE["orange"],
        ms=3.4,
        label=r"$SU(2)$ singlet ($A^{1.015}$)",
    )
    ax4.loglog(
        a_ent,
        [r["bulk_only_3D_radiation_S"] for r in ent],
        "s-",
        color=PALETTE["red"],
        ms=3.4,
        label=r"Bulk 3D rad. only ($A^{0.750}$)",
    )
    ax4.set_xlabel(r"Horizon area $A/\ell_P^2$")
    ax4.set_ylabel(r"Entropy / $\ln D$")
    ax4.legend(loc="upper left", fontsize=5.3, handletextpad=0.35)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig6_preview.png", dpi=220, facecolor="white")
    save(fig, str(HERE / "fig6_unified_bulk_corner_gluing"))
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate unified Wave 3 Paper II vector figures.")
    parser.add_argument("--preview-dir", type=Path, default=None, help="Optional PNG preview directory.")
    args = parser.parse_args()

    d_b1 = load_unified("results_b1_gpu.json")
    d_a3 = load_unified("results_a3.json")
    make_fig4_cavity_compactness_and_scaling(d_b1, d_a3, args.preview_dir)
    print("Generated fig4_cavity_compactness_and_scaling.{pdf,svg}")

    d_ol = load_unified("results_oneloop.json")
    d_ep = load_unified("results_matter_ep.json")
    make_fig5_oneloop_and_matter_ep(d_ol, d_ep, args.preview_dir)
    print("Generated fig5_oneloop_and_matter_ep.{pdf,svg}")

    d_tc = load_unified("results_trackc_unified.json")
    d_md = load_unified("results_multidiamond.json")
    make_fig6_unified_bulk_corner_gluing(d_tc, d_md, args.preview_dir)
    print("Generated fig6_unified_bulk_corner_gluing.{pdf,svg}")


if __name__ == "__main__":
    main()
