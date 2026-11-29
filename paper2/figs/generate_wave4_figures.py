#!/usr/bin/env python3
"""Generate publication vector figures (Figures 7 and 8) for Paper II v0.4 (Wave 4).

Reads verified JSON artifacts strictly from `verification/wave4_20261129/` and
renders PDF + SVG pairs at exact TEXT = 5.5 in width using `orx_figstyle`.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VERIF_WAVE4 = ROOT / "verification" / "wave4_20261129"
sys.path.insert(0, str(HERE))

from orx_figstyle import BASELINE, PALETTE, TEXT, figure_grid, panel_labels, save, use_style


def load_wave4(name: str) -> dict:
    return json.loads((VERIF_WAVE4 / name).read_text(encoding="utf-8"))


def fmt_sci(val: float, digits: int = 2) -> str:
    """Format a positive float as LaTeX mantissa \\times 10^{exp}."""
    exp = int(math.floor(math.log10(abs(val))))
    man = val / (10.0**exp)
    return rf"{man:.{digits}f}\times 10^{{{exp}}}"


def make_fig7_covariant_pv_finite_rank_1loop(
    d_pv: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 7:
    (a) 3/5/6-ghost PV sharp-ball & smooth p=8,12 boundary errors vs Lambda_spec/M_max;
    (b) Finite-rank P_R symmetry residuals (Pi_PR(0), 2-pt/4-pt Ward, Lorentz) 3-ghost vs 6-ghost;
    (c) Covariant 4D IR --++ Weinberg Re+Im & CM-vs-boosted invariance vs v0.3 CM pinch;
    (d) Full Dunbar-Norridge Eq. (5.8) R_DN real-part match + inset non-circular ++++ O(s/M_PV^2).
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.88)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): 3/5/6-ghost sharp-ball & p=8,12 smooth boundary errors (M_PV=20)
    # -------------------------------------------------------------------------
    p4 = d_pv["part4_finite_rank_spectral"]
    scans_m20 = {
        int(g["pv_order"]): g["scan"]
        for g in p4["grid_comparison"]
        if abs(float(g["M_pv"]) - 20.0) < 1e-9
    }
    r3 = scans_m20[3]
    r5 = scans_m20[5]
    r6 = scans_m20[6]

    ax1.semilogy(
        [x["Lambda_over_Mmax"] for x in r3],
        [x["grav_sharp_ball_rel_err"] for x in r3],
        "s--",
        color=PALETTE["red"],
        ms=3.4,
        label="3-ghost sharp ball",
    )
    ax1.semilogy(
        [x["Lambda_over_Mmax"] for x in r5],
        [x["grav_sharp_ball_rel_err"] for x in r5],
        "^:",
        color=PALETTE["orange"],
        ms=3.4,
        label="5-ghost sharp ball",
    )
    ax1.semilogy(
        [x["Lambda_over_Mmax"] for x in r6],
        [x["grav_sharp_ball_rel_err"] for x in r6],
        "o-",
        color=PALETTE["blue"],
        ms=3.6,
        label="6-ghost sharp ball",
    )
    r6_p8 = [x for x in r6 if x["grav_smooth_p8_rel_err"] is not None]
    r6_p12 = [x for x in r6 if x["grav_smooth_p12_rel_err"] is not None]
    ax1.semilogy(
        [x["Lambda_over_Mmax"] for x in r6_p8],
        [x["grav_smooth_p8_rel_err"] for x in r6_p8],
        "d-.",
        color=PALETTE["purple"],
        ms=3.2,
        label=r"6-ghost smooth ($p=8$)",
    )
    ax1.semilogy(
        [x["Lambda_over_Mmax"] for x in r6_p12],
        [x["grav_smooth_p12_rel_err"] for x in r6_p12],
        "v-",
        color=PALETTE["green"],
        ms=3.2,
        label=r"6-ghost smooth ($p=12$)",
    )
    ax1.axhline(0.01, color=BASELINE, ls="--", lw=0.75)
    ax1.text(16.1, 0.014, "1%", fontsize=5.3, color=BASELINE, ha="right", va="bottom")

    drop_fac = p4["summary_M20_L12"]["reduction_factor_6ghost_vs_3ghost_grav"]
    y3_12 = p4["summary_M20_L12"]["3ghost_grav_rel_err"]
    y6_12 = p4["summary_M20_L12"]["6ghost_grav_rel_err"]
    ax1.annotate(
        "",
        xy=(12.0, y6_12 * 1.9),
        xytext=(12.0, y3_12 * 0.55),
        arrowprops={"arrowstyle": "<->", "color": PALETTE["black"], "lw": 0.8},
    )
    ax1.text(
        12.45,
        math.sqrt(y3_12 * y6_12) * 1.4,
        rf"{drop_fac / 1e7:.2f}$\times 10^7\times$",
        fontsize=5.4,
        ha="left",
        va="center",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6},
    )
    ax1.set_xticks([4, 6, 8, 12, 16])
    ax1.set_xlim(3.5, 16.8)
    ax1.set_ylim(4e-5, 6e5)
    ax1.set_yticks([1e-3, 1e-1, 1e1, 1e3, 1e5])
    ax1.yaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlabel(r"Spectral ratio $\Lambda_{\rm spec}/M_{\max}$ ($M_{\rm PV}=20$)")
    ax1.set_ylabel(r"4D grav. boundary rel. err.")
    ax1.legend(loc="lower left", fontsize=5.1, handletextpad=0.35, labelspacing=0.22)

    # -------------------------------------------------------------------------
    # Panel (b): Finite-rank P_R symmetry residuals (3-ghost vs 6-ghost)
    # -------------------------------------------------------------------------
    p2 = d_pv["part2_symmetries_and_ward"]
    pr_rows = p2["finite_rank_PR_radial_truncation"]["rows"]
    pr3 = [r for r in pr_rows if int(r["pv_order"]) == 3]
    pr6 = [r for r in pr_rows if int(r["pv_order"]) == 6]
    x_pr = [r["Lambda_over_Mmax"] for r in pr6]

    metrics = [
        ("Ward_4pt_PR_rel", "4-pt Ward", PALETTE["red"], "s"),
        ("Pi_PR_k0_tadpole_matched", r"$|\Pi_{P_R}(0)|$", PALETTE["blue"], "o"),
        ("Ward_2pt_PR_rel", "2-pt Ward", PALETTE["orange"], "^"),
        ("Lorentz_CM_vs_Boost_PR_rel", "Lorentz", PALETTE["green"], "d"),
    ]
    for key, label, col, mk in metrics:
        ax2.semilogy(
            x_pr,
            [r[key] for r in pr3],
            linestyle="--",
            marker=mk,
            color=col,
            ms=3.2,
            lw=1.0,
            alpha=0.82,
        )
        ax2.semilogy(
            x_pr,
            [r[key] for r in pr6],
            linestyle="-",
            marker=mk,
            color=col,
            ms=3.4,
            lw=1.2,
            label=label,
        )

    c_max = max(
        p2["continuum_pv_Lambda_inf"]["max_amplitude_boost_rel_diff_3frame"],
        p2["continuum_pv_Lambda_inf"]["ward_4pt_onshell_rel"],
        p2["continuum_pv_Lambda_inf"]["graviton_mass_shift_Pi_k0_ren_max"],
    )
    ax2.axhline(c_max, color=BASELINE, ls=":", lw=0.85)
    ax2.text(
        8.15,
        c_max * 2.4,
        rf"Continuum PV ($\Lambda=\infty$): $\leq {fmt_sci(c_max, 1)}$",
        fontsize=5.1,
        color=BASELINE,
        ha="left",
    )
    ax2.text(
        8.2,
        7.0,
        "3-ghost (dashed): 9.2%–371%",
        fontsize=5.2,
        color=PALETTE["red"],
        ha="left",
        bbox={"facecolor": "#FBECEC", "edgecolor": "#D5A8A8", "lw": 0.45, "pad": 1.4},
    )
    ax2.text(
        15.85,
        1.9e-7,
        r"6-ghost (solid): $\propto \Lambda_{\rm spec}^{-8}$" "\n" r"($1.17$–$3.73\times 10^{-9}$ at 16)",
        fontsize=5.1,
        color=PALETTE["blue"],
        ha="right",
        va="bottom",
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax2.set_xticks([8, 12, 16])
    ax2.set_xlim(7.5, 16.5)
    ax2.set_ylim(2e-12, 60.0)
    ax2.set_yticks([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0])
    ax2.yaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_xlabel(r"Spectral ratio $\Lambda_{\rm spec}/M_{\max}$ ($M_{\rm PV}=15$)")
    ax2.set_ylabel(r"Finite-rank $P_R$ symmetry residual")
    ax2.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), ncol=2, fontsize=5.1, handletextpad=0.3, columnspacing=0.6)

    # -------------------------------------------------------------------------
    # Panel (c): Covariant 4D IR --++ Weinberg Re+Im vs v0.3 CM pinch
    # -------------------------------------------------------------------------
    p5 = d_pv["part5_mhv_ir_and_eft"]
    ir_rows = p5["m_ir_scan_cm_and_boost"]
    m_vals = np.array([r["m_ir"] for r in ir_rows], dtype=float)
    L_ir = np.log(1.0 / (m_vals**2))
    cm_re = np.array([r["cm_ren_over_tree"][0] for r in ir_rows], dtype=float)
    bo_re = np.array([r["boost_ren_over_tree"][0] for r in ir_rows], dtype=float)
    cm_im = np.array([r["cm_ren_over_tree"][1] for r in ir_rows], dtype=float)
    bo_im = np.array([r["boost_ren_over_tree"][1] for r in ir_rows], dtype=float)

    t6 = next(t for t in d_pv["part6_adversarial_tampers"]["tampers"] if t["name"] == "T6_3d_yukawa_cm_pinch_recreation")
    v03_coeff = float(t6["paper2_v03_full_4corner_reference"])
    L_dense = np.linspace(float(L_ir.min()), float(L_ir.max()), 80)
    m_dense = np.exp(-0.5 * L_dense)
    v03_pinch = v03_coeff / m_dense

    wb = p5["weinberg_benchmark_fits"]
    re_line = cm_re[-1] + float(wb["weinberg_re_exact"]) * (L_dense - L_ir[-1])
    im_line = cm_im[-1] + float(wb["weinberg_im_exact"]) * (L_dense - L_ir[-1])

    ax3.plot(L_dense, v03_pinch, "--", color=PALETTE["red"], lw=1.1, label=r"v0.3 3D ADM CM pinch ($+0.00668/m_{\rm IR}$)")
    ax3.plot(L_dense, im_line, ":", color=PALETTE["green"], lw=0.9)
    ax3.plot(L_ir, cm_im, "s", color=PALETTE["green"], ms=3.8, label=r"Cov. PV $\mathrm{Im}$ (CM & boost)")
    ax3.plot(L_ir, bo_im, "+", color=PALETTE["black"], ms=4.2, mew=0.7)
    ax3.plot(L_dense, re_line, ":", color=PALETTE["blue"], lw=0.9)
    ax3.plot(L_ir, cm_re, "o", color=PALETTE["blue"], ms=3.8, label=r"Cov. PV $\mathrm{Re}$ (CM & boost)")
    ax3.plot(L_ir, bo_re, "+", color=PALETTE["black"], ms=4.2, mew=0.7)
    ax3.axhline(0.0, color=BASELINE, ls="-", lw=0.6)

    min_cm_diff = min(r["cm_vs_boost_rel_diff"] for r in ir_rows)
    ax3.text(
        0.03,
        0.73,
        (
            rf"CM vs boost: ${fmt_sci(min_cm_diff, 2)}$" "\n"
            rf"Re slope: ${wb['re_slope_3param_fit']:.5f}$" "\n"
            rf"(exact ${wb['weinberg_re_exact']:.5f}$, {100.0*wb['re_slope_3param_rel_err']:.2f}%)"
        ),
        transform=ax3.transAxes,
        ha="left",
        va="top",
        fontsize=5.1,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.6},
    )
    ax3.set_xlim(4.3, 10.9)
    ax3.set_ylim(-0.18, 1.38)
    ax3.set_xlabel(r"IR logarithm $L_{\rm IR} = \ln(1/m_{\rm IR}^2)$")
    ax3.set_ylabel(r"$\mathcal{M}_4^{(1)}(--++) / \mathcal{M}_4^{\rm tree}$")
    ax3.legend(loc="upper left", fontsize=5.1, handletextpad=0.35, labelspacing=0.22)

    # -------------------------------------------------------------------------
    # Panel (d): Full DN Eq. (5.8) R_DN across 5 angles + inset ++++ O(s/M_PV^2)
    # -------------------------------------------------------------------------
    dn_re = p5["full_dunbar_norridge_real_part_check"]
    ang_rows = dn_re["angles"]
    x_ang = np.array([r["x_tu_over_s2"] for r in ang_rows], dtype=float)
    rdn_meas = np.array([r["rational_rem_measured_over_s"] for r in ang_rows], dtype=float)
    tot_errs = [r["total_real_rel_err"] for r in ang_rows]
    scale_err = float(dn_re["scale_invariance_E1p2_vs_E2p4_th90"]["rel_diff"])

    x_grid = np.linspace(0.015, 0.26, 120)
    rdn_curve = (841.0 / 90.0) * x_grid - (95.0 / 12.0) * (x_grid**2) + (x_grid**3)
    ax4.plot(x_grid, rdn_curve, "-", color=BASELINE, lw=1.2, label=r"Exact $R_{\rm DN}(1682,5303,7422)/s$")
    ax4.plot(x_ang, rdn_meas, "o", color=PALETTE["blue"], ms=4.2, zorder=4, label=r"Cov. PV (0 free const.)")
    ax4.text(
        0.04,
        0.78,
        (
            "Full DN Eq. (5.8) Re err:\n"
            rf"${fmt_sci(min(tot_errs), 2)}$–${fmt_sci(max(tot_errs), 2)}$" "\n"
            rf"Scale inv.: ${fmt_sci(scale_err, 2)}$"
        ),
        transform=ax4.transAxes,
        ha="left",
        va="top",
        fontsize=5.1,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.5},
    )
    ax4.set_xlim(0.0, 0.275)
    ax4.set_ylim(0.0, 2.35)
    ax4.set_xlabel(r"Kinematics $x = tu/s^2$ (5 angles $\theta$)")
    ax4.set_ylabel(r"Rational remainder $R_{\rm DN}/s$")
    ax4.legend(loc="upper left", fontsize=5.1, handletextpad=0.35, labelspacing=0.22)

    # Inset: Non-circular ++++ O(s/M_PV^2) convergence (5-ghost + 6-ghost live)
    ax_in = ax4.inset_axes([0.55, 0.22, 0.42, 0.39])
    m5_rows = d_pv["part3_noncircular_all_plus"]["M_pv_convergence_scan"]
    m6_rows = p4["double_scaling_6ghost_trajectory"]
    mpv5 = np.array([r["M_pv"] for r in m5_rows], dtype=float)
    err5 = np.array([r["rel_err_vs_one_loop_all_plus"] for r in m5_rows], dtype=float)
    mpv6 = np.array([r["M_pv"] for r in m6_rows], dtype=float)
    err6 = np.array([r["actual_6ghost_grav_rel_err"] for r in m6_rows], dtype=float)
    c6_an = float(p4["analytic_6ghost_O_invM2_coeff"])

    ax_in.loglog(mpv5, c6_an / (mpv5**2), "--", color=BASELINE, lw=0.8)
    ax_in.loglog(mpv5, err5, "o-", color=PALETTE["blue"], ms=2.6, lw=0.9, label="5g")
    ax_in.loglog(mpv6, err6, "s:", color=PALETTE["green"], ms=2.6, lw=0.9, label="6g")
    ax_in.xaxis.set_minor_locator(mticker.NullLocator())
    ax_in.yaxis.set_minor_locator(mticker.NullLocator())
    ax_in.set_xticks([10, 20, 40, 80])
    ax_in.set_xticklabels(["10", "20", "40", "80"], fontsize=5.1)
    ax_in.set_yticks([1e-4, 1e-3, 1e-2])
    ax_in.set_yticklabels([r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$"], fontsize=5.1)
    ax_in.tick_params(axis="both", pad=1.5)
    ax_in.set_xlabel(r"$M_{\rm PV}$ ($++++$)", fontsize=5.2, labelpad=1.5)
    ax_in.set_ylabel("Rel. err.", fontsize=5.2, labelpad=1.5)
    ax_in.set_xlim(8.2, 96.0)
    ax_in.set_ylim(5e-5, 1.2e-2)
    ax_in.legend(loc="lower left", fontsize=5.1, handlelength=0.9, handletextpad=0.25, borderaxespad=0.15)
    ax_in.grid(True, which="major", color="#E2E2E2", lw=0.35)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig7_preview.png", dpi=240, facecolor="white")
    save(fig, str(HERE / "fig7_covariant_pv_finite_rank_1loop"))
    plt.close(fig)


def make_fig8_pure_gr_cavity_and_so3_corner(
    d_bc: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 8:
    (a) Pure-GR cavity quantization on Y_+ (zero Q^7): cond=1.0 Weyl + p_D^2 bracket vs bare H2+H3+H4 plunge;
    (b) Horizon ceiling E_max=R_*/G, Weyl vs LB spread across hbar_eff, & 2D (E2,B2) quad vs non-quad;
    (c) Finite-N SO(3) Trilemma, BT O(1/N^2) Raychaudhuri/Witt (N<=64), & monopole BT EP scaling;
    (d) Genuine U_q(sl_2)_k (G_q>0) + pure-GR H_BY 3-diamond & 1->2->4 subdivision + 5-hel KLT decoupling.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.88)
    ax1, ax2, ax3, ax4 = axes.flat

    p1 = d_bc["part1_pure_GR_brown_york_quantization"]
    p2 = d_bc["part2_so3_equivariant_berezin_toeplitz_corner"]

    # -------------------------------------------------------------------------
    # Panel (a): Pure-GR cavity on Y_+ vs bare perturbative H2+H3+H4 plunge
    # -------------------------------------------------------------------------
    e2 = p1["single_mode_quantization"]["E2_m0"]
    b2 = p1["single_mode_quantization"]["B2_m0"]
    c_e2 = e2["grid_and_basis_convergence_24_36_48_64"]
    c_b2 = b2["grid_and_basis_convergence_24_36_48_64"]
    pert = e2["perturbative_taylor_and_failure"]["truncated_pert_unbounded_scan"]

    n_gr = [r["n_basis"] for r in c_e2]
    e2_w = [r["E0_weyl"] for r in c_e2]
    e2_lo = [r["pD2_spectral_bracket"]["E0_bracket_min"] for r in c_e2]
    e2_hi = [r["pD2_spectral_bracket"]["E0_bracket_max"] for r in c_e2]
    b2_w = [r["E0_weyl"] for r in c_b2]

    n_pf = [r["n_fock"] for r in pert]
    lam_pf = [r["lambda_min"] for r in pert]

    ax1.set_yscale("symlog", linthresh=2.0, linscale=0.65)
    ax1.fill_between(n_gr, e2_lo, e2_hi, color=PALETTE["blue"], alpha=0.22, label=r"$E_2$ $\hat{p}_D^2$ bracket")
    ax1.plot(n_gr, e2_w, "o-", color=PALETTE["blue"], ms=3.5, label=r"Pure-GR $E_2$ Weyl ($\mathrm{cond}=1$)")
    ax1.plot(n_gr, b2_w, "^-", color=PALETTE["green"], ms=3.5, label=r"Pure-GR $B_2$ Weyl ($\mathrm{cond}=1$)")
    ax1.plot(n_pf, lam_pf, "s--", color=PALETTE["red"], ms=3.5, label=r"Bare $H_2{+}H_3{+}H_4$ (no $\mathcal{Y}_+$)")
    ax1.axhline(0.0, color=BASELINE, ls=":", lw=0.75)

    rs_e2 = 100.0 * e2["weak_field_kappa_scan"][0]["rel_err_Delta_E0_2"]
    rs_b2 = 100.0 * b2["weak_field_kappa_scan"][0]["rel_err_Delta_E0_2"]
    ax1.text(
        0.97,
        0.05,
        (
            "Zero $Q^7$ wall\n"
            rf"RS PT ($\kappa=0.06$): {rs_e2:.2f}% / {rs_b2:.2f}%" "\n"
            rf"Bare $\lambda_{{\min}}={lam_pf[-1]:.1f}$"
        ),
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.1,
        bbox={"facecolor": "#FBECEC", "edgecolor": "#D5A8A8", "lw": 0.45, "pad": 1.6},
    )
    ax1.set_xlim(5, 68)
    ax1.set_ylim(-900.0, 9.5)
    ax1.set_yticks([-500, -50, -5, 0, 1, 5])
    ax1.set_yticklabels(["−500", "−50", "−5", "0", "1", "5"])
    ax1.yaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlabel(r"Basis / Fock truncation $N$")
    ax1.set_ylabel(r"Ground energy $E_0$ or $\lambda_{\min}$")
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), fontsize=5.1, handletextpad=0.32, labelspacing=0.22)

    # -------------------------------------------------------------------------
    # Panel (b): Horizon ceiling E_max=R_*/G, Weyl vs LB spread, & 2D (E2,B2)
    # -------------------------------------------------------------------------
    hz_e2 = e2["horizon_ceiling_and_ordering_scan"]
    hz_b2 = b2["horizon_ceiling_and_ordering_scan"]
    hb_e = np.array([r["hbar_eff"] for r in hz_e2], dtype=float)
    e0_e = np.array([r["E0_weyl"] for r in hz_e2], dtype=float)
    lb_e = np.array([r["E0_weyl"] * (1.0 + r["weyl_vs_LB_E0_rel"]) for r in hz_e2], dtype=float)
    hb_b = np.array([r["hbar_eff"] for r in hz_b2], dtype=float)
    e0_b = np.array([r["E0_weyl"] for r in hz_b2], dtype=float)

    c2d = p1["coupled_2mode_EB_quantization"]
    e0_2d_q = float(c2d["converged_D22_quad_E0"])
    e0_2d_nq = float(c2d["nonquadratic_2d_self_binding"]["calibrated_nonquad_2d_E0"])

    ax2.loglog(hb_e, e0_e, "o-", color=PALETTE["blue"], ms=3.3, label=r"$E_2$ Weyl $E_0$")
    ax2.loglog(hb_e, lb_e, "s--", color=PALETTE["orange"], ms=3.0, label=r"$E_2$ LB ($1.6$–$39.7\%$ spread)")
    ax2.loglog(hb_b, e0_b, "^:", color=PALETTE["green"], ms=3.2, label=r"$B_2$ Weyl $E_0$")
    ax2.fill_between(hb_e, e0_e, lb_e, color=PALETTE["orange"], alpha=0.16)
    ax2.axhline(16.0 * math.pi, color=PALETTE["red"], ls="--", lw=0.95)
    ax2.text(0.085, 16.0 * math.pi * 1.15, r"Horizon ceiling $E_{\max} = R_*/G = 16\pi$", fontsize=5.1, color=PALETTE["red"])

    ax2.scatter([0.25], [e0_2d_q], color=PALETTE["purple"], marker="D", s=24, zorder=5, label=rf"2D quad ($D=22$): {e0_2d_q:.4f}")
    ax2.scatter([0.25], [e0_2d_nq], color=PALETTE["black"], marker="x", s=26, linewidths=1.0, zorder=6, label=rf"2D non-quad: {e0_2d_nq:.4f}")
    ax2.annotate(
        r"2D $(E_2,B_2)$",
        xy=(0.25, e0_2d_q),
        xytext=(0.10, 6.2),
        fontsize=5.1,
        ha="left",
        arrowprops={"arrowstyle": "->", "color": PALETTE["purple"], "lw": 0.75},
    )

    ax2.set_xlim(0.068, 6.0)
    ax2.set_ylim(0.22, 115.0)
    ax2.set_yticks([1e0, 1e1, 1e2])
    ax2.set_xlabel(r"Effective quantum coupling $\hbar_{\rm eff}$")
    ax2.set_ylabel(r"Ground-state energy $E_0$")
    ax2.legend(loc="lower right", fontsize=5.05, handletextpad=0.3, labelspacing=0.20)

    # -------------------------------------------------------------------------
    # Panel (c): SO(3) Trilemma, BT O(1/N^2) Raych/Witt, & monopole EP scaling
    # -------------------------------------------------------------------------
    h2h = p2["head_to_head_N_sweep_4_to_64"]
    sl_h = p2["fitted_scaling_exponents_N24_to_64"]
    ns_h = [r["N"] for r in h2h]
    cartan = [r["cartan_SO3_hausdorff_defect"] for r in h2h]
    bt_ray = [r["bt_raychaudhuri_rel_4pi2_norm"] for r in h2h]
    ns_w = [r["N"] for r in h2h if r["N"] >= 6]
    bt_witt = [r["bt_jordan_witt_jacobi_rel"] for r in h2h if r["N"] >= 6]

    ep_sw = p2["matter_equivalence_principle"]["asymptotic_closed_form_sweep_j2"]
    sl_ep = p2["matter_equivalence_principle"]["asymptotic_slopes_N64_to_256"]
    ns_ep = [r["N"] for r in ep_sw]
    moyal_ep = [r["onesided_EP_split_w0_w2"] for r in ep_sw]
    beta_ep = [r["sym_beta_split_w2_vs_w0"] for r in ep_sw]
    op_j_ep = [r["sym_op_jordan_bt_EP_split"] for r in ep_sw]

    ax3.loglog(ns_h, cartan, "d--", color=PALETTE["orange"], ms=3.0, label=rf"Cartan $SO(3)$ ($N^{{{sl_h['cartan_SO3_hausdorff_vs_N']:.2f}}}$)")
    ax3.loglog(ns_ep, moyal_ep, "v--", color=PALETTE["red"], ms=3.0, label=rf"1-sided Moyal EP ($N^{{{sl_ep['onesided_moyal_slope_vs_N']:.2f}}}$)")
    ax3.loglog(ns_ep, beta_ep, "x:", color=PALETTE["black"], ms=3.2, lw=0.95, label=rf"Monopole $\beta_j$ EP ($N^{{{sl_ep['sym_beta_split_asympt_slope_vs_N']:.2f}}}$)")
    ax3.loglog(ns_w, bt_witt, "^-", color=PALETTE["purple"], ms=3.1, label=rf"BT Witt ($N^{{{sl_h['bt_jordan_witt_jacobi_vs_N']:.2f}}}$)")
    ax3.loglog(ns_h, bt_ray, "o-", color=PALETTE["blue"], ms=3.2, label=rf"BT Raych. ($N^{{{sl_h['bt_raychaudhuri_4pi2_vs_N']:.2f}}}$)")
    ax3.loglog(ns_ep, op_j_ep, "s-", color=PALETTE["green"], ms=3.1, label=rf"Op. Jordan BT EP ($N^{{{sl_ep['sym_op_jordan_bt_asympt_slope_vs_N']:.2f}}}$)")

    ax3.text(
        0.03,
        0.04,
        r"$N=4$ Witt $= 2.4\times 10^{-15}$ ($\mathrm{Cl}_5$)",
        transform=ax3.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.1,
        bbox={"facecolor": "white", "edgecolor": "#CFCFCF", "lw": 0.4, "pad": 1.2},
    )
    ax3.set_xlim(3.5, 310)
    ax3.set_ylim(9e-5, 2.0)
    ax3.set_yticks([1e-4, 1e-3, 1e-2, 1e-1, 1e0])
    ax3.set_xlabel(r"Fuzzy / Berezin–Toeplitz rank $N$")
    ax3.set_ylabel("Algebraic / EP defect")
    ax3.legend(loc="lower left", bbox_to_anchor=(0.01, 0.14), fontsize=5.05, handletextpad=0.28, labelspacing=0.18)

    # -------------------------------------------------------------------------
    # Panel (d): Genuine U_q(sl_2)_k (G_q>0) + pure-GR H_BY network & 5-hel KLT
    # -------------------------------------------------------------------------
    cg = p2["so3_equivariant_corner_and_multidiamond"]
    md = cg["genuine_uq_multidiamond_network"]
    sw_ext = md["sequential_sw_3diamond_extensive_sweep"]
    sw_fix = md["sequential_sw_3diamond_fixed_O1_sweep"]
    sub_sw = md["subdivision_1_2_4_pure_GR_Gq"]["sweep_R1_to_R8"]
    klt_sw = cg["klt_5hel_decoupling_sweep"]

    ax4.loglog(
        [r["A_over_lP2"] for r in sw_fix],
        [r["T_eff_rel_diff"] for r in sw_fix],
        "s--",
        color=PALETTE["red"],
        ms=3.1,
        label=r"3-diam. SW fixed $O(1)$",
    )
    ax4.loglog(
        [r["A_over_lP2"] for r in sw_ext],
        [r["T_eff_rel_diff"] for r in sw_ext],
        "^-",
        color=PALETTE["green"],
        ms=3.3,
        label=rf"3-diam. SW ext. ($A^{{{md['sequential_sw_extensive_T_slope_vs_A']:.2f}}}$)",
    )
    ax4.loglog(
        [r["A_over_lP2"] for r in sub_sw],
        [r["sub4_graviton_amp_rel_err"] for r in sub_sw],
        "d-.",
        color=PALETTE["orange"],
        ms=3.2,
        label=rf"$1\to 4$ GR amp ($A^{{{md['subdivision_1_2_4_pure_GR_Gq']['sub4_graviton_amp_slope_vs_A']:.2f}}}$)",
    )
    ax4.loglog(
        [r["A_over_lP2"] for r in sub_sw],
        [r["sub4_nonmarkov_semigroup_defect"] for r in sub_sw],
        "v:",
        color=PALETTE["purple"],
        ms=3.1,
        label=rf"$1\to 4$ non-Markov ($A^{{{md['subdivision_1_2_4_pure_GR_Gq']['sub4_nonmarkov_slope_vs_A']:.2f}}}$)",
    )
    ax4.loglog(
        [r["A_over_lP2"] for r in klt_sw],
        [r["max_5hel_KLT_rel_err"] for r in klt_sw],
        "o-",
        color=PALETTE["blue"],
        ms=3.4,
        label=rf"5-hel KLT ($A^{{{cg['klt_5hel_slope_vs_A']:.3f}}}$)",
    )
    f_err = float(md["max_exact_3d_hamiltonian_rel_diff"])
    ax4.text(
        0.97,
        0.96,
        rf"Exact 3-diam. $F$-move: ${fmt_sci(f_err, 2)}$",
        transform=ax4.transAxes,
        ha="right",
        va="top",
        fontsize=5.1,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax4.set_xlim(9.0, 1.8e6)
    ax4.set_ylim(8e-11, 5.0)
    ax4.set_yticks([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0])
    ax4.yaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_xlabel(r"Boundary area $A_*/\ell_P^2$")
    ax4.set_ylabel("Gluing / KLT rel. error")
    ax4.legend(loc="upper right", bbox_to_anchor=(0.99, 0.85), fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig8_preview.png", dpi=240, facecolor="white")
    save(fig, str(HERE / "fig8_pure_gr_cavity_and_so3_corner"))
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Paper II v0.4 Wave 4 vector figures (Figs 7 and 8).")
    parser.add_argument("--preview-dir", type=Path, default=None, help="Optional PNG preview directory.")
    args = parser.parse_args()

    d_pv = load_wave4("results_covariant_pv_curated.json")
    make_fig7_covariant_pv_finite_rank_1loop(d_pv, args.preview_dir)
    print("Generated fig7_covariant_pv_finite_rank_1loop.{pdf,svg}")

    d_bc = load_wave4("results_bulk_corner_curated.json")
    make_fig8_pure_gr_cavity_and_so3_corner(d_bc, args.preview_dir)
    print("Generated fig8_pure_gr_cavity_and_so3_corner.{pdf,svg}")


if __name__ == "__main__":
    main()
