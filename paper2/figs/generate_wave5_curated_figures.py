#!/usr/bin/env python3
"""Generate publication vector figures (Figures 11-14) for Paper II v0.5.2 (Wave 5 Curated Unification).

Reads verified JSON artifacts strictly from `verification/wave5_20261129/` and
renders PDF + SVG pairs at exact TEXT = 5.5 in width using `orx_figstyle`.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VERIF_WAVE5 = ROOT / "verification" / "wave5_20261129"
sys.path.insert(0, str(HERE))

from orx_figstyle import BASELINE, PALETTE, TEXT, figure_grid, panel_labels, save, use_style


def load_wave5(name: str) -> dict:
    return json.loads((VERIF_WAVE5 / name).read_text(encoding="utf-8"))


def fmt_sci(val: float, digits: int = 2) -> str:
    """Format a nonzero float as LaTeX mantissa \\times 10^{exp}."""
    exp = int(math.floor(math.log10(abs(val))))
    man = val / (10.0**exp)
    return rf"{man:.{digits}f}\times 10^{{{exp}}}"


def _mirror_preview(fig, stem: str, mirror_dir: Path | None) -> None:
    if mirror_dir is None:
        return
    mirror_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(mirror_dir / f"{stem}_preview.png", dpi=240, facecolor="white")


def _mirror_pdf(stem: str, mirror_dir: Path | None) -> None:
    if mirror_dir is None:
        return
    mirror_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HERE / f"{stem}.pdf", mirror_dir / f"{stem}.pdf")


def make_fig11_unified_action_pure_gr_hmc(
    d1: dict, mirror_dir: Path | None = None
) -> None:
    """Fig 11 (Track 1):
    (a) Exact DtN radial flux O(l_P^2 / A_*) decoupling (B2-even & B2-odd);
    (b) D_2d Weyl convergence vs direct 4D PDE + strong-momentum saturation inset;
    (c) Zero-Q^7 Pure-GR HMC correlators & transfer-operator OS vs dual Stelle R^2 controls;
    (d) Finite-R_* -> inf anisotropic Poisson-Bessel convergence + general alpha_gf curved Ward inset.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.90)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): Exact DtN radial flux O(l_P^2 / A_*) decoupling (even & odd)
    # -------------------------------------------------------------------------
    p1a = d1["part1a_exact_boundary_flux"]
    scan = p1a["R_star_decoupling_scan"]
    exp1a = p1a["fitted_asymptotic_exponents"]
    a_vals = np.array([r["A_over_lP2"] for r in scan], dtype=float)
    g1_err = np.array([r["gap1_even_rel_err"] for r in scan], dtype=float)
    g2_err = np.array([r["gap2_odd_rel_err"] for r in scan], dtype=float)
    g3_err = np.array([r["gap3_even_rel_err"] for r in scan], dtype=float)

    ax1.loglog(
        a_vals,
        g2_err,
        "s-",
        color=PALETTE["orange"],
        ms=3.4,
        label=rf"$\Delta E_2^{{(\mathrm{{odd}})}}$ ($A^{{{exp1a['gap2_odd_rel_err_vs_A_over_lP2_slope']:.3f}}}$)",
    )
    ax1.loglog(
        a_vals,
        g3_err,
        "^--",
        color=PALETTE["green"],
        ms=3.3,
        label=rf"$\Delta E_3^{{(\mathrm{{even}})}}$ ($A^{{{exp1a['gap3_even_rel_err_vs_A_over_lP2_slope']:.3f}}}$)",
    )
    ax1.loglog(
        a_vals,
        g1_err,
        "o-",
        color=PALETTE["blue"],
        ms=3.4,
        label=rf"$\Delta E_1^{{(\mathrm{{even}})}}$ ($A^{{{exp1a['gap1_even_rel_err_vs_A_over_lP2_slope']:.3f}}}$)",
    )
    ref_line = g2_err[0] * (a_vals[0] / a_vals) * 1.45
    ax1.loglog(a_vals, ref_line, ":", color=BASELINE, lw=0.95, label=r"$\propto \ell_P^2 / A_*$ guide")

    uq4 = p1a["coupled_Uq_exact_DtN_models"]["Uq_k4_exact_DtN_Gq"]
    ax1.text(
        0.04,
        0.05,
        (
            r"Exact $-\partial_r\psi|_{\partial B}$ (zero $W_{\rm gr}$)" "\n"
            r"$n_{\rm lad}=48$ (no $R_*=1$ sign flip)" "\n"
            rf"$U_q(k=4)$ alg: $\leq {fmt_sci(uq4['uq_star_unitarity_err'], 1)}$"
        ),
        transform=ax1.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax1.set_xlim(9.0, 2.0e4)
    ax1.set_ylim(2e-7, 6e-3)
    ax1.set_yticks([1e-6, 1e-5, 1e-4, 1e-3])
    ax1.yaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlabel(r"Cavity boundary area $A_*/\ell_P^2$")
    ax1.set_ylabel(r"Coupled gap shift $|\Delta E - \Delta E_{\rm bare}|/\Delta E_{\rm bare}$")
    ax1.legend(loc="upper right", fontsize=5.05, handletextpad=0.3, labelspacing=0.20)

    # -------------------------------------------------------------------------
    # Panel (b): D_2d Weyl convergence + strong-momentum saturation inset
    # -------------------------------------------------------------------------
    p1b = d1["part1b_nonquadratic_2d_pde"]
    conv = p1b["basis_convergence_D14_D18_D22"]
    d2d = np.array([r["D_2d"] for r in conv], dtype=float)
    q_e0 = np.array([r["quad_sym_E0"] for r in conv], dtype=float)
    nq_e0 = np.array([r["nonquad_weyl_E0"] for r in conv], dtype=float)
    q_g1 = np.array([r["quad_sym_gap1"] for r in conv], dtype=float)
    nq_g1 = np.array([r["nonquad_weyl_gap1"] for r in conv], dtype=float)
    d4_e0 = float(p1b["direct_4d_pde_weyl"]["E0_direct_weak"])
    d4_g1 = float(p1b["direct_4d_pde_weyl"]["gap1_direct_weak"])

    ax2.plot(d2d, q_e0, "s--", color=PALETTE["red"], ms=3.5, label=r"Quad. proxy $E_0$")
    ax2.plot(d2d, nq_e0, "o-", color=PALETTE["blue"], ms=3.6, label=r"Non-quad Weyl $E_0$")
    ax2.plot(d2d, q_g1, "^--", color=PALETTE["orange"], ms=3.4, label=r"Quad. proxy $\Delta E_1$")
    ax2.plot(d2d, nq_g1, "d-", color=PALETTE["green"], ms=3.5, label=r"Non-quad Weyl $\Delta E_1$")
    ax2.axhline(d4_e0, color=PALETTE["blue"], ls=":", lw=0.9)
    ax2.axhline(d4_g1, color=PALETTE["green"], ls=":", lw=0.9)
    ax2.text(
        14.15,
        d4_e0 - 0.025,
        rf"4D PDE $E_0={d4_e0:.4f}$",
        fontsize=5.05,
        color=PALETTE["blue"],
        va="top",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4, "alpha": 0.88},
    )
    ax2.text(
        14.15,
        d4_g1 - 0.025,
        rf"4D PDE $\Delta E_1={d4_g1:.4f}$",
        fontsize=5.05,
        color=PALETTE["green"],
        va="top",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4, "alpha": 0.88},
    )

    ax2.set_xticks([14, 18, 22])
    ax2.set_xlim(13.3, 22.8)
    ax2.set_ylim(1.62, 2.54)
    ax2.set_xlabel(r"2D disk truncation degree $D_{2{\rm d}}$ ($\hbar_{\rm eff}=0.25$)")
    ax2.set_ylabel(r"Energy / gap (cavity units)")
    ax2.legend(loc="upper right", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: p=(10,10) strong-momentum saturation vs quadratic proxy
    lp = p1b["large_p_10_10_check"]
    ax2_in = ax2.inset_axes([0.62, 0.11, 0.36, 0.33])
    ax2_in.set_facecolor("white")
    vals_lp = [float(lp["exact_nonlinear_pde"]), float(lp["quadratic_proxy"])]
    ax2_in.bar([0, 1], vals_lp, width=0.58, color=[PALETTE["blue"], PALETTE["red"]], edgecolor="none")
    ax2_in.set_xticks([0, 1])
    ax2_in.set_xticklabels(["PDE", "Quad"], fontsize=5.05)
    ax2_in.set_yticks([0, 100, 200])
    ax2_in.set_yticklabels(["0", "100", "200"], fontsize=5.05)
    ax2_in.set_ylim(0, 250)
    ax2_in.tick_params(axis="both", pad=1.2)
    ax2_in.set_ylabel(r"$H_{\rm BY}(10)$", fontsize=5.05, labelpad=1.2)
    ax2_in.text(0, vals_lp[0] + 10, f"{vals_lp[0]:.1f}", ha="center", va="bottom", fontsize=5.05, color=PALETTE["blue"])
    ax2_in.text(1, vals_lp[1] + 8, f"{lp['overestimate_factor']:.2f}x", ha="center", va="bottom", fontsize=5.05, color=PALETTE["red"])

    # -------------------------------------------------------------------------
    # Panel (c): Zero-Q^7 Pure-GR HMC correlators + dual Stelle OS witness inset
    # -------------------------------------------------------------------------
    p1c = d1["part1c_pure_gr_hmc"]
    gr = p1c["pure_gr_hmc"]
    chE = gr["channel_E_gap1_and_OS"]
    chB = gr["channel_B_gap2_and_OS"]
    dtau = float(p1c["action_parameters"]["dtau"])
    hbar_eff = float(p1c["action_parameters"]["hbar_eff"])
    n_lag = np.arange(len(chE["G_mean_0_to_10"]), dtype=float)
    tau_arr = n_lag * dtau
    ge = np.array(chE["G_mean_0_to_10"], dtype=float)
    gb = np.array(chB["G_mean_0_to_10"], dtype=float)

    top10 = p1c["exact_2d_transfer_operator_OS_audit"]["NH10_full"]
    ax3.semilogy(tau_arr, ge, "o", color=PALETTE["blue"], ms=3.4, label=rf"HMC $E_2$ ($\Delta E_1={chE['gap_mean']:.3f}\pm{chE['gap_se']:.3f}$)")
    ax3.semilogy(tau_arr, ge[0] * np.exp(-float(top10["gap1"]) * tau_arr / hbar_eff), "-", color=PALETTE["blue"], lw=1.05, alpha=0.88)
    ax3.semilogy(tau_arr, gb, "s", color=PALETTE["green"], ms=3.3, label=rf"HMC $B_2$ ($\Delta E_2={chB['gap_mean']:.3f}\pm{chB['gap_se']:.3f}$)")
    ax3.semilogy(tau_arr, gb[0] * np.exp(-float(top10["gap2"]) * tau_arr / hbar_eff), "--", color=PALETTE["green"], lw=1.05, alpha=0.88)

    ax3.text(
        0.04,
        0.05,
        (
            r"Zero $Q^7$; 80k HMC" "\n"
            r"$T_{\Delta\tau}$: $0$ neg. evals" "\n"
            rf"SD: ${gr['schwinger_dyson']['E_mean']:.4f}, {gr['schwinger_dyson']['B_mean']:.4f}$"
        ),
        transform=ax3.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.2},
    )
    ax3.set_xlim(-0.008, 0.212)
    ax3.set_ylim(2.2e-3, 1.05e-1)
    ax3.set_yticks([3e-3, 1e-2, 3e-2, 1e-1])
    ax3.set_yticklabels([r"$3\times 10^{-3}$", r"$10^{-2}$", r"$3\times 10^{-2}$", r"$10^{-1}$"])
    ax3.yaxis.set_minor_locator(mticker.NullLocator())
    ax3.set_xlabel(r"Euclidean time separation $\tau = n\Delta\tau$")
    ax3.set_ylabel(r"Correlator $G(\tau)$ (cavity units)")
    ax3.legend(loc="upper right", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: OS witness z-score (Pure-GR vs Stelle m_g=12 & m_g=25) in upper-right open space
    st12 = p1c["stelle_R2_lee_wick_control_mg12"]
    st25 = p1c["stelle_R2_real_ostrogradsky_control_mg25"]
    ax3_in = ax3.inset_axes([0.61, 0.49, 0.37, 0.31])
    ax3_in.set_facecolor("white")
    z_e = [float(chE["os_heldout_witness_z"]), float(st25["os_heldout_witness_E_z_sigma"]), float(st12["os_heldout_witness_E_z_sigma"])]
    z_b = [float(chB["os_heldout_witness_z"]), float(st25["os_heldout_witness_B_z_sigma"]), float(st12["os_heldout_witness_B_z_sigma"])]
    y_pos = np.array([2.0, 1.0, 0.0])
    ax3_in.barh(y_pos + 0.17, z_e, height=0.32, color=PALETTE["blue"], label="E")
    ax3_in.barh(y_pos - 0.17, z_b, height=0.32, color=PALETTE["red"], label="B")
    ax3_in.axvline(0.0, color=BASELINE, lw=0.7)
    ax3_in.set_yticks(y_pos)
    ax3_in.set_yticklabels(["GR", r"$m_g25$", r"$m_g12$"], fontsize=5.05)
    ax3_in.set_xlim(-76, 12)
    ax3_in.set_xticks([-60, -30, 0])
    ax3_in.set_xticklabels(["−60", "−30", "0"], fontsize=5.05)
    ax3_in.tick_params(axis="both", pad=1.2)
    ax3_in.set_xlabel(r"OS witness $z$ ($\sigma$)", fontsize=5.05, labelpad=1.2)
    ax3_in.legend(loc="lower left", fontsize=5.0, handlelength=0.8, handletextpad=0.25, borderaxespad=0.1)

    # -------------------------------------------------------------------------
    # Panel (d): Finite-R_* -> inf anisotropic Poisson-Bessel + alpha_gf inset
    # -------------------------------------------------------------------------
    p1d = d1["part1d_unified_action_and_tampers"]
    fscan = [r for r in p1d["finite_R_star_recovery_scan"] if r["R_star"] != "inf"]
    r_vals = np.array([float(r["R_star"]) for r in fscan], dtype=float)
    dlam = np.array([max(float(r["dLam_1pt_vs_continuum_rel"]), 1e-17) for r in fscan], dtype=float)
    pik0 = np.array([float(r["Pi_k0_ren_abs"]) for r in fscan], dtype=float)
    ward2 = np.array([float(r["ward_2pt_offshell_rel"]) for r in fscan], dtype=float)
    pisp_mask = [i for i, r in enumerate(fscan) if float(r["Pi_sp_vs_continuum_rel"]) > 0]
    r_pisp = r_vals[pisp_mask]
    pisp = np.array([float(fscan[i]["Pi_sp_vs_continuum_rel"]) for i in pisp_mask], dtype=float)

    ax4.loglog(r_vals, ward2, "s-", color=PALETTE["red"], ms=3.3, label=r"2-pt Ward rel.")
    ax4.loglog(r_pisp, pisp, "^--", color=PALETTE["orange"], ms=3.3, label=r"$\Pi_{\rm sp}$ rel.")
    ax4.loglog(r_vals, pik0, "o-", color=PALETTE["blue"], ms=3.3, label=r"$|\Pi_{\rm ren}(0)|$")
    ax4.loglog(r_vals, dlam, "d:", color=PALETTE["green"], ms=3.2, label=r"1-pt $\Delta\Lambda$ rel.")
    ax4.set_xlim(3.2, 340.0)
    ax4.set_ylim(1e-17, 5e-2)
    ax4.set_xticks([4, 16, 64, 256])
    ax4.set_xticklabels(["4", "16", "64", "256"])
    ax4.xaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_yticks([1e-16, 1e-12, 1e-8, 1e-4])
    ax4.yaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_xlabel(r"Cavity radius $R_*$ (Poisson–Bessel)")
    ax4.set_ylabel(r"Continuum recovery residual")
    ax4.legend(loc="lower left", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: general alpha_gf curved invariance vs true off-shell shift
    ascan = p1d["alpha_gf_gauge_independence_scan"]
    agf = np.array([float(r["alpha_gf"]) for r in ascan], dtype=float)
    offsh = np.array([max(float(r["offshell_nonRicciFlat_diff_vs_alpha1"]), 1e-16) for r in ascan], dtype=float)
    w_agf = np.array([float(r["ward_2pt_offshell_rel"]) for r in ascan], dtype=float)
    tt_agf = np.array([float(r["onshell_TT_Pi_abs"]) for r in ascan], dtype=float)
    ax4_in = ax4.inset_axes([0.58, 0.56, 0.40, 0.40])
    ax4_in.set_facecolor("white")
    ax4_in.semilogy(agf[agf != 1.0], offsh[agf != 1.0], "o-", color=PALETTE["purple"], ms=2.8, lw=0.9, label="Off-sh.")
    ax4_in.semilogy(agf, tt_agf, "s--", color=PALETTE["blue"], ms=2.6, lw=0.9, label="TT")
    ax4_in.semilogy(agf, w_agf, "^:", color=PALETTE["green"], ms=2.6, lw=0.9, label="Ward")
    ax4_in.set_xticks([0.5, 1.0, 1.5, 2.0])
    ax4_in.set_xticklabels(["0.5", "1", "1.5", "2"], fontsize=5.05)
    ax4_in.set_yticks([1e-14, 1e-7, 1e0])
    ax4_in.set_yticklabels([r"$10^{-14}$", r"$10^{-7}$", r"$1$"], fontsize=5.05)
    ax4_in.set_ylim(1e-15, 12.0)
    ax4_in.yaxis.set_minor_locator(mticker.NullLocator())
    ax4_in.tick_params(axis="both", pad=1.2)
    ax4_in.set_xlabel(r"$\alpha_{\rm gf}$", fontsize=5.05, labelpad=1.0)
    ax4_in.set_ylabel("Mag.", fontsize=5.05, labelpad=1.2)
    ax4_in.legend(loc="center left", fontsize=5.0, handlelength=0.8, handletextpad=0.22, borderaxespad=0.1)

    panel_labels([ax1, ax2, ax3, ax4])
    stem = "fig11_unified_action_pure_gr_hmc"
    _mirror_preview(fig, stem, mirror_dir)
    save(fig, str(HERE / stem))
    _mirror_pdf(stem, mirror_dir)
    plt.close(fig)


def make_fig12_unitary_uv_bakeoff_and_2loop_c3(
    d2: dict, mirror_dir: Path | None = None
) -> None:
    """Fig 12 (Track 2):
    (a) U1 Lorentzian UV blowup & adaptive UHP complex ghost poles (FALSIFIED);
    (b) U2 D=4,10 partial-wave positivity + critical D + Clarabel Q-SDP vs Phase 8A placement inset;
    (c) Modular F 1-loop & Siegel F_2 2-loop UV finiteness vs strip 1/eps divergence;
    (d) Eguchi-Hanson & Schwarzschild I_3 = C^3 curvature profiles + live SVD/lstsq obstruction inset.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.90)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): U1a Lorentzian UV blowup & UHP complex ghost poles (FALSIFIED)
    # -------------------------------------------------------------------------
    u1a = d2["part_2a_u1_entire_function"]["lorentzian_above_Lambda"]["U1a_exp_minus_p2"]
    bscan = u1a["bubble_scan"]
    s_vals = np.array([float(r["s_over_Lambda2"]) for r in bscan], dtype=float)
    re_u1 = np.array([abs(float(r["Re_B_U1a"])) for r in bscan], dtype=float)
    re_qft = np.array([abs(float(r["Re_B_causal_disp"])) for r in bscan], dtype=float)
    pw_rat = np.array([float(r["pw_unitarity_circle_ratio_lam0p05"]) for r in bscan], dtype=float)

    ax1.semilogy(s_vals, re_u1, "o-", color=PALETTE["red"], ms=3.4, label=r"$|\mathrm{Re}\,\mathcal{B}_{\rm U1a}(s)|$")
    ax1.semilogy(s_vals, pw_rat, "s--", color=PALETTE["orange"], ms=3.3, label=r"$|\mathcal{M}_0|/(16\pi/\beta)$")
    ax1.semilogy(s_vals, re_qft, "^:", color=PALETTE["blue"], ms=3.3, label=r"$|\mathrm{Re}\,\mathcal{B}_{\rm QFT}^{\rm causal}|$")
    ax1.axhline(1.0, color=BASELINE, ls="--", lw=0.85)
    ax1.text(0.8, 1.8, "PW unitarity ceiling = 1", fontsize=5.05, color=BASELINE, va="bottom")

    p_amp = u1a["complex_upper_half_plane_poles"]["resummed_amplitude_uhp_pole"]
    p_prp = u1a["complex_upper_half_plane_poles"]["dressed_propagator_uhp_pole"]
    ax1.text(
        0.04,
        0.96,
        (
            "U1 FALSIFIED above $\\Lambda$:\n"
            rf"Amp. pole: ${p_amp['s_pole_re']:.2f}+{p_amp['s_pole_im']:.2f}i$" "\n"
            rf"Prop. pole: ${p_prp['s_pole_re']:.2f}+{p_prp['s_pole_im']:.2f}i$" "\n"
            rf"(adaptive mp.quad res $\leq {fmt_sci(p_amp['residual'], 1)}$)"
        ),
        transform=ax1.transAxes,
        ha="left",
        va="top",
        fontsize=5.05,
        bbox={"facecolor": "#FBECEC", "edgecolor": "#D5A8A8", "lw": 0.45, "pad": 1.3},
    )
    ax1.set_xlim(-0.8, 36.8)
    ax1.set_ylim(2e-4, 6e10)
    ax1.set_yticks([1e-3, 1e0, 1e3, 1e6, 1e9])
    ax1.yaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlabel(r"Mandelstam invariant $s / \Lambda^2$")
    ax1.set_ylabel(r"Bubble amplitude / unitarity ratio")
    ax1.legend(loc="center left", bbox_to_anchor=(0.02, 0.56), fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # -------------------------------------------------------------------------
    # Panel (b): U2 D=4,10 partial-wave positivity + Clarabel Q-SDP vs Phase 8A
    # -------------------------------------------------------------------------
    u2 = d2["part_2b_u2_linear_regge_modular"]
    tw = u2["partial_wave_positivity"]["sample_tower_table"]
    ns_tw = np.array([int(r["n"]) for r in tw], dtype=float)
    vs_leg = np.array([float(r["VS_D4_Legendre_min"]) for r in tw], dtype=float)
    vs_jac = np.array([float(r["VS_D4_Jacobi08_min"]) for r in tw], dtype=float)
    het_leg = np.array([float(r["Het_D4_Legendre_min"]) for r in tw], dtype=float)
    het_jac = np.array([float(r["Het_D4_Jacobi08_min"]) for r in tw], dtype=float)

    ax2.loglog(ns_tw, vs_leg, "o-", color=PALETTE["blue"], ms=3.4, label=r"VS $D=4$ $P_J$")
    ax2.loglog(ns_tw, vs_jac, "s--", color=PALETTE["cyan"], ms=3.2, label=r"VS $D=4$ $P_{J-4}^{(0,8)}$")
    ax2.loglog(ns_tw, het_leg, "^-", color=PALETTE["green"], ms=3.3, label=r"Het $D=4$ $P_J$")
    ax2.loglog(ns_tw, het_jac, "d:", color=PALETTE["purple"], ms=3.2, label=r"Het $D=4$ $P_{J-4}^{(0,8)}$")

    ax2.text(
        0.04,
        0.05,
        (
            r"$D_{\rm crit}=10$ (open) / $23$ (VS)" "\n"
            r"Fail: $D=11$ ($-4.2\times 10^{-3}$)," "\n"
            r"$D=24$ ($-1.3\times 10^{-7}$)"
        ),
        transform=ax2.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.3},
    )
    ax2.set_xlim(0.85, 38.0)
    ax2.set_ylim(1e-17, 45.0)
    ax2.set_xticks([1, 2, 5, 10, 30])
    ax2.set_xticklabels(["1", "2", "5", "10", "30"])
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_yticks([1e-16, 1e-12, 1e-8, 1e-4, 1e0])
    ax2.yaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_xlabel(r"Regge tower level $n$ ($n \leq 30$, 140 dps)")
    ax2.set_ylabel(r"Min partial-wave weight $c_{n,J} > 0$")
    ax2.legend(loc="lower left", bbox_to_anchor=(0.01, 0.30), fontsize=5.05, handletextpad=0.28, labelspacing=0.16)

    # Inset: Clarabel Q-SDP & Phase 8A placement in (g0, g2)
    sm = u2["ir_eft_and_sdp"]["smeared_4d_efthedron"]
    p8r = sm["phase8a_reference_ranges_p0p01"]
    lbd = sm["live_smeared_bounds"]
    cand = sm["candidates_placement"]
    ax2_in = ax2.inset_axes([0.59, 0.58, 0.39, 0.39])
    ax2_in.set_facecolor("white")
    # Draw Clarabel box and Phase 8A Joint-Jacobi box
    g0_clar = float(lbd["g0_max"]["upper_bound"])
    g2_clar = float(lbd["g2_max"]["upper_bound"])
    g0_p8 = float(p8r["joint_jac08_g0_range"][1])
    g2_p8_lo, g2_p8_hi = float(p8r["joint_jac08_g2_range"][0]), float(p8r["joint_jac08_g2_range"][1])
    ax2_in.add_patch(plt.Rectangle((0.0, 0.0), g0_clar, g2_clar, fc="#EAF2F5", ec=PALETTE["blue"], lw=0.75, label="Clarabel"))
    ax2_in.add_patch(plt.Rectangle((0.0, g2_p8_lo), g0_p8, g2_p8_hi - g2_p8_lo, fc="none", ec=PALETTE["green"], ls="--", lw=0.75, label="Ph8A"))
    vs_pt = cand["U2_TypeII_VS"]["phase8a_joint_jac08"]
    het_pt = cand["U2_Heterotic_MHV"]["phase8a_joint_jac08"]
    u1b_pt = cand["U1b_entire_negative_g0_g2"]["phase8a_joint_jac08"]
    ax2_in.scatter([vs_pt["g0"]], [vs_pt["g2"]], c=PALETTE["blue"], marker="o", s=16, zorder=5)
    ax2_in.scatter([het_pt["g0"]], [het_pt["g2"]], c=PALETTE["green"], marker="^", s=16, zorder=5)
    ax2_in.scatter([u1b_pt["g0"]], [u1b_pt["g2"]], c=PALETTE["red"], marker="x", s=20, lw=1.0, zorder=6)
    ax2_in.text(10.0, 48.0, "VS/Het", fontsize=5.0, color=PALETTE["blue"])
    ax2_in.text(2.0, -78.0, "U1b excl.", fontsize=5.0, color=PALETTE["red"])
    ax2_in.set_xlim(-14.0, 114.0)
    ax2_in.set_ylim(-100.0, 560.0)
    ax2_in.set_xticks([0, 50, 100])
    ax2_in.set_xticklabels(["0", "50", "100"], fontsize=5.05)
    ax2_in.set_yticks([0, 250, 500])
    ax2_in.set_yticklabels(["0", "250", "500"], fontsize=5.05)
    ax2_in.tick_params(axis="both", pad=1.0)
    ax2_in.set_xlabel(r"$g_0$", fontsize=5.05, labelpad=0.8)
    ax2_in.set_ylabel(r"$g_2$", fontsize=5.05, labelpad=0.8)

    # -------------------------------------------------------------------------
    # Panel (c): Modular F 1-loop & Siegel F_2 2-loop finiteness vs strip 1/eps
    # -------------------------------------------------------------------------
    mod = u2["modular_torus_finiteness"]
    rows_m = mod["point_particle_uv_divergence_contrast"]
    inv_eps = np.array([1.0 / float(r["uv_cutoff_eps"]) for r in rows_m], dtype=float)
    st_vol = np.array([float(r["point_particle_strip_vol_1_over_eps"]) for r in rows_m], dtype=float)
    st_q4 = np.array([float(r["point_particle_quartic_div"]) for r in rows_m], dtype=float)
    st_log = np.array([float(r["point_particle_log_div"]) for r in rows_m], dtype=float)
    f_vol = np.full_like(inv_eps, float(mod["vol_F_numeric"]))
    f_q4 = np.full_like(inv_eps, float(mod["I_F_quartic_finite"]))
    f_log = np.full_like(inv_eps, float(mod["I_F_log_finite"]))

    ax3.loglog(inv_eps, st_q4, "s--", color=PALETTE["red"], ms=3.4, label=r"Strip quartic ($\propto\epsilon^{-2}$)")
    ax3.loglog(inv_eps, st_vol, "^--", color=PALETTE["orange"], ms=3.3, label=r"Strip vol. ($1/\epsilon$)")
    ax3.loglog(inv_eps, st_log, "d:", color=PALETTE["purple"], ms=3.2, label=r"Strip log ($\ln 1/\epsilon$)")
    ax3.loglog(inv_eps, f_log, "v-", color=PALETTE["green"], ms=3.2, label=rf"Modular $\mathcal{{F}}$ log ({f_log[0]:.2f})")
    ax3.loglog(inv_eps, f_vol, "o-", color=PALETTE["blue"], ms=3.4, label=rf"$\mathrm{{Vol}}(\mathcal{{F}})=\pi/3$ ({f_vol[0]:.2f})")
    ax3.loglog(inv_eps, f_q4, ".-", color=PALETTE["black"], ms=4.5, label=rf"Modular $\mathcal{{F}}$ quartic ({f_q4[0]:.2f})")

    f2_det = float(d2["part_2d_2loop_goroff_sagnotti"]["modular_string_uv_absorption"]["genus2_Siegel_F2_minkowski_det_Im_Omega_lower_bound"])
    ax3.text(
        0.96,
        0.05,
        (
            r"1L $\mathcal{F}$: $\tau_2 \geq \sqrt{3}/2$" "\n"
            rf"2L $\mathcal{{F}}_2$: $\det\mathrm{{Im}}\,\Omega \geq 9/16$"
        ),
        transform=ax3.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.0,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.2},
    )
    ax3.set_xlim(7.5, 1.5e4)
    ax3.set_ylim(0.22, 3.0e8)
    ax3.set_yticks([1e0, 1e2, 1e4, 1e6, 1e8])
    ax3.yaxis.set_minor_locator(mticker.NullLocator())
    ax3.set_xlabel(r"UV proper-time cutoff $1/\epsilon$")
    ax3.set_ylabel(r"Torus modular / strip integral")
    ax3.legend(loc="upper left", fontsize=5.0, handletextpad=0.25, labelspacing=0.16)

    # -------------------------------------------------------------------------
    # Panel (d): Eguchi-Hanson & Schwarzschild I_3=C^3 + G^{mn}X_{mn} obstruction
    # -------------------------------------------------------------------------
    gs = d2["part_2d_2loop_goroff_sagnotti"]
    eh = gs["geometries"]["D4_Eguchi_Hanson_Ricci_flat_instanton"]
    sch_samps = gs["geometries"]["D4_Schwarzschild_Ricci_flat"]["numerical_samples"]
    ct = gs["goroff_sagnotti_2loop_counterterm"]

    r_eh = np.linspace(1.0, 2.6, 80)
    i3_eh = 3072.0 / (r_eh**18)
    r_sc = np.linspace(1.5, 5.2, 80)
    i3_sc = 96.0 / (r_sc**9)
    r_sc_pts = np.array([float(s["r"]) for s in sch_samps], dtype=float)
    i3_sc_pts = np.array([float(s["I3"]) for s in sch_samps], dtype=float)

    ax4.loglog(r_eh, i3_eh, "-", color=PALETTE["blue"], lw=1.3, label=r"Eguchi–Hanson $3072/r^{18}$")
    ax4.loglog(r_sc, i3_sc, "--", color=PALETTE["orange"], lw=1.2, label=r"Schwarzschild $96/r^9$")
    ax4.loglog(r_sc_pts, i3_sc_pts, "s", color=PALETTE["orange"], ms=3.6, zorder=5)
    ax4.text(
        0.04,
        0.05,
        (
            rf"$\int_{{\rm EH}}\!\sqrt{{g}}\,I_3 = \frac{{1536\pi^2}}{{7a^2}} = {eh['global_int_I3_a1_symbolic']:.1f}/a^2$" "\n"
            rf"(quad err ${fmt_sci(eh['global_int_I3_quad_rel_err'], 1)}$)" "\n"
            r"4D $I_2=\frac{1}{2}I_3$; $D=6$ breaks (1.63)"
        ),
        transform=ax4.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.3},
    )
    ax4.set_xlim(0.95, 5.8)
    ax4.set_ylim(1e-6, 1.2e4)
    ax4.set_xticks([1, 2, 3, 5])
    ax4.set_xticklabels(["1", "2", "3", "5"])
    ax4.xaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_yticks([1e-5, 1e-2, 1e1, 1e4])
    ax4.yaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_xlabel(r"Dimensionless radius $r/a$ or $r/M$")
    ax4.set_ylabel(r"Cubic Weyl invariant $I_3 = C^3$")
    ax4.legend(loc="upper right", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: G^{mn} X_{mn} trace reduction vs live lstsq obstruction
    ax4_in = ax4.inset_axes([0.56, 0.42, 0.41, 0.34])
    ax4_in.set_facecolor("white")
    cats = ["Tr", "Crv", "RF"]
    vals_ob = [
        max(float(ct["offshell_trace_reduction_max_err"]), 1e-16),
        float(ct["offshell_curved_lstsq_obstruction_ratio"]),
        float(ct["field_redefinition_obstruction_ratio"]),
    ]
    ax4_in.bar([0, 1, 2], vals_ob, width=0.58, color=[PALETTE["green"], PALETTE["orange"], PALETTE["red"]])
    ax4_in.set_yscale("log")
    ax4_in.set_xticks([0, 1, 2])
    ax4_in.set_xticklabels(cats, fontsize=5.05)
    ax4_in.set_ylim(1e-16, 8.0)
    ax4_in.set_yticks([1e-15, 1e-8, 1e0])
    ax4_in.set_yticklabels([r"$10^{-15}$", r"$10^{-8}$", r"$1$"], fontsize=5.05)
    ax4_in.yaxis.set_minor_locator(mticker.NullLocator())
    ax4_in.tick_params(axis="both", pad=1.0)
    ax4_in.set_ylabel("Obst. res.", fontsize=5.05, labelpad=1.0)
    ax4_in.text(1, 1.3, f"{vals_ob[1]:.2f}", ha="center", va="bottom", fontsize=5.0, color=PALETTE["orange"])
    ax4_in.text(2, 1.3, "1.00", ha="center", va="bottom", fontsize=5.0, color=PALETTE["red"])

    panel_labels([ax1, ax2, ax3, ax4])
    stem = "fig12_unitary_uv_bakeoff_and_2loop_c3"
    _mirror_preview(fig, stem, mirror_dir)
    save(fig, str(HERE / stem))
    _mirror_pdf(stem, mirror_dir)
    plt.close(fig)


def make_fig13_braid_corner_and_palatini_holst_cs(
    d3: dict, mirror_dir: Path | None = None
) -> None:
    """Fig 13 (Track 3):
    (a) Spherical B_{N_p}(S^2) Schur-Braid No-Go full-superoperator sigma_{min>0} + escapes & entangled Np6;
    (b) Coupled toy cavity 6-way ablation & fusion-space non-dropout (extensive vs fixed O(1));
    (c) Exact 4D Cartan Palatini-Holst slicing-boost positivity domain c^2(1+gamma^2) < 1;
    (d) Finite-k Verlinde shift gamma_0(k) - gamma_0(inf) = -1.935/(k+2)^2 + microcanonical DP exponents inset.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.90)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): Full-superoperator sigma_{min>0} across (k, N_p) + escapes
    # -------------------------------------------------------------------------
    p3a = d3["part3a_braid_commutant_and_dynamics"]
    sw = p3a["homogeneous_spin_half_BNp_sweep"]
    k_styles = [
        (3, PALETTE["blue"], "o-"),
        (4, PALETTE["green"], "s--"),
        (5, PALETTE["orange"], "^-."),
        (6, PALETTE["purple"], "d:"),
    ]
    for k_lvl, col, sty in k_styles:
        rows_k = sorted([r for r in sw if int(r["level_k"]) == k_lvl], key=lambda x: x["n_p"])
        ax1.plot(
            [r["n_p"] for r in rows_k],
            [r["min_nonzero_sv"] for r in rows_k],
            sty,
            color=col,
            ms=3.5,
            label=rf"$k={k_lvl}$ ($\dim\mathrm{{End}}=1$)",
        )
    ax1.axhline(0.0, color=BASELINE, ls=":", lw=0.75)

    ent = p3a["nontrivial_braid_invariant_multisector_dynamics"]["Np6_entangled_noncommuting_k4"]
    ax1.text(
        0.04,
        0.05,
        (
            r"Escapes: $k=4,j=1$ ($11=10\oplus 1$, $43=35\oplus 8$)" "\n"
            r"Perm-closed $(1,1,\frac{3}{2},\frac{3}{2})$: $18=12\oplus 6$" "\n"
            rf"Entangled $N_p=6$: $\|[T_a,T_b]\|={ent['max_noncommuting_term_commutator']:.2f}$," "\n"
            rf"$S_{{\rm vN}}={ent['entanglement_and_heisenberg_dynamics']['max_fusion_cell_von_neumann_entropy']:.3f}$, "
            rf"$\|[H,R_i]\|={fmt_sci(ent['H_corner_braid_comm_err'], 1)}$"
        ),
        transform=ax1.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.0,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.3},
    )
    ax1.set_xticks([4, 6, 8, 10])
    ax1.set_xlim(3.5, 10.5)
    ax1.set_ylim(-0.08, 1.72)
    ax1.set_xlabel(r"Homogeneous spin-1/2 punctures $N_p$ on $S^2$")
    ax1.set_ylabel(r"Full-superoperator $\sigma_{\min>0}$")
    ax1.legend(loc="upper right", fontsize=5.05, handletextpad=0.3, labelspacing=0.16)

    # -------------------------------------------------------------------------
    # Panel (b): Coupled toy cavity 6-way ablation & fusion non-dropout
    # -------------------------------------------------------------------------
    cav = p3a["bulk_graviton_decoupling"]["coupled_toy_cavity_ablation"]
    ab = cav["ablation_summary"]
    series_b = [
        ("full_J0sq_plus_Xq_extensive_eta", rf"Full $J_0^2+X_q$ 17D ($A^{{{cav['full_J0sq_plus_Xq_extensive_eta']['slope_vs_A']:.2f}}}$)", PALETTE["purple"], "d-"),
        ("full_J0sq_plus_Xq_no_fusion_dA0_scalar1", r"Full $J_0^2+X_q$ 1D (no fus.)", PALETTE["orange"], "v--"),
        ("pure_corner_exchange_Xq_fixed_O1_eta4", rf"Pure $X_q$ fixed $\gamma_\eta=4$ ($A^{{{ab['pure_Xq_fixed_O1_slope']:.2f}}}$)", PALETTE["red"], "s--"),
        ("pure_corner_exchange_Xq_extensive_eta", rf"Pure $X_q$ ext. 17D ($A^{{{ab['pure_Xq_extensive_slope']:.2f}}}$)", PALETTE["blue"], "o-"),
        ("pure_corner_exchange_Xq_no_fusion_scalar1", r"Pure $X_q$ ext. 1D (no fus.)", PALETTE["green"], "^:"),
    ]
    for key, lbl, col, sty in series_b:
        rows = cav[key]["sweep"]
        ax2.loglog(
            [r["A_over_lP2"] for r in rows],
            [r["bulk_transfer_amp_rel_shift"] for r in rows],
            sty,
            color=col,
            ms=3.2,
            label=lbl,
        )
    ax2.text(
        0.04,
        0.05,
        (
            rf"No fusion dropout: {100*ab['pure_Xq_fusion_vs_no_fusion_rel_diff_at_A100']:.1f}% ($X_q$) / "
            rf"{100*ab['full_J0sq_plus_Xq_fusion_vs_no_fusion_rel_diff_at_A100']:.1f}% (full)" "\n"
            rf"Fixed $O(1)$ is {ab['pure_Xq_fixed_over_ext_ratio_at_A6400']:.0f}$\times$ worse at $A_*=6400$"
        ),
        transform=ax2.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.0,
        bbox={"facecolor": "#FBECEC", "edgecolor": "#D5A8A8", "lw": 0.45, "pad": 1.3},
    )
    ax2.set_xlim(75.0, 9000.0)
    ax2.set_ylim(1.5e-9, 18.0)
    ax2.set_xticks([100, 400, 1600, 6400])
    ax2.set_xticklabels(["100", "400", "1600", "6400"])
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_yticks([1e-8, 1e-6, 1e-4, 1e-2])
    ax2.yaxis.set_minor_locator(mticker.NullLocator())
    ax2.set_xlabel(r"Corner area $A_*/\ell_P^2$ (3-level toy cavity)")
    ax2.set_ylabel(r"Bulk transfer rel. shift")
    ax2.legend(loc="upper right", fontsize=5.0, handletextpad=0.25, labelspacing=0.14)

    # -------------------------------------------------------------------------
    # Panel (c): Exact 4D Cartan slicing-boost domain c^2(1 + gamma^2) < 1
    # -------------------------------------------------------------------------
    hor = d3["part3b_palatini_holst_sympy_derivation"]["horizon_4d_cartan_and_slicing_domain"]
    s_sweep = hor["slicing_domain_sweep"]
    c_grid = np.linspace(0.0, 1.0, 250)
    g_crit = np.sqrt(np.maximum(1.0 / np.maximum(c_grid**2, 1e-9) - 1.0, 0.0))
    g_cap = np.minimum(g_crit, 1.85)

    ax3.fill_between(c_grid, 0.0, g_cap, color=PALETTE["green"], alpha=0.15, label=r"Compact $k>0$ ($c^2(1+\gamma^2)<1$)")
    ax3.fill_between(c_grid, g_cap, 1.85, color=PALETTE["red"], alpha=0.12, label=r"Forbidden $k<0$")
    c_curve = np.linspace(0.49, 1.0, 180)
    ax3.plot(c_curve, np.sqrt(np.maximum(1.0 / (c_curve**2) - 1.0, 0.0)), "-", color=PALETTE["black"], lw=1.2)
    ax3.axvline(1.0 / math.sqrt(2.0), color=BASELINE, ls=":", lw=0.75)

    for row in s_sweep:
        cv = float(row["c_boost"])
        gv = float(row["gamma"])
        reg = row["regime"]
        if reg == "compact_positive_k":
            ax3.scatter([cv], [gv], c=PALETTE["blue"], marker="o", s=22, zorder=5)
        elif reg == "pole_alpha_H_zero":
            ax3.scatter([cv], [gv], c=PALETTE["orange"], marker="D", s=26, edgecolor=PALETTE["black"], lw=0.6, zorder=6)
        else:
            ax3.scatter([cv], [gv], c=PALETTE["red"], marker="x", s=26, lw=1.1, zorder=6)

    ax3.text(0.03, 0.34, "Bif. ($c=0$)", fontsize=5.05, color=PALETTE["blue"])
    ax3.text(0.66, 0.12, "KS/ENP\n($\\gamma_0$)", fontsize=5.0, color=PALETTE["blue"], ha="right")
    ax3.text(0.73, 1.05, r"Pole $\alpha_H=0$", fontsize=5.0, color=PALETTE["orange"], ha="left")
    ax3.text(0.99, 0.45, "PG ($c=1$)\n$k<0$", fontsize=5.0, color=PALETTE["red"], ha="right")
    ax3.text(
        0.04,
        0.95,
        r"Real-$\gamma$ 4D dS bulk Kodama retracted" "\n" r"($62.4\%$ $S^3$, $107.5\%$ FLRW); static $c=0$ only",
        transform=ax3.transAxes,
        ha="left",
        va="top",
        fontsize=5.0,
        bbox={"facecolor": "white", "edgecolor": "#CFCFCF", "lw": 0.4, "pad": 1.2},
    )
    ax3.set_xlim(-0.04, 1.06)
    ax3.set_ylim(0.0, 1.85)
    ax3.set_xlabel(r"Horizon slicing boost $c = 1/\sqrt{h_{rr}(r_H)}$")
    ax3.set_ylabel(r"Barbero–Immirzi parameter $\gamma$")
    ax3.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), fontsize=5.0, handletextpad=0.25, labelspacing=0.18)

    # -------------------------------------------------------------------------
    # Panel (d): Finite-k Verlinde shift + microcanonical DP log exponents inset
    # -------------------------------------------------------------------------
    cs = d3["part3b_cs_quantization_and_immirzi"]
    fk = cs["finite_k_verlinde_gamma0_sweep"]
    c_ver = float(cs["immirzi_asymptotic_exact"]["C_Verlinde_exact_O_kplus2_inv2_coeff"])
    kp2 = np.array([int(r["level_k"]) + 2 for r in fk], dtype=float)
    dgam = np.array([abs(float(r["delta_gamma0_k_minus_inf"])) for r in fk], dtype=float)
    pred = c_ver / (kp2**2)

    ax4.loglog(kp2, dgam, "o", color=PALETTE["blue"], ms=3.5, label=r"Exact $|\gamma_0(k)-\gamma_0^{\rm ENP}|$")
    ax4.loglog(kp2, pred, "--", color=PALETTE["red"], lw=1.1, label=rf"${c_ver:.3f}/(k+2)^2$ asymp.")
    ax4.set_xlim(4.2, 650.0)
    ax4.set_ylim(4e-6, 0.25)
    ax4.set_xticks([5, 10, 50, 200, 500])
    ax4.set_xticklabels(["5", "10", "50", "200", "500"])
    ax4.xaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1])
    ax4.yaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_xlabel(r"Shifted Chern–Simons level $k + 2$")
    ax4.set_ylabel(r"Finite-$k$ Immirzi shift $|\Delta\gamma_0(k)|$")
    ax4.legend(loc="lower left", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: Microcanonical DP fixed-slope & free-fit ln(x) exponents
    dp = cs["exact_microcanonical_dp_verification"]
    ax4_in = ax4.inset_axes([0.50, 0.50, 0.47, 0.46])
    ax4_in.set_facecolor("white")
    labels_dp = ["k=4", "U(1)", "SU(2)"]
    fix_vals = [
        float(dp["verlinde_uq_finite_k"]["k_4"]["subleading_log_coeff_fixed_slope"]),
        float(dp["u1_dlm_m_pm_j_M0"]["subleading_log_coeff_fixed_slope"]),
        float(dp["su2_full_intertwiner_J0"]["subleading_log_coeff_fixed_slope"]),
    ]
    free_vals = [
        float(dp["verlinde_uq_finite_k"]["k_4"]["subleading_log_coeff_free_fit"]),
        float(dp["u1_dlm_m_pm_j_M0"]["subleading_log_coeff_free_fit"]),
        float(dp["su2_full_intertwiner_J0"]["subleading_log_coeff_free_fit"]),
    ]
    th_vals = [0.0, -0.5, -1.5]
    xp = np.arange(3)
    ax4_in.bar(xp - 0.18, fix_vals, width=0.34, color=PALETTE["blue"], label="Fix")
    ax4_in.bar(xp + 0.18, free_vals, width=0.34, color=PALETTE["orange"], label="Free")
    ax4_in.scatter(xp, th_vals, color=PALETTE["black"], marker="_", s=65, lw=1.2, zorder=5, label="Th.")
    ax4_in.axhline(0.0, color=BASELINE, lw=0.6)
    ax4_in.set_xticks(xp)
    ax4_in.set_xticklabels(labels_dp, fontsize=5.05)
    ax4_in.set_yticks([-1.5, -0.5, 0.0])
    ax4_in.set_yticklabels(["−1.5", "−0.5", "0"], fontsize=5.05)
    ax4_in.set_ylim(-1.90, 0.55)
    ax4_in.tick_params(axis="both", pad=1.0)
    ax4_in.set_ylabel(r"DP $\ln x$", fontsize=5.05, labelpad=1.0)
    ax4_in.legend(loc="upper right", fontsize=5.0, ncol=3, handlelength=0.55, handletextpad=0.18, columnspacing=0.3, borderaxespad=0.1)

    panel_labels([ax1, ax2, ax3, ax4])
    stem = "fig13_braid_corner_and_palatini_holst_cs"
    _mirror_preview(fig, stem, mirror_dir)
    save(fig, str(HERE / stem))
    _mirror_pdf(stem, mirror_dir)
    plt.close(fig)


def make_fig14_dynamical_collapse_qnm_and_page_curve(
    d4: dict, mirror_dir: Path | None = None
) -> None:
    """Fig 14 (Track 4):
    (a) Outgoing nonlinear Bondi-Sachs scalar + l=2 GW mass-loss convergence + waveform inset;
    (b) Ingoing double-pulse AH area growth & Penrose margin + Choptuik scaled/fixed R0 inset;
    (c) l=2 RW & Zerilli ringdown isospectrality vs Leaver + Price tail t^-7 / t^-8 inset;
    (d) Coupled GSL & dual unconstrained/singlet Verlinde planar PSSY Page curves vs Hawking breach.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.90)
    ax1, ax2, ax3, ax4 = axes.flat

    p4a = d4["part_4a_bondi_sachs_collapse"]
    p4b = d4["part_4b_rw_zerilli_ringdown_tail"]
    p4c = d4["part_4c_coupled_evaporation_uq_page"]
    p4d = d4["part_4d_adversarial_tampers"]

    # -------------------------------------------------------------------------
    # Panel (a): Outgoing Bondi-Sachs mass-loss convergence + M_B(u_B) inset
    # -------------------------------------------------------------------------
    out = p4a["outgoing_bondi_sachs_mass_loss"]
    nrs = np.array([128, 256, 512], dtype=float)
    res_sc = np.array([float(out["scalar_only"][str(int(n))]["max_rel_bondi_residual"]) for n in nrs])
    res_gw = np.array([float(out["gw_l2_only"][str(int(n))]["max_rel_bondi_residual"]) for n in nrs])
    res_cp = np.array([float(out["coupled_scalar_gw_l2"][str(int(n))]["max_rel_bondi_residual"]) for n in nrs])

    ax1.loglog(nrs, res_gw, "s--", color=PALETTE["orange"], ms=3.4, label=r"Pure $\ell=2$ GW")
    ax1.loglog(nrs, res_cp, "o-", color=PALETTE["blue"], ms=3.6, label=r"Coupled $\phi+\ell=2$ GW")
    ax1.loglog(nrs, res_sc, "^:", color=PALETTE["green"], ms=3.3, label=r"Pure scalar $\phi$")
    ref4 = res_cp[0] * (nrs[0] / nrs) ** 4 * 1.4
    ax1.loglog(nrs, ref4, ":", color=BASELINE, lw=0.9, label=r"$O(N_r^{-4})$ guide")

    ax1.set_xticks([128, 256, 512])
    ax1.set_xticklabels(["128", "256", "512"])
    ax1.xaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlim(105, 620)
    ax1.set_ylim(1.2e-8, 2.0e-4)
    ax1.set_yticks([1e-7, 1e-6, 1e-5, 1e-4])
    ax1.yaxis.set_minor_locator(mticker.NullLocator())
    ax1.set_xlabel(r"Compactified radial grid $N_r$ ($R_0=5$)")
    ax1.set_ylabel(r"Max rel. Bondi mass-loss residual")
    ax1.legend(loc="lower left", fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: Coupled Nr=256 Bondi mass M_B(u_B) decay
    ser = out["coupled_scalar_gw_l2"]["256"]["series"]
    ub = np.array(ser["u_B"], dtype=float)
    mb = np.array(ser["M_B"], dtype=float)
    mb_max = float(np.max(mb))
    yt_top = round(mb_max, 2) if mb_max >= 0.04 else round(mb_max, 3)
    yt_mid = round(0.5 * yt_top, 3)
    ax1_in = ax1.inset_axes([0.55, 0.54, 0.42, 0.42])
    ax1_in.set_facecolor("white")
    ax1_in.plot(ub, mb, "-", color=PALETTE["blue"], lw=1.1)
    ax1_in.set_xlim(0.0, float(ub[-1]))
    ax1_in.set_ylim(-0.04 * mb_max, mb_max * 1.15)
    ax1_in.set_xticks([0, 15, 30])
    ax1_in.set_xticklabels(["0", "15", "30"], fontsize=5.05)
    ax1_in.set_yticks([0.0, yt_mid, yt_top])
    ax1_in.set_yticklabels(["0", f"{yt_mid:g}", f"{yt_top:g}"], fontsize=5.05)
    ax1_in.tick_params(axis="both", pad=1.0)
    ax1_in.set_xlabel(r"$u_B$", fontsize=5.05, labelpad=0.8)
    ax1_in.set_ylabel(r"$M_B(u_B)$", fontsize=5.05, labelpad=1.0)
    ax1_in.text(0.95, 0.88, "14.6% GW", transform=ax1_in.transAxes, ha="right", va="top", fontsize=5.0, color=PALETTE["orange"])

    # -------------------------------------------------------------------------
    # Panel (b): Phase I double-pulse AH growth + Choptuik scaled/fixed R0 inset
    # -------------------------------------------------------------------------
    lc = p4c["sampled_lifecycle"]
    t_lc = np.array(lc["t"], dtype=float)
    a_lc = np.array(lc["A_AH"], dtype=float)
    mask_p1 = t_lc <= 22.5001
    t_p1, a_p1 = t_lc[mask_p1], a_lc[mask_p1]

    acc256 = p4a["ingoing_double_pulse_accretion"]["256"]
    ax2.plot(t_p1, a_p1, "-", color=PALETTE["blue"], lw=1.35, label=rf"$A_{{\rm AH}}(v)$ ($\times{acc256['accretion_area_growth_ratio']:.2f}$)")
    ax2.axvline(float(acc256["v_formation"]), color=BASELINE, ls=":", lw=0.85)
    ax2.text(float(acc256["v_formation"]) - 0.3, 6.0, rf"$v_{{\rm form}}={acc256['v_formation']:.2f}$", fontsize=5.05, color=BASELINE, ha="right")
    ax2.text(
        0.04,
        0.95,
        (
            r"Hawking $\Delta A_{\rm AH}\geq 0$ exact" "\n"
            rf"Penrose $\geq +{acc256['min_penrose_margin_M_inf']:.3f}$" "\n"
            r"(AT5 phantom: $-15.83$)"
        ),
        transform=ax2.transAxes,
        ha="left",
        va="top",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.3},
    )
    ax2.set_xlim(0.0, 23.0)
    ax2.set_ylim(-0.8, 32.0)
    ax2.set_xlabel(r"Ingoing null time $v$ (double-pulse collapse)")
    ax2.set_ylabel(r"Apparent-horizon area $A_{\rm AH}(v)$")
    ax2.legend(loc="upper left", bbox_to_anchor=(0.01, 0.72), fontsize=5.05, handletextpad=0.3, labelspacing=0.18)

    # Inset: Choptuik A_crit scaled R0=3*w1 vs fixed R0=3.0 in open lower-right
    ch = p4a["choptuik_scale_invariance_sweep"]["cases"]
    ax2_in = ax2.inset_axes([0.55, 0.10, 0.42, 0.36])
    ax2_in.set_facecolor("white")
    w_sc = [0.8, 1.0, 1.4]
    a_sc = [
        float(ch["scaled_w0p8_R0_2p4"]["A_mid"]),
        float(ch["baseline_w1p0_R0_3p0"]["A_mid"]),
        float(ch["scaled_w1p4_R0_4p2"]["A_mid"]),
    ]
    a_fx = [
        float(ch["fixed_w0p8_R0_3p0"]["A_mid"]),
        float(ch["baseline_w1p0_R0_3p0"]["A_mid"]),
        float(ch["fixed_w1p4_R0_3p0"]["A_mid"]),
    ]
    ax2_in.plot(w_sc, (np.array(a_sc) - a_sc[1]) * 1e4, "o-", color=PALETTE["blue"], ms=3.0, lw=1.0, label=r"$R_0=3w_1$")
    ax2_in.plot(w_sc, (np.array(a_fx) - a_sc[1]) * 1e4, "s--", color=PALETTE["red"], ms=3.0, lw=1.0, label=r"Fix $R_0=3$")
    ax2_in.axhline(0.0, color=BASELINE, lw=0.6)
    ax2_in.set_xticks([0.8, 1.0, 1.4])
    ax2_in.set_xticklabels(["0.8", "1.0", "1.4"], fontsize=5.05)
    ax2_in.set_yticks([-0.5, 0.0, 1.2])
    ax2_in.set_yticklabels(["−0.5", "0", "1.2"], fontsize=5.05)
    ax2_in.set_ylim(-0.75, 1.60)
    ax2_in.tick_params(axis="both", pad=1.0)
    ax2_in.set_xlabel(r"Pulse width $w_1$", fontsize=5.05, labelpad=0.8)
    ax2_in.set_ylabel(r"$\Delta A_c \times 10^4$", fontsize=5.05, labelpad=0.8)
    ax2_in.legend(loc="upper right", fontsize=5.0, handlelength=0.8, handletextpad=0.22, borderaxespad=0.1)

    # -------------------------------------------------------------------------
    # Panel (c): l=2 RW & Zerilli QNM isospectrality + Price tail t^-7 / t^-8
    # -------------------------------------------------------------------------
    rw_q = p4b["regge_wheeler_qnm"]
    z_q = p4b["zerilli_qnm"]
    lv = p4b["leaver_reference_l2_n0"]
    at2 = p4d["tampers"]["AT2_corrupted_zerilli_breaks_isospectrality"]

    ax3.scatter([float(lv["Re"])], [-float(lv["Im"])], c=PALETTE["black"], marker="*", s=65, zorder=6, label="Leaver exact")
    ax3.scatter([float(rw_q["omega_real"])], [-float(rw_q["omega_imag"])], c=PALETTE["blue"], marker="o", s=34, zorder=5, label="RW (axial)")
    ax3.scatter([float(z_q["omega_real"])], [-float(z_q["omega_imag"])], c=PALETTE["green"], marker="^", s=34, zorder=5, label="Zerilli (polar)")
    ax3.scatter([float(at2["corrupted_omega_Z"][0])], [-float(at2["corrupted_omega_Z"][1])], c=PALETTE["red"], marker="x", s=38, lw=1.2, zorder=6, label="AT2 corrupt Z")

    ax3.text(
        0.04,
        0.96,
        (
            rf"Isospectrality: ${fmt_sci(p4b['isospectrality_rel_diff'], 2)}$" "\n"
            rf"Leaver err: $\leq {100*max(p4b['leaver_comparison']['rw_re_rel_err'], p4b['leaver_comparison']['z_im_rel_err']):.2f}\%$" "\n"
            rf"Darboux err: ${fmt_sci(p4b['chandrasekhar_darboux_identity']['max_abs_err_RW_darboux'], 1)}$"
        ),
        transform=ax3.transAxes,
        ha="left",
        va="top",
        fontsize=5.05,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.3},
    )
    ax3.set_xlim(0.3715, 0.3910)
    ax3.set_ylim(0.0884, 0.09075)
    ax3.set_xticks([0.374, 0.380, 0.388])
    ax3.set_yticks([0.0886, 0.0894, 0.0902])
    ax3.set_xlabel(r"$\ell=2$ QNM frequency $M\,\mathrm{Re}\,\omega$")
    ax3.set_ylabel(r"Damping rate $-M\,\mathrm{Im}\,\omega$")
    ax3.legend(loc="upper left", bbox_to_anchor=(0.01, 0.68), fontsize=5.0, handletextpad=0.25, labelspacing=0.16)

    # Inset: Price tail exponents p cleanly placed in lower-right open area
    pt7 = p4b["price_tail_dynamic_t_minus_7"]
    pt8 = p4b["price_tail_time_symmetric_control_t_minus_8"]
    ax3_in = ax3.inset_axes([0.55, 0.14, 0.42, 0.38])
    ax3_in.set_facecolor("white")
    p_vals = [float(pt7["regge_wheeler"]["p_loglog"]), float(pt7["zerilli"]["p_loglog"]), float(pt8["p_loglog"])]
    ax3_in.bar([0, 1, 2], p_vals, width=0.55, color=[PALETTE["blue"], PALETTE["green"], PALETTE["purple"]])
    ax3_in.axhline(7.0, color=BASELINE, ls="--", lw=0.7)
    ax3_in.axhline(8.0, color=BASELINE, ls=":", lw=0.7)
    ax3_in.set_xticks([0, 1, 2])
    ax3_in.set_xticklabels(["RW", "Zer", "TS"], fontsize=5.05)
    ax3_in.set_yticks([6.5, 7.0, 8.0])
    ax3_in.set_yticklabels(["6.5", "7", "8"], fontsize=5.05)
    ax3_in.set_ylim(6.3, 8.55)
    ax3_in.tick_params(axis="both", pad=1.0)
    ax3_in.set_ylabel(r"Tail $p$", fontsize=5.05, labelpad=1.0)

    # -------------------------------------------------------------------------
    # Panel (d): Coupled GSL & dual unconstrained/singlet Verlinde PSSY Page curves
    # -------------------------------------------------------------------------
    mask_ev = t_lc >= 22.5
    t_ev = t_lc[mask_ev]
    t_evap = float(t_ev[-1] - 22.5)
    tau_f = (t_ev - 22.5) / t_evap
    s_gen = np.array(lc["S_gen"], dtype=float)[mask_ev]
    s_hawk = np.array(lc["S_rad_thermo_hawking"], dtype=float)[mask_ev]
    ln_dp = np.array(lc["ln_D_punct"], dtype=float)[mask_ev]
    ln_dv = np.array(lc["ln_D_verlinde_even"], dtype=float)[mask_ev]
    s_unc = np.array(lc["S_rad_unitary_pssy_unconstrained"], dtype=float)[mask_ev]
    s_sng = np.array(lc["S_rad_unitary_pssy_singlet"], dtype=float)[mask_ev]

    ax4.plot(tau_f, s_gen, "-", color=PALETTE["black"], lw=1.0, alpha=0.75, label=r"$S_{\rm gen}$ (GSL $\geq 0$)")
    ax4.plot(tau_f, s_hawk, "--", color=PALETTE["red"], lw=1.15, label=r"Hawking ($+103.7$ breach)")
    ax4.plot(tau_f, ln_dp, ":", color=PALETTE["orange"], lw=1.1, label=r"$\ln D_{\rm punct}=S_{\rm BH}$")
    ax4.plot(tau_f, ln_dv, "-.", color=PALETTE["purple"], lw=0.95, label=r"$\ln D_{\rm Verl.}$ ($-\ln 6$)")
    ax4.plot(tau_f, s_unc, "-", color=PALETTE["blue"], lw=1.45, label=r"PSSY unconst.")
    ax4.plot(tau_f, s_sng, "--", color=PALETTE["green"], lw=1.25, label=r"PSSY $SU(2)_4$-singlet")

    tp_th = float(p4c["unitary_page_curve_pssy"]["t_page_fraction_theory"])
    ax4.axvline(tp_th, color=BASELINE, ls=":", lw=0.8)
    ax4.text(tp_th + 0.02, 4.0, rf"$t_{{\rm Page}}/t_{{\rm evap}}={tp_th:.4f}$", fontsize=5.0, color=BASELINE, va="bottom")

    ax4.set_xlim(0.0, 1.0)
    ax4.set_ylim(-2.5, 112.0)
    ax4.set_yticks([0, 25, 50, 75, 100])
    ax4.set_xlabel(r"Evaporation fraction $(t - v_{\rm splice}) / t_{\rm evap}$")
    ax4.set_ylabel(r"Entropy / log-dim (nats)")
    ax4.legend(loc="upper left", fontsize=5.0, handletextpad=0.25, labelspacing=0.14)

    panel_labels([ax1, ax2, ax3, ax4])
    stem = "fig14_dynamical_collapse_qnm_and_page_curve"
    _mirror_preview(fig, stem, mirror_dir)
    save(fig, str(HERE / stem))
    _mirror_pdf(stem, mirror_dir)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Paper II v0.5.2 Wave 5 curated unification vector figures (Figs 11-14).")
    parser.add_argument(
        "--mirror-dir",
        type=Path,
        default=None,
        help="Optional directory to mirror preview PNGs and PDFs.",
    )
    args = parser.parse_args()

    d1 = load_wave5("results_unified_action_hmc_curated.json")
    make_fig11_unified_action_pure_gr_hmc(d1, args.mirror_dir)
    print("Generated fig11_unified_action_pure_gr_hmc.{pdf,svg}")

    d2 = load_wave5("results_unitary_uv_2loop_curated.json")
    make_fig12_unitary_uv_bakeoff_and_2loop_c3(d2, args.mirror_dir)
    print("Generated fig12_unitary_uv_bakeoff_and_2loop_c3.{pdf,svg}")

    d3 = load_wave5("results_braid_corner_cs_curated.json")
    make_fig13_braid_corner_and_palatini_holst_cs(d3, args.mirror_dir)
    print("Generated fig13_braid_corner_and_palatini_holst_cs.{pdf,svg}")

    d4 = load_wave5("results_dynamical_collapse_page_curated.json")
    make_fig14_dynamical_collapse_qnm_and_page_curve(d4, args.mirror_dir)
    print("Generated fig14_dynamical_collapse_qnm_and_page_curve.{pdf,svg}")


if __name__ == "__main__":
    main()
