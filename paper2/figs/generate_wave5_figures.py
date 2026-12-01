#!/usr/bin/env python3
"""Generate publication vector figures for Paper II Wave 5 additions.

Reads curated JSON artifacts from `verification/wave5_20261129/` and renders
PDF + SVG pairs at exact TEXT = 5.5 in width using the shared figure style module.
Supports rendering Figure 10 (W4-3-FIX dynamical collapse & W4-2 fixed FGNP/Type II1)
immediately, and Figure 9 once W4-1-FIX results are curated.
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
VERIF_W5 = ROOT / "verification" / "wave5_20261129"
sys.path.insert(0, str(HERE))

from orx_figstyle import BASELINE, MUTED, PALETTE, TEXT, figure_grid, panel_labels, save, use_style


def load_w5(relpath: str) -> dict:
    return json.loads((VERIF_W5 / relpath).read_text(encoding="utf-8"))


def make_fig10_dynamical_collapse_and_gsl(
    d_dc: dict, d_ca: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 10:
    (a) Non-time-symmetric (K_ij != 0) coupled Brown-York compactness & Penrose vs linearized tamper;
    (b) Non-band-limited rational Bondi-Sachs spectral scaling (Route C p=10.0 vs Fuzzy 6j vs 1-sided vs Moyal);
    (c) Task 2C monotonic Hawking area growth dA_AH(v) & O(dy^4) Ricci vs Task 2B uncapped dispersal;
    (d) Multi-mode Type II_1 UV-finite Delta S vs linear S_bare + fixed GL FGNP S/S_BH at A_*=1e6.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.88)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): K_ij != 0 Coupled Cavity Brown-York Compactness & Penrose
    # -------------------------------------------------------------------------
    cfgs = d_dc["task1_coupled_cavity"]["configurations"]
    idx = np.arange(len(cfgs), dtype=float)
    eby_nl = np.array([c["E_BY"] for c in cfgs], dtype=float)
    eby_lin = np.array([c["E_BY_lin"] for c in cfgs], dtype=float)
    mirr = np.array([c["mots"]["M_irr"] if c["mots"]["has_apparent_horizon"] else np.nan for c in cfgs], dtype=float)
    ah_mask = np.isfinite(mirr)

    ax1.semilogy(idx, eby_lin, "s--", color=PALETTE["red"], ms=3.3, label=r"Linearized $E_{\mathrm{BY}}^{\mathrm{lin}}$ tamper (up to $4.40$)")
    ax1.semilogy(idx, eby_nl, "o-", color=PALETTE["blue"], ms=3.5, label=r"Nonlinear $E_{\mathrm{BY}}^{\mathrm{NL}} \leq 0.8166$")
    ax1.semilogy(idx[ah_mask], mirr[ah_mask], "^-", color=PALETTE["green"], ms=3.6, label=r"Horizon $M_{\mathrm{irr}} \leq E_{\mathrm{BY}}^{\mathrm{NL}}$ (Penrose)")
    ax1.axhline(1.0, color=BASELINE, ls=":", lw=0.85)
    ax1.text(0.2, 1.07, r"BY ceiling $R_*/G=1$", fontsize=5.3, color=BASELINE, ha="left", va="bottom")
    ax1.set_xticks([0, 3, 6, 9, 11])
    ax1.set_xticklabels(["sub1", "near1", "sup1", "sup4", "sup6"], fontsize=6.0)
    ax1.set_ylim(0.15, 7.2)
    ax1.set_xlabel(r"Coupled $K_{ij}\neq 0$ spinning model index ($12$ H100 runs)")
    ax1.set_ylabel(r"Quasilocal energy / mass ($R_*/G$)")
    ax1.text(
        0.04,
        0.96,
        r"$3$D FD $\mathcal{H},\mathcal{M}$ drop $108$–$311\times$" "\n"
        r"$\max|J_{\mathrm{BY}}-J_{\mathrm{vol}}|<10^{-5}$",
        transform=ax1.transAxes,
        ha="left",
        va="top",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.6},
    )
    ax1.legend(loc="lower right", fontsize=5.2, handletextpad=0.3, labelspacing=0.2)

    # -------------------------------------------------------------------------
    # Panel (b): Non-band-limited rational Bondi-Sachs scaling
    # -------------------------------------------------------------------------
    rat = d_dc["task2_bondi_asymptotic"]["rational_nonband_fuzzy_sweep"]
    rates = rat["fitted_rates"]
    N_rt = np.array([r["N"] for r in rat["route_c"]], dtype=float)
    err_rc = np.array([r["M_asp_l2_err"] for r in rat["route_c"]], dtype=float)
    err_sym = np.array([r["M_asp_l2_err"] for r in rat["fuzzy_symmetrized"]], dtype=float)
    err_1s = np.array([r["M_asp_l2_err"] for r in rat["fuzzy_onesided"]], dtype=float)
    err_moy = np.array([r["moyal_bondi_flux_rel_err"] for r in rat["moyal_static_O_theta2_baseline"]], dtype=float)

    ax2.loglog(N_rt, err_rc, "o-", color=PALETTE["blue"], ms=3.5, label=rf"Route C $P_N$ ($N^{{-{rates['route_c_M_asp_power_p']:.1f}}}$)")
    ax2.loglog(N_rt, err_sym, "^-", color=PALETTE["green"], ms=3.5, label=rf"Fuzzy Sym $6j$ ($N^{{-{rates['fuzzy_sym_M_asp_power_p']:.2f}}}$)")
    ax2.loglog(N_rt, err_1s, "s--", color=PALETTE["orange"], ms=3.3, label=rf"Fuzzy 1-Sided ($N^{{-{rates['fuzzy_onesided_M_asp_power_p']:.2f}}}$)")
    ax2.loglog(N_rt, err_moy, "d:", color=PALETTE["red"], ms=3.2, label=r"Static $O(\theta^2)$ Moyal ($N^{-2.00}$)")
    ax2.set_xticks([8, 12, 16, 24, 32])
    ax2.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax2.minorticks_off()
    ax2.set_ylim(5e-9, 0.35)
    ax2.set_xlabel(r"Angular rank $N$ (smooth rational news)")
    ax2.set_ylabel(r"$M_{\mathrm{asp}}$ / flux $L^2$ error")
    ax2.text(
        0.04,
        0.05,
        r"AC memory: $\Delta C_{\mathrm{NL}}=1.58\times 10^{-3}$" "\n"
        r"vs. lin. tamper $7.1\times 10^{-17}$",
        transform=ax2.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.5},
    )
    ax2.legend(loc="upper right", fontsize=5.2, handletextpad=0.3, labelspacing=0.18)

    # -------------------------------------------------------------------------
    # Panel (c): Task 2B uncapped dispersal vs Task 2C O(dy^4) Ricci & Hawking area
    # -------------------------------------------------------------------------
    t2c = d_dc["task2_ingoing_bh_mots_qnm"]
    ric = t2c["ricci_4d_coordinate_fd_convergence"]
    N_y = np.array([r["Ny"] for r in ric], dtype=float)
    r_v0 = np.array([r["v0"]["max_ricci"] for r in ric], dtype=float)
    r_v04 = np.array([r["v0p4"]["max_ricci"] for r in ric], dtype=float)
    r12_v04 = np.array([r["v0p4"]["R_12"] for r in ric], dtype=float)

    ax3.loglog(N_y, r_v0, "o-", color=PALETTE["blue"], ms=3.5, label=r"Ingoing FD $|R_{\mu\nu}|_{\max}$ ($v=0$)")
    ax3.loglog(N_y, r_v04, "s-", color=PALETTE["green"], ms=3.4, label=r"Ingoing FD $|R_{\mu\nu}|_{\max}$ ($v=0.4$)")
    ax3.loglog(N_y, r12_v04, "^--", color=PALETTE["purple"], ms=3.4, label=r"Hypersurface $R_{12}$ ($v=0.4$)")
    ny_ref = np.array([64.0, 128.0])
    ax3.loglog(ny_ref, 3.8e-5 * (64.0 / ny_ref) ** 4, ":", color=BASELINE, lw=0.95, label=r"$\propto N_y^{-4}$ reference")
    ax3.set_xticks([64, 96, 128])
    ax3.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax3.minorticks_off()
    ax3.set_xlim(58, 138)
    ax3.set_ylim(4e-8, 1.1e-4)
    ax3.set_xlabel(r"Ingoing Bondi radial resolution $N_y$")
    ax3.set_ylabel(r"4D coordinate FD Ricci $\max|R_{\mu\nu}|$")
    ax3.text(
        0.04,
        0.05,
        r"MOTS $|\theta_+|\leq 8.3\times 10^{-12}$, $\Delta A_{\mathrm{AH}}=+2.72\times 10^{-3}$" "\n"
        r"Self-cont. $\Delta S_{\mathrm{gen}}=+7.50\times 10^{-4}$; 2B $2m/r=1.55$ disp.",
        transform=ax3.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.5},
    )
    ax3.legend(loc="upper right", fontsize=5.2, handletextpad=0.3, labelspacing=0.18)

    # -------------------------------------------------------------------------
    # Panel (d): Type II1 UV-finiteness & fixed GL FGNP gamma -> +-i scaling
    # -------------------------------------------------------------------------
    fg_rows = [r for r in d_ca["section_3_entropy_gamma_vs_selfdual"]["fgnp_analytic_continuation_gamma_pm_i"]["area_sweep"] if not r["N8_below_casimir_floor"]]
    A_arr = np.array([r["A_star"] for r in fg_rows], dtype=float)
    n4_rat = np.array([r["N4_large_s_S_over_SBH"] for r in fg_rows], dtype=float)
    n8_rat = np.array([r["N8_large_s_S_over_SBH"] for r in fg_rows], dtype=float)
    ext_rat = np.array([r["extensive_N_s1_S_over_SBH"] for r in fg_rows], dtype=float)

    ax4.semilogx(A_arr, n4_rat, "o-", color=PALETTE["blue"], ms=3.5, label=r"FGNP $N=4$ GL ($1.000009$ at $10^6$)")
    ax4.semilogx(A_arr, n8_rat, "^-", color=PALETTE["green"], ms=3.4, label=r"FGNP $N=8$ GL ($1.000158$ at $10^6$)")
    ax4.semilogx(A_arr, ext_rat, "s--", color=PALETTE["red"], ms=3.3, label=r"Extensive $N\propto A_*$ ($1/\sin\theta$ pole)")
    ax4.axhline(1.0, color=BASELINE, ls=":", lw=0.9)
    ax4.set_xlim(350.0, 1.6e6)
    ax4.set_ylim(0.88, 2.42)
    ax4.set_xlabel(r"Horizon area $A_*/\ell_P^2$ (GL quadrature)")
    ax4.set_ylabel(r"FGNP entropy ratio $S / S_{\mathrm{BH}}$")
    uv = d_ca["section_4_multimode_typeII1_gsl"]["uv_divergence_vs_finiteness_Nq256"]
    ax4.text(
        0.97,
        0.16,
        rf"Type $\mathrm{{II}}_1$ ($M=4\to 16$): $S_{{\mathrm{{bare}}}}\to {uv['S_bare_KMS'][-1]:.1f}$ ($3.79\times$)" "\n"
        rf"Dressed $\Delta S_{{\mathrm{{II}}_1}}={uv['Delta_S_II1'][-1]:.5f}$; $M=12$ A100 $3.4\times 10^{{-5}}$",
        transform=ax4.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.5},
    )
    ax4.legend(loc="upper left", fontsize=5.2, handletextpad=0.3, labelspacing=0.18)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig10_preview.png", dpi=240, facecolor="white")
    save(fig, str(HERE / "fig10_dynamical_collapse_and_gsl"))
    plt.close(fig)


def make_fig9_covariant_adm_oneloop_audit(
    d_adm: dict, preview_png_dir: Path | None = None
) -> None:
    """Fig 9:
    (a) ++++ 4D ADM (fdh_2pol & hv_5pol_4d): |Im(h34)| and |Im(h34+h56)| vs BDDK reference;
    (b) Self-energy |Pi^(1)(0)| across M_pv = 1.5..6.0: legacy unsplit (300,500) vs cusp-split (1000,2000);
    (c) --++ UV-IR shell |Delta Re| across [20,40], [40,80], [80,160] (Wave 2 No-PV vs Wave 4.6 Uniform PV);
    (d) Route C Spectral-Gaunt N convergence: ++++ vs --++ i_eps=0.0 pole vs --++ i_eps=0.10.
    """
    use_style("sans")
    fig, axes = figure_grid(nrows=2, ncols=2, width=TEXT, ratio=0.88)
    ax1, ax2, ax3, ax4 = axes.flat

    # -------------------------------------------------------------------------
    # Panel (a): ++++ 4D ADM h34 & h34+h56 vs BDDK Reference
    # -------------------------------------------------------------------------
    t1 = d_adm["test1_all_plus"]
    ref_im = abs(t1["continuum_ref"][1])
    rows = t1["mpv_scan"]
    m_all = np.array([r["M_pv"] for r in rows], dtype=float)
    fdh_h34 = np.array([abs(r["fdh_2pol"]["h34"][1]) for r in rows], dtype=float)
    hv4_h34 = np.array([abs(r["hv_5pol_4d"]["h34"][1]) for r in rows], dtype=float)
    m_tot = np.array([r["M_pv"] for r in rows if r["M_pv"] <= 2.51], dtype=float)
    fdh_tot = np.array([abs(r["fdh_2pol"]["total"][1]) for r in rows if r["M_pv"] <= 2.51], dtype=float)
    hv4_tot = np.array([abs(r["hv_5pol_4d"]["total"][1]) for r in rows if r["M_pv"] <= 2.51], dtype=float)

    ax1.semilogy(m_all, fdh_h34, "o--", color=PALETTE["blue"], ms=3.4, label=r"fdh_2pol $|h_{34}|$")
    ax1.semilogy(m_tot, fdh_tot, "o-", color=PALETTE["blue"], ms=3.6, label=r"fdh_2pol $|h_{34}+h_{56}|$ ($86\mathrm{–}104\times$)")
    ax1.semilogy(m_all, hv4_h34, "s--", color=PALETTE["orange"], ms=3.3, label=r"hv_5pol_4d $|h_{34}|$")
    ax1.semilogy(m_tot, hv4_tot, "s-", color=PALETTE["orange"], ms=3.5, label=r"hv_5pol_4d $|h_{34}+h_{56}|$ ($160\mathrm{–}164\times$)")
    ax1.axhline(ref_im, color=PALETTE["green"], ls=":", lw=1.0, label=rf"BDDK ref $|{{\rm Im}}|={ref_im:.2e}$")
    ax1.set_xticks([1.5, 2.5, 4.0])
    ax1.set_xlim(1.3, 4.2)
    ax1.set_ylim(6e-5, 0.25)
    ax1.set_xlabel(r"Pauli–Villars scale $M_{\mathrm{PV}}$ (++++; $H_5+H_6$ at $1.5,2.5$)")
    ax1.set_ylabel(r"$|\mathrm{Im}(\mathcal{M}_{\mathrm{ADM}} / \mathcal{M}_{\mathrm{tree}})|$")
    ax1.text(
        0.97,
        0.19,
        r"Fixed ADMJetND(4,3): $3.59\times 10^{-15}$" "\n"
        r"Tampers: Lich $67.9\%$, $R^{(4)}$ $21.7\%$, York $17.9\%$" "\n"
        r"CM overshoot $1448\times$, $92.85\%$ boost diff",
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.52), fontsize=5.2, handletextpad=0.3, labelspacing=0.14)

    # -------------------------------------------------------------------------
    # Panel (b): Self-Energy |Pi^(1)(0)| Cusp Split (1000,2000) vs Legacy (300,500)
    # -------------------------------------------------------------------------
    t2 = d_adm["test2_self_energy"]
    cov = t2["covariant_pv"]
    leg = t2["legacy_unsplit_300_500_comparison"]

    def _by_scheme(items: list[dict], sch: str) -> tuple[np.ndarray, np.ndarray]:
        sub = sorted([r for r in items if r["scheme"] == sch], key=lambda r: r["M_pv"])
        return np.array([r["M_pv"] for r in sub], dtype=float), np.array([abs(r["tot"]) for r in sub], dtype=float)

    m_fc, y_fc = _by_scheme(cov, "fdh_2pol")
    m_hc, y_hc = _by_scheme(cov, "hv_5pol_4d")
    m_fl, y_fl = _by_scheme(leg, "fdh_2pol")
    m_hl, y_hl = _by_scheme(leg, "hv_5pol_4d")

    ax2.semilogy(m_fl, y_fl, "o--", color=PALETTE["red"], ms=3.4, label=r"Unsplit $(300,500)$ fdh ($+4.74\times 10^{-4}$ at $6$)")
    ax2.semilogy(m_hl, y_hl, "s--", color=PALETTE["purple"], ms=3.3, label=r"Unsplit $(300,500)$ hv4 ($+1.51\times 10^{-3}$ at $6$)")
    ax2.semilogy(m_fc, y_fc, "o-", color=PALETTE["blue"], ms=3.5, label=r"Cusp split $(1000,2000)$ fdh ($99.86\%$)")
    ax2.semilogy(m_hc, y_hc, "^-", color=PALETTE["green"], ms=3.5, label=r"Cusp split $(1000,2000)$ hv4 ($98.94\%$)")
    ax2.set_xticks([1.5, 2.5, 4.0, 6.0])
    ax2.set_xlim(1.2, 6.35)
    ax2.set_ylim(7.0e-6, 7.5e-3)
    ax2.set_xlabel(r"Pauli–Villars mass $M_{\mathrm{PV}}$ ($|\vec{k}_p|=1.057124$ split)")
    ax2.set_ylabel(r"Graviton self-energy $|\Pi^{(1)}(0)|$")
    ax2.text(
        0.04,
        0.05,
        r"$M_{\mathrm{PV}}=6$ resolved: $+2.03\times 10^{-5}$ ($\leq 3.87\times 10^{-5}$ fp64)" "\n"
        r"Darboux: $\ln\det M^{-1/2}=+(d/24)\mathrm{tr}(Q^2)$ ($0.1\mathrm{–}1.1\%$)",
        transform=ax2.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax2.legend(loc="upper left", fontsize=5.2, handletextpad=0.3, labelspacing=0.14)

    # -------------------------------------------------------------------------
    # Panel (c): --++ UV-IR Shell Suppression (20-40, 40-80, 80-160)
    # -------------------------------------------------------------------------
    shells = d_adm["test3_mhv_ir_and_dn"]["uv_ir_shells"]
    x_sh = np.arange(len(shells), dtype=float)
    sh_labels = [f"[{int(s['shell'][0])},{int(s['shell'][1])}]" for s in shells]
    y_w2 = np.array([abs(s["wave2_no_pv_dRe"]) for s in shells], dtype=float)
    y_pv = np.array([abs(s["wave4_uniform_pv_dRe"]) for s in shells], dtype=float)
    y_nu = np.array([abs(s["tamper_nonuniform_constraints_dRe"]) for s in shells], dtype=float)

    ax3.semilogy(x_sh, y_w2, "s--", color=PALETTE["red"], ms=3.6, label=r"Wave 2 No-PV $|\Delta\mathrm{Re}|$ (UV $\Lambda^4$ growth)")
    ax3.semilogy(x_sh, y_pv, "o-", color=PALETTE["blue"], ms=3.7, label=r"Wave 4.6 Uniform PV ($21{,}226\times$ drop at $[80,160]$)")
    ax3.semilogy(x_sh, y_nu, "^:", color=PALETTE["orange"], ms=3.4, label=r"Nonuniform $1/K^2$ UV shell (IR $196{,}828\times$ blowup)")
    ax3.set_xticks(x_sh)
    ax3.set_xticklabels(sh_labels, fontsize=6.0)
    ax3.set_xlim(-0.25, 2.25)
    ax3.set_ylim(1.5e-6, 4.0)
    ax3.yaxis.set_major_locator(mticker.FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]))
    ax3.yaxis.set_minor_locator(mticker.NullLocator())
    ax3.set_xlabel(r"UV radial shell $[R_1, R_2]$ (--++ $\Delta m_{\mathrm{IR}}$ shift)")
    ax3.set_ylabel(r"UV shell difference $|\Delta\mathrm{Re}|$")
    ax3.text(
        0.04,
        0.95,
        r"CM $0.15$-ball $+0.00668/m_{\mathrm{IR}}$ (glob $+0.00664$, no-Lich $-1.8\times 10^{-5}$)" "\n"
        r"$s_{\mathrm{cut}}$ Im $-1.18\%$ ($m=0.08$) $\to -0.02\%$ ($0.012$); boost Re $109.5\%$ off",
        transform=ax3.transAxes,
        ha="left",
        va="top",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax3.legend(loc="center left", bbox_to_anchor=(0.02, 0.46), fontsize=5.2, handletextpad=0.3, labelspacing=0.14)

    # -------------------------------------------------------------------------
    # Panel (d): Route C Spectral-Gaunt N_convergence (n_rad = 18)
    # -------------------------------------------------------------------------
    t4 = d_adm["test4_route_c_gaunt"]
    c_pppp = t4["pppp"]["n_rad_18"]["N_convergence"]
    c_m0 = t4["mmpp"]["n_rad_18"]["N_convergence"]
    c_m1 = t4["mmpp_ieps_0p10"]["n_rad_18"]["N_convergence"]
    N_g = np.array([r["N"] for r in c_pppp], dtype=float)

    ax4.loglog(N_g, [r["integrand_L2_rel_err"] for r in c_m0], "s--", color=PALETTE["red"], ms=3.4, label=r"--++ $i\varepsilon=0$ $L^2$ ($0.790$, peak $7.67\times 10^5$)")
    ax4.loglog(N_g, [r["integrand_L2_rel_err"] for r in c_m1], "^-", color=PALETTE["green"], ms=3.5, label=r"--++ $i\varepsilon=0.10$ $L^2$ ($0.0984$, $122\times$ drop)")
    ax4.loglog(N_g, [r["gaunt_bilinear_bub_rel_err"] for r in c_m0], "o:", color=PALETTE["orange"], ms=3.3, label=r"--++ Parseval $\mathrm{bub}_N$ ($0.703\%$ at $32$)")
    ax4.loglog(N_g, [r["gaunt_bilinear_bub_rel_err"] for r in c_pppp], "o--", color=PALETTE["purple"], ms=3.3, label=r"++++ $\mathrm{bub}_N$ err ($1.02\%$ at $32$)")
    ax4.loglog(N_g, [r["integrand_L2_rel_err"] for r in c_pppp], "o-", color=PALETTE["blue"], ms=3.5, label=r"++++ $L^2$ err ($2.00\times 10^{-5}$ at $32$)")
    ax4.set_xticks([8, 12, 16, 24, 32])
    ax4.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax4.minorticks_off()
    ax4.set_xlim(7.2, 35.0)
    ax4.set_ylim(2.0e-6, 3.0)
    ax4.yaxis.set_major_locator(mticker.FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]))
    ax4.yaxis.set_minor_locator(mticker.NullLocator())
    ax4.set_xlabel(r"Harmonic cutoff $N$ ($n_{\mathrm{rad}}=18$, $[0.1,2.5]$)")
    ax4.set_ylabel(r"Relative truncation error ($L^2$ / bilinear)")
    ax4.text(
        0.04,
        0.04,
        r"$Y_{\ell m}$ ortho $6.74\times 10^{-14}$; $[40,80]$ $N=32$ PV $316.8\times$ drop",
        transform=ax4.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.2,
        bbox={"facecolor": "#EAF2F5", "edgecolor": "#B5CEDA", "lw": 0.45, "pad": 1.4},
    )
    ax4.legend(loc="center left", bbox_to_anchor=(0.08, 0.43), fontsize=5.2, handletextpad=0.3, labelspacing=0.13)

    panel_labels([ax1, ax2, ax3, ax4])
    if preview_png_dir is not None:
        preview_png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_png_dir / "fig9_preview.png", dpi=240, facecolor="white")
    save(fig, str(HERE / "fig9_covariant_adm_oneloop_audit"))
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Paper II Wave 5 vector figures (Figs 9 and 10).")
    parser.add_argument("--preview-dir", type=Path, default=None, help="Optional PNG preview directory (use /tmp).")
    args = parser.parse_args()

    d_adm = load_w5("covariant_adm_oneloop/results_covariant_adm_oneloop.json")
    d_dc = load_w5("dynamical_collapse/results_dynamical_collapse_gpu.json")
    d_ca = load_w5("corner_action/results_corner_action_derivation.json")
    make_fig9_covariant_adm_oneloop_audit(d_adm, args.preview_dir)
    make_fig10_dynamical_collapse_and_gsl(d_dc, d_ca, args.preview_dir)
    print("Generated fig9_covariant_adm_oneloop_audit.{pdf,svg} and fig10_dynamical_collapse_and_gsl.{pdf,svg}")


if __name__ == "__main__":
    main()
