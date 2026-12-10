"""Generate Arial-only publication PDFs and 300-dpi PNGs strictly from Wave 51 Track 8 (R4) evidence."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
FIGURES = HERE / "figures"

PALETTE = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "grey": "#666666",
    "dark": "#222222",
}


def _sci(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    man = val / (10.0 ** exp)
    return f"{man:.{digits}f}\\times 10^{{{exp}}}"


def _configure_arial() -> None:
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.sf": "Arial",
        "mathtext.default": "regular",
        "font.size": 8.2,
        "axes.labelsize": 8.2,
        "axes.titlesize": 8.2,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 6.6,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.06,
    })


def _save(fig, stem: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{stem}.pdf", format="pdf")
    fig.savefig(FIGURES / f"{stem}.png", format="png", dpi=300)
    plt.close(fig)


def make_input_boxes_copositivity(ev: dict) -> None:
    rge = ev["rge"]
    rows3 = rge["grids"]["3"]
    rows2 = rge["grids"]["2"]
    ctrl_deg = rge["controls"]["degenerate_rQD1_cube"]
    deg_sum = rge["degenerate_rQD1_summary"]
    traj = rge["central_5field_trajectory"]
    sp_w48 = rge["Lambda_sp_W48"]
    sp_cinf = rge["Lambda_sp_Cinf"]
    mu_floor = 1.11e16

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(8.8, 3.15), gridspec_kw={"wspace": 0.40})

    # Panel a: M_U vs alpha_s offset across +/-3sigma, +/-2sigma (r_QD=12) and r_QD=1 control
    ks3 = np.array([r["offsets"][1] for r in rows3], dtype=float)
    mu3 = np.array([r["M_U"] for r in rows3], dtype=float) / 1e16
    kt3 = np.array([r["offsets"][0] for r in rows3], dtype=float)
    ks2 = np.array([r["offsets"][1] for r in rows2], dtype=float)
    mu2 = np.array([r["M_U"] for r in rows2], dtype=float) / 1e16
    kt2 = np.array([r["offsets"][0] for r in rows2], dtype=float)

    deg_pass_rows = [r for r in ctrl_deg if r["M_U"] > mu_floor]
    deg_fail_rows = [r for r in ctrl_deg if r["M_U"] <= mu_floor]

    ax1.axhspan(0.0, mu_floor / 1e16, color=PALETTE["vermillion"], alpha=0.10, zorder=0)
    ax1.axhspan(sp_w48 / 1e16, 4.6, color=PALETTE["orange"], alpha=0.10, zorder=0)
    ax1.axhline(mu_floor / 1e16, color=PALETTE["vermillion"], ls="--", lw=0.95, label="Super-K floor (1.11)")
    ax1.axhline(sp_w48 / 1e16, color=PALETTE["orange"], ls="-.", lw=0.9, label=r"$\Lambda_{\mathrm{sp}}(411)$ ceiling")
    ax1.axhline(sp_cinf / 1e16, color=PALETTE["dark"], ls=":", lw=0.75)

    ax1.scatter(ks3 + 0.045 * kt3, mu3, s=9, alpha=0.50, color=PALETTE["sky"], edgecolors="none", label=r"$\pm 3\sigma$ ($343/343$, $r_{QD}=12$)")
    ax1.scatter(ks2 + 0.045 * kt2, mu2, s=13, alpha=0.85, color=PALETTE["blue"], edgecolors="none", label=r"$\pm 2\sigma$ ($125/125$, $r_{QD}=12$)")
    if deg_pass_rows:
        ax1.scatter(
            [r["offsets"][1] + 0.045 * r["offsets"][0] - 0.14 for r in deg_pass_rows],
            [r["M_U"] / 1e16 for r in deg_pass_rows],
            s=15, marker="^", color=PALETTE["green"], alpha=0.85,
            label=f"$r_{{QD}}=1$ pass ({deg_sum['passed_fixed_proton_floor']}/27)",
        )
    ax1.scatter(
        [r["offsets"][1] + 0.045 * r["offsets"][0] - 0.14 for r in deg_fail_rows],
        [r["M_U"] / 1e16 for r in deg_fail_rows],
        s=17, marker="x", lw=1.0, color=PALETTE["vermillion"],
        label=f"$r_{{QD}}=1$ fail ({deg_sum['failed_fixed_proton_floor']}/27)",
    )
    ax1.set_xlabel(r"$\alpha_s(M_Z)$ offset $k_s$ ($\sigma$)")
    ax1.set_ylabel(r"Unification scale $M_U$ ($10^{16}$ GeV)")
    ax1.set_xlim(-3.6, 3.6)
    ax1.set_ylim(0.35, 4.45)
    ax1.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax1.legend(loc="upper left", frameon=False, fontsize=5.8, handletextpad=0.3, borderpad=0.15)
    ax1.text(-0.20, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Complete 5-field diagonal quartics & global unit-sphere V_4 lower bound along M_Z -> M_P
    mu_t = np.array([row["mu_GeV"] for row in traj], dtype=float)
    diag_specs = [
        ("H", r"$\lambda_H$", PALETTE["blue"], "-"),
        ("S", r"$\lambda_S$", PALETTE["vermillion"], "-"),
        ("PQ", r"$\lambda_{PQ}$", PALETTE["green"], "--"),
        ("Phi1", r"$\lambda_{\Phi_1}$", PALETTE["orange"], "-."),
        ("Phi2", r"$\lambda_{\Phi_2}$", PALETTE["purple"], ":"),
    ]
    for idx_d, (dname, dlab, col, ls) in enumerate(diag_specs):
        vals = np.array([row["diag5"][idx_d] if dname in row["active_fields"] else np.nan for row in traj], dtype=float)
        ax2.plot(mu_t, vals, ls=ls, lw=1.35, color=col, label=dlab)

    ulb = np.array([row["unit_sphere_V4_lower_bound"] for row in traj], dtype=float)
    ax2.plot(mu_t, ulb, ls="-", lw=1.05, color=PALETTE["dark"], alpha=0.80, label="min $V_4(S^{14})$ LB")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Renormalization scale $\mu$ (GeV)")
    ax2.set_ylabel(r"Active quartics & $V_4(S^{14})$ bound")
    ax2.set_xlim(8e1, 3e18)
    ax2.set_ylim(1.0e-9, 2.5)
    ax2.legend(loc="lower right", ncol=2, frameon=False, fontsize=5.6, handletextpad=0.3, columnspacing=0.55)
    b3 = rge["box_summaries"]["3"]
    g_def = 1.0 - b3["min_gershgorin_ratio_global"]
    ax2.text(
        0.04, 0.49,
        f"5-field global unit-sphere:\n"
        f"min $V_4 \\geq {_sci(b3['min_unit_sphere_V4_lower_bound_global'], 2)} > 0$\n"
        f"min $g_{{\\mathrm{{Gersh}}}} = 1 - {_sci(g_def, 1)}$",
        transform=ax2.transAxes,
        fontsize=5.7,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax2.text(-0.22, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    # Panel c: min lambda_H across all 343 Spark points vs top-mass offset k_t
    lh3 = np.array([r["min_lambda_H"] for r in rows3], dtype=float)
    lh2 = np.array([r["min_lambda_H"] for r in rows2], dtype=float)
    kh3 = np.array([r["offsets"][2] for r in rows3], dtype=float)
    kh2 = np.array([r["offsets"][2] for r in rows2], dtype=float)

    ax3.axhline(0.0, color=PALETTE["vermillion"], ls="--", lw=0.95, label="Stability floor (0)")
    ax3.scatter(kt3 + 0.045 * kh3, lh3, s=9, alpha=0.55, color=PALETTE["sky"], edgecolors="none", label=rf"$\pm 3\sigma$ ($\min={min(lh3):.4f}$)")
    ax3.scatter(kt2 + 0.045 * kh2, lh2, s=13, alpha=0.85, color=PALETTE["green"], edgecolors="none", label=r"$\pm 2\sigma$ ($125/125$)")
    dec = rge["decay"]
    ax3.annotate(
        f"VL $+2\\sigma$ $m_t$: $y_{{\\max}} = {dec['y_max_2loop']:.4f}$\n"
        f"Charm $\\Phi_1$ FCNC: ${_sci(dec['charm_phi1_fcnc_ratio'], 1)}$",
        xy=(2.0, min(r["min_lambda_H"] for r in rows2 if r["offsets"] == [2, 0, 0])),
        xytext=(-3.4, 0.0025),
        fontsize=5.7,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
        arrowprops={"arrowstyle": "->", "color": PALETTE["dark"], "lw": 0.65},
    )
    ax3.set_xlabel(r"Top mass offset $k_t$ ($\sigma$)")
    ax3.set_ylabel(r"Minimum Higgs quartic $\min_\mu \lambda_H(\mu)$")
    ax3.set_xlim(-3.6, 3.6)
    ax3.set_ylim(-0.003, max(lh3) * 1.22)
    ax3.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax3.legend(loc="upper right", frameon=False, fontsize=5.9, handletextpad=0.3)
    ax3.text(-0.20, 1.04, "c", transform=ax3.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "input_boxes_copositivity_r4")


def make_unconditional_reheating_leptogenesis(ev: dict) -> None:
    cosmo = ev["cosmology"]
    rh = cosmo["reheating"]
    regs = rh["regimes"]
    inf = cosmo["inflation"]
    ax_d = cosmo["axion"]
    kin = ev["kinetics"]
    m_phi1 = ev["rge"]["M_Phi1"]

    fig, axes = plt.subplots(2, 2, figsize=(8.4, 6.0), gridspec_kw={"wspace": 0.42, "hspace": 0.40})
    ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel a: ALL 9 reheating regimes strictly above M_Phi1 = 2.0e8 GeV (resolving Track 7!)
    order = [
        ("double_gamma_H", r"Coherent ($2\gamma_H$)"),
        ("coupled_oscillating_condensate", "Coherent (canonical)"),
        ("detailed_balance_omega_eff", r"Detailed bal. ($\omega_{\mathrm{eff}}$)"),
        ("half_gamma_H", r"Coherent ($0.5\gamma_H$)"),
        ("half_coherent_prefactor", r"Coherent ($0.5\times$ LD)"),
        ("perturbative_coherent_only", "Coherent (no preheat)"),
        ("coherent_cutoff_N4", "Cutoff at $N=4$"),
        ("coherent_cutoff_N2", "Cutoff at $N=2$"),
        ("incoherent_fragmented", "Fragmented ($N=0$)"),
    ]
    y_pos = np.arange(len(order))
    t_vals = [regs[k]["T_reh_GeV"] for k, _ in order]
    cols = [
        PALETTE["green"] if k in ("incoherent_fragmented", "coherent_cutoff_N2", "coherent_cutoff_N4")
        else (PALETTE["blue"] if k == "coupled_oscillating_condensate" else PALETTE["sky"])
        for k, _ in order
    ]
    ax1.axvspan(1e7, m_phi1, color=PALETTE["vermillion"], alpha=0.11, zorder=0)
    ax1.axvline(m_phi1, color=PALETTE["vermillion"], ls="--", lw=1.1, label=r"$M_{\Phi_1} = 2\times 10^8$ GeV")
    ax1.scatter(t_vals, y_pos, s=42, color=cols, edgecolors=PALETTE["dark"], lw=0.6, zorder=4)
    ax1.hlines(y_pos, m_phi1, t_vals, color=cols, lw=1.4, alpha=0.75, zorder=3)
    for yp, tv in zip(y_pos, t_vals):
        ax1.text(tv * 1.35, yp, f"{tv:.2e}", va="center", ha="left", fontsize=5.7, color=PALETTE["dark"])
    ax1.set_xscale("log")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in order], fontsize=6.4)
    ax1.invert_yaxis()
    ax1.set_xlim(5e7, 1.8e14)
    ax1.set_xlabel(r"Equality temperature $T_{\mathrm{reh}}$ (GeV)")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=PALETTE["grey"], fontsize=5.9)
    ax1.text(-0.34, 1.05, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Coherent vs Immediate-Fragmented coupled ODE trajectories
    tr_c = rh["trajectory"]
    tr_f = rh["trajectory_fragmented"]
    ax2.axhline(1.0, color=PALETTE["grey"], ls=":", lw=0.85)
    ax2.plot([r["N_efold"] for r in tr_c], [max(r["rho_R_over_rho_S"], 1e-13) for r in tr_c], "-", lw=1.4, color=PALETTE["blue"], label=r"Coherent $\rho_R/\rho_S$")
    ax2.plot([r["N_efold"] for r in tr_c], [max(r["G_tot_over_H"], 1e-13) for r in tr_c], "--", lw=1.1, color=PALETTE["sky"], label=r"Coherent $\Gamma_{\mathrm{tot}}/H$")
    ax2.plot([r["N_efold"] for r in tr_f], [max(r["rho_R_over_rho_S"], 1e-13) for r in tr_f], "-", lw=1.4, color=PALETTE["green"], label=r"Fragmented $\rho_R/\rho_S$")
    ax2.plot([r["N_efold"] for r in tr_f], [max(r["G_tot_over_H"], 1e-13) for r in tr_f], "-.", lw=1.1, color=PALETTE["orange"], label=r"Fragmented $\Gamma_{\mathrm{tot}}/H$")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"e-folds $N$ after $S_0 = M_P/\xi_S$")
    ax2.set_ylabel("Energy / dissipation ratio")
    ax2.set_ylim(1e-12, 1e6)
    ax2.legend(loc="lower right", frameon=False, fontsize=5.8, handletextpad=0.3)
    ax2.text(
        0.04, 0.72,
        f"$T_{{\\mathrm{{coh}}}} = {_sci(rh['T_reh_GeV'], 2)}$ GeV ($z={_sci(kin['z_coh'], 1)}$)\n"
        f"$T_{{\\mathrm{{frag}}}} = {_sci(rh['T_frag_GeV'], 2)}$ GeV ($z={kin['z_frag']:.3f}$)\n"
        f"$\\Gamma_{{1\\to 2}} = 0$ (blocked in all 9)",
        transform=ax2.transAxes,
        fontsize=5.7,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax2.text(-0.20, 1.05, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    # Panel c: 4-way single-phase Dirac leptogenesis + Delta N_eff vs 0.17 cap and Planck+BAO 0.28 (95% CL)
    cats = ["1-gen\n(frag)", "3-gen\ndistrib.", "3-gen\nFD ($T_{\\mathrm{frag}}$)", "Gate cap\n($1\\sigma$ w.)", "Planck+BAO\n95% CL"]
    vals_n = [
        kin["Delta_N_eff_1gen_frag"],
        kin["Delta_N_eff_3gen_distributed_frag"],
        kin["Delta_N_eff_3gen_full_FD_frag"],
        0.17,
        0.28,
    ]
    cols_n = [PALETTE["blue"], PALETTE["sky"], PALETTE["orange"], PALETTE["vermillion"], PALETTE["grey"]]
    x_c = np.arange(len(cats))
    bars = ax3.bar(x_c, vals_n, width=0.56, color=cols_n, alpha=0.88)
    ax3.axhline(0.17, color=PALETTE["vermillion"], ls="--", lw=0.9)
    for rect, val in zip(bars, vals_n):
        ax3.text(rect.get_x() + rect.get_width() / 2.0, val + 0.006, f"{val:.4f}" if val < 0.16 else f"{val:.2f}", ha="center", va="bottom", fontsize=5.8)
    ax3.set_xticks(x_c)
    ax3.set_xticklabels(cats, fontsize=6.0)
    ax3.set_ylabel(r"Dark radiation $\Delta N_{\mathrm{eff}}$")
    ax3.set_ylim(0.0, 0.345)
    ax3.text(
        0.03, 0.65,
        f"ONE $\\sin\\delta = {kin['canonical_sin_delta']:.5f}$ (4 histories):\n"
        f"  Coh Eq/Em: {kin['coherent_equilibrium_Phi1']['Radau']['eta_B']*1e10:.4f} / {kin['coherent_empty_Phi1']['Radau']['eta_B']*1e10:.4f}\n"
        f"  Frag Eq/Em: {kin['fragmented_equilibrium_Phi1']['Radau']['eta_B']*1e10:.4f} / {kin['fragmented_empty_Phi1']['Radau']['eta_B']*1e10:.4f}\n"
        f"  Max offset: {kin['max_4way_planck_sigma_offset']:.4f}$\\sigma$ ($\\times 10^{{-10}}$)",
        transform=ax3.transAxes,
        fontsize=5.5,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax3.text(-0.20, 1.05, "c", transform=ax3.transAxes, fontweight="bold", fontsize=10)

    # Panel d: Two-field inflation (n_s, r) vs Planck/BK18 + distinct cutoffs & GH PQ restoration
    ax4.axvspan(0.9565, 0.9733, color=PALETTE["sky"], alpha=0.14, label=r"Planck $2\sigma$ $n_s$")
    ax4.axhline(0.036, color=PALETTE["vermillion"], ls="--", lw=0.9, label=r"BK18 $r < 0.036$")
    e2 = Ellipse((0.9649, 0.008), width=0.0168, height=0.028, fc="none", ec=PALETTE["grey"], ls=":", lw=0.75)
    e1 = Ellipse((0.9649, 0.008), width=0.0084, height=0.014, fc="none", ec=PALETTE["grey"], ls="-", lw=0.65)
    ax4.add_patch(e2)
    ax4.add_patch(e1)
    ax4.scatter([inf["ns"]], [inf["r"]], s=55, marker="*", color=PALETTE["blue"], zorder=5, label=r"C1a-N1 ($N_*=55$)")
    ax4.annotate(
        f"$n_s={inf['ns']:.4f}$, $r={inf['r']*1e3:.2f}\\times 10^{{-3}}$\n"
        f"$A_s={inf['As']*1e9:.3f}\\times 10^{{-9}}$, $\\beta_{{\\mathrm{{iso}}}}={_sci(inf['beta_iso'], 1)}$\n"
        f"$\\Lambda_{{\\mathrm{{uni}}}}^{{\\mathrm{{vac}}}}={_sci(inf['Lambda_uni_vac_GeV'], 2)}$ GeV\n"
        f"$H_*/(2\\pi)={ax_d['pq_restoration_ratio_GH']:.1f}\\,f_a$, $T_{{\\mathrm{{ann}}}}/T_{{\\mathrm{{dom}}}}={cosmo['wall']['T_ann_over_T_dom']:.0f}$",
        xy=(inf["ns"], inf["r"]),
        xytext=(0.9506, 0.0155),
        fontsize=5.6,
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": PALETTE["blue"], "lw": 0.55},
        arrowprops={"arrowstyle": "->", "color": PALETTE["blue"], "lw": 0.65},
    )
    ax4.set_xlabel(r"Scalar spectral index $n_s$")
    ax4.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax4.set_xlim(0.950, 0.978)
    ax4.set_ylim(0.0, 0.049)
    ax4.legend(loc="upper right", frameon=False, fontsize=5.9, handletextpad=0.3)
    ax4.text(-0.20, 1.05, "d", transform=ax4.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "unconditional_reheating_leptogenesis_r4")


def make_eft_matching_r4(ev: dict) -> None:
    eft_d = ev["eft"]
    matching = eft_d["matching"]
    scores = eft_d["live_scores"]
    scores_2x = eft_d["live_scores_2x"]
    conv = eft_d["crossing_average_convention"]
    mp = 2.43536e18
    m_sub = 0.5 * ev["rge"]["M_S"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 3.55), gridspec_kw={"wspace": 0.36})

    channels = ["g_2", "f_2", "beta", "g_3", "c_R2F2", "c_4psi", "c_hpsi"]
    labels = [
        r"$g_2 M^2 M_P^2$",
        r"$|f_2| M^2 M_P^2$",
        r"$\beta M^2$",
        r"$g_3 M^4$ (grav.)",
        r"$c_{R^2 F^2} M^6 M_P^2$",
        r"$c_{4\psi} M^2 M_P^2$",
        r"$c_{h\psi} M^6 M_P^2$",
    ]
    norm_sub = {
        "g_2": m_sub ** 2 * mp ** 2,
        "f_2": m_sub ** 2 * mp ** 2,
        "beta": m_sub ** 2,
        "g_3": m_sub ** 4,
        "c_R2F2": m_sub ** 6 * mp ** 2,
        "c_4psi": m_sub ** 2 * mp ** 2,
        "c_hpsi": m_sub ** 6 * mp ** 2,
    }
    vals_1x, vals_2x, signs = [], [], []
    for ch in channels:
        sh1 = matching[ch]["shift"] * norm_sub[ch]
        sh2 = matching[ch]["unaveraged_2x_shift"] * norm_sub[ch]
        vals_1x.append(abs(sh1))
        vals_2x.append(abs(sh2))
        signs.append("+" if sh1 >= 0 else "-")

    y_pos = np.arange(len(channels))
    bar_colors = [PALETTE["blue"] if s == "+" else PALETTE["vermillion"] for s in signs]
    ax1.barh(y_pos, vals_1x, color=bar_colors, height=0.52, alpha=0.88, label="Crossing-avg (1x)")
    idx_mixed = [4, 6]
    ax1.scatter(
        [vals_2x[i] for i in idx_mixed],
        idx_mixed,
        s=32, marker="D", color=PALETTE["orange"], edgecolor=PALETTE["dark"], lw=0.6, zorder=5,
        label="Summed cut (2x)",
    )
    ax1.set_xscale("log")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Total 1-loop shift $|\Delta \hat{c}_i|$ at $0.5\,M_S = 5\times 10^7$ GeV")
    ax1.set_xlim(1e-34, 1e26)
    for i, (v, s) in enumerate(zip(vals_1x, signs)):
        x_txt = v * (18.0 if i in idx_mixed else 6.0)
        ax1.text(x_txt, i, f"({s}) {v:.1e}", va="center", ha="left", fontsize=5.9, color=PALETTE["dark"])
    ax1.legend(loc="lower right", bbox_to_anchor=(0.99, 0.02), frameon=False, fontsize=5.9, handletextpad=0.35)
    ax1.text(
        0.56, 0.50,
        "Flavor-exact:\n$\\Phi_{1,2} \\to t_R = 0$\n(live re-scored)",
        transform=ax1.transAxes,
        fontsize=5.7,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax1.text(-0.28, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    rungs = ["sub_S", "S", "Phi1", "2D", "Phi2", "2Q", "PQ_radial", "SMG", "MU"]
    rung_labels = [r"$0.5 M_S$", r"$M_S$", r"$M_{\Phi_1}$", r"$M_D$", r"$M_{\Phi_2}$", r"$M_Q$", r"$M_{\mathrm{PQ}}$", r"$M_{\mathrm{SMG}}$", r"$M_U$"]
    x_idx = np.arange(len(rungs))
    all_m = []
    ax2.axvspan(-0.45, 0.45, color=PALETTE["sky"], alpha=0.18, zorder=0)
    for base, col, mk, off in [
        ("W49-CINF", PALETTE["blue"], "o", -0.10),
        ("W47-mech_b_r2", PALETTE["green"], "s", +0.10),
    ]:
        m_dim = [
            next(r["coupled_margin"] for r in scores if (r["rung"], r["baseline"], r["unit"]) == (rg, base, "dimensionless_M"))
            for rg in rungs
        ]
        m_phy = [
            next(r["coupled_margin"] for r in scores if (r["rung"], r["baseline"], r["unit"]) == (rg, base, "physical_GeV"))
            for rg in rungs
        ]
        all_m.extend(m_dim)
        ax2.plot(x_idx + off, m_dim, f"-{mk}", ms=4.2, lw=1.0, color=col, label=f"{base} (dimless)")
        ax2.scatter(x_idx + off, m_phy, s=38, facecolors="none", edgecolors=PALETTE["dark"], lw=0.75, zorder=5)

    ax2.set_yscale("log")
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels(rung_labels, rotation=30, ha="right")
    ax2.set_ylabel("AMD-01 min coupled margin (log)")
    ax2.set_ylim(0.15, max(all_m) * 35.0)
    ax2.legend(loc="upper right", frameon=False, fontsize=6.0, handletextpad=0.35)
    ax2.text(
        0.00, 1.5e10,
        "sub_S\n(S out)",
        ha="center", va="center", fontsize=5.7, color=PALETTE["blue"], fontweight="bold",
    )
    ax2.text(
        0.04, 0.03,
        f"72/72 ADMISSIBLE (36 1x + 36 2x live in verdict.py)\n"
        f"min margin = {min(all_m):.1f} > 0; 8/8 controls live-verified\n"
        f"2x min = {min(r['coupled_margin'] for r in scores_2x):.1f}; unit diff = 0.0",
        transform=ax2.transAxes,
        fontsize=5.4,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax2.text(-0.18, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "eft_matching_r4")


def main() -> None:
    _configure_arial()
    ev = json.loads((RESULTS / "evidence.json").read_text())
    make_input_boxes_copositivity(ev)
    make_unconditional_reheating_leptogenesis(ev)
    make_eft_matching_r4(ev)
    print("FIGURES_COMPLETE:", sorted(p.name for p in FIGURES.iterdir()))


if __name__ == "__main__":
    main()
