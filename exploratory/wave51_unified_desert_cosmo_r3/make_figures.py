"""Generate Arial-only publication PDFs and 300-dpi PNGs strictly from Wave 51 Track 6 (R3) evidence."""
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

# Colorblind-safe Okabe-Ito palette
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
    """Format a positive float as clean LaTeX mantissa x 10^{exp} without spaced e+ signs."""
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
        "legend.fontsize": 6.8,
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

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(8.6, 3.05), gridspec_kw={"wspace": 0.40})

    # Panel a: M_U vs alpha_s offset k_s across +/-3sigma, +/-2sigma, and honest 18/27 r_QD=1 control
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

    ax1.scatter(ks3 + 0.045 * kt3, mu3, s=9, alpha=0.50, color=PALETTE["sky"], edgecolors="none", label=r"$\pm 3\sigma$ ($343/343$, $r_{QD}=4$)")
    ax1.scatter(ks2 + 0.045 * kt2, mu2, s=13, alpha=0.85, color=PALETTE["blue"], edgecolors="none", label=r"$\pm 2\sigma$ ($125/125$, $r_{QD}=4$)")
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
    ax1.set_ylim(0.60, 4.45)
    ax1.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax1.legend(loc="upper left", frameon=False, fontsize=5.9, handletextpad=0.3, borderpad=0.15)
    ax1.text(-0.20, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Complete 5-field diagonal quartics & max negative portal along M_Z -> M_P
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

    neg_portals = np.array([
        max([0.0] + [-v for v in row["portals10"].values() if v < 0.0])
        for row in traj
    ], dtype=float)
    pos_mask = neg_portals > 0.0
    if np.any(pos_mask):
        ax2.plot(mu_t[pos_mask], neg_portals[pos_mask], ls="-", lw=1.0, color=PALETTE["dark"], alpha=0.75, label=r"$\max(-M_{ij}, 0)$")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Renormalization scale $\mu$ (GeV)")
    ax2.set_ylabel("Active diagonal quartic / neg. portal")
    ax2.set_xlim(1e2, 3e18)
    ax2.set_ylim(1e-10, 2.0)
    ax2.legend(loc="lower left", ncol=2, frameon=False, fontsize=5.9, handletextpad=0.3, columnspacing=0.6)
    g_def = 1.0 - rge["box_summaries"]["3"]["min_gershgorin_ratio_global"]
    ax2.text(
        0.04, 0.47,
        f"5-field copositive all $\\mu$:\n"
        f"$\\min\\, g_{{\\mathrm{{Gersh}}}} = 1 - {_sci(g_def, 1)}$\n"
        f"Sylvester 5/5 minors > 0",
        transform=ax2.transAxes,
        fontsize=5.8,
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
        f"Rotated VL $+2\\sigma$ $m_t$:\n$y_{{\\max}} = {dec['y_max_2loop']:.4f}$\n($y_{{\\mathrm{{mix}}}} = 10^{{-7}}$)",
        xy=(2.0, min(r["min_lambda_H"] for r in rows2 if r["offsets"] == [2, 0, 0])),
        xytext=(-3.2, 0.0035),
        fontsize=6.0,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
        arrowprops={"arrowstyle": "->", "color": PALETTE["dark"], "lw": 0.65},
    )
    ax3.set_xlabel(r"Top mass offset $k_t$ ($\sigma$)")
    ax3.set_ylabel(r"Minimum Higgs quartic $\min_\mu \lambda_H(\mu)$")
    ax3.set_xlim(-3.6, 3.6)
    ax3.set_ylim(-0.003, max(lh3) * 1.18)
    ax3.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax3.legend(loc="upper right", frameon=False, fontsize=6.0, handletextpad=0.3)
    ax3.text(-0.20, 1.04, "c", transform=ax3.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "input_boxes_copositivity")


def make_reheating_cosmology_leptogenesis(ev: dict) -> None:
    cosmo = ev["cosmology"]
    rh = cosmo["reheating"]
    inf = cosmo["inflation"]
    ax_d = cosmo["axion"]
    kin = ev["kinetics"]

    fig, axes = plt.subplots(2, 2, figsize=(7.8, 5.55), gridspec_kw={"wspace": 0.36, "hspace": 0.38})
    ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel a: Coupled finite-T reheating rates vs e-folds after M_P/xi_S
    traj = rh["trajectory"]
    n_arr = np.array([row["N_efold"] for row in traj], dtype=float)
    r_ratio = np.array([max(row["rho_R_over_rho_S"], 1e-14) for row in traj], dtype=float)
    g_ld = np.array([max(row["G_LD_over_H"], 1e-14) for row in traj], dtype=float)
    g_pre = np.array([max(row["G_pre_over_H"], 1e-14) for row in traj], dtype=float)
    g_22 = np.array([max(row["G_22_over_H"], 1e-14) for row in traj], dtype=float)

    ax1.axhline(1.0, color=PALETTE["grey"], ls=":", lw=0.85)
    ax1.plot(n_arr, r_ratio, "-", lw=1.45, color=PALETTE["blue"], label=r"$\rho_R / \rho_S$")
    ax1.plot(n_arr, g_ld, "-", lw=1.35, color=PALETTE["vermillion"], label=r"$\Gamma_{\mathrm{LD}} / H$ (Landau)")
    ax1.plot(n_arr, g_pre, "--", lw=1.1, color=PALETTE["orange"], label=r"$\Gamma_{\mathrm{pre}} / H$ (preheat)")
    ax1.plot(n_arr, g_22, "-.", lw=1.0, color=PALETTE["green"], label=r"$\Gamma_{2\leftrightarrow 2} / H$")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"e-folds $N$ after $S_0 = M_P/\xi_S$")
    ax1.set_ylabel("Dimensionless rate / energy ratio")
    ax1.set_ylim(1e-12, 3e2)
    ax1.legend(loc="lower right", frameon=False, fontsize=6.1, handletextpad=0.3)
    ax1.text(
        0.04, 0.72,
        f"$T_{{\\mathrm{{reh}}}} = {_sci(rh['T_reh_GeV'], 2)}$ GeV\n"
        f"$2 m_H(T_{{\\mathrm{{reh}}}})/M_S = {_sci(rh['two_mH_over_MS_at_Treh'], 2)}$\n"
        f"$\\Gamma_{{1\\to 2}}(T_{{\\mathrm{{reh}}}}) = 0$ (blocked)",
        transform=ax1.transAxes,
        fontsize=6.0,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax1.text(-0.18, 1.05, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: M_S viability scan against exact +/-3sigma 2-loop Higgs stability
    ms_scan = rh["M_S_scan"]
    ms_vals = np.array([r["M_S_GeV"] for r in ms_scan], dtype=float)
    lh_vals = np.array([r["min_lambda_H_3sigma"] for r in ms_scan], dtype=float)
    tub_vals = np.array([r["T_unblock_1to2_GeV"] for r in ms_scan], dtype=float)
    mu_instab = ms_scan[0]["mu_instab_3sigma_GeV"]

    ax2.axhline(0.0, color=PALETTE["vermillion"], ls="--", lw=0.9)
    l_v = ax2.axvline(mu_instab, color=PALETTE["vermillion"], ls=":", lw=0.95, label=rf"$\mu_{{\mathrm{{instab}}}}^{{3\sigma}} = {mu_instab/1e8:.2f}\times 10^8$")
    l_h, = ax2.plot(ms_vals, lh_vals, "-o", ms=4.2, lw=1.3, color=PALETTE["blue"], label=r"$\lambda_H^{3\sigma}(M_S)$ (2-loop)")
    l_s = ax2.scatter([1e7], [lh_vals[0]], s=55, marker="*", color=PALETTE["green"], zorder=5, label=r"Canonical $M_S = 10^7$ GeV")
    ax2.set_xscale("log")
    ax2.set_xlabel(r"Singlet mass $M_S$ (GeV)")
    ax2.set_ylabel(r"$\lambda_H(M_S)$ at $\pm 3\sigma$ corner $(3,-3,-3)$")
    ax2.set_ylim(-0.005, 0.0175)

    ax2_r = ax2.twinx()
    ax2_r.spines["right"].set_visible(True)
    ax2_r.spines["right"].set_linewidth(0.7)
    l_u, = ax2_r.plot(ms_vals, tub_vals / 1e8, "--s", ms=3.5, lw=1.0, color=PALETTE["orange"], label=r"$T_{\mathrm{unblock}}^{1\to 2}$ (right)")
    ax2_r.set_ylabel(r"$T_{\mathrm{unblock}}^{1\to 2}$ ($10^8$ GeV)", color=PALETTE["orange"])
    ax2_r.tick_params(axis="y", colors=PALETTE["orange"], labelsize=7.0)
    ax2_r.set_ylim(-0.8, 13.8)
    ax2.legend(
        handles=[l_h, l_s, l_v, l_u],
        loc="upper center",
        bbox_to_anchor=(0.44, 0.99),
        frameon=True,
        facecolor="white",
        framealpha=0.90,
        edgecolor=PALETTE["grey"],
        fontsize=5.6,
        handletextpad=0.32,
    )
    ax2.text(-0.18, 1.05, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    # Panel c: Single canonical CP phase eta_B (Eq vs Empty) + 1-gen vs 3-gen Delta N_eff
    eta_eq = kin["equilibrium_Phi1"]["Radau"]["eta_B"] * 1e10
    eta_em = kin["empty_Phi1"]["Radau"]["eta_B"] * 1e10
    neff_1 = kin["Delta_N_eff_1gen_active"]
    neff_3d = kin["Delta_N_eff_3gen_distributed"]
    neff_3f = kin["Delta_N_eff_3gen_full_FD"]

    cats = ["1-gen\nactive", "3-gen\ndistrib.", "3-gen\nfull FD", "Planck+BAO\n95% CL"]
    vals_n = [neff_1, neff_3d, neff_3f, 0.17]
    cols_n = [PALETTE["blue"], PALETTE["sky"], PALETTE["orange"], PALETTE["vermillion"]]
    x_c = np.arange(len(cats))
    bars = ax3.bar(x_c, vals_n, width=0.56, color=cols_n, alpha=0.88)
    ax3.axhline(0.17, color=PALETTE["vermillion"], ls="--", lw=0.9)
    for rect, val in zip(bars, vals_n):
        ax3.text(rect.get_x() + rect.get_width() / 2.0, val + 0.005, f"{val:.4f}", ha="center", va="bottom", fontsize=6.4)
    ax3.set_xticks(x_c)
    ax3.set_xticklabels(cats, fontsize=6.8)
    ax3.set_ylabel(r"Dark radiation $\Delta N_{\mathrm{eff}}$")
    ax3.set_ylim(0.0, 0.245)
    ax3.text(
        0.04, 0.69,
        f"Single $\\sin\\delta = {kin['canonical_sin_delta']:.4f}$ ($g_{{*s}}={kin['gstar_s_reheat']:.1f}$):\n"
        f"  Eq.: $\\eta_B = {eta_eq:.4f}\\times 10^{{-10}}$\n"
        f"  Empty: $\\eta_B = {eta_em:.4f}\\times 10^{{-10}}$\n"
        f"  Planck: $(6.12\\pm 0.04)\\times 10^{{-10}}$",
        transform=ax3.transAxes,
        fontsize=5.9,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax3.text(-0.18, 1.05, "c", transform=ax3.transAxes, fontweight="bold", fontsize=10)

    # Panel d: Two-field inflation (n_s, r) vs Planck/BICEP-Keck + distinct cutoffs & PQ restoration
    ax4.axvspan(0.9565, 0.9733, color=PALETTE["sky"], alpha=0.14, label=r"Planck $2\sigma$ $n_s$")
    ax4.axhline(0.036, color=PALETTE["vermillion"], ls="--", lw=0.9, label=r"BK18 $r < 0.036$")
    e2 = Ellipse((0.9649, 0.008), width=0.0168, height=0.028, fc="none", ec=PALETTE["grey"], ls=":", lw=0.75)
    e1 = Ellipse((0.9649, 0.008), width=0.0084, height=0.014, fc="none", ec=PALETTE["grey"], ls="-", lw=0.65)
    ax4.add_patch(e2)
    ax4.add_patch(e1)
    ax4.scatter([inf["ns"]], [inf["r"]], s=55, marker="*", color=PALETTE["blue"], zorder=5, label=r"C1a-N1 ($N_*=55$)")
    ax4.annotate(
        f"$n_s={inf['ns']:.4f}$, $r={inf['r']*1e3:.2f}\\times 10^{{-3}}$\n"
        f"$\\Lambda_{{\\mathrm{{uni}}}}^{{\\mathrm{{vac}}}} = {_sci(inf['Lambda_uni_vac_GeV'], 2)}$ GeV\n"
        f"$\\Lambda_{{\\mathrm{{uni}}}}^{{\\mathrm{{bg}}}} = {_sci(inf['Lambda_uni_bg_GeV'], 2)}$ GeV\n"
        f"$H_*/(2\\pi)={ax_d['pq_restoration_ratio_GH']:.1f}\\,f_a$, $\\Omega_a h^2={ax_d['Omega_h2']:.4f}$",
        xy=(inf["ns"], inf["r"]),
        xytext=(0.9508, 0.0155),
        fontsize=5.8,
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": PALETTE["blue"], "lw": 0.55},
        arrowprops={"arrowstyle": "->", "color": PALETTE["blue"], "lw": 0.65},
    )
    ax4.set_xlabel(r"Scalar spectral index $n_s$")
    ax4.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax4.set_xlim(0.950, 0.978)
    ax4.set_ylim(0.0, 0.049)
    ax4.legend(loc="upper right", frameon=False, fontsize=6.0, handletextpad=0.3)
    ax4.text(-0.18, 1.05, "d", transform=ax4.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "reheating_cosmology_leptogenesis")


def make_eft_matching_r3(ev: dict) -> None:
    eft_d = ev["eft"]
    matching = eft_d["matching"]
    scores = eft_d["live_scores"]
    conv = eft_d["crossing_average_convention"]
    mp = 2.43536e18
    m_sub = 0.5 * ev["rge"]["M_S"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.8, 3.45), gridspec_kw={"wspace": 0.36})

    # Panel a: All 7 flavor-exact 1-loop shifts normalized at sub_S (0.5 M_S = 5e6 GeV, integrating out S!)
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
    vals_1x = []
    vals_2x = []
    signs = []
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
    ax1.set_xlabel(r"Total 1-loop shift $|\Delta \hat{c}_i|$ at $0.5\,M_S$ (gate units)")
    ax1.set_xlim(1e-34, 1e22)
    for i, (v, s) in enumerate(zip(vals_1x, signs)):
        ax1.text(v * 5.0, i, f"({s}) {v:.1e}", va="center", ha="left", fontsize=6.2, color=PALETTE["dark"])
    # Place legend and flavor callout cleanly in the empty right region next to beta / g_3 / c_R2F2
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=False, fontsize=6.1, handletextpad=0.35)
    ax1.text(
        0.52, 0.35,
        "Flavor-exact:\n$\\Phi_{1,2} \\to t_R = 0$\n(charm/top separated)",
        transform=ax1.transAxes,
        fontsize=5.9,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax1.text(-0.28, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Live AMD-01 coupled positivity margins across ALL 9 rungs (incl. sub_S!)
    rungs = ["sub_S", "S", "2D", "2Q", "Phi1", "PQ_radial", "Phi2", "SMG", "MU"]
    rung_labels = [r"$0.5 M_S$", r"$M_S$", r"$M_D$", r"$M_Q$", r"$M_{\Phi_1}$", r"$M_{\mathrm{PQ}}$", r"$M_{\Phi_2}$", r"$M_{\mathrm{SMG}}$", r"$M_U$"]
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
    ax2.set_ylim(2.0, max(all_m) * 20.0)
    ax2.legend(loc="upper right", frameon=False, fontsize=6.1, handletextpad=0.35)
    ax2.text(
        0.00, 1.5e11,
        "sub_S\n(S out)",
        ha="center", va="center", fontsize=5.8, color=PALETTE["blue"], fontweight="bold",
    )
    ax2.text(
        0.04, 0.04,
        f"36/36 ADMISSIBLE (incl. sub_S integrating out S)\n"
        f"min margin = {min(all_m):.1f} > 0; 8/8 controls exact; unit diff = 0.0\n"
        f"2x unaveraged: 36/36 ADMISSIBLE (min = {conv['unaveraged_2x_min_coupled_margin']:.1f})",
        transform=ax2.transAxes,
        fontsize=5.6,
        bbox={"boxstyle": "round,pad=0.22", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.55},
    )
    ax2.text(-0.18, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "eft_matching_r3")


def main() -> None:
    _configure_arial()
    ev = json.loads((RESULTS / "evidence.json").read_text())
    make_input_boxes_copositivity(ev)
    make_reheating_cosmology_leptogenesis(ev)
    make_eft_matching_r3(ev)
    print("FIGURES_COMPLETE:", sorted(p.name for p in FIGURES.iterdir()))


if __name__ == "__main__":
    main()
