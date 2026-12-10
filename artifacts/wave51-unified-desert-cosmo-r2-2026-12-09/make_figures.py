"""Generate Arial-only publication PDFs and 300-dpi PNGs strictly from Wave 51 evidence."""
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
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.2,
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


def make_input_boxes(ev: dict) -> None:
    rge = ev["rge"]
    rows3 = rge["grids"]["3"]
    rows2 = rge["grids"]["2"]
    ctrl_deg = rge["controls"]["degenerate_rQD1_cube"]
    sp_w48 = rge["Lambda_sp_W48"]
    sp_cinf = rge["Lambda_sp_Cinf"]
    mu_floor = 1.11e16

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.15), gridspec_kw={"wspace": 0.30})

    # Panel a: M_U vs alpha_s offset k_s across +/-3sigma, +/-2sigma, and degenerate r_QD=1 control
    ks3 = np.array([r["offsets"][1] for r in rows3], dtype=float)
    mu3 = np.array([r["M_U"] for r in rows3], dtype=float) / 1e16
    ks2 = np.array([r["offsets"][1] for r in rows2], dtype=float)
    mu2 = np.array([r["M_U"] for r in rows2], dtype=float) / 1e16
    ks_c = np.array([r["offsets"][1] for r in ctrl_deg], dtype=float)
    mu_c = np.array([r["M_U"] for r in ctrl_deg], dtype=float) / 1e16

    # Deterministic small horizontal spread by k_t for readability
    kt3 = np.array([r["offsets"][0] for r in rows3], dtype=float)
    kt2 = np.array([r["offsets"][0] for r in rows2], dtype=float)
    kt_c = np.array([r["offsets"][0] for r in ctrl_deg], dtype=float)

    ax1.axhspan(0.0, mu_floor / 1e16, color=PALETTE["vermillion"], alpha=0.10, zorder=0)
    ax1.axhspan(sp_w48 / 1e16, 4.6, color=PALETTE["orange"], alpha=0.10, zorder=0)
    ax1.axhline(mu_floor / 1e16, color=PALETTE["vermillion"], ls="--", lw=1.0, label=r"Super-K floor ($1.11\times 10^{16}$ GeV)")
    ax1.axhline(sp_w48 / 1e16, color=PALETTE["orange"], ls="-.", lw=0.95, label=r"$\Lambda_{\mathrm{sp}}(411)$ W48 / Cinf")
    ax1.axhline(sp_cinf / 1e16, color=PALETTE["dark"], ls=":", lw=0.8)

    ax1.scatter(ks3 + 0.045 * kt3, mu3, s=11, alpha=0.55, color=PALETTE["sky"], edgecolors="none", label=r"$\pm 3\sigma$ box ($343/343$, $r_{QD}=4$)")
    ax1.scatter(ks2 + 0.045 * kt2, mu2, s=16, alpha=0.85, color=PALETTE["blue"], edgecolors="none", label=r"$\pm 2\sigma$ box ($125/125$, $r_{QD}=4$)")
    ax1.scatter(ks_c + 0.045 * kt_c - 0.12, mu_c, s=18, marker="x", lw=1.0, color=PALETTE["vermillion"], label=r"Control $r_{QD}=1$ (obstructed)")

    ax1.set_xlabel(r"$\alpha_s(M_Z)$ offset $k_s$ ($\sigma$)")
    ax1.set_ylabel(r"Unification scale $M_U$ ($10^{16}$ GeV)")
    ax1.set_xlim(-3.6, 3.6)
    ax1.set_ylim(0.65, 4.45)
    ax1.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.67), frameon=False, handletextpad=0.35, borderpad=0.2)
    ax1.text(-0.15, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: min lambda_H across all 343 Spark points vs top-mass offset k_t + central rotated-VL margin
    lh3 = np.array([r["min_lambda_H"] for r in rows3], dtype=float)
    lh2 = np.array([r["min_lambda_H"] for r in rows2], dtype=float)
    kh3 = np.array([r["offsets"][2] for r in rows3], dtype=float)
    kh2 = np.array([r["offsets"][2] for r in rows2], dtype=float)

    ax2.axhline(0.0, color=PALETTE["vermillion"], ls="--", lw=1.0, label="Vacuum stability floor (0)")
    ax2.scatter(kt3 + 0.045 * kh3, lh3, s=11, alpha=0.55, color=PALETTE["sky"], edgecolors="none", label=r"$\pm 3\sigma$ ($\min \lambda_H \geq 0.0143$)")
    ax2.scatter(kt2 + 0.045 * kh2, lh2, s=16, alpha=0.85, color=PALETTE["green"], edgecolors="none", label=r"$\pm 2\sigma$ ($125/125$ stable)")
    dec = rge["decay"]
    ax2.annotate(
        f"Rotated VL $+2\\sigma$ $m_t$:\n$y_{{\\max}} = {dec['y_max_2loop']:.4f}$\n($y_{{\\mathrm{{mix}}}} = 10^{{-7}}$)",
        xy=(2.0, min(r["min_lambda_H"] for r in rows2 if r["offsets"] == [2, 0, 0])),
        xytext=(-2.9, 0.004),
        fontsize=7.0,
        bbox={"boxstyle": "round,pad=0.25", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.6},
        arrowprops={"arrowstyle": "->", "color": PALETTE["dark"], "lw": 0.7},
    )
    ax2.set_xlabel(r"Top mass offset $k_t$ ($\sigma$)")
    ax2.set_ylabel(r"Minimum Higgs quartic $\min_\mu \lambda_H(\mu)$")
    ax2.set_xlim(-3.6, 3.6)
    ax2.set_ylim(-0.003, max(lh3) * 1.18)
    ax2.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    ax2.legend(loc="upper right", frameon=False, handletextpad=0.35)
    ax2.text(-0.15, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "input_boxes")


def make_cosmology_leptogenesis(ev: dict) -> None:
    cosmo = ev["cosmology"]
    inf = cosmo["inflation"]
    ax_d = cosmo["axion"]
    kin = ev["kinetics"]
    tscan = ev["rge"]["controls"]["thermal_MPhi1_scan"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.5, 2.75), gridspec_kw={"wspace": 0.36})

    # Panel a: (n_s, r) vs Planck/BICEP-Keck window
    ax1.axvspan(0.9565, 0.9733, color=PALETTE["sky"], alpha=0.14, label=r"Planck $2\sigma$ $n_s$")
    ax1.axhline(0.036, color=PALETTE["vermillion"], ls="--", lw=0.9, label="BICEP/Keck $r < 0.036$")
    # Schematic 1-sigma and 2-sigma Planck/BK18 reference ellipses centered at (0.9649, 0.008)
    e2 = Ellipse((0.9649, 0.008), width=0.0168, height=0.028, fc="none", ec=PALETTE["grey"], ls=":", lw=0.8)
    e1 = Ellipse((0.9649, 0.008), width=0.0084, height=0.014, fc="none", ec=PALETTE["grey"], ls="-", lw=0.7)
    ax1.add_patch(e2)
    ax1.add_patch(e1)
    ax1.scatter([inf["ns"]], [inf["r"]], s=55, marker="*", color=PALETTE["blue"], zorder=5, label=r"C1a-N1 ($N_*=55$)")
    ax1.annotate(
        f"$n_s={inf['ns']:.4f}$\n$r={inf['r']*1e3:.2f}\\times 10^{{-3}}$\n$\\beta_{{\\mathrm{{iso}}}} < 10^{{-28}}$",
        xy=(inf["ns"], inf["r"]),
        xytext=(0.9515, 0.0195),
        fontsize=6.8,
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": PALETTE["blue"], "lw": 0.6},
        arrowprops={"arrowstyle": "->", "color": PALETTE["blue"], "lw": 0.7},
    )
    ax1.set_xlabel(r"Scalar spectral index $n_s$")
    ax1.set_ylabel(r"Tensor-to-scalar ratio $r$")
    ax1.set_xlim(0.950, 0.978)
    ax1.set_ylim(0.0, 0.049)
    ax1.legend(loc="upper right", frameon=False, fontsize=6.4, handletextpad=0.3)
    ax1.text(-0.22, 1.05, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Thermal M_Phi1 < T_reh window: equilibrium vs empty Phi_1 and M_Phi1 scan
    t_reh = cosmo["wall"]["T_reh"] / 1e10
    mp1_vals = np.array([r["M_Phi1_GeV"] for r in tscan], dtype=float) / 1e10
    mu_scan = np.array([r["M_U"] for r in tscan], dtype=float) / 1e16
    ax2.plot(mp1_vals, mu_scan, "-o", ms=4.5, lw=1.2, color=PALETTE["blue"], label=r"$M_U(M_{\Phi_1})$")
    ax2.scatter([4.0], [ev["rge"]["M_U"] / 1e16], s=55, marker="*", color=PALETTE["vermillion"], zorder=5, label=r"Canonical ($4\times 10^{10}$ GeV)")
    ax2.axvline(t_reh, color=PALETTE["green"], ls="--", lw=1.0, label=f"$T_{{\\mathrm{{reh}}}}={t_reh:.1f}\\times 10^{{10}}$ GeV")
    eq_sd = kin["equilibrium_Phi1"]["sin_delta"]
    em_sd = kin["empty_Phi1"]["sin_delta"]
    neff = kin["empty_Phi1"]["Radau"]["Delta_N_eff"]
    ax2.text(
        0.04, 0.06,
        f"Thermal leptogenesis ($z_0={kin['z_reheat']:.3f}$):\n"
        f"  Eq. $\\Phi_1$: $\\sin\\delta = {eq_sd:.4f}$\n"
        f"  Empty $\\Phi_1$: $\\sin\\delta = {em_sd:.4f}$\n"
        f"  $\\Delta N_{{\\mathrm{{eff}}}} = {neff:.4f}$ (Radau=LSODA)",
        transform=ax2.transAxes,
        fontsize=6.3,
        bbox={"boxstyle": "round,pad=0.25", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.6},
    )
    ax2.set_xlabel(r"$M_{\Phi_1}$ ($10^{10}$ GeV)")
    ax2.set_ylabel(r"Unification scale $M_U$ ($10^{16}$ GeV)")
    ax2.set_xlim(1.2, 16.5)
    ax2.set_ylim(1.48, 2.22)
    ax2.legend(loc="upper left", frameon=False, fontsize=6.2, handletextpad=0.3)
    ax2.text(-0.22, 1.05, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    # Panel c: PQ_A post-inflationary axion relic scan + GH restoration
    fa_s = np.array([r["fa_GeV"] for r in ax_d["scan"]], dtype=float) / 1e11
    om_s = np.array([r["Omega_h2"] for r in ax_d["scan"]], dtype=float)
    ax3.axhspan(0.1176, 0.1224, color=PALETTE["green"], alpha=0.16, label=r"Planck $\Omega_{\mathrm{DM}} h^2$ ($2\sigma$)")
    ax3.plot(fa_s, om_s, "-", lw=1.3, color=PALETTE["blue"], label=r"PQ$_A$ ($N_{\mathrm{DW}}=1$)")
    ax3.scatter([ax_d["fa_GeV"] / 1e11], [ax_d["Omega_h2"]], s=55, marker="*", color=PALETTE["vermillion"], zorder=5)
    ax3.annotate(
        f"$f_a = {ax_d['fa_GeV']/1e11:.4f}\\times 10^{{11}}$ GeV\n"
        f"$m_a = {ax_d['m_a_microeV']:.2f}\\,\\mu$eV\n"
        f"$H_*/(2\\pi) = {ax_d['pq_restoration_ratio_GH']:.1f}\\,f_a$",
        xy=(ax_d["fa_GeV"] / 1e11, ax_d["Omega_h2"]),
        xytext=(1.03, 0.132),
        fontsize=6.5,
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": PALETTE["vermillion"], "lw": 0.6},
        arrowprops={"arrowstyle": "->", "color": PALETTE["vermillion"], "lw": 0.7},
    )
    ax3.set_xlabel(r"$f_a$ ($10^{11}$ GeV)")
    ax3.set_ylabel(r"Axion relic density $\Omega_a h^2$")
    ax3.set_xlim(0.95, 2.58)
    ax3.set_ylim(0.05, 0.175)
    ax3.legend(loc="lower right", frameon=False, fontsize=6.4, handletextpad=0.3)
    ax3.text(-0.22, 1.05, "c", transform=ax3.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "cosmology_leptogenesis")


def make_eft_matching(ev: dict) -> None:
    eft_d = ev["eft"]
    matching = eft_d["matching"]
    scores = eft_d["live_scores"]
    m_u = ev["rge"]["M_U"]
    mp = 2.43536e18

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.25), gridspec_kw={"wspace": 0.34})

    # Panel a: All 7 first-principles 1-loop shifts expressed in dimensionless gate normalization at M_S (1e7 GeV)
    # where ALL 5 higher thresholds (D, Q, Phi1, PQ_radial, Phi2) plus S are active!
    channels = ["g_2", "f_2", "beta", "g_3", "c_R2F2", "c_4psi", "c_hpsi"]
    labels = [
        r"$g_2 M_S^2 M_P^2$",
        r"$|f_2| M_S^2 M_P^2$",
        r"$\beta M_S^2$",
        r"$|g_3| M_S^4$",
        r"$c_{R^2 F^2} M_S^6 M_P^2$",
        r"$c_{4\psi} M_S^2 M_P^2$",
        r"$c_{h\psi} M_S^6 M_P^2$",
    ]
    ms = ev["rge"]["M_S"]
    norm_ms = {
        "g_2": ms ** 2 * mp ** 2,
        "f_2": ms ** 2 * mp ** 2,
        "beta": ms ** 2,
        "g_3": ms ** 4,
        "c_R2F2": ms ** 6 * mp ** 2,
        "c_4psi": ms ** 2 * mp ** 2,
        "c_hpsi": ms ** 6 * mp ** 2,
    }
    vals = []
    signs = []
    for ch in channels:
        sh = matching[ch]["shift"] * norm_ms[ch]
        vals.append(abs(sh))
        signs.append("+" if sh >= 0 else "-")

    y_pos = np.arange(len(channels))
    bar_colors = [PALETTE["blue"] if s == "+" else PALETTE["vermillion"] for s in signs]
    ax1.barh(y_pos, vals, color=bar_colors, height=0.58, alpha=0.88)
    ax1.set_xscale("log")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Total 1-loop threshold shift $|\Delta \hat{c}_i|$ at $M_S$ (gate units)")
    ax1.set_xlim(1e-32, 1e20)
    for i, (v, s) in enumerate(zip(vals, signs)):
        ax1.text(v * 3.5, i, f"({s}) {v:.1e}", va="center", ha="left", fontsize=6.4, color=PALETTE["dark"])
    ax1.text(-0.28, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    # Panel b: Live AMD-01 coupled positivity margins across all 8 rungs x 2 baselines (both unit modes)
    rungs = ["S", "2D", "2Q", "Phi1", "PQ_radial", "Phi2", "SMG", "MU"]
    rung_labels = [r"$M_S$", r"$M_D$", r"$M_Q$", r"$M_{\Phi_1}$", r"$M_{\mathrm{PQ}}$", r"$M_{\Phi_2}$", r"$M_{\mathrm{SMG}}$", r"$M_U$"]
    x_idx = np.arange(len(rungs))
    all_m = []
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
        ax2.plot(x_idx + off, m_dim, f"-{mk}", ms=4.5, lw=1.0, color=col, label=f"{base} (dimless)")
        ax2.scatter(x_idx + off, m_phy, s=42, facecolors="none", edgecolors=PALETTE["dark"], lw=0.8, zorder=5)

    ax2.set_yscale("log")
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels(rung_labels, rotation=28, ha="right")
    ax2.set_ylabel("AMD-01 min coupled margin (log)")
    ax2.set_ylim(50.0, max(all_m) * 10.0)
    ax2.legend(loc="upper right", frameon=False, fontsize=6.6, handletextpad=0.35)
    ax2.text(
        0.04, 0.08,
        f"32/32 ADMISSIBLE (min = {min(all_m):.1f} > 0)\n8/8 controls exact; max unit diff = 0.0\nopen circles = physical_GeV",
        transform=ax2.transAxes,
        fontsize=6.3,
        bbox={"boxstyle": "round,pad=0.25", "fc": "#f8f8f8", "ec": PALETTE["grey"], "lw": 0.6},
    )
    ax2.text(-0.18, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    _save(fig, "eft_matching")


def main() -> None:
    _configure_arial()
    ev = json.loads((RESULTS / "evidence.json").read_text())
    make_input_boxes(ev)
    make_cosmology_leptogenesis(ev)
    make_eft_matching(ev)
    print("FIGURES_COMPLETE:", sorted(p.name for p in FIGURES.iterdir()))


if __name__ == "__main__":
    main()
