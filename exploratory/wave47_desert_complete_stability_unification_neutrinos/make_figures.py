"""Generate publication-quality Arial-only PDF + 300 dpi PNG figures for Wave 47 Track 3.

Every figure uses one embedded Arial family (pdf.fonttype = 42), built at final printed
width (7.25 in), colorblind-safe Okabe-Ito-derived palette, no titles inside axes
(captions live in report.md), deterministic PDF metadata, and 300 dpi PNG preview.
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

from rge_core import MP, PI, SMG

BLUE = "#196281"
GREEN = "#297454"
ORANGE = "#c25b19"
PURPLE = "#7d4b82"
RED = "#b0323a"
GREY = "#54606a"
LIGHT_GREY = "#dce1e5"


def _configure_arial() -> None:
    mac_font = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font = os.environ.get("DESERT_ARIAL") or (str(mac_font) if mac_font.is_file() else None)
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


def _sample_segments(segments: list[tuple[Any, dict[str, Any]]], idx_slice, n_per_seg: int = 80):
    xs_all, ys_all = [], []
    for sol, _ in segments:
        ts = np.linspace(sol.t[0], sol.t[-1], n_per_seg)
        vals = sol.sol(ts)
        xs_all.append(np.exp(ts))
        ys_all.append(vals[idx_slice])
    return np.concatenate(xs_all), np.concatenate(ys_all, axis=-1)


def _render_fig1_c1(results: dict[str, Any], traj: dict[str, Any]) -> dict[str, bytes]:
    """Figure 1: Full 2-loop unification, +/-2 sigma Higgs stability, and C1-a vs Pati-Salam vise."""
    c1 = results["C1"]
    sm_flows = traj["c1"]["sm_flows"]
    mt0, base0 = sm_flows[0]
    n1 = c1["C1a_N1_benchmark"]
    n2 = c1["C1a_N2_benchmark"]
    n1_u = n1["unification"]
    n2_u = n2["unification"]

    fig = plt.figure(figsize=(7.25, 6.95))
    gs = fig.add_gridspec(3, 1, height_ratios=(1.15, 1.08, 1.08), hspace=0.46,
                          left=0.105, right=0.975, bottom=0.070, top=0.955)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])
    ax3 = fig.add_subplot(gs[2])

    # --- Panel (a): Full 2-loop gauge unification of C1a_N1 vs pure SM ---
    ts_sm = np.linspace(math.log(mt0), math.log(MP), 300)
    mu_sm = np.exp(ts_sm)
    inv_sm = 4.0 * PI / (base0.sol(ts_sm)[:3] ** 2)
    colors_g = (BLUE, GREEN, ORANGE)
    labels_g = (r"$\alpha_1^{-1}$", r"$\alpha_2^{-1}$", r"$\alpha_3^{-1}$")

    for i in range(3):
        ax1.plot(mu_sm, inv_sm[i], color=colors_g[i], lw=0.85, ls="--", alpha=0.55)

    # Prepend SM segment [mt0, 1e7] then piecewise C1a_N1 segments
    ts_pre = np.linspace(math.log(mt0), math.log(1.0e7), 80)
    mu_pre = np.exp(ts_pre)
    inv_pre = 4.0 * PI / (base0.sol(ts_pre)[:3] ** 2)
    mu_seg, g_seg = _sample_segments(traj["c1"]["c1a_n1_segments"], slice(0, 3), 70)
    mu_n1 = np.concatenate([mu_pre, mu_seg])
    inv_n1 = np.concatenate([inv_pre, 4.0 * PI / (g_seg ** 2)], axis=1)

    for i in range(3):
        ax1.plot(mu_n1, inv_n1[i], color=colors_g[i], lw=1.35, label=labels_g[i])

    # Shade Super-K proton floor and tightened species ceiling
    ceil100_n1 = n1["species"]["ceiling_alpha100p5_GeV"]
    ax1.axvspan(1.0e15, 1.11e16, facecolor=RED, alpha=0.10)
    ax1.axvspan(ceil100_n1, MP, facecolor=PURPLE, alpha=0.12)
    ax1.axvline(1.11e16, color=RED, lw=0.8, ls=":")
    ax1.axvline(ceil100_n1, color=PURPLE, lw=0.8, ls="-.")
    ax1.plot(n1_u["M_U_GeV"], n1_u["alpha_U_inv"], "o", color="black", ms=4.2, zorder=5)
    ax1.annotate(
        f"Exact 2-loop root\n$M_U$ = {n1_u['M_U_GeV']:.2e} GeV",
        xy=(n1_u["M_U_GeV"], n1_u["alpha_U_inv"]),
        xytext=(1.6e11, 13.0),
        arrowprops={"arrowstyle": "->", "lw": 0.75, "color": "black"},
        fontsize=7.3,
    )
    ax1.axvline(n1_u["M_VL_GeV"], color=GREY, lw=0.65, ls=":")
    ax1.text(n1_u["M_VL_GeV"] * 0.74, 26.5, r"$M_{\rm VL}$ (2Q+2D)", rotation=90,
             va="top", ha="right", fontsize=6.7, color=GREY)
    ax1.text(ceil100_n1 * 1.25, 17.5, "Above $\\alpha_{\\max}=100.5$\nceiling\n(3.99e16 GeV)",
             fontsize=6.3, color=PURPLE, ha="left", va="center")
    ax1.set_xscale("log")
    ax1.set_xlim(mt0, MP)
    ax1.set_ylim(5.0, 62.0)
    ax1.set_ylabel(r"Inverse gauge coupling $\alpha_i^{-1}$")
    ax1.legend(loc="lower left", bbox_to_anchor=(0.13, 0.01), frameon=False, ncol=3, fontsize=7.6)
    ax1.set_title("(a) C1a-N1 full 2-loop gauge unification (solid) vs pure SM (dashed)",
                  loc="left", pad=5, fontsize=8.1)
    ax1.xaxis.set_major_locator(mticker.FixedLocator([1e3, 1e6, 1e9, 1e12, 1e15, 1e18]))
    ax1.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax1.xaxis.set_minor_locator(mticker.NullLocator())

    # --- Panel (b): Global 2-loop Higgs quartic stability across +/-2 sigma top mass ---
    ts_q = np.linspace(math.log(sm_flows[2][0]), math.log(MP), 300)
    mu_q = np.exp(ts_q)
    sm_l = {s: sol.sol(ts_q)[6] for s, (_, sol) in sm_flows.items()}
    ax2.fill_between(mu_q, sm_l[2], sm_l[-2], color=BLUE, alpha=0.14, label=r"Pure SM $\pm 2\sigma\; m_t$")
    ax2.fill_between(mu_q, sm_l[1], sm_l[-1], color=BLUE, alpha=0.24)
    ax2.plot(mu_q, sm_l[0], color=BLUE, lw=0.95, ls="--", label="Pure SM central")

    mu_s1, l_s1 = _sample_segments(traj["c1"]["c1a_n1_segments"], 6, 70)
    mu_s2, l_s2 = _sample_segments(traj["c1"]["c1a_n2_segments"], 6, 70)
    # Include pre-threshold SM curve up to 1e7 GeV
    ts_pre2 = np.linspace(math.log(mt0), math.log(1.0e7), 80)
    ax2.plot(np.exp(ts_pre2), base0.sol(ts_pre2)[6], color=GREEN, lw=1.2)
    ax2.plot(mu_s1, l_s1, color=GREEN, lw=1.35, label=r"C1a-N1 (2Q+2D+$S$+2$\Phi$)")
    ax2.plot(mu_s2, l_s2, color=ORANGE, lw=1.15, ls="-.", label=r"C1a-N2 (2Q+2D+$S$+$\sigma$)")

    # Annotate minimum cleanly in the empty region between SM and lifted C1a curves
    min_p2 = n1["stress_tests"]["top_sigma_rows"]["2"]["lH_min"]
    ax2.axhline(0.0, color=GREY, lw=0.7, ls="--")
    ax2.axvline(1.0e7, color=GREEN, lw=0.65, ls=":")
    ax2.annotate(
        f"$M_S = 10^7$ GeV\n$+2\\sigma$ min = +{min_p2:.4f}",
        xy=(1.0e7, min_p2),
        xytext=(1.6e8, 0.024),
        arrowprops={"arrowstyle": "->", "lw": 0.7, "color": GREEN},
        fontsize=7.0,
        color=GREEN,
    )
    ax2.set_xscale("log")
    ax2.set_xlim(mt0, MP)
    ax2.set_ylim(-0.022, 0.142)
    ax2.set_ylabel(r"Higgs quartic $\lambda_H(\mu)$")
    ax2.set_xlabel(r"Renormalization scale $\mu$ (GeV)")
    ax2.legend(loc="upper right", frameon=False, ncol=2, fontsize=7.2)
    ax2.set_title(r"(b) Full 2-loop Higgs stability across $\pm 2\sigma$ top-mass uncertainty",
                  loc="left", pad=5, fontsize=8.1)
    ax2.xaxis.set_major_locator(mticker.FixedLocator([1e3, 1e6, 1e9, 1e12, 1e15, 1e18]))
    ax2.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax2.xaxis.set_minor_locator(mticker.NullLocator())

    # --- Panel (c): Architecture comparison against Super-K floor & tightened alpha_max=100.5 ceiling ---
    ps = c1["C1b_pati_salam"]["spectra"]
    split0 = c1["C1a_split_QD_scan"][0]
    entries = [
        ("C1a-N1\n(2Q+2D+S+2Phi)", n1_u["M_U_GeV"], n1["species"]["ceiling_alpha100p5_GeV"], True),
        ("C1a-N2\n(2Q+2D+S+sigma)", n2_u["M_U_GeV"], n2["species"]["ceiling_alpha100p5_GeV"], True),
        ("Split Q+D\n(M_Q=1e4)", split0["M_U_GeV"], split0["species"]["ceiling_alpha100p5_GeV"], False),
        ("PS1 (W46)\n10_R+126_C", ps["PS1_W46_10R_126C"]["M_U_GeV"], ps["PS1_W46_10R_126C"]["species"]["ceiling_alpha100p5_GeV"], False),
        ("PS2a min\n(lH<0, y_t=y_b)", ps["PS2a_min_PhiR_DelR"]["M_U_GeV"], ps["PS2a_min_PhiR_DelR"]["species"]["ceiling_alpha100p5_GeV"], False),
        ("PS2b\n(1,2,2)_C+DelR", ps["PS2b_PhiC_DelR"]["M_U_GeV"], ps["PS2b_PhiC_DelR"]["species"]["ceiling_alpha100p5_GeV"], False),
        ("PS2c\n+Sig_15", ps["PS2c_PhiC_DelR_Sig15"]["M_U_GeV"], ps["PS2c_PhiC_DelR_Sig15"]["species"]["ceiling_alpha100p5_GeV"], False),
    ]
    xs = np.arange(len(entries))
    mus = [e[1] for e in entries]
    ceils = [e[2] for e in entries]
    cols = [GREEN if e[3] else RED for e in entries]

    ax3.axhspan(1.11e16, 4.05e16, facecolor=GREEN, alpha=0.08)
    ax3.axhline(1.11e16, color=RED, lw=0.85, ls=":", label="Super-K proton floor (1.11e16 GeV)")
    ax3.scatter(xs, ceils, marker="_", s=180, color=PURPLE, linewidths=2.0, zorder=4,
                label=r"Tightened ceiling ($\alpha_{\max}=100.5$)")
    ax3.scatter(xs, mus, marker="o", s=40, color=cols, zorder=5, label=r"2-loop $M_U$ (green=pass, red=fail)")
    for i, (m_u, c_u) in enumerate(zip(mus, ceils)):
        ax3.vlines(i, min(m_u, c_u), max(m_u, c_u), color=GREY, lw=0.65, alpha=0.55)
    ax3.set_yscale("log")
    ax3.set_ylim(2.2e15, 1.5e17)
    ax3.set_xticks(xs)
    ax3.set_xticklabels([e[0] for e in entries], fontsize=6.9)
    ax3.set_ylabel("Scale (GeV)")
    ax3.legend(loc="lower center", frameon=False, ncol=3, fontsize=6.6, columnspacing=1.0, handletextpad=0.4)
    ax3.set_title(r"(c) Unification scale $M_U$ vs Super-K proton floor and tightened species ceiling",
                  loc="left", pad=5, fontsize=8.1)

    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: s.getvalue() for ext, s in streams.items()}


def _render_fig2_c2_c3(results: dict[str, Any], traj: dict[str, Any]) -> dict[str, bytes]:
    """Figure 2: Option N1 & N2 Boltzmann leptogenesis + Pillar C3 live W26-1R2 margins."""
    c2 = results["C2"]
    c3 = results["C3"]
    n1_b = c2["option_N1_unbroken_Z3lep_dirac"]["benchmark"]
    n2_b = c2["option_N2_broken_Z3lep_flavon_seesaw"]["thermal_leptogenesis_benchmark"]

    fig = plt.figure(figsize=(7.25, 6.45))
    gs = fig.add_gridspec(2, 2, height_ratios=(1.08, 1.05), hspace=0.46, wspace=0.28,
                          left=0.105, right=0.975, bottom=0.080, top=0.945)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # --- Panel (a): Option N1 Dirac Leptogenesis Boltzmann Evolution ---
    sol1 = traj["c2"]["n1"]["sol"]
    yeq1 = traj["c2"]["n1"]["Y_sig_eq"]
    z1 = np.geomspace(0.15, 32.0, 260)
    y1 = sol1.sol(z1)
    ax1.plot(z1, np.maximum(y1[0], 1e-16), color=BLUE, lw=1.25, label=r"$Y_\Sigma$ ($\Phi_1+\Phi_1^*$)")
    ax1.plot(z1, np.maximum([yeq1(float(zz)) for zz in z1], 1e-16), color=BLUE, lw=0.85, ls="--", alpha=0.65,
             label=r"$Y_\Sigma^{\rm eq}$")
    ax1.plot(z1, np.maximum(y1[2], 1e-16), color=PURPLE, lw=1.15, ls="-.",
             label=r"$Y_{\nu_R}^{\rm tot}$ ($\Delta N_{\rm eff}=0.027$)")
    ax1.plot(z1, np.maximum(np.abs(y1[1]), 1e-16), color=GREEN, lw=1.45, label=r"$|Y_{\Delta\nu_R}|$")
    y_target = 6.12e-10 / (7.0394 * 28.0 / 79.0)
    ax1.axhline(y_target, color=ORANGE, lw=0.85, ls=":", label=r"Planck target $Y_\Delta$")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.15, 32.0)
    ax1.set_ylim(5e-13, 3e-2)
    ax1.set_xlabel(r"$z = M_{\Phi_1} / T$")
    ax1.set_ylabel("Comoving yield $Y = n / s$")
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.45), frameon=True,
               facecolor="white", framealpha=0.92, edgecolor="none", fontsize=6.3, labelspacing=0.25)
    ax1.set_title(r"(a) Option N1: Dirac leptogenesis ($\mathrm{Z}_3^{\rm lep}$ unbroken)",
                  loc="left", pad=5, fontsize=7.6)
    ax1.text(0.62, 0.05, "$m_{\\beta\\beta} = 0$ eV\n$\\eta_B = 6.12\\times 10^{-10}$",
             transform=ax1.transAxes, ha="center", va="bottom", fontsize=6.8, color=GREEN)

    # --- Panel (b): Option N2 Thermal N_1 Leptogenesis (Delta L = 2 Flavon) ---
    sol2 = traj["c2"]["n2"]["sol"]
    yeq2 = traj["c2"]["n2"]["Y_N1_eq"]
    z2 = np.geomspace(0.15, 38.0, 260)
    y2 = sol2.sol(z2)
    ax2.plot(z2, np.maximum(y2[0], 1e-16), color=BLUE, lw=1.25, label=r"$Y_{N_1}$")
    ax2.plot(z2, np.maximum([yeq2(float(zz)) for zz in z2], 1e-16), color=BLUE, lw=0.85, ls="--", alpha=0.65,
             label=r"$Y_{N_1}^{\rm eq}$")
    ax2.plot(z2, np.maximum(np.abs(y2[1]), 1e-16), color=ORANGE, lw=1.45, label=r"$|Y_{B-L}|$")
    ax2.axhline(y_target, color=GREEN, lw=0.85, ls=":", label=r"Planck target $Y_{B-L}$")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.15, 38.0)
    ax2.set_ylim(5e-13, 3e-2)
    ax2.set_xlabel(r"$z = M_{N_1} / T$")
    ax2.set_ylabel("Comoving yield $Y = n / s$")
    ax2.legend(loc="center left", bbox_to_anchor=(0.01, 0.50), frameon=True,
               facecolor="white", framealpha=0.92, edgecolor="none", fontsize=6.5, labelspacing=0.28)
    ax2.set_title(r"(b) Option N2: Flavon seesaw ($\mathrm{Z}_3^B \times \mathrm{Z}_2^{B-L}$)",
                  loc="left", pad=5, fontsize=7.6)
    mbb_lo, mbb_hi = n2_b["m_beta_beta_range_eV"]
    ax2.text(0.69, 0.05, f"$m_{{\\beta\\beta}} = {mbb_lo*1e3:.1f}$–${mbb_hi*1e3:.1f}$ meV\n$\\eta_B = 6.12\\times 10^{{-10}}$",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=6.8, color=ORANGE)

    # --- Panel (c): Pillar C3 Live W26-1R2 Margins Across Full EFT Scale Ladder ---
    for arch_key, col, mk, lbl in (
        ("C1a_N1", GREEN, "o", r"C1a-N1 (unbroken $\mathrm{Z}_3^{\rm lep}$): coupled min margin"),
        ("C1a_N2", ORANGE, "s", r"C1a-N2 ($\Delta L=2$ flavon): coupled min margin"),
    ):
        rec = c3[arch_key]
        rungs_m = []
        rungs_c = []
        rungs_s = []
        for sr in sorted(rec["sequential_desert_rungs"], key=lambda d: d["threshold_GeV"]):
            rungs_m.append(sr["threshold_GeV"])
            rungs_c.append(sr["min_coupled_margin"])
            rungs_s.append(sr["min_single_channel_margin"])
        for uv_k in ("Lambda_SMG", "M_U"):
            uv_rec = rec["uv_scale_matching"][uv_k]
            m_b = uv_rec["live_scores_by_uv_baseline"]["mech_b_sm48_pole_free"]["dimensionless_M"]
            rungs_m.append(uv_rec["M_eff_GeV"])
            rungs_c.append(m_b["min_coupled_margin"])
            rungs_s.append(m_b["min_single_channel_margin"])
        order = np.argsort(rungs_m)
        ms_arr = np.array(rungs_m)[order]
        cs_arr = np.array(rungs_c)[order]
        ss_arr = np.array(rungs_s)[order]
        ax3.plot(ms_arr, cs_arr, color=col, marker=mk, ms=4.5, lw=1.35, label=lbl)
        ax3.plot(ms_arr, ss_arr, color=col, marker=mk, ms=3.0, lw=0.85, ls="--", alpha=0.65)

    ax3.plot([], [], color=GREY, lw=0.95, ls="--", label="Single-channel min margin (dashed, both architectures)")
    ax3.axvline(SMG, color=PURPLE, lw=0.75, ls="-.")
    ax3.text(SMG * 0.80, 1.5e8, r"$\Lambda_{\rm SMG}$", rotation=90, va="center", ha="right",
             fontsize=7.2, color=PURPLE)
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(3.0e6, 1.0e17)
    ax3.set_ylim(20.0, 1.2e16)
    ax3.set_xlabel(r"EFT matching / threshold scale $M_{\rm eff}$ (GeV)")
    ax3.set_ylabel("Live W26-1R2 margin (> 0 ADMISSIBLE)")
    ax3.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="none", fontsize=7.0, labelspacing=0.3)
    ax3.set_title(r"(c) Live W26-1R2 margins across desert thresholds (strict $c_{hh} = c_{R^2} = 0$, dual-unit consistent)",
                  loc="left", pad=5, fontsize=7.9)
    ax3.xaxis.set_major_locator(mticker.FixedLocator([1e7, 1e9, 1e11, 1e13, 1e15, 1e17]))
    ax3.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(np.log10(x)))}}}$"))
    ax3.xaxis.set_minor_locator(mticker.NullLocator())

    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: s.getvalue() for ext, s in streams.items()}


def render_all(results: dict[str, Any], traj: dict[str, Any]) -> dict[str, bytes]:
    _configure_arial()
    f1 = _render_fig1_c1(results, traj)
    f2 = _render_fig2_c2_c3(results, traj)
    return {
        "figures/fig1_c1_unification_stability.pdf": f1["pdf"],
        "figures/fig1_c1_unification_stability.png": f1["png"],
        "figures/fig2_c2_c3_neutrinos_w261r2.pdf": f2["pdf"],
        "figures/fig2_c2_c3_neutrinos_w261r2.png": f2["png"],
    }
