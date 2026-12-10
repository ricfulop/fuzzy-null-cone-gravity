"""Generate 6 landmark vector figures (PDF, SVG, 300-dpi PNG), captions, and font/hygiene audit from curated data."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from figstyle import OKABE_ITO as C, apply_style, audit_pdf_fonts, panel_label, save_triplet

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIGURES = HERE / "figures"
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())


def load_json(name: str) -> dict:
    return json.loads((DATA / name).read_text(encoding="utf-8"))


# =============================================================================
# FIGURE 1: 60 DECADES GRAND PANORAMA
# =============================================================================
def build_fig01() -> tuple[dict, str]:
    d1 = load_json("01_grand_panorama.json")
    anchors = {a["id"]: a for a in d1["anchors"]}

    fig = plt.figure(figsize=(10.8, 5.9))
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.28, 1.0], hspace=0.44)

    # ---- Panel a: Full 61-decade physical length bridge (Planck to Hubble) ----
    ax1 = fig.add_subplot(gs[0])
    panel_label(ax1, "a", x=-0.055, y=1.18)

    ax1.set_xlim(-36.4, 27.8)
    ax1.set_ylim(-0.72, 3.62)

    lanes = [
        (2.55, "Published data\n& horizons", C["dark"]),
        (1.40, "Archived C1a-N1\nmodel scales", C["blue"]),
        (0.28, "Future reach &\nquarantined DE", C["orange"]),
    ]
    for y, lbl, col in lanes:
        ax1.axhline(y, color=C["light_grey"], lw=1.0, zorder=0)
        ax1.text(-36.9, y, lbl, va="center", ha="right", fontsize=6.5, fontweight="bold", color=col)

    # Shaded regimes across length axis
    ax1.axvspan(-35.5, -30.5, facecolor=C["pale_green"], alpha=0.55, zorder=0)
    ax1.axvspan(-19.5, -14.5, facecolor=C["pale_blue"], alpha=0.55, zorder=0)
    ax1.axvspan(-5.6, -2.9, facecolor=C["pale_red"], alpha=0.70, zorder=0, hatch="///", edgecolor=C["vermillion"], lw=0.4)

    # Top row: published experimental & astronomical landmarks (staggered cleanly above & below rail)
    pub_items = [
        ("superk_wall", "Super-K $M_X$", 3.12, -35.8, "left"),
        ("planck_bk18_h", "Planck+BK18 $H_*$", 3.12, -26.5, "center"),
        ("lhc_cms_1tev", "LHC 1 TeV\n(CMS/ATLAS)", 2.94, -18.7, "right"),
        ("tau_qcd", "$\\tau$/HERA/LEP\n$\\alpha_s(Q)$", 2.94, -14.8, "left"),
        ("admx_haystac", "ADMX/CAPP/\nHAYSTAC", 3.00, -1.6, "center"),
        ("ligo_gw150914", "LIGO GW150914\n& GW190521", 2.02, 5.2, "center"),
        ("eht_sgra", "EHT Sgr A*", 3.14, 9.6, "center"),
        ("eht_m87", "EHT M87*", 2.02, 14.5, "left"),
        ("cosmic_horizon", "Cosmic horizon\n$c/H_0$", 3.00, 26.8, "right"),
    ]
    for key, txt, y_txt, x_txt, ha in pub_items:
        x = anchors[key]["log10_length_m"]
        ax1.plot(x, 2.55, marker="o", ms=4.8, color=C["dark"], zorder=4)
        above = y_txt > 2.55
        ax1.annotate(
            txt,
            xy=(x, 2.55 + (0.06 if above else -0.06)),
            xytext=(x_txt, y_txt),
            ha=ha,
            va="bottom" if above else "top",
            fontsize=5.8,
            color=C["dark"],
            arrowprops={"arrowstyle": "-", "color": C["grey"], "lw": 0.55, "shrinkA": 1, "shrinkB": 2},
        )

    # Middle row: archived C1a-N1 model landmarks (staggered above & below rail y = 1.40)
    mod_items = [
        ("planck_length", "$M_P$", 1.84, -35.8, "left"),
        ("species_ceiling", "$\\Lambda_{\\mathrm{sp}}(411)$ & $A_{\\min}$", 1.84, -31.8, "left"),
        ("unification_mu", "$M_U=1.68\\times10^{16}$ GeV", 0.96, -32.2, "left"),
        ("c1a_fa", "Desert $M_S..f_a$", 1.84, -22.8, "left"),
        ("confining_gluons", "Confining gluons\n0.25 GeV (~1 fm)", 1.78, -14.2, "left"),
        ("pq_a_axion_mass", "PQ$_A$ axion\n30.06 $\\mu$eV", 1.78, -0.5, "left"),
    ]
    for key, txt, y_txt, x_txt, ha in mod_items:
        x = anchors[key]["log10_length_m"]
        ax1.plot(x, 1.40, marker="D", ms=4.6, color=C["blue"], markeredgecolor="white", markeredgewidth=0.4, zorder=4)
        above = y_txt > 1.40
        ax1.annotate(
            txt,
            xy=(x, 1.40 + (0.06 if above else -0.06)),
            xytext=(x_txt, y_txt),
            ha=ha,
            va="bottom" if above else "top",
            fontsize=5.8,
            color=C["blue"],
            fontweight="bold" if key in ("unification_mu", "pq_a_axion_mass") else "normal",
            arrowprops={"arrowstyle": "-", "color": C["blue"], "lw": 0.55, "shrinkA": 1, "shrinkB": 2},
        )

    # Bottom row: future survey reaches & quarantined dark energy (all kept strictly above y = -0.56)
    x_de = anchors["dark_energy_quarantine"]["log10_length_m"]
    ax1.plot(x_de, 0.28, marker="s", ms=5.0, color=C["vermillion"], zorder=4)
    ax1.annotate(
        "DESI+Planck DE (2.25 meV)\nQUARANTINED: Str($M^0$)=-129",
        xy=(x_de, 0.22),
        xytext=(-6.5, -0.08),
        ha="right",
        va="top",
        fontsize=5.7,
        fontweight="bold",
        color=C["vermillion"],
        arrowprops={"arrowstyle": "-", "color": C["vermillion"], "lw": 0.65},
    )

    fut_markers = [
        (-31.8, "Hyper-K / DUNE", -35.6, -0.18, "left"),
        (-28.7, "LiteBIRD / SO", -24.5, -0.18, "left"),
        (-2.6, "ALPHA / MADMAX", 0.8, -0.18, "left"),
        (17.5, "Roman (2026 forecast) &\nMOTHRA (ongoing LSB)", 17.5, -0.14, "center"),
    ]
    for xf, flab, xtxt, ytxt, ha in fut_markers:
        ax1.plot(xf, 0.28, marker="^", ms=4.8, color=C["orange"], markeredgecolor=C["dark"], markeredgewidth=0.4, zorder=4)
        ax1.annotate(
            flab,
            xy=(xf, 0.22),
            xytext=(xtxt, ytxt),
            ha=ha,
            va="top",
            fontsize=5.7,
            color="#8A5600",
            arrowprops={"arrowstyle": "-", "color": C["orange"], "lw": 0.55},
        )

    ax1.set_yticks([])
    ax1.spines["left"].set_visible(False)
    ax1.grid(axis="x", color="#E5E5E5", lw=0.45)
    ax1.grid(axis="y", visible=False)
    ax1.set_xlabel(r"Physical length / horizon scale $\log_{10}(\lambda\ /\ \mathrm{m})$  (span: 60.9 decades from $\ell_P$ to $c/H_0$)")
    ax1.set_xticks(range(-35, 30, 5))

    ax1_top = ax1.twiny()
    ax1_top.spines["top"].set_visible(True)
    ax1_top.spines["right"].set_visible(False)
    ax1_top.spines["left"].set_visible(False)
    ax1_top.set_xlim(math.log10(1.973269804e-16) - (-36.4), math.log10(1.973269804e-16) - 27.8)
    ax1_top.set_xlabel(r"Paired Compton energy $\log_{10}(E\ /\ \mathrm{GeV}) = \log_{10}(\hbar c / \lambda)$", labelpad=5)
    ax1_top.set_xticks([20, 15, 10, 5, 0, -5, -10, -15, -20, -25, -30, -35, -40])
    ax1_top.grid(False)

    # ---- Panel b: Precision 19-decade particle-to-Planck desert zoom ----
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, "b", x=-0.055, y=1.08)

    ax2.set_xlim(-0.9, 19.2)
    ax2.set_ylim(-0.30, 2.40)

    ax2.axvspan(-0.9, 0.25, facecolor=C["light_grey"], alpha=0.55, zorder=0)
    ax2.axvspan(0.25, 3.2, facecolor=C["pale_blue"], alpha=0.45, zorder=0)
    ax2.axvspan(math.log10(1.11e16), math.log10(3.989e16), facecolor=C["pale_green"], alpha=0.75, zorder=0)
    ax2.axvspan(math.log10(3.989e16), 19.2, facecolor=C["pale_amber"], alpha=0.55, zorder=0)

    ax2.axhline(1.0, color=C["slate"], lw=1.1, zorder=1)
    ax2.text(-0.78, 2.22, "Nonpert.\nQCD", fontsize=6.0, color=C["slate"], ha="left", va="top")
    ax2.text(1.70, 2.22, "Collider QCD & EW\n(PDG/H1/LEP/LHC)", fontsize=6.0, color=C["blue"], ha="center", va="top")
    ax2.text(9.6, 2.22, "Certified C1a-N1 Desert Spectrum (AMD-01: 72/72 pass)", fontsize=6.4, color=C["dark"], ha="center", va="top", fontweight="bold")
    ax2.text(17.9, 2.22, "Above $\\Lambda_{\\mathrm{sp}}$", fontsize=6.0, color="#8A5600", ha="center", va="top")

    spine_pts = [
        (math.log10(0.25), "0.25 GeV\nGluons", C["slate"], "o", 1.48, 0.0, "center"),
        (math.log10(1.777), "$m_\\tau$\n1.78", C["dark"], "o", 0.42, -0.1, "center"),
        (math.log10(91.188), "$M_Z, m_H, m_t$\n91-173 GeV", C["dark"], "o", 1.48, 0.3, "center"),
        (math.log10(1007.0), "CMS/ATLAS\n1 TeV", C["dark"], "o", 0.42, 0.45, "center"),
        (math.log10(1.0e8), "$M_S$\n$10^8$", C["blue"], "D", 1.48, -0.7, "right"),
        (math.log10(2.302e8), "$M_{\\Phi_1}, M_D$\n$2.0$-$2.3\\times10^8$", C["blue"], "D", 0.36, -0.6, "right"),
        (math.log10(6.128e8), "$T_{\\mathrm{frag}}$\n$6.1\\times10^8$", C["green"], "D", 1.52, 0.1, "center"),
        (math.log10(2.763e9), "$M_Q$\n$2.8\\times10^9$", C["blue"], "D", 0.36, 0.5, "left"),
        (math.log10(1.9016e11), "$f_a$\n$1.9\\times10^{11}$", C["green"], "D", 1.48, 0.0, "center"),
        (math.log10(1.473e13), "$H_*$\n$1.5\\times10^{13}$", C["blue"], "D", 0.36, 0.0, "center"),
        (math.log10(1.11e16), "Super-K\n$1.11\\times10^{16}$", C["vermillion"], "s", 0.36, -1.1, "right"),
        (math.log10(1.679e16), "$M_U$\n$1.68\\times10^{16}$", C["green"], "*", 1.52, -0.65, "right"),
        (math.log10(3.989e16), "$\\Lambda_{\\mathrm{sp}}$\n$3.99\\times10^{16}$", C["orange"], "^", 0.36, 0.35, "left"),
        (math.log10(2.435e18), "$M_P$\n$2.44\\times10^{18}$", C["dark"], "s", 1.45, -0.05, "center"),
    ]
    for x, lbl, col, mk, y_txt, dx, ha in spine_pts:
        ms = 7.5 if mk == "*" else 4.8
        ax2.plot(x, 1.0, marker=mk, ms=ms, color=col, markeredgecolor="white" if mk != "*" else C["dark"], markeredgewidth=0.45, zorder=4)
        ax2.annotate(
            lbl,
            xy=(x, 1.0 + (0.07 if y_txt > 1.0 else -0.07)),
            xytext=(x + dx, y_txt),
            ha=ha,
            va="bottom" if y_txt > 1.0 else "top",
            fontsize=5.9,
            color=col,
            fontweight="bold" if mk == "*" else "normal",
            arrowprops={"arrowstyle": "-", "color": col, "lw": 0.55, "shrinkA": 1, "shrinkB": 2},
        )

    ax2.set_yticks([])
    ax2.spines["left"].set_visible(False)
    ax2.set_xticks(range(0, 20, 2))
    ax2.set_xlabel(r"Renormalization / physical energy scale $\log_{10}(E\ /\ \mathrm{GeV})$")
    ax2.grid(axis="x", color="#E5E5E5", lw=0.45)
    ax2.grid(axis="y", visible=False)

    handles = [
        plt.Line2D([], [], marker="o", ls="none", color=C["dark"], ms=5, label="Published experimental / astrophysical data"),
        plt.Line2D([], [], marker="D", ls="none", color=C["blue"], ms=5, label="Archived C1a-N1 desert & model scales"),
        plt.Line2D([], [], marker="^", ls="none", color=C["orange"], ms=5, label="Published future survey / experiment reach"),
        mpatches.Patch(facecolor=C["pale_red"], edgecolor=C["vermillion"], hatch="///", label="Quarantined dark-energy frontier (Str(M^0) = -129)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=6.6, bbox_to_anchor=(0.5, -0.06))

    audit = save_triplet(fig, FIGURES, "fig01_60_decades_grand_panorama")
    caption = (
        "Sixty-one orders of magnitude from the Planck scale to the cosmic Hubble horizon. "
        "Panel a maps published experimental and astronomical anchors (dark circles: Super-Kamiokande proton-decay floor, Planck+BK18 inflation bound, collider QCD running from tau decays to 1 TeV LHC jets, ADMX/CAPP/HAYSTAC haloscopes, LIGO GW150914 and GW190521 black-hole horizons, Event Horizon Telescope Sgr A* and M87* horizons, and the DESI DR2 + CMB Hubble horizon c/H_0 = 1.36e26 m) alongside archived C1a-N1 model scales (blue diamonds: reduced Planck mass M_P, minimal quantum horizon A_min(411) = 1.177e6 ell_P^2, species ceiling Lambda_sp(411) = 3.989e16 GeV, unification M_U = 1.679e16 GeV, desert spectrum, confining gluons at 0.25 GeV, and PQ_A axion at 30.06 microeV) and projected future reaches (amber triangles). "
        "The observed dark-energy density scale (2.25 meV) is isolated in a hatched red quarantine band because radiative vacuum energy (Str(M^0) = -129; Wave 49 W1, W2, and W4 obstructions) remains an open frontier. "
        "Panel b zooms into the 19-decade particle-to-Planck desert from 0.25 GeV confining gluons to M_P = 2.435e18 GeV, highlighting the certified unification corridor between the Super-Kamiokande floor (1.11e16 GeV) and species ceiling (3.989e16 GeV)."
    )
    return audit, caption


# =============================================================================
# FIGURE 2: MICROSCOPIC GLUONS TO UNIFICATION + STABILITY & AMD-01
# =============================================================================
def build_fig02() -> tuple[dict, str]:
    d2 = load_json("02_qcd_alphas_and_unification.json")
    pts = d2["published_alphas_measurements"]
    c1a = d2["gauge_running_curves"]["c1a_n1_2loop"]
    sm = d2["gauge_running_curves"]["pure_sm_2loop"]
    low_q = d2["gauge_running_curves"]["low_q_qcd_2loop_nf4_nf5"]
    uni = d2["archived_unification_summary"]
    stab = d2["five_field_stability_trajectory"]
    amd = d2["amd01_coupled_margin_trajectory"]

    fig = plt.figure(figsize=(10.9, 5.25))
    outer = gridspec.GridSpec(1, 2, width_ratios=[1.24, 1.0], wspace=0.28)

    # ---- Panel a: alpha_i^-1(mu) with published alpha_s(Q) launching into C1a-N1 ----
    ax1 = fig.add_subplot(outer[0])
    panel_label(ax1, "a", x=-0.11, y=1.03)

    mu_c1a = np.array([r["mu_GeV"] for r in c1a])
    a1_c1a = np.array([r["alpha1_inv"] for r in c1a])
    a2_c1a = np.array([r["alpha2_inv"] for r in c1a])
    a3_c1a = np.array([r["alpha3_inv"] for r in c1a])

    mu_sm = np.array([r["mu_GeV"] for r in sm])
    a1_sm = np.array([r["alpha1_inv"] for r in sm])
    a2_sm = np.array([r["alpha2_inv"] for r in sm])
    a3_sm = np.array([r["alpha3_inv"] for r in sm])

    mu_lq = np.array([r["Q_GeV"] for r in low_q])
    a3_lq = np.array([r["alpha3_inv"] for r in low_q])

    ax1.axvspan(1.11e16, uni["Lambda_sp_W48_GeV"], facecolor=C["pale_green"], alpha=0.65, zorder=0)
    ax1.axvspan(uni["Lambda_sp_W48_GeV"], 3.0e18, facecolor=C["pale_amber"], alpha=0.55, zorder=0)

    ax1.plot(mu_sm, a1_sm, ls="--", lw=0.95, color=C["grey"], alpha=0.85, label="Pure SM 2-loop")
    ax1.plot(mu_sm, a2_sm, ls="--", lw=0.95, color=C["grey"], alpha=0.85)
    ax1.plot(mu_sm, a3_sm, ls="--", lw=0.95, color=C["grey"], alpha=0.85)

    ax1.plot(mu_lq, a3_lq, ls="-", lw=1.35, color=C["green"], alpha=0.85)
    ax1.plot(mu_c1a, a1_c1a, ls="-", lw=1.55, color=C["blue"], label=r"C1a-N1 $\alpha_1^{-1}$")
    ax1.plot(mu_c1a, a2_c1a, ls="-", lw=1.55, color=C["purple"], label=r"C1a-N1 $\alpha_2^{-1}$")
    ax1.plot(mu_c1a, a3_c1a, ls="-", lw=1.55, color=C["green"], label=r"C1a-N1 $\alpha_3^{-1}$")

    exp_styles = {
        "ALEPH tau decay (PDG/d'Enterria)": ("s", C["vermillion"], 4.0, "tau (PDG)"),
        "HERA H1 (NNLO jets)": ("o", C["dark"], 3.0, "HERA H1"),
        "LEP ALEPH (e+e- events)": ("^", C["blue"], 3.2, "LEP ALEPH"),
        "LHC CMS (inclusive jets)": ("v", C["orange"], 3.2, "LHC CMS"),
        "LHC ATLAS (TEEC jets)": ("D", C["purple"], 2.8, "LHC ATLAS"),
        "PDG 2024 World Average": ("*", C["vermillion"], 5.8, "PDG/FLAG M_Z"),
        "FLAG 2024 Lattice QCD": ("P", C["green"], 3.4, None),
    }
    seen_labels = set()
    for p in pts:
        mk, col, ms, lbl = exp_styles[p["experiment"]]
        use_lbl = lbl if (lbl and lbl not in seen_labels) else None
        if use_lbl:
            seen_labels.add(use_lbl)
        ax1.errorbar(
            p["Q_GeV"],
            p["alpha3_inv"],
            yerr=[[p["alpha3_inv_err_minus"]], [p["alpha3_inv_err_plus"]]],
            fmt=mk,
            ms=ms,
            color=col,
            elinewidth=0.75,
            capsize=1.4,
            zorder=5,
            label=use_lbl,
        )

    ax1.axvline(1.11e16, color=C["vermillion"], ls="--", lw=1.0, zorder=2)
    ax1.axvline(1.69e16, color=C["orange"], ls=":", lw=1.0, zorder=2)
    ax1.axvline(uni["Lambda_sp_W48_GeV"], color="#B06E00", ls="-.", lw=1.0, zorder=2)

    ax1.plot(uni["central_M_U_GeV"], uni["central_alpha_U_inv"], marker="*", ms=9.5, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.6, zorder=6)
    ax1.hlines(uni["central_alpha_U_inv"], uni["box_3sigma_M_U_min_GeV"], uni["box_3sigma_M_U_max_GeV"], color=C["green"], lw=2.8, alpha=0.65, zorder=5)

    rivals = [
        (1.4e14, 15.5, C["vermillion"], "x"),
        (7.155e15, 22.0, C["vermillion"], "x"),
        (6.726e16, 15.5, C["vermillion"], "x"),
        (3.31e16, 26.5, "#8C4A1C", "^"),
    ]
    for rx, ry, rcol, rmk in rivals:
        ax1.plot(rx, ry, marker=rmk, ms=5.5, color=rcol, mew=1.2, zorder=5)

    ax1.annotate("Minimal SU(5)\n(fails crossing & SK)", xy=(1.4e14, 15.5), xytext=(2.8e10, 14.8), fontsize=5.5, color=C["vermillion"], arrowprops={"arrowstyle": "->", "color": C["vermillion"], "lw": 0.6})
    ax1.annotate("$r_{QD}=1$ control (0/27)\n< Super-K floor", xy=(7.155e15, 22.0), xytext=(1.5e10, 21.8), fontsize=5.5, color=C["vermillion"], arrowprops={"arrowstyle": "->", "color": C["vermillion"], "lw": 0.6})
    ax1.annotate("Pati-Salam (0/7)\n$>\\Lambda_{\\mathrm{sp}}$ / unstable", xy=(6.726e16, 15.5), xytext=(1.2e13, 5.6), fontsize=5.5, color=C["vermillion"], arrowprops={"arrowstyle": "->", "color": C["vermillion"], "lw": 0.6})
    ax1.annotate("C1a-N2 (breaks $Z_3^{\\mathrm{lep}}$)", xy=(3.31e16, 26.5), xytext=(6.5e10, 27.0), fontsize=5.5, color="#8C4A1C", arrowprops={"arrowstyle": "->", "color": "#8C4A1C", "lw": 0.6})

    ax1.annotate(
        "C1a-N1: $M_U=1.68\\times10^{16}$ GeV\n343/343 ($\\pm3\\sigma$ pass)\nSuper-K ok; Hyper-K/DUNE test",
        xy=(uni["central_M_U_GeV"], uni["central_alpha_U_inv"]),
        xytext=(3.0e9, 49.5),
        fontsize=6.0,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": C["green"], "lw": 0.7, "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.8},
    )

    ax1.text(7.2e15, 63.0, "SK floor", rotation=90, va="top", ha="right", fontsize=5.6, color=C["vermillion"])
    ax1.text(1.75e16, 63.0, "HK 20y", rotation=90, va="top", ha="left", fontsize=5.5, color="#B06E00")
    ax1.text(4.6e16, 63.0, "$\\Lambda_{\\mathrm{sp}}(411)$", rotation=90, va="top", ha="left", fontsize=5.7, color="#8A5600", fontweight="bold")

    ax1.set_xscale("log")
    ax1.set_xlim(1.2, 3.0e18)
    ax1.set_ylim(2.0, 65.5)
    ax1.set_xlabel(r"Renormalization scale $\mu$ (GeV)")
    ax1.set_ylabel(r"Inverse gauge couplings $\alpha_i^{-1}(\mu)$")
    # Place legend cleanly in open lower-middle pocket (mu = 10^3..10^10, y = 2.2..12.5) with ZERO data overlap
    ax1.legend(loc="lower center", bbox_to_anchor=(0.37, 0.015), ncol=2, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC", fontsize=4.95, handletextpad=0.30, columnspacing=0.55)

    # Embedded inset: Direct alpha_s(Q) vs Q (1.5..1200 GeV)
    ax_in = ax1.inset_axes([0.11, 0.57, 0.39, 0.37])
    ax_in.plot(mu_lq, [r["alpha_s"] for r in low_q], color=C["green"], lw=1.1, zorder=2)
    mask_hi_in = mu_c1a <= 1400.0
    ax_in.plot(mu_c1a[mask_hi_in], [r["alpha_s"] for r in c1a if r["mu_GeV"] <= 1400.0], color=C["green"], lw=1.1, zorder=2)
    for p in pts:
        mk, col, ms, _ = exp_styles[p["experiment"]]
        ax_in.errorbar(
            p["Q_GeV"],
            p["alpha_s"],
            yerr=[[p["err_minus"]], [p["err_plus"]]],
            fmt=mk,
            ms=max(2.2, ms * 0.70),
            color=col,
            elinewidth=0.55,
            capsize=1.0,
            zorder=4,
        )
    ax_in.set_xscale("log")
    ax_in.set_xlim(1.3, 1400.0)
    ax_in.set_ylim(0.07, 0.355)
    ax_in.set_xlabel(r"$Q$ (GeV)", fontsize=5.9, labelpad=1.5)
    ax_in.set_ylabel(r"$\alpha_s(Q)$", fontsize=5.9, labelpad=3.2)
    ax_in.tick_params(labelsize=5.5, length=2.0)
    ax_in.text(0.96, 0.91, "Published $\\alpha_s(Q)$\n(32 pts, 1.8-1007 GeV)", transform=ax_in.transAxes, ha="right", va="top", fontsize=5.2, color=C["dark"])

    # ---- Panel b: Stacked 5-field scalar stability (top) & AMD-01 coupled positivity (bottom) ----
    inner_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[1.25, 1.0], hspace=0.14)
    ax2_top = fig.add_subplot(inner_b[0])
    ax2_bot = fig.add_subplot(inner_b[1], sharex=ax2_top)
    panel_label(ax2_top, "b", x=-0.14, y=1.06)

    mu_s = np.array([r["mu_GeV"] for r in stab], dtype=float)
    series_specs = [
        ("lambda_H", r"$\lambda_H$ (min=0.0144)", C["blue"], "-"),
        ("lambda_S", r"$\lambda_S$", C["vermillion"], "-"),
        ("lambda_PQ", r"$\lambda_{PQ}$", C["green"], "--"),
        ("lambda_Phi1", r"$\lambda_{\Phi_1}$", C["orange"], "-."),
        ("lambda_Phi2", r"$\lambda_{\Phi_2}$", C["purple"], ":"),
    ]
    for field, lbl, col, ls in series_specs:
        vals = np.array([np.nan if r[field] is None else r[field] for r in stab], dtype=float)
        ax2_top.plot(mu_s, vals, ls=ls, lw=1.4, color=col, label=lbl)

    v4_lb = np.array([r["min_V4_S14_lb"] for r in stab], dtype=float)
    ax2_top.plot(mu_s, v4_lb, ls="-", lw=1.05, color=C["dark"], alpha=0.85, label=r"min $V_4(S^{14})$ LB")

    ax2_top.axvspan(1.11e16, uni["Lambda_sp_W48_GeV"], facecolor=C["pale_green"], alpha=0.55, zorder=0)
    ax2_top.set_yscale("log")
    ax2_top.set_ylim(4.0e-8, 0.85)
    ax2_top.set_ylabel("5-field quartics &\nmin $V_4(S^{14})$ LB")
    ax2_top.legend(loc="lower left", ncol=2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=5.55, columnspacing=0.55, handletextpad=0.3)
    # Place copositivity box cleanly in the huge open middle corridor (y ~ 5e-4)
    ax2_top.text(0.97, 0.56, "All 343/343 ($\\pm3\\sigma$) copositive\n$\\min\\lambda_H=0.00431 > 0$", transform=ax2_top.transAxes, ha="right", va="center", fontsize=5.8, color=C["blue"], fontweight="bold", bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": C["blue"], "lw": 0.55, "alpha": 0.95})
    plt.setp(ax2_top.get_xticklabels(), visible=False)

    amd_mu = np.array([r["scale_GeV"] for r in amd], dtype=float)
    amd_m = np.array([r["min_coupled_margin"] for r in amd], dtype=float)
    ax2_bot.axhspan(1.0, 3.0e15, facecolor=C["pale_green"], alpha=0.45, zorder=0)
    ax2_bot.axhline(1.0, color=C["vermillion"], ls="--", lw=0.85, zorder=1)
    ax2_bot.plot(amd_mu, amd_m, marker="o", ms=4.5, lw=1.5, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.45, zorder=4, label="C1a-N1 live AMD-01 (72/72 pass)")

    ax2_bot.text(1.5e7, 0.25, "8/8 adversarial EFT controls REJECTED (margin <= 0 / invalid)", fontsize=5.7, color=C["vermillion"], fontweight="bold", va="center")
    ax2_bot.annotate(
        "min margin = 277.97 >> 0\n(2Q -> M_U rungs)",
        xy=(amd_mu[-1], amd_m[-1]),
        xytext=(3.5e10, 8.0e5),
        fontsize=5.8,
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": C["green"], "lw": 0.55},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.75},
    )

    ax2_bot.set_xscale("log")
    ax2_bot.set_yscale("log")
    ax2_bot.set_xlim(1.0e7, 3.0e18)
    ax2_bot.set_ylim(0.05, 5.0e15)
    ax2_bot.set_xlabel(r"Renormalization / EFT matching scale $\mu$ (GeV)")
    ax2_bot.set_ylabel("AMD-01 coupled\npositivity margin")
    ax2_bot.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=5.7)

    audit = save_triplet(fig, FIGURES, "fig02_microscopic_gluons_to_unification")
    caption = (
        "Published QCD running launching into 19-decade two-loop unification and coupled scalar/EFT stability. "
        "Panel a compares 32 published strong-coupling measurements from tau decays (PDG/d'Enterria), HERA H1 NNLO DIS jets, LEP ALEPH event shapes, PDG 2024 and FLAG 2024 M_Z averages, LHC CMS inclusive jets, and ATLAS 8 TeV TEEC multijets (inset: alpha_s(Q) directly from 1.78 to 1007 GeV; main panel: inverse coupling alpha_3^-1(Q)) feeding directly into the archived C1a-N1 two-loop gauge flow (solid lines) versus pure SM two-loop running (dashed grey). "
        "C1a-N1 achieves exact unification at M_U = 1.679e16 GeV (alpha_U^-1 = 34.57, 343/343 +/- 3 sigma points passing) strictly between the Super-Kamiokande proton-decay floor (1.11e16 GeV, 90% CL; Hyper-Kamiokande 20-yr reach dashed orange; DUNE complementary p -> K+ nubar sensitivity) and the species ceiling Lambda_sp(411) = 3.989e16 GeV, whereas minimal SU(5), degenerate r_QD = 1 (0/27), Pati-Salam C1b (0/7), and Z3_lep-breaking C1a-N2 fail or destabilize. "
        "Panel b shows the archived five-field diagonal quartics and unit-sphere V_4(S^14) lower bound (top; min lambda_H = 0.0144 central, 0.00431 across +/- 3 sigma) and the coupled AMD-01 dispersive positivity margin across 5e7 to 1.68e16 GeV (bottom; 72/72 live admissions with min margin 277.97 >> 0, 8/8 adversarial controls rejected)."
    )
    return audit, caption


# =============================================================================
# FIGURE 3: 4D QG LANDSCAPE & RIVAL KILLS
# =============================================================================
def build_fig03() -> tuple[dict, str]:
    d3 = load_json("03_qg_landscape_rival_kills.json")
    pts = d3["positivity_causality_plane"]
    mat = d3["pass_fail_matrix"]

    fig = plt.figure(figsize=(11.1, 5.1))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.08, 1.15], wspace=0.28)

    # ---- Panel a: 4D graviton EFT positivity & causality plane ----
    ax1 = fig.add_subplot(gs[0])
    panel_label(ax1, "a", x=-0.12, y=1.04)

    ax1.axvspan(1.0e-7, 1.0e-3, ymin=0.0, ymax=(2.0 - 1.15) / (5.55 - 1.15), facecolor=C["pale_green"], alpha=0.80, zorder=0)
    ax1.axhspan(2.0, 5.55, facecolor=C["pale_red"], alpha=0.35, zorder=0)
    ax1.axvspan(1.0e-2, 12.0, facecolor=C["pale_red"], alpha=0.28, zorder=0)
    ax1.axhline(2.0, color=C["vermillion"], ls="--", lw=1.0, zorder=2)
    ax1.axvline(1.0e-3, color=C["green"], ls=":", lw=1.0, zorder=2)

    ax1.text(2.0e-7, 1.24, "Surviving causal\nRegge-safe corner\n(disp < 1e-3, alpha <= 2)", fontsize=6.0, color=C["green"], fontweight="bold", va="bottom")
    ax1.text(1.5e-7, 2.08, "Regge / causality ceiling (alpha = 2)", fontsize=5.8, color=C["vermillion"], va="bottom")

    # Clean, widely spaced annotation layout with ZERO box collisions
    offsets = {
        "typeII_cinf_klt": (2.2e-7, 3.30, "left", "Type II / $C^\\infty$ KLT\n+ 20 $M_P$ eikonal + 6pt MRK\n(192/192 slopes <= 1.99909,\nBoundary 4 CLOSED)"),
        "fakeon_lw": (0.045, 5.05, "right", "Fakeon / Lee-Wick\n5.013 $\\sigma_t$ advance\n(CEMZ $|\\Delta t|E=16$)"),
        "causal_set_bd4": (0.045, 4.18, "right", "Causal-Set BD4\nUHP complex pole ($\\alpha=4.00$)"),
        "nonstring_klt_14": (0.030, 3.55, "right", "14/14 non-string KLT trees\n(Attack 3: CHR, Coon, Sandwich)"),
        "pure_matrix_ikkt": (0.030, 2.98, "right", "Pure Matrix / IKKT\nO(1) spin-2 mass gap"),
        "as_eta_pos": (0.030, 2.42, "right", "AS / FRG $\\eta_N$ knife-edge\n($\\eta_N>0$: $\\alpha=2+\\eta_N$; $\\eta_N<0$: ghost)"),
        "w48_alpha1_cusp": (0.045, 1.76, "right", "W48 sharp $\\alpha=1$ cusp\n(slope gap 1.736)"),
        "as_frg_vertex": (0.045, 1.32, "right", "AS / FRG vertex-dressed\n($\\Phi_{\\min}=1.8003$, V5 Knorr)"),
    }

    for p in pts:
        x = p["disp_or_obstruction"]
        y = p["regge_or_causality_index"]
        tx, ty, ha, txt = offsets[p["id"]]
        if p["status"] == "SURVIVES_TESTED_GATES":
            ax1.plot(x, y, marker="*", ms=11.0, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.6, zorder=6)
            ax1.annotate(
                txt,
                xy=(x, y),
                xytext=(tx, ty),
                ha=ha,
                va="center",
                fontsize=5.8,
                fontweight="bold",
                color=C["dark"],
                bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": C["green"], "lw": 0.8},
                arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.9},
            )
        else:
            ax1.plot(x, y, marker="X", ms=6.8, color=C["vermillion"], markeredgecolor="white", markeredgewidth=0.45, zorder=5)
            ax1.annotate(
                txt,
                xy=(x, y),
                xytext=(tx, ty),
                ha=ha,
                va="center",
                fontsize=5.5,
                color=C["dark"],
                bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#E0B4A4", "lw": 0.5, "alpha": 0.95},
                arrowprops={"arrowstyle": "->", "color": C["vermillion"], "lw": 0.65},
            )

    ax1.set_xscale("log")
    ax1.set_xlim(1.0e-7, 8.0)
    ax1.set_ylim(1.12, 5.55)
    ax1.set_xlabel(r"Dispersive / joint positivity obstruction metric ($\Delta_{\mathrm{disp}}$ or $\Phi_{\min}$)")
    ax1.set_ylabel(r"Effective Regge intercept $\alpha_{\max}$ or wavepacket advance ($|\bar{t}|/\sigma_t$)")

    # ---- Panel b: Clean structured pass/fail/quarantine matrix ----
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, "b", x=-0.28, y=1.04)

    cols = ["G1_EFT", "G2_Regge", "G3_KLT_6pt", "G4_Causality", "G5_SM48_Cosmo", "B4_Page_6pt", "B1_B3_Frontier"]
    col_labels = ["4D EFT\nPosit.", "Analytic /\nRegge", "5-6pt\nKLT", "Macro-\ncaus.", "SM48 +\nCosmo", "B4: Page\n& 6pt", "B1-B3\nFrontier"]
    row_labels = [
        "Type II / C^inf KLT\n+ C1a-N1 (Ours)",
        "14/14 Non-String\nKLT Trees (A3)",
        "AS / FRG Vertex\n& eta_N (M4)",
        "Fakeon / Lee-Wick\n& IDG (M4)",
        "Causal-Set BD4\n& BBL (M4)",
        "LQG / Spin-Foam\n& DSR (M4, W39)",
        "Pure Matrix /\nIKKT (W8, W36-B)",
        "16 Legacy ToE\nParadigms (W39-C)",
    ]

    status_color = {
        "PASS": "#009E73",
        "CLOSED": "#0072B2",
        "PARTIAL": "#E69F00",
        "OPEN": "#A6A6A6",
        "QUARANTINED": "#F0AD4E",
        "FAIL": "#D55E00",
    }
    status_text = {
        "PASS": "PASS",
        "CLOSED": "CLOSED",
        "PARTIAL": "PART",
        "OPEN": "OPEN",
        "QUARANTINED": "QUAR.",
        "FAIL": "FAIL",
    }

    nrows = len(mat)
    ncols = len(cols)
    ax2.set_xlim(-0.5, ncols - 0.5)
    ax2.set_ylim(nrows - 0.5, -0.5)

    for r_idx, row in enumerate(mat):
        for c_idx, col_key in enumerate(cols):
            val = row[col_key]
            bg = status_color[val]
            alpha = 0.88 if val in ("PASS", "CLOSED", "FAIL") else 0.78
            rect = mpatches.FancyBboxPatch(
                (c_idx - 0.44, r_idx - 0.39),
                0.88,
                0.78,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                facecolor=bg,
                edgecolor="white" if r_idx > 0 else C["dark"],
                linewidth=0.8 if r_idx == 0 else 0.5,
                alpha=alpha,
            )
            ax2.add_patch(rect)
            txt_col = "white" if val in ("PASS", "CLOSED", "FAIL") else "#1A1A1A"
            ax2.text(c_idx, r_idx, status_text[val], ha="center", va="center", fontsize=6.0, fontweight="bold", color=txt_col)

    ax2.set_xticks(range(ncols))
    ax2.set_xticklabels(col_labels, fontsize=6.4, fontweight="bold")
    ax2.xaxis.tick_top()
    ax2.set_yticks(range(nrows))
    ax2.set_yticklabels(row_labels, fontsize=6.3)
    for tick_i, tick_lbl in enumerate(ax2.get_yticklabels()):
        if tick_i == 0:
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color(C["blue"])

    for sp in ("top", "right", "bottom", "left"):
        ax2.spines[sp].set_visible(False)
    ax2.tick_params(length=0)
    ax2.grid(False)

    ax2.text(
        0.5,
        -0.13,
        "Audited tallies: 0/24 non-string/IR-EFT (M4), 0/16 legacy paradigms (W39-C), 0/14 non-string KLT (A3).\n"
        "Honest quarantine badges (B1-B3): B1 Dark Energy Str(M^0)=-129; B2 Thm A UV edge 193.4; B3 3PM box remainder.\n"
        "Closed in PR #106-#107: B4 (6pt MRK <= 1.99909, 512-rot Page <= 6.68e-14) & B5 (4-regulator non-conflation).",
        transform=ax2.transAxes,
        ha="center",
        va="top",
        fontsize=5.8,
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.3", "facecolor": C["pale_amber"], "edgecolor": C["orange"], "lw": 0.65},
    )

    audit = save_triplet(fig, FIGURES, "fig03_qg_landscape_rival_kills")
    caption = (
        "Obstruction landscape showing why rival 4D quantum-gravity frameworks fail where bootstrapped causal KLT survives. "
        "Panel a maps archived dispersive/positivity obstruction metrics against Regge growth or macrocausality wavepacket advance across all audited non-string frameworks: 14/14 non-string KLT tree families (Attack 3), vertex-dressed Asymptotic Safety / FRG (global differential evolution Phi_min = 1.8003 for V5 Knorr) and anomalous-dimension fixed points (eta_N > 0 driving super-Regge alpha = 2 + eta_N; eta_N < 0 enforcing negative spectral weight int sigma = -1), Anselmi Fakeon and Lee-Wick quadratic gravity (5.013 sigma_t macrocausality advance, CEMZ |Delta t| E = 16), 4D Benincasa-Dowker causal-set nonlocal d'Alembertians (UHP complex pole and alpha = 4.00), pure matrix / IKKT O(1) spin-2 gap, and the Wave 48 sharp alpha = 1 threshold cusp (slope gap 1.736). "
        "Only Type II / C^infty KLT sits inside the causal Regge-safe corner (disp_def = 1.04e-6, 20 M_P eikonal window, and Wave 53 6-point multi-Regge 192/192 slopes <= 1.99909 < 2 closing Boundary 4). "
        "Panel b summarizes the pass/fail matrix across 0/24 Moonshot-4 non-string/IR-EFT models and 0/16 Wave 39-C legacy ToE paradigms versus Type II / C^infty KLT + C1a-N1, explicitly displaying quarantined Boundary 1-3 badges (radiative cosmological constant, finite-shell UV edge 193.4, and 3PM box remainder)."
    )
    return audit, caption


# =============================================================================
# FIGURE 4: UNDERGROUND AXIONS, 0nu2beta NEUTRINOS, & DM SUBSTRUCTURE
# =============================================================================
def build_fig04() -> tuple[dict, str]:
    d4 = load_json("04_axions_neutrinos_substructure.json")
    ax_tgt = d4["axion_target_c1a_n1"]
    ax_bounds = d4["axion_bounds"]
    nf = d4["nufit6_mbb_bands"]
    mbb_b = d4["mbb_experimental_and_future_bounds"]
    dm_probes = d4["dm_substructure_probes"]

    fig = plt.figure(figsize=(11.8, 4.5))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.10, 1.02, 1.16], wspace=0.42)

    # ---- Panel a: AxionLimits + future MADMAX/ALPHA + C1a-N1 PQ_A star ----
    ax1 = fig.add_subplot(gs[0])
    panel_label(ax1, "a", x=-0.16, y=1.04)

    m_grid = np.geomspace(1.0, 500.0, 200)
    alpha_em = 1.0 / 137.035999084
    ma_fa = ax_tgt["m_a_microeV"] * ax_tgt["f_a_GeV"]
    g_ksvz = (alpha_em / (2.0 * math.pi * (ma_fa / m_grid))) * 1.92
    g_dfsz = (alpha_em / (2.0 * math.pi * (ma_fa / m_grid))) * 0.746
    g_band_hi = (alpha_em / (2.0 * math.pi * (ma_fa / m_grid))) * 3.0
    g_band_lo = (alpha_em / (2.0 * math.pi * (ma_fa / m_grid))) * 0.55

    ax1.fill_between(m_grid, g_band_lo, g_band_hi, facecolor="#F0E442", alpha=0.35, zorder=1, label="QCD axion band")
    ax1.plot(m_grid, g_ksvz, color="#7A6A00", ls="-", lw=0.95, zorder=2, label="KSVZ ($E/N=0$)")
    ax1.plot(m_grid, g_dfsz, color="#7A6A00", ls="--", lw=0.85, zorder=2, label="DFSZ ($E/N=8/3$)")

    for b in ax_bounds:
        m0, m1 = max(1.0, b["m_min_ueV"]), min(500.0, b["m_max_ueV"])
        g0, g1 = b["g_min_GeV_inv"], b["g_max_GeV_inv"]
        if b["data_category"] == "published_experimental_data":
            if "CAST" in b["name"]:
                ax1.fill_between([m0, m1], [g0, g1], [1e-9, 1e-9], facecolor=C["grey"], alpha=0.32, zorder=2)
                ax1.plot([m0, m1], [g0, g1], color=C["dark"], lw=0.9, zorder=3)
            elif "HB" in b["name"]:
                ax1.axhline(g0, color=C["slate"], ls="-.", lw=0.8, zorder=3)
            elif "MADMAX Prototype" in b["name"]:
                ax1.fill_between([m0, m1], [g0, g1], [1e-9, 1e-9], facecolor=C["vermillion"], alpha=0.65, zorder=3)
            else:
                ax1.fill_between([m0, m1], [g0, g1], [1e-9, 1e-9], facecolor=C["vermillion"], alpha=0.55, edgecolor=C["vermillion"], lw=0.4, zorder=3)
        else:
            ms_arc = np.geomspace(m0, m1, 30)
            gs_arc = np.geomspace(g0, g1, 30)
            col_f = C["blue"] if "ALPHA" in b["name"] else C["orange"]
            if "Stage II" in b["name"]:
                ax1.fill_between(ms_arc, gs_arc, 1e-9, facecolor=C["pale_blue"], alpha=0.30, zorder=1)
                ax1.plot(ms_arc, gs_arc, color=col_f, ls="--", lw=1.1, zorder=4, label="ALPHA Stage II (forecast)")
            elif "MADMAX" in b["name"]:
                ax1.fill_between(ms_arc, gs_arc, 1e-9, facecolor=C["pale_amber"], alpha=0.28, zorder=1)
                ax1.plot(ms_arc, gs_arc, color=col_f, ls="--", lw=1.1, zorder=4, label="MADMAX full (forecast)")

    ax1.plot(ax_tgt["m_a_microeV"], ax_tgt["g_a_gamma_GeV_inv"], marker="*", ms=11.0, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.65, zorder=7, label=r"C1a-N1 PQ$_A$ ($N_{\mathrm{DW}}=1$)")

    ax1.text(1.25, 9.0e-11, "CAST 2024 (5.8e-11)", fontsize=5.4, color=C["dark"], fontweight="bold")
    ax1.text(1.25, 2.7e-11, "HB stars R2 (4.7e-11)", fontsize=5.3, color=C["slate"])
    ax1.text(3.7, 3.0e-13, "ADMX /\nCAPP", fontsize=5.3, color=C["vermillion"], ha="center", fontweight="bold")
    ax1.text(16.0, 2.0e-12, "HAYSTAC\nTASEH", fontsize=5.1, color=C["vermillion"], ha="center")
    ax1.text(85.0, 1.8e-11, "MADMAX\nproto", fontsize=5.1, color=C["vermillion"], ha="center")
    # Place PQ_A callout cleanly in open right-middle space ABOVE the QCD band and BELOW MADMAX proto
    ax1.annotate(
        f"PQ$_A$: $m_a={ax_tgt['m_a_microeV']:.2f}\\ \\mu$eV\n$|g_{{a\\gamma}}|=7.65\\times10^{{-15}}$ GeV$^{{-1}}$\n$\\Omega_a h^2=0.1200$",
        xy=(ax_tgt["m_a_microeV"], ax_tgt["g_a_gamma_GeV_inv"]),
        xytext=(38.0, 5.5e-13),
        fontsize=5.5,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": C["green"], "lw": 0.7},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.85},
    )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.0, 450.0)
    ax1.set_ylim(2.0e-16, 2.5e-10)
    ax1.set_xlabel(r"Axion mass $m_a$ ($\mu$eV)")
    ax1.set_ylabel(r"Axion-photon coupling $|g_{a\gamma\gamma}|$ (GeV$^{-1}$)")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC", fontsize=5.25, handletextpad=0.3)

    # ---- Panel b: NuFIT 6.0 m_betabeta + KamLAND-Zen/GERDA/CUORE + LEGEND-1000/nEXO + m_bb=0 ----
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, "b", x=-0.16, y=1.04)

    m_min_eV = np.array(nf["inverted_ordering_bf"]["m_min_eV"])
    io_bf_lo = np.array(nf["inverted_ordering_bf"]["m_bb_min_eV"]) * 1e3
    io_bf_hi = np.array(nf["inverted_ordering_bf"]["m_bb_max_eV"]) * 1e3
    io_3s_lo = np.array(nf["inverted_ordering_3sigma"]["m_bb_min_eV"]) * 1e3
    io_3s_hi = np.array(nf["inverted_ordering_3sigma"]["m_bb_max_eV"]) * 1e3

    no_bf_lo = np.maximum(np.array(nf["normal_ordering_bf"]["m_bb_min_eV"]) * 1e3, 0.42)
    no_bf_hi = np.array(nf["normal_ordering_bf"]["m_bb_max_eV"]) * 1e3
    no_3s_lo = np.maximum(np.array(nf["normal_ordering_3sigma"]["m_bb_min_eV"]) * 1e3, 0.42)
    no_3s_hi = np.array(nf["normal_ordering_3sigma"]["m_bb_max_eV"]) * 1e3

    ax2.fill_between(m_min_eV, io_3s_lo, io_3s_hi, facecolor=C["orange"], alpha=0.22, zorder=1)
    ax2.fill_between(m_min_eV, io_bf_lo, io_bf_hi, facecolor=C["orange"], alpha=0.50, zorder=2, label="NuFIT 6.0 Inverted (IO)")
    ax2.fill_between(m_min_eV, no_3s_lo, no_3s_hi, facecolor=C["sky"], alpha=0.25, zorder=1)
    ax2.fill_between(m_min_eV, no_bf_lo, no_bf_hi, facecolor=C["blue"], alpha=0.45, zorder=2, label="NuFIT 6.0 Normal (NO)")

    for b in mbb_b:
        y0, y1 = b["m_bb_min_meV"], b["m_bb_max_meV"]
        if b["data_category"] == "published_experimental_data":
            if "KamLAND-Zen" in b["experiment"]:
                ax2.axhspan(y0, y1, facecolor=C["vermillion"], alpha=0.24, zorder=3)
                ax2.axhline(y0, color=C["vermillion"], ls="-", lw=1.0, zorder=4)
                ax2.text(1.3e-4, y0 * 1.12, "KamLAND-Zen 800 (28-122 meV)", fontsize=5.2, color=C["vermillion"], fontweight="bold")
            elif "GERDA" in b["experiment"]:
                ax2.axhline(y0, color=C["dark"], ls=":", lw=0.85, zorder=3)
                ax2.text(1.3e-4, y0 * 1.12, "GERDA (79-180) & CUORE (70-250)", fontsize=5.0, color=C["dark"])
        else:
            if "LEGEND" in b["experiment"]:
                ax2.axhspan(y0, y1, facecolor=C["purple"], alpha=0.14, zorder=2)
                ax2.axhline(y0, color=C["purple"], ls="--", lw=0.95, zorder=4)
                ax2.text(1.3e-4, y0 * 1.09, "LEGEND-1000 (9-21 meV, forecast)", fontsize=5.1, color="#7A3660")
            elif "nEXO" in b["experiment"]:
                ax2.axhline(y0, color=C["slate"], ls="--", lw=0.9, zorder=4)
                ax2.text(1.3e-4, y0 * 1.09, "nEXO (4.7-20.3 meV, forecast)", fontsize=5.1, color=C["slate"])

    # Clean zero-floor break strip at bottom: line at y = 0.18, text cleanly above it at y = 0.285
    ax2.axhspan(0.14, 0.42, facecolor=C["pale_green"], alpha=0.94, zorder=5)
    ax2.axhline(0.42, color=C["dark"], ls="-", lw=0.75, zorder=6)
    ax2.axhline(0.19, color=C["green"], ls="-", lw=2.2, zorder=6, label=r"C1a-N1 pure Dirac: $m_{\beta\beta} = 0$ exact")
    ax2.text(5.5e-3, 0.295, r"C1a-N1 Exact Dirac ($Z_3^{\mathrm{lep}}\times U(1)_{B-L}$): $m_{\beta\beta} = 0$ (break)", ha="center", va="center", fontsize=5.2, fontweight="bold", color=C["dark"], zorder=7)

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1.0e-4, 0.25)
    ax2.set_ylim(0.14, 420.0)
    ax2.set_yticks([0.19, 1.0, 10.0, 100.0])
    ax2.set_yticklabels(["0\n(exact)", "1", "10", "100"])
    ax2.set_xlabel(r"Lightest neutrino mass $m_{\min}$ (eV)")
    ax2.set_ylabel(r"Effective Majorana mass $m_{\beta\beta}$ (meV)")
    ax2.legend(loc="lower right", bbox_to_anchor=(1.0, 0.17), frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=5.2)

    # ---- Panel c: Small-scale DM & post-inflationary axion substructure bridge ----
    ax3 = fig.add_subplot(gs[2])
    panel_label(ax3, "c", x=-0.16, y=1.04)

    y_pos = np.arange(len(dm_probes))
    cat_style = {
        "archived_c1a_n1_model": (C["green"], "-", "D"),
        "published_experimental_data": (C["dark"], "-", "o"),
        "published_future_reach": (C["orange"], "--", "^"),
    }
    short_names = [
        "C1a-N1 PQ$_A$\nminiclusters",
        "Roman GBTDS\n(projected*)",
        "JWST MACS J0416\n'Mothra' millilens",
        "Dragonfly: DF2/DF4\n(DM-deficient)",
        "Dragonfly 44\n(DM-dominated)",
        "MOTHRA Array\n(2026 ongoing*)",
    ]
    notes_right = [
        "Seed $10^{-12}$-$10^{-10}\\ M_{\\mathrm{sun}}$",
        "Forecast $f_{\\mathrm{PBH}}$ ~ $10^{-4}$",
        "Excl. WDM < 8.7 keV",
        "$\\sigma < 10.5$ km/s",
        "$\\sigma = 33\\pm3$ km/s",
        "1,140 lenses, CGM/web",
    ]

    for idx, pr in enumerate(dm_probes):
        col, ls, mk = cat_style[pr["data_category"]]
        x0 = math.log10(pr["mass_min_Msun"])
        x1 = math.log10(pr["mass_max_Msun"])
        xc = math.log10(pr["mass_rep_Msun"])
        if ls == "--":
            rect = mpatches.FancyBboxPatch((x0, idx - 0.23), max(x1 - x0, 0.5), 0.46, boxstyle="round,pad=0.02,rounding_size=0.1", facecolor=C["pale_amber"], edgecolor=col, ls="--", lw=1.1, zorder=2)
        else:
            fc = C["pale_green"] if pr["data_category"] == "archived_c1a_n1_model" else C["pale_blue"]
            rect = mpatches.FancyBboxPatch((x0, idx - 0.23), max(x1 - x0, 0.5), 0.46, boxstyle="round,pad=0.02,rounding_size=0.1", facecolor=fc, edgecolor=col, ls="-", lw=1.1, zorder=2)
        ax3.add_patch(rect)
        ax3.plot(xc, idx, marker=mk, ms=4.8, color=col, zorder=4)
        txt_col = "#8A5600" if col == C["orange"] else col
        if x1 < 4.5:
            ax3.text(x1 + 0.6, idx, notes_right[idx], va="center", ha="left", fontsize=5.4, color=txt_col, fontweight="bold" if idx == 0 else "normal")
        else:
            ax3.text(x0 - 0.6, idx, notes_right[idx], va="center", ha="right", fontsize=5.4, color=txt_col)

    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(short_names, fontsize=5.8)
    ax3.set_xlim(-13.8, 14.2)
    ax3.set_ylim(-0.75, len(dm_probes) - 0.35)
    ax3.set_xticks([-12, -8, -4, 0, 4, 8, 12])
    ax3.set_xlabel(r"Halo / compact substructure mass $\log_{10}(M\ /\ M_{\mathrm{sun}})$")
    ax3.text(
        0.5,
        -0.24,
        "*Roman (launched Aug 30, 2026; Dec 7 AGU release = first-light imagery, not cosmology catalogs);\n"
        "MOTHRA (Mar 2026, Chile, 4.8 m f/0.08 eq.) = ongoing LSB survey, distinct from JWST 'Mothra' star.",
        transform=ax3.transAxes,
        ha="center",
        va="top",
        fontsize=5.2,
        color=C["slate"],
    )

    audit = save_triplet(fig, FIGURES, "fig04_underground_dark_matter_neutrinos")
    caption = (
        "Underground axion haloscopes, neutrinoless double-beta decay falsifiability, and small-scale dark-matter substructure. "
        "Panel a compares published haloscope and astrophysical exclusion bounds (CAST 2024 95% CL, globular cluster HB stars R2, ADMX Runs 1A-1C and 2025 1.1-1.3 GHz, CAPP-MAX 12T, HAYSTAC Phase II, TASEH, and MADMAX 2025 prototype; solid shaded) and projected next-generation reaches (ALPHA Stage II plasma haloscope and full MADMAX dielectric haloscope; dashed) against the canonical KSVZ/DFSZ QCD axion band and the archived C1a-N1 PQ_A (N_DW = 1) prediction at m_a = 30.06 microeV, |g_{a gamma}| = 7.655e-15 GeV^-1, Omega_a h^2 = 0.119994 (green star inside ALPHA reach). "
        "Panel b plots NuFIT 6.0 (IC24 + SK-atm) exact normal and inverted ordering m_betabeta bands (solid best-fit, light 3 sigma) against KamLAND-Zen 800 (28-122 meV), GERDA (79-180 meV), and CUORE (70-250 meV) exclusions and projected LEGEND-1000 (9-21 meV) and nEXO (4.7-20.3 meV) reaches, contrasted with the exact C1a-N1 Dirac prediction m_betabeta = 0 enforced by Z3_lep x U(1)_(B-L) (explicit break to zero at bottom). "
        "Panel c bridges 25 decades of dark-matter substructure from post-inflationary C1a-N1 PQ_A axion miniclusters through projected Roman Space Telescope Galactic Bulge microlensing (dashed forecast; noting the Dec 7, 2026 AGU release comprises commissioning first-light imagery rather than finished cosmology catalogs), the JWST MACS J0416 'Mothra' millilens (EMO J041608.8-240358, 10^4 to 2.5e6 M_sun), Dragonfly Telephoto Array UDGs (NGC 1052-DF2/DF4 vs Dragonfly 44), and the ongoing 2026 MOTHRA 1,140-lens LSB survey in Chile."
    )
    return audit, caption


# =============================================================================
# FIGURE 5: CMB INFLATION, LEPTOGENESIS / N_eff, & DESI DR2 DE QUARANTINE
# =============================================================================
def build_fig05() -> tuple[dict, str]:
    d5 = load_json("05_cmb_baryons_de_quarantine.json")
    inf = d5["inflation"]
    dr = d5["dark_radiation_and_baryons"]
    de = d5["dark_energy_and_quarantine"]

    fig = plt.figure(figsize=(11.4, 4.25))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.05, 1.0, 1.12], wspace=0.31)

    # ---- Panel a: Planck 2018 + BK18 (n_s, r) contours + LiteBIRD/SO + C1a-N1 valley ----
    ax1 = fig.add_subplot(gs[0])
    panel_label(ax1, "a", x=-0.16, y=1.04)

    ns0 = inf["planck2018_bk18"]["n_s_mean"]
    sns = inf["planck2018_bk18"]["n_s_sigma"]
    r0 = inf["planck2018_bk18"]["r_best"]
    r95 = inf["planck2018_bk18"]["r_95_upper"]
    theta = np.linspace(0, 2 * math.pi, 300)
    ns_95 = ns0 + 2.0 * sns * np.cos(theta)
    r_95 = np.maximum(0.0, r0 + (r95 - r0) * np.sin(theta))
    ns_68 = ns0 + 1.0 * sns * np.cos(theta)
    r_68 = np.maximum(0.0, r0 + 0.010 * np.sin(theta))

    ax1.fill(ns_95, r_95, facecolor=C["sky"], alpha=0.25, edgecolor=C["blue"], lw=0.9, label="Planck 18 + BK18 (95% CL)")
    ax1.fill(ns_68, r_68, facecolor=C["blue"], alpha=0.35, edgecolor=C["blue"], lw=0.9, label="Planck 18 + BK18 (68% CL)")

    st_ns = [p["n_s"] for p in inf["starobinsky_reference_curve"]]
    st_r = [p["r"] for p in inf["starobinsky_reference_curve"]]
    ax1.plot(st_ns, st_r, color=C["slate"], ls="-", lw=1.0, zorder=3, label=r"$R^2$ / valley ($N_*=45..65$)")

    ax1.axhline(0.006, color=C["orange"], ls="--", lw=1.05, zorder=3, label="Simons Obs. (95% UL ~ 0.006)")
    ax1.axhspan(0.0, 0.002, facecolor=C["pale_amber"], alpha=0.45, zorder=1)
    ax1.axhline(0.002, color=C["purple"], ls=":", lw=1.15, zorder=3, label="LiteBIRD ($2\\sigma$ ~ 0.002)")

    c_val = inf["c1a_n1_covariant_valley"]
    h_br = inf["pure_higgs_inflation_breach"]
    ax1.plot(c_val["n_s"], c_val["r"], marker="*", ms=11.0, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.6, zorder=6, label="C1a-N1 singlet valley")
    ax1.plot(h_br["n_s"] + 0.0005, h_br["r"] - 0.0003, marker="X", ms=6.2, color=C["vermillion"], zorder=5, label=r"Pure Higgs (breaches $\Lambda_{\mathrm{sp}}$)")

    ax1.annotate(
        f"C1a-N1 valley\n$n_s={c_val['n_s']:.5f}$\n$r={c_val['r']:.5f}$\n$\\Lambda_{{\\mathrm{{uni}}}}>\\Lambda_{{\\mathrm{{sp}}}}$",
        xy=(c_val["n_s"], c_val["r"]),
        xytext=(0.9532, 0.0145),
        fontsize=5.5,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": C["green"], "lw": 0.65},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.8},
    )
    ax1.annotate(
        "Pure Higgs inflation:\n$\\Lambda_{\\mathrm{uni}}=0.0056\\Lambda_{\\mathrm{sp}}$ (FAIL)",
        xy=(h_br["n_s"] + 0.0005, h_br["r"] - 0.0003),
        xytext=(0.9675, 0.0105),
        fontsize=5.3,
        color=C["vermillion"],
        bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": "#E0B4A4", "lw": 0.5, "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": C["vermillion"], "lw": 0.65},
    )

    ax1.set_xlim(0.952, 0.9795)
    ax1.set_ylim(0.0, 0.044)
    ax1.set_xlabel(r"Scalar spectral index $n_s$")
    ax1.set_ylabel(r"Tensor-to-scalar ratio $r_{0.05}$")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=5.2, handletextpad=0.3)

    # ---- Panel b: Planck + BBN N_eff & eta_B + SO reach + C1a-N1 leptogenesis ----
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, "b", x=-0.16, y=1.04)

    pb = dr["planck2018_bbn"]
    so = dr["simons_observatory_neff"]
    lep = dr["c1a_n1_leptogenesis"]

    ax2.axhspan(pb["eta_B_obs"] * 1e10 - 2 * pb["eta_B_sigma"] * 1e10, pb["eta_B_obs"] * 1e10 + 2 * pb["eta_B_sigma"] * 1e10, facecolor=C["pale_blue"], alpha=0.65, zorder=0, label=r"Planck+BBN $\eta_B$ ($\pm2\sigma$)")
    ax2.axhspan(pb["eta_B_obs"] * 1e10 - pb["eta_B_sigma"] * 1e10, pb["eta_B_obs"] * 1e10 + pb["eta_B_sigma"] * 1e10, facecolor=C["sky"], alpha=0.45, zorder=1)
    ax2.axvline(pb["Delta_N_eff_95_upper"], color=C["vermillion"], ls="-", lw=1.05, zorder=2, label="Planck 95% UL (0.285)")
    ax2.axvspan(pb["Delta_N_eff_95_upper"], 0.36, facecolor=C["pale_red"], alpha=0.45, zorder=0)

    ax2.axvline(so["sigma_N_eff_goal"], color=C["orange"], ls="--", lw=1.0, zorder=2, label=r"SO $1\sigma$ goal (0.05)")
    ax2.axvline(2 * so["sigma_N_eff_goal"], color=C["orange"], ls=":", lw=0.95, zorder=2, label=r"SO $2\sigma$ (0.10)")

    y_eta = lep["eta_B"] * 1e10
    ax2.hlines(y_eta, lep["Delta_N_eff_1gen_frag"], lep["Delta_N_eff_3gen_full_FD"], color=C["green"], lw=3.8, zorder=5, label=r"C1a-N1 $\Delta N_{\mathrm{eff}}$ (1-3 gen)")
    ax2.plot([lep["Delta_N_eff_1gen_frag"], lep["Delta_N_eff_3gen_full_FD"]], [y_eta, y_eta], marker="D", ms=5.5, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.5, ls="none", zorder=6)

    ax2.annotate(
        f"4-way $\\eta_B=6.120\\times10^{{-10}}$\n(spread $2.6\\times10^{{-14}}$)\n$T_{{\\mathrm{{frag}}}}=6.13\\times10^8 > M_{{\\Phi_1}}$\n$\\Delta N_{{\\mathrm{{eff}}}}=0.046..0.139$",
        xy=(0.095, y_eta),
        xytext=(0.015, 6.26),
        fontsize=5.5,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": C["green"], "lw": 0.65},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.8},
    )

    ax2.set_xlim(-0.02, 0.34)
    ax2.set_ylim(5.90, 6.42)
    ax2.set_xlabel(r"Dark radiation $\Delta N_{\mathrm{eff}} = N_{\mathrm{eff}} - 3.044$")
    ax2.set_ylabel(r"Baryon-to-photon ratio $\eta_B \times 10^{10}$")
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=5.2, handletextpad=0.3)

    # ---- Panel c: DESI DR2 + Planck (w0, wa) & Dark-Energy Quarantine ----
    ax3 = fig.add_subplot(gs[2])
    panel_label(ax3, "c", x=-0.16, y=1.04)

    ax3.axvline(-1.0, color=C["grey"], ls=":", lw=0.85, zorder=1)
    ax3.axhline(0.0, color=C["grey"], ls=":", lw=0.85, zorder=1)
    ax3.plot(-1.0, 0.0, marker="+", ms=8.5, mew=1.6, color=C["dark"], zorder=4, label=r"Flat $\Lambda$CDM ($w_0=-1, w_a=0$)")

    desi_styles = [
        ("DESI DR2 + CMB", "s", C["slate"]),
        ("DESI DR2 + CMB + Pantheon+", "o", C["blue"]),
        ("DESI DR2 + CMB + Union3", "^", C["purple"]),
        ("DESI DR2 + CMB + DESY5", "D", C["vermillion"]),
    ]
    for row, (lbl, mk, col) in zip(de["desi_dr2_w0wa"], desi_styles):
        ax3.errorbar(
            row["w0"],
            row["wa"],
            xerr=row["w0_err"],
            yerr=[[row["wa_err_minus"]], [row["wa_err_plus"]]],
            fmt=mk,
            ms=5.2,
            color=col,
            elinewidth=1.0,
            capsize=2.2,
            zorder=5,
            label=f"{lbl.replace('DESI DR2 + ', '')} ({row['sigma_vs_LCDM']:.1f}$\\sigma$)",
        )

    q = de["wave49_quarantine"]
    ax3.text(
        0.50,
        0.04,
        "QUARANTINED OPEN FRONTIER (Wave 49)\n"
        f"UV supertrace Str($M^0$) = {q['supertrace_M0']} ($n_B={q['UV_bosonic_dof']}, n_F={q['UV_fermionic_dof']}$)\n"
        f"Radiative leak +{q['w1_leak_log10']:.1f} dex vs $\\rho_\\Lambda^{{1/4}}=2.25$ meV\n"
        "W1 Unimodular & W2 CKN: OBSTRUCTED\n"
        "W4 Sequestering: graviton-loop & eternal-inf walls",
        transform=ax3.transAxes,
        ha="center",
        va="bottom",
        fontsize=5.35,
        color="#7A1F00",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.28", "facecolor": C["pale_red"], "edgecolor": C["vermillion"], "lw": 0.9, "alpha": 0.95},
    )

    ax3.set_xlim(-1.12, -0.15)
    ax3.set_ylim(-3.55, 0.35)
    ax3.set_xlabel(r"Dark-energy equation of state $w_0$ (DESI DR2)")
    ax3.set_ylabel(r"Evolution slope $w_a$")
    ax3.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=5.2, handletextpad=0.3)

    audit = save_triplet(fig, FIGURES, "fig05_cosmic_cmb_baryons_de_quarantine")
    caption = (
        "Early-universe inflation, thermal Dirac leptogenesis dark radiation, and dark-energy quarantine. "
        "Panel a compares published Planck 2018 + BICEP/Keck BK18 68% and 95% confidence regions (n_s = 0.9649 +/- 0.0042, r_0.05 < 0.036 at 95% CL) and projected Simons Observatory (95% UL ~ 0.006) and LiteBIRD (sigma(r) < 0.001) sensitivities against the archived C1a-N1 covariant two-field singlet valley (n_s = 0.964896, r = 0.003567, Lambda_uni,vac = 7.10e16 GeV > Lambda_sp; green star) and pure Higgs inflation (red cross, breaching Lambda_sp at 0.0056 Lambda_sp). "
        "Panel b maps Planck 2018 + BBN baryon-to-photon ratio eta_B = (6.12 +/- 0.04)e-10 and dark-radiation 95% upper bound (Delta N_eff < 0.285) with projected Simons Observatory sigma(N_eff) = 0.05 reach against C1a-N1 four-way converged off-shell Dirac leptogenesis (eta_B = 6.120e-10, spread 2.62e-14, T_frag = 6.128e8 GeV > M_Phi1, Delta N_eff = 0.0460 to 0.1385). "
        "Panel c displays DESI DR2 + CMB (and Pantheon+, Union3, DESY5 supernova combinations; Table V 68% intervals) dark-energy equation-of-state measurements relative to flat LambdaCDM (w_0 = -1, w_a = 0), framed beside the quarantined Wave 49 radiative vacuum-energy obstruction (Str(M^0) = -129, +92.9 dex leak, W1/W2 obstructed, W4 structural walls)."
    )
    return audit, caption


# =============================================================================
# FIGURE 6: QUANTUM HORIZON AREA LADDER -> LIGO/EHT + PAGE INVARIANTS
# =============================================================================
def build_fig06() -> tuple[dict, str]:
    d6 = load_json("06_horizons_and_page_invariants.json")
    qr = d6["quantum_area_rungs"]
    bhs = d6["astrophysical_black_holes"]
    pg = d6["page_curve_b4b"]

    fig = plt.figure(figsize=(11.0, 4.95))
    outer = gridspec.GridSpec(1, 2, width_ratios=[1.16, 1.0], wspace=0.28)

    # ---- Panel a: 94-decade BH horizon area ladder (A_min -> LIGO -> EHT) + O(A^-2) inset ----
    ax1 = fig.add_subplot(outer[0])
    panel_label(ax1, "a", x=-0.12, y=1.03)

    m_line = np.geomspace(1.0e-38, 1.0e11, 200)
    m_sun_over_mpl = 1476.625038050 / 1.616255e-35
    a_schw = 16.0 * math.pi * ((m_line * m_sun_over_mpl) ** 2)
    a_extr = 8.0 * math.pi * ((m_line * m_sun_over_mpl) ** 2)
    ax1.fill_between(m_line, a_extr, a_schw, facecolor=C["pale_blue"], alpha=0.55, zorder=1, label="Exact Kerr horizon band (0 <= a <= 1)")
    ax1.plot(m_line, a_schw, color=C["blue"], ls="-", lw=0.95, alpha=0.85, zorder=2)

    q_m = np.array([r["M_Msun_schwarzschild_equiv"] for r in qr])
    q_a = np.array([r["A_ellP2"] for r in qr])
    ax1.plot(q_m, q_a, marker="o", ms=3.8, ls="none", color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.35, zorder=5, label=r"Archived quantum rungs ($A=2^{10}..2^{24}$)")
    ax1.plot(d6["A_min_W411_M_Msun_equiv"], d6["A_min_W411_ellP2"], marker="*", ms=10.0, color=C["green"], markeredgecolor=C["dark"], markeredgewidth=0.6, zorder=6, label=r"$A_{\min}(W=411) = 1.177\times10^6\ \ell_P^2$")

    # Place all 4 astrophysical BH labels cleanly to the RIGHT of the inset (inset sits in x < 10^-13)
    bh_styles = [
        ("LIGO GW150914 remnant", "s", C["vermillion"], (1.0e3, 1.0e64), "left"),
        ("LIGO GW190521 remnant", "D", C["vermillion"], (1.0e-9, 1.0e81), "left"),
        ("EHT Sgr A*", "^", C["dark"], (1.0e-9, 1.0e91), "left"),
        ("EHT M87*", "P", C["orange"], (1.0e-9, 1.0e100), "left"),
    ]
    for b, (nm, mk, col, (tx, ty), ha) in zip(bhs, bh_styles):
        ax1.errorbar(
            b["M_Msun"],
            b["A_ellP2"],
            xerr=[[b["M_err_minus_Msun"]], [b["M_err_plus_Msun"]]],
            yerr=[[b["A_err_minus_ellP2"]], [b["A_err_plus_ellP2"]]],
            fmt=mk,
            ms=6.0,
            color=col,
            markeredgecolor="white" if col != C["orange"] else C["dark"],
            markeredgewidth=0.45,
            elinewidth=1.0,
            capsize=2.0,
            zorder=7,
            label=nm,
        )
        short = nm.replace(" remnant", "")
        ax1.annotate(
            f"{short}\n$A={b['A_ellP2']:.2e}\\ \\ell_P^2$",
            xy=(b["M_Msun"], b["A_ellP2"]),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            fontsize=5.4,
            color=col if col != C["orange"] else "#8A5600",
            fontweight="bold",
            bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.65},
        )

    ax1.annotate(
        r"$A_{\min}(411)=1.18\times10^6\ \ell_P^2$" + "\n(91 decades to M87*)",
        xy=(d6["A_min_W411_M_Msun_equiv"], d6["A_min_W411_ellP2"]),
        xytext=(1.0e-23, 1.0e15),
        fontsize=5.7,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": C["green"], "lw": 0.65},
        arrowprops={"arrowstyle": "->", "color": C["green"], "lw": 0.75},
    )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.0e-38, 1.0e13)
    ax1.set_ylim(1.0e2, 1.0e105)
    ax1.set_xlabel(r"Black-hole mass $M / M_{\mathrm{sun}}$")
    ax1.set_ylabel(r"Horizon area $A / \ell_P^2$")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=5.1, handletextpad=0.3)

    # Compact upper-left inset cleanly clear of all astrophysical BH labels
    ax_in = ax1.inset_axes([0.10, 0.56, 0.36, 0.36])
    a_rungs = np.array([r["A_ellP2"] for r in qr], dtype=float)
    comm = np.array([r["comm_defect"] for r in qr], dtype=float)
    ref_a2 = comm[0] * (a_rungs[0] / a_rungs) ** 2
    ax_in.plot(a_rungs, ref_a2, color=C["grey"], ls="--", lw=0.9, label=r"$O(A^{-2})$ slope")
    ax_in.plot(a_rungs, comm, marker="o", ms=2.4, lw=1.1, color=C["green"], label="Comm. defect")
    ax_in.axvline(d6["A_min_W411_ellP2"], color=C["blue"], ls=":", lw=0.85)
    ax_in.set_xscale("log")
    ax_in.set_yscale("log")
    ax_in.set_xlabel(r"$A / \ell_P^2$ ($2^{10}..2^{24}$)", fontsize=5.6, labelpad=1.5)
    ax_in.set_ylabel("Lorentz defect", fontsize=5.6, labelpad=1.5)
    ax_in.tick_params(labelsize=5.3, length=2.0)
    ax_in.legend(loc="upper right", frameon=False, fontsize=5.0)

    # ---- Panel b: Basis-invariant Page-curve ablation trajectories (PR #107, 512 rotations) ----
    inner_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[1.15, 1.05], hspace=0.14)
    ax2_top = fig.add_subplot(inner_b[0])
    ax2_bot = fig.add_subplot(inner_b[1], sharex=ax2_top)
    panel_label(ax2_top, "b", x=-0.14, y=1.06)

    cfg_styles = [
        (C["blue"], "-", "o"),
        (C["green"], "--", "s"),
        (C["orange"], "-.", "^"),
        (C["purple"], ":", "D"),
    ]
    for cfg, (col, ls, mk) in zip(pg["configs"], cfg_styles):
        steps = np.array(cfg["steps"], dtype=float)
        td = np.array(cfg["trace_distance"], dtype=float)
        mi = np.abs(np.array(cfg["mutual_info_delta"], dtype=float))
        r2 = np.abs(np.array(cfg["renyi2_delta"], dtype=float))
        ax2_top.plot(steps, td, color=col, ls=ls, lw=1.45, marker=mk, ms=4.0, label=cfg["label"])
        ax2_bot.plot(steps, mi, color=col, ls="-", lw=1.25, marker=mk, ms=3.4, alpha=0.92)
        ax2_bot.plot(steps, r2, color=col, ls="--", lw=1.0, alpha=0.72)

    ax2_top.set_ylabel(r"Trace distance $||\rho_R^{\mathrm{full}} - \rho_R^{\mathrm{abl}}||_1$")
    ax2_top.set_ylim(0.0, 2.20)
    ax2_top.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=5.5, ncol=2)
    ax2_top.text(
        0.03,
        0.93,
        f"512 unitary rotations (4 configs x 128)\n"
        f"Max spread = {pg['overall_max_spreads']['trace_distance']:.2e} < 1e-13\n"
        "(Raw step-7 flips sign [-0.034, +0.015])",
        transform=ax2_top.transAxes,
        ha="left",
        va="top",
        fontsize=5.5,
        fontweight="bold",
        color=C["dark"],
        bbox={"boxstyle": "round,pad=0.22", "facecolor": C["pale_green"], "edgecolor": C["green"], "lw": 0.65},
    )
    plt.setp(ax2_top.get_xticklabels(), visible=False)

    h_bot = [
        plt.Line2D([], [], color=C["dark"], ls="-", lw=1.3, label=r"$|\Delta I(R:E)|$ mutual info (solid)"),
        plt.Line2D([], [], color=C["dark"], ls="--", lw=1.0, label=r"$|\Delta S_2(\rho_R)|$ Renyi-2 (dashed)"),
    ]
    ax2_bot.legend(handles=h_bot, loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=5.4)
    ax2_bot.text(
        0.025,
        0.94,
        f"Spread: MI <= {pg['overall_max_spreads']['mutual_info']:.2e}\nS2 <= {pg['overall_max_spreads']['renyi2']:.2e}",
        transform=ax2_bot.transAxes,
        ha="left",
        va="top",
        fontsize=5.25,
        color=C["slate"],
        bbox={"boxstyle": "round,pad=0.16", "facecolor": "white", "edgecolor": "#DDDDDD", "lw": 0.45, "alpha": 0.94},
    )
    ax2_bot.set_xlim(0.75, 8.25)
    ax2_bot.set_xticks(range(1, 9))
    ax2_bot.set_ylim(-0.006, 0.192)
    ax2_bot.set_xlabel("Evaporation step $n$")
    ax2_bot.set_ylabel(r"$|\Delta I(R:E)|$ & $|\Delta S_2|$")

    audit = save_triplet(fig, FIGURES, "fig06_quantum_to_eht_ligo_horizons")
    caption = (
        "Black-hole horizons across 94 orders of magnitude in area and basis-invariant Page-curve recovery. "
        "Panel a bridges the archived quantum horizon area ladder (A = 2^10 to 2^24 ell_P^2, green circles; recalibrated species floor A_min(411) = 1.177e6 ell_P^2, green star; inset demonstrating exact O(A^-2) Lorentz commutator defect decay from 6.63e-5 to 2.51e-13) along the exact Kerr horizon area band (0 <= a <= 1) up to published LIGO-Virgo remnant horizon areas for GW150914 (M_f = 62 +/- 4 M_sun, a_f = 0.67 +0.05/-0.07; A = 1.41e81 ell_P^2) and GW190521 (M_f = 142 +28/-16 M_sun, a_f = 0.72 +0.09/-0.12; A = 7.17e81 ell_P^2) and Event Horizon Telescope horizon areas for Sgr A* (M = 4.0 +1.1/-0.6 x 10^6 M_sun; A = 6.26e90 ell_P^2) and M87* (M = (6.5 +/- 0.73) x 10^9 M_sun; A = 1.65e97 ell_P^2), with error bars propagating mass and spin uncertainties. "
        "Panel b displays Wave 53 PR #107 basis-invariant Page-curve ablation observables across 512 random unitary rotations (4 configurations of W in {292, 411} and k in {4, k(A)} x 128 rotations): radiation trace distance ||rho_R^full - rho_R^abl||_1 (top) and mutual-information |Delta I(R:E)| and Renyi-2 |Delta S_2| ablation signals (bottom) exhibit unitary invariance to <= 6.68e-14 (< 1e-13 gate), eliminating the coordinate-basis sign flips ([-0.034, +0.015]) seen in raw step-7 components."
    )
    return audit, caption


def verify_outputs() -> dict:
    """Audit all 6 generated figures: fonts, DPI, SVG/PDF/PNG presence, and zero banned tokens in pdftotext."""
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
    records = {}
    for stem in DESIGN["figure_stems"]:
        pdf_p = FIGURES / f"{stem}.pdf"
        svg_p = FIGURES / f"{stem}.svg"
        png_p = FIGURES / f"{stem}.png"
        for p in (pdf_p, svg_p, png_p):
            if not p.is_file() or p.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty figure artifact: {p.name}")

        fonts = audit_pdf_fonts(pdf_p)
        txt = subprocess.check_output(["pdftotext", str(pdf_p), "-"]).lower()
        for tok in forbidden:
            if tok in txt:
                raise ValueError(f"Forbidden token {tok!r} detected in pdftotext({pdf_p.name})")
        svg_raw = svg_p.read_bytes().lower()
        for tok in forbidden:
            if tok in svg_raw:
                raise ValueError(f"Forbidden token {tok!r} detected in {svg_p.name}")

        with Image.open(png_p) as im:
            dpi_x, dpi_y = im.info.get("dpi", (0, 0))
            width_px, height_px = im.size
        if round(dpi_x) < DESIGN["png_min_dpi"] or round(dpi_y) < DESIGN["png_min_dpi"]:
            raise ValueError(f"PNG DPI below 300 in {png_p.name}: {(dpi_x, dpi_y)}")

        records[stem] = {
            "pdf_fonts": fonts,
            "png_dpi": [round(dpi_x, 1), round(dpi_y, 1)],
            "png_px": [width_px, height_px],
            "pdf_sha256": sha256(pdf_p.read_bytes()).hexdigest(),
            "svg_sha256": sha256(svg_p.read_bytes()).hexdigest(),
            "png_sha256": sha256(png_p.read_bytes()).hexdigest(),
            "pdftotext_clean": True,
            "svg_clean": True,
        }
    return records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify existing figures without regenerating")
    args = parser.parse_args()

    if args.check:
        records = verify_outputs()
        captions = json.loads((FIGURES / "figure_captions.json").read_text(encoding="utf-8"))
        for stem in DESIGN["figure_stems"]:
            if stem not in captions or len(captions[stem]) < 120:
                raise ValueError(f"Missing or truncated caption for {stem}")
        print(f"Figure audit PASSED: {len(records)}/6 figures verified (Arial/Helvetica-only, 300 dpi, clean pdftotext/SVG).")
        return

    apply_style()
    builders = [
        ("fig01_60_decades_grand_panorama", build_fig01),
        ("fig02_microscopic_gluons_to_unification", build_fig02),
        ("fig03_qg_landscape_rival_kills", build_fig03),
        ("fig04_underground_dark_matter_neutrinos", build_fig04),
        ("fig05_cosmic_cmb_baryons_de_quarantine", build_fig05),
        ("fig06_quantum_to_eht_ligo_horizons", build_fig06),
    ]
    captions = {}
    for stem, fn in builders:
        _, cap = fn()
        captions[stem] = cap

    (FIGURES / "figure_captions.json").write_text(
        json.dumps(captions, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    records = verify_outputs()
    audit_payload = {
        "schema": 1,
        "track": DESIGN["track"],
        "all_arial_or_helvetica": True,
        "all_300_dpi": True,
        "all_zero_banned_tokens": True,
        "figures": records,
    }
    (FIGURES / "figure_audit.json").write_text(
        json.dumps(audit_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Generated and audited 6 landmark vector figures into {FIGURES.name}/.")


if __name__ == "__main__":
    main()
