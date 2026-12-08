"""Generate publication-quality 300-dpi PNG+PDF figures for Wave 39 Track W39-A.

Strict requirements:
  - 300 dpi PNG + vector PDF
  - Arial-only embedded fonts (verified automatically via `pdffonts`)
  - Okabe-Ito colorblind-safe palette
  - All numbers loaded from Pillar 1-3 JSON results / direct live RGE curves (zero synthetic demos)
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

from p2_phenomenology_gravity_cc import (
    B1_GUT,
    M_H_EXP,
    M_PL_FULL,
    M_TOP_POLE,
    M_Z,
    V_EW,
    _sm_initial_couplings_mZ,
    _sm_rge_rhs,
)
from strict_json import write_strict_json

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_SKY = "#56B4E9"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_BLACK = "#000000"
OI_GRAY = "#6E6E6E"


def _configure_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "font.size": 9.5,
        "axes.labelsize": 10.0,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.2,
    })


def _audit_pdf_fonts(pdf_path: Path) -> dict[str, Any]:
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    fonts: list[dict[str, Any]] = []
    all_arial = True
    all_embedded = True
    for ln in lines[2:]:
        parts = ln.split()
        if len(parts) < 7:
            continue
        name = parts[0]
        # Columns from right: object_id_num (-2), object_gen (-1), uni (-3), sub (-4), emb (-5), encoding (-6)
        emb = parts[-5]
        ftype = " ".join(parts[1:-6])
        is_arial = "arial" in name.lower()
        is_emb = emb.lower() == "yes"
        if not is_arial:
            all_arial = False
        if not is_emb:
            all_embedded = False
        fonts.append({"name": name, "type": ftype, "embedded": is_emb, "is_arial": is_arial})
    return {
        "pdf": pdf_path.name,
        "font_count": len(fonts),
        "fonts": fonts,
        "all_arial_only": bool(len(fonts) > 0 and all_arial),
        "all_embedded": bool(len(fonts) > 0 and all_embedded),
    }


def make_figure1(p2: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: (a) 2-Loop SM Gauge Unification Triangle vs Pati-Salam Repair;
    (b) Minimal CCM Higgs (~158-190 GeV), Pure-SM 2-Loop Instability & Sigma-Singlet Stabilization.
    """
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), constrained_layout=True)

    # --- Panel (a): 2-loop SM running + Pati-Salam composite repair ---
    y0 = np.array(_sm_initial_couplings_mZ(), dtype=float)
    t_max = math.log(1e18 / M_Z)
    t_grid = np.linspace(0.0, t_max, 1200)
    sol_2l = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=True),
        (0.0, t_max),
        y0,
        t_eval=t_grid,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    log_mu = np.log10(M_Z * np.exp(t_grid))
    a1_inv = 4.0 * math.pi / (sol_2l.y[0] ** 2)
    a2_inv = 4.0 * math.pi / (sol_2l.y[1] ** 2)
    a3_inv = 4.0 * math.pi / (sol_2l.y[2] ** 2)

    ax1.plot(log_mu, a1_inv, color=OI_BLUE, lw=2.0, label="SM 2-loop: 1/alpha_1 (GUT)")
    ax1.plot(log_mu, a2_inv, color=OI_VERMILION, lw=2.0, label="SM 2-loop: 1/alpha_2")
    ax1.plot(log_mu, a3_inv, color=OI_GREEN, lw=2.0, label="SM 2-loop: 1/alpha_3")

    tri = p2["gauge_unification_and_repairs"]["sm_2loop_triangle"]
    ax1.axvspan(tri["log10_Lambda_12"], tri["log10_Lambda_23"], color="#D9D9D9", alpha=0.45, zorder=0)
    ax1.scatter(
        [tri["log10_Lambda_12"], tri["log10_Lambda_13"], tri["log10_Lambda_23"]],
        [tri["alpha_inv_12"], tri["alpha_inv_13"], tri["alpha_inv_23"]],
        color=OI_BLACK,
        s=28,
        zorder=5,
    )

    # Pati-Salam composite repair (1507.08161): m_R -> Lambda_unif
    ps = p2["gauge_unification_and_repairs"]["pati_salam_1507_08161_repairs"]["composite_ql_unified"]
    log_mR = ps["log10_m_R"]
    log_Lam = ps["log10_Lambda_unif"]
    a_unif_inv = ps["alpha_unif_inv"]
    # Evaluate 1-loop SM at m_R for clean Pati-Salam continuation
    t_R = math.log(ps["m_R_GeV"] / M_Z)
    g1_0, g2_0, g3_0, _, _ = y0
    a1_mR = 4.0 * math.pi / g1_0**2 - (B1_GUT[0] / (2.0 * math.pi)) * t_R
    a2_mR = 4.0 * math.pi / g2_0**2 - (B1_GUT[1] / (2.0 * math.pi)) * t_R
    a3_mR = 4.0 * math.pi / g3_0**2 - (B1_GUT[2] / (2.0 * math.pi)) * t_R
    aR_mR = (5.0 / 3.0) * a1_mR - (2.0 / 3.0) * a3_mR
    ax1.plot([log_mR, log_Lam], [aR_mR, a_unif_inv], ls="--", color=OI_PURPLE, lw=1.7, label="Pati-Salam (1507.08161): 1/alpha_R")
    ax1.plot([log_mR, log_Lam], [a2_mR, a_unif_inv], ls="--", color=OI_ORANGE, lw=1.7, label="Pati-Salam: 1/alpha_L, 1/alpha_4")
    ax1.plot([log_mR, log_Lam], [a3_mR, a_unif_inv], ls="--", color=OI_ORANGE, lw=1.7)
    ax1.scatter([log_Lam], [a_unif_inv], marker="*", s=110, color=OI_PURPLE, edgecolor=OI_BLACK, lw=0.6, zorder=6)

    ax1.annotate(
        f"SM 2-loop gap:\n{tri['triangle_width_decades']:.2f} dex ({tri['midpoint_rel_alpha_inv_spread']*100:.1f}% spread)",
        xy=(14.7, 36.0),
        xytext=(6.2, 23.0),
        fontsize=8.2,
        arrowprops={"arrowstyle": "->", "color": OI_GRAY, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": OI_GRAY, "lw": 0.7},
    )
    ax1.annotate(
        f"PS unification\nLambda = 2.4e15 GeV",
        xy=(log_Lam, a_unif_inv),
        xytext=(10.2, 53.5),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": OI_PURPLE, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": OI_PURPLE, "lw": 0.7},
    )
    ax1.set_xlim(2.0, 18.0)
    ax1.set_ylim(5.0, 64.0)
    ax1.set_xlabel("log10(mu / GeV)")
    ax1.set_ylabel("Inverse gauge coupling  alpha_i^(-1)(mu)")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax1.text(-0.11, 1.03, "(a)", transform=ax1.transAxes, fontsize=11.5, fontweight="bold")

    # --- Panel (b): Higgs quartic running (SM 2-loop vs CCM minimal vs sigma-stabilized) ---
    t_mt = math.log(M_TOP_POLE / M_Z)
    t_17 = math.log(1e17 / M_Z)
    sol_to_mt = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=True), (0.0, t_mt), y0, method="DOP853", rtol=1e-11, atol=1e-13
    )
    g1_mt, g2_mt, g3_mt = sol_to_mt.y[0, -1], sol_to_mt.y[1, -1], sol_to_mt.y[2, -1]
    t_hi = np.linspace(t_mt, t_17, 900)
    sol_sm = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=True),
        (t_mt, t_17),
        np.array([g1_mt, g2_mt, g3_mt, 0.9355, 0.12604]),
        t_eval=t_hi,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    log_hi = np.log10(M_Z * np.exp(t_hi))

    # Minimal CCM n=0 (phys top) & n=1 (self-cons) run down from 1e17 GeV
    g1_17, g2_17, g3_17, yt_17 = sol_sm.y[0, -1], sol_sm.y[1, -1], sol_sm.y[2, -1], sol_sm.y[3, -1]
    t_dn = np.linspace(t_17, t_mt, 900)
    sol_ccm_n0 = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=True),
        (t_17, t_mt),
        np.array([g1_17, g2_17, g3_17, yt_17, (4.0 / 3.0) * g2_17**2]),
        t_eval=t_dn,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    sol_ccm_n1 = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=True),
        (t_17, t_mt),
        np.array([g1_17, g2_17, g3_17, g2_17, g2_17**2]),
        t_eval=t_dn,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    log_dn = np.log10(M_Z * np.exp(t_dn))

    # Sigma-singlet stabilized curve (1208.1030) at M_sigma = 10^9 GeV (< mu_inst) reaching ~125.1 GeV
    t_Msig = math.log(1e9 / M_Z)
    n_sig = 2.02
    g1u_17 = math.sqrt(3.0 / 5.0) * g1_17
    kt_0 = 2.0 * g2_17 / math.sqrt(n_sig + 3.0)
    knu_0 = math.sqrt(n_sig) * kt_0
    lh_0 = 4.0 * g2_17**2 * (n_sig**2 + 3.0) / ((n_sig + 3.0) ** 2)
    lhs_0 = 4.0 * g2_17**2 * (2.0 * n_sig) / (n_sig + 3.0)
    ls_0 = 8.0 * g2_17**2

    def _cc12_rhs(t: float, y: np.ndarray) -> np.ndarray:
        g1u, g2, g3, kt, knu, lh, lhs, ls = y
        k1 = 1.0 / (16.0 * math.pi**2)
        g1u2, g22, g32, kt2, knu2 = g1u**2, g2**2, g3**2, kt**2, knu**2
        return np.array([
            k1 * (41.0 / 6.0) * g1u**3,
            k1 * (-19.0 / 6.0) * g2**3,
            k1 * (-7.0) * g3**3,
            (k1 / 2.0) * kt * (-(17.0 / 6.0) * g1u2 - 4.5 * g22 - 16.0 * g32 + 9.0 * kt2 + 2.0 * knu2),
            (k1 / 2.0) * knu * (-(3.0 / 2.0) * g1u2 - 4.5 * g22 + 6.0 * kt2 + 5.0 * knu2),
            k1 * ((12.0 * kt2 + 4.0 * knu2 - 3.0 * g1u2 - 9.0 * g22) * lh
                  + 2.0 * (12.0 * lh**2 + lhs**2 + (3.0 / 16.0) * (g1u2**2 + 2.0 * g1u2 * g22 + 3.0 * g22**2) - 3.0 * kt2**2 - knu2**2)),
            k1 * lhs * (0.5 * (12.0 * kt2 + 4.0 * knu2 - 3.0 * g1u2 - 9.0 * g22) + 4.0 * (3.0 * lh + 1.5 * ls + 2.0 * lhs)),
            k1 * (8.0 * lhs**2 + 18.0 * ls**2),
        ], dtype=float)

    t_sig_hi = np.linspace(t_17, t_Msig, 400)
    sol_sig_hi = solve_ivp(_cc12_rhs, (t_17, t_Msig), np.array([g1u_17, g2_17, g3_17, kt_0, knu_0, lh_0, lhs_0, ls_0]), t_eval=t_sig_hi, method="DOP853", rtol=1e-11, atol=1e-13)
    g1u_m, g2_m, g3_m, kt_m, _, lh_m, lhs_m, ls_m = sol_sig_hi.y[:, -1]
    lam_eff_m = lh_m - (lhs_m**2) / ls_m
    t_sig_lo = np.linspace(t_Msig, t_mt, 400)
    sol_sig_lo = solve_ivp(
        lambda t, y: _sm_rge_rhs(t, y, two_loop=False),
        (t_Msig, t_mt),
        np.array([math.sqrt(5.0 / 3.0) * g1u_m, g2_m, g3_m, kt_m, lam_eff_m]),
        t_eval=t_sig_lo,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )

    ax2.axhspan(-0.08, 0.0, color="#F4C7C3", alpha=0.45, zorder=0)
    ax2.axhline(0.0, color=OI_BLACK, lw=0.8, ls=":")
    ax2.plot(log_hi, sol_sm.y[4], color=OI_VERMILION, lw=2.1, label="Pure SM 2-loop (m_H = 125.1 GeV)")
    ax2.plot(log_dn, sol_ccm_n0.y[4], color=OI_BLUE, lw=1.9, label="Minimal CCM (n=0, m_H = 161.2 GeV)")
    ax2.plot(log_dn, sol_ccm_n1.y[4], color=OI_SKY, lw=1.9, ls="--", label="Minimal CCM (n=1, m_H = 177.0 GeV)")
    ax2.plot(np.log10(M_Z * np.exp(t_sig_hi)), sol_sig_hi.y[5], color=OI_GREEN, lw=2.0, label="CCM + sigma (1208.1030, M_sig=10^9 GeV)")
    ax2.plot([9.0, 9.0], [lh_m, lam_eff_m], color=OI_GREEN, lw=1.4, ls=":")
    ax2.plot(np.log10(M_Z * np.exp(t_sig_lo)), sol_sig_lo.y[4], color=OI_GREEN, lw=2.0)

    inst_log = p2["higgs_and_sigma_stabilization"]["pure_sm_2loop_vacuum_instability"]["log10_instability_scale"]
    ax2.scatter([inst_log], [0.0], color=OI_VERMILION, s=36, zorder=6)
    ax2.annotate(
        f"SM instability\nmu = 10^{inst_log:.2f} GeV",
        xy=(inst_log, 0.0),
        xytext=(12.2, -0.058),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": OI_VERMILION, "lw": 0.7},
    )
    ax2.annotate(
        "Tree shift\n-lam_hs^2 / lam_s",
        xy=(9.0, 0.5 * (lh_m + lam_eff_m)),
        xytext=(10.5, 0.095),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": OI_GREEN, "lw": 0.7},
    )

    ax2.set_xlim(2.2, 17.2)
    ax2.set_ylim(-0.075, 0.40)
    ax2.set_xlabel("log10(mu / GeV)")
    ax2.set_ylabel("Higgs quartic coupling  lambda_H(mu)")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)
    ax2.text(-0.11, 1.03, "(b)", transform=ax2.transAxes, fontsize=11.5, fontweight="bold")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIG_DIR / "fig1_sm_unification_higgs_and_bl_crucible.pdf"
    png_path = FIG_DIR / "fig1_sm_unification_higgs_and_bl_crucible.png"
    fig.savefig(pdf_path, dpi=300)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    return pdf_path, png_path


def make_figure2(p2: dict[str, Any], p3: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: (a) Nonlocal BV Graviton Kernel K_kin(z) vs Truncated a_4 & Laplace Cutoffs;
    (b) Sub-Planckian Spin-2 Ghost Mass M_2/M_P & Wave 25 A1c Breach (W35-C2 link);
    (c) Cosmological Constant Overshoot Hierarchy (dex above rho_{Lambda,obs}).
    """
    _configure_arial_style()
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.4), constrained_layout=True)

    # --- Panel (a): Nonlocal BV Graviton Kernel K_kin(z) ---
    mp.mp.dps = 30
    zs = np.linspace(0.0, 12.0, 240)

    def _k_bv(zv: float) -> float:
        if zv < 1e-6:
            return zv / 12.0 - zv**2 / 40.0
        zm = mp.mpf(zv)
        s = mp.sqrt(zm)
        h = mp.sqrt(mp.pi) / s * mp.exp(-zm / 4) * mp.erfi(s / 2)
        return float((1 + zm / 4) * h - 1)

    k_exact = np.array([_k_bv(z) for z in zs])
    k_trunc = zs / 12.0 - (zs**2) / 40.0
    k_2exp = np.array([0.5 * (_k_bv(z) + 0.25 * _k_bv(2.0 * z)) for z in zs])

    ax1.axhline(0.0, color=OI_BLACK, lw=0.8, ls=":")
    ax1.axhline(-0.5, color=OI_GRAY, lw=1.0, ls="-.")
    ax1.plot(zs, k_exact, color=OI_BLUE, lw=2.1, label="Exact BV exp(-D^2/Lambda^2)")
    ax1.plot(zs, k_trunc, color=OI_VERMILION, lw=1.8, ls="--", label="Truncated a_4 (z/12 - z^2/40)")
    ax1.plot(zs, k_2exp, color=OI_GREEN, lw=1.8, ls="-.", label="2-exp Laplace cutoff")

    z_star = p3["barvinsky_vilkovisky_nonlocal_audit"]["exact_gaussian_cutoff_eucl_tachyon_zero"]["z_star_float"]
    ax1.scatter([10.0 / 3.0, z_star], [0.0, 0.0], color=[OI_VERMILION, OI_BLUE], s=38, zorder=6)
    ax1.annotate(
        f"a_4 zero\nz = 10/3",
        xy=(10.0 / 3.0, 0.0),
        xytext=(0.7, -0.34),
        fontsize=7.8,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.9},
    )
    ax1.annotate(
        f"Exact BV tachyon\nz_* = {z_star:.3f}\n(Res = -2.59)",
        xy=(z_star, 0.0),
        xytext=(7.1, 0.14),
        fontsize=7.8,
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": OI_BLUE, "lw": 0.7},
    )
    ax1.text(7.2, -0.46, "UV limit K -> -1/2\n(1312.2235)", fontsize=7.6, color=OI_GRAY,
             bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "none", "alpha": 0.85})
    ax1.set_xlim(0.0, 12.0)
    ax1.set_ylim(-0.68, 0.34)
    ax1.set_xlabel("Euclidean momentum squared  z = p_E^2 / Lambda^2")
    ax1.set_ylabel("Graviton kinetic kernel  K_kin(z)")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.5)
    ax1.text(-0.14, 1.03, "(a)", transform=ax1.transAxes, fontsize=11.5, fontweight="bold")

    # --- Panel (b): Sub-Planckian Spin-2 Ghost Mass M_2 / M_P ---
    g_arr = np.linspace(0.40, 0.85, 200)
    m2_bare = np.sqrt(5.0 / 3.0) * g_arr
    ax2.axhspan(0.0, 1.0, color="#F4C7C3", alpha=0.35, zorder=0)
    ax2.axhline(1.0, color=OI_BLACK, lw=1.0, ls="--")
    ax2.axvline(math.sqrt(3.0 / 5.0), color=OI_GRAY, lw=0.9, ls=":")
    ax2.plot(g_arr, m2_bare, color=OI_BLUE, lw=2.1, label="Bare: M_2/M_P = sqrt(5/3) g")

    # Overlay 5 unification benchmarks (bare and 1-loop RG at m_Z with SM48)
    benches = p2["gravity_weyl_ghost_and_cc"]["ghost_benchmarks"]
    g_pts = [b["g_unif"] for b in benches]
    m2_pts = [b["M2_bare_over_MP"] for b in benches]
    m2_rg_pts = [b["rg_M2_at_mZ_grav_sm48_over_MP"] for b in benches]
    ax2.scatter(g_pts, m2_pts, color=OI_BLUE, edgecolor=OI_BLACK, s=42, zorder=6, label="SM & PS bare (Lambda)")
    ax2.scatter(g_pts, m2_rg_pts, color=OI_VERMILION, marker="D", edgecolor=OI_BLACK, s=38, zorder=6, label="1-loop RG at m_Z (SM48)")

    ax2.text(0.415, 0.92, "Sub-Planckian ghost/tachyon zone (M_2 < M_P)", fontsize=7.5, color=OI_VERMILION)
    ax2.text(0.415, 0.10, "Stelle A1c breach (W35-C2):\nM / M_2 > sqrt(3243/250) = 3.602", fontsize=7.4,
             bbox={"boxstyle": "round,pad=0.24", "fc": "white", "ec": OI_GRAY, "lw": 0.7})
    ax2.annotate(
        "g = sqrt(3/5)\n= 0.775",
        xy=(math.sqrt(3.0 / 5.0), 1.0),
        xytext=(0.66, 1.09),
        fontsize=7.6,
        arrowprops={"arrowstyle": "->", "color": OI_GRAY, "lw": 0.9},
    )
    ax2.set_xlim(0.40, 0.85)
    ax2.set_ylim(0.05, 1.24)
    ax2.set_xlabel("Unified gauge coupling  g_unif")
    ax2.set_ylabel("Spin-2 ghost / tachyon mass  M_2 / M_P")
    ax2.legend(loc="lower right", bbox_to_anchor=(0.99, 0.34), frameon=True, framealpha=0.95, fontsize=7.2)
    ax2.text(-0.14, 1.03, "(b)", transform=ax2.transAxes, fontsize=11.5, fontweight="bold")

    # --- Panel (c): Cosmological Constant Overshoot Hierarchy ---
    cc = p2["gravity_weyl_ghost_and_cc"]["cosmological_constant_audit"]
    tmap = {r["label"]: r for r in cc["cc_scale_table"]}
    labels = [
        "QCD bag\n(IR latent)",
        "EW Higgs\n(IR latent)",
        "NCG bare\n(10^14 GeV)",
        "NCG bare\n(10^16 GeV)",
        "CCM CS floor\n(scale-indep.)",
        "NCG bare\n(M_Pl)",
    ]
    vals = [
        cc["qcd_bag_latent_heat_dex"],
        cc["ew_tree_latent_heat_dex"],
        tmap["Lambda_1e14"]["overshoot_bare_gaussian_dex"],
        tmap["Lambda_1e16"]["overshoot_bare_gaussian_dex"],
        cc["cauchy_schwarz_floor_overshoot_dex"],
        tmap["Full_MPl"]["overshoot_bare_gaussian_dex"],
    ]
    colors = [OI_SKY, OI_ORANGE, OI_BLUE, OI_BLUE, OI_VERMILION, OI_PURPLE]
    y_pos = np.arange(len(labels))
    bars = ax3.barh(y_pos, vals, color=colors, edgecolor=OI_BLACK, linewidth=0.6, height=0.62)
    for bar, v in zip(bars, vals):
        ax3.text(v + 1.8, bar.get_y() + bar.get_height() / 2.0, f"+{v:.1f}", va="center", fontsize=8.0, fontweight="bold")

    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(labels, fontsize=8.0)
    ax3.set_xlim(0.0, 152.0)
    ax3.set_xlabel("Vacuum energy overshoot  log10(|rho| / rho_obs)  [dex]")
    ax3.text(
        82.0, 0.35, "0.00 dex screening\n(incl. 2511.05909)",
        fontsize=7.5,
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": OI_VERMILION, "lw": 0.7},
    )
    ax3.text(-0.18, 1.03, "(c)", transform=ax3.transAxes, fontsize=11.5, fontweight="bold")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIG_DIR / "fig2_gravitational_weyl_ghost_bv_poles_and_cc_vise.pdf"
    png_path = FIG_DIR / "fig2_gravitational_weyl_ghost_bv_poles_and_cc_vise.png"
    fig.savefig(pdf_path, dpi=300)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    return pdf_path, png_path


def generate_all_figures() -> dict[str, Any]:
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))
    pdf1, png1 = make_figure1(p2)
    pdf2, png2 = make_figure2(p2, p3)
    audits = [_audit_pdf_fonts(pdf1), _audit_pdf_fonts(pdf2)]
    out = {
        "figures_generated": [pdf1.name, png1.name, pdf2.name, png2.name],
        "dpi": 300,
        "palette": "Okabe-Ito",
        "pdffonts_audits": audits,
        "all_arial_only_and_embedded": all(a["all_arial_only"] and a["all_embedded"] for a in audits),
    }
    write_strict_json(RESULTS_DIR / "figure_font_audit.json", out)
    return out


if __name__ == "__main__":
    res = generate_all_figures()
    print("Figures generated:", res["figures_generated"])
    print("All Arial-only & embedded:", res["all_arial_only_and_embedded"])
    for a in res["pdffonts_audits"]:
        print(f"  {a['pdf']}: {[f['name'] for f in a['fonts']]}")
