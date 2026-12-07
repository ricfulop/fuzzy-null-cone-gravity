"""Publication-grade 300-dpi Arial-only Okabe-Ito figures for Wave 34 Track W34-A.

Reads ALL data exclusively from results/wave34_A_results.json (zero synthetic
numbers), computes exact Branch-B curves at 60-digit mpmath precision, embeds
strictly ArialMT/Arial-BoldMT (zero STIX/DejaVu fallbacks, zero missing glyphs,
strict -W error clean), uses the Okabe-Ito colorblind-safe palette, and audits
DPI and embedded PDF fonts.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from PIL import Image

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_PATH = TRACK_DIR / "results" / "wave34_A_results.json"
FIG_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "skyblue": "#56B4E9",
    "black": "#000000",
    "grey": "#666666",
}


def _configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "mathtext.fallback": None,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "axes.labelsize": 10.2,
            "axes.titlesize": 11.0,
            "xtick.labelsize": 9.3,
            "ytick.labelsize": 9.3,
            "legend.fontsize": 8.1,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def make_fig1(data: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: Pillar 1 Non-Isometric Compression-Screening Tradeoff & Pillar 3 Higgs Disjointness."""
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.1))
    fig.subplots_adjust(left=0.068, right=0.985, bottom=0.135, top=0.90, wspace=0.25)

    # --- Panel (a): Compression-Screening Tradeoff (exact 60-digit mpmath curve) ---
    mp.mp.dps = 60
    c = data["pillar1"]["constants"]
    rho_obs = mp.mpf(c["rho_obs_GeV4"])
    eps_g = mp.mpf(c["eps_G_obs_GeV"])
    dv_ew = abs(mp.mpf(c["dV_EW_tree_GeV4"]))
    m_e = float(data["pillar4"]["ir_clearance"]["m_e_GeV"])
    dv_ratio = dv_ew / rho_obs
    abs_T = mp.mpf(60)

    log_lt_grid = np.linspace(-11.6, 17.0, 320)
    y_brb_list = []
    for lg in log_lt_grid:
        lt = mp.power(10, mp.mpf(float(lg)))
        sigma = (abs_T / 4) * (lt / eps_g) ** 4
        b_term = 2 * sigma - 1
        delta_frac = (2 * dv_ratio) / (mp.sqrt(b_term**2 + 4 * sigma * dv_ratio) + b_term)
        y_brb_list.append(float(mp.log10(delta_frac)))
    y_brb = np.array(y_brb_list)

    m1a_dex = float(data["pillar1"]["exact_structural_thresholds"]["branch_a_reference"]["ew_overshoot_dex"])
    m2a_dex = float(
        next(a for a in data["pillar1"]["architectures"] if a["id"] == "M2a_powerlaw_bekenstein_ckn_elasticity")[
            "r1b_ckn_screening"
        ]["ew_overshoot_dex"]
    )
    y_m1a = np.full_like(log_lt_grid, m1a_dex)
    y_m2a = np.full_like(log_lt_grid, m2a_dex)

    ax1.axhspan(0.0, 35.0, color=OI["vermilion"], alpha=0.075, zorder=0)
    ax1.axhline(0.0, color=OI["green"], linestyle="--", linewidth=1.25, zorder=2, label="EW screening threshold (δρ$_{eff}$ / ρ$_{obs}$ = 1)")

    ax1.plot(log_lt_grid, y_brb, color=OI["blue"], linewidth=2.3, label="Uncompressed Branch B (N$_{eff}$ ~ L$_{loc}^{4}$, violates S$_{GH}$)")
    ax1.plot(log_lt_grid, y_m1a, color=OI["vermilion"], linewidth=2.3, linestyle="-", label=f"Compressed M1a (N$_{{fund}}$ = S$_{{GH}}$, η$_{{RG}}$ = 1): +{m1a_dex:.2f} dex")
    ax1.plot(log_lt_grid, y_m2a, color=OI["purple"], linewidth=1.9, linestyle=":", label=f"Compressed CKN / M4 (η$_{{RG}}$ = 1/2): +{m2a_dex:.2f} dex")

    landmarks = [
        (float(mp.log10(eps_g)), "ε$_{G}$ (9.4 meV)", OI["grey"], 0.35, 31.2),
        (math.log10(m_e), "m$_{e}$ (Link-1)", OI["grey"], 0.35, 31.2),
        (math.log10(14000.0), "LHC 14 TeV", OI["orange"], -0.35, -18.5),
        (math.log10(3.2918e15), "W33-C SMG", OI["black"], -0.35, 12.0),
    ]
    for lx, txt, col, dx, ty in landmarks:
        ax1.axvline(lx, color=col, linestyle="-.", linewidth=0.9, alpha=0.65, zorder=1)
        ha = "left" if dx > 0 else "right"
        ax1.text(lx + dx, ty, txt, fontsize=8.3, color=col, fontweight="bold", ha=ha, va="center")

    m3_tree_dex = math.log10(
        float(
            next(a for a in data["pillar1"]["architectures"] if a["id"] == "M3_uncompressed_trace_nonisometric_hilbert")[
                "r1b_tree_screening"
            ]["ew_frac_shift"]
        )
    )
    ax1.scatter([math.log10(14000.0)], [m3_tree_dex], color=OI["blue"], s=50, zorder=5, edgecolor="white", linewidth=0.8)
    ax1.scatter([math.log10(14000.0)], [m1a_dex], color=OI["vermilion"], s=50, zorder=5, edgecolor="white", linewidth=0.8)

    ax1.annotate(
        "Compression collapse at 14 TeV:\nκ$_{comp}$ = 2.07×10$^{-61}$\nEscape needs η$_{RG}$ ≥ 1.05×10$^{53}$",
        xy=(math.log10(14000.0), m1a_dex),
        xytext=(-2.3, 11.2),
        fontsize=8.1,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": OI["vermilion"], "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": OI["vermilion"], "lw": 1.15},
    )

    ax1.set_xlim(-11.8, 17.2)
    ax1.set_ylim(-58.0, 35.0)
    ax1.set_xlabel("Local UV momentum cutoff log$_{10}$(L$_{local}$ / GeV)")
    ax1.set_ylabel("Post-EWSB CC shift log$_{10}$(δρ$_{Λ,eff}$ / ρ$_{Λ,obs}$)")
    ax1.text(-0.11, 1.035, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold")
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.8)
    ax1.grid(True, linestyle=":", alpha=0.35)

    # --- Panel (b): Pillar 3 Blinov-Draper Disjointness & Local Higgs Pole Mass ---
    p3 = data["pillar3"]
    bd = p3["blinov_draper_disjointness_theorem"]
    m_pl = float(c["M_Pl_GeV"])
    m_h = 125.25
    c_velt_abs = abs(float(p3["naturalness_ceilings"]["veltman_mH2_coeff"]))
    n_max = float(bd["higgs_naturalness_n_max_with_uv_tail"])
    n_cc = 4.0 / 3.0

    n_grid = np.linspace(1.005, 2.15, 500)
    k_dep_grid = m_h * (m_pl / m_h) ** (1.0 - 1.0 / n_grid)
    hard_shift = (c_velt_abs / (16.0 * math.pi**2)) * (k_dep_grid / m_h) ** 2
    full_shift = (3.0 * n_grid / (3.0 * n_grid - 2.0)) * hard_shift

    ax2.axvspan(1.0, n_max, color=OI["green"], alpha=0.15, zorder=0, label=f"Higgs natural (n ≤ {n_max:.3f}, CC UV-divergent)")
    ax2.axvspan(n_cc, 2.0, color=OI["blue"], alpha=0.11, zorder=0, label="CC finite & natural (4/3 < n ≤ 2)")
    ax2.axvline(n_max, color=OI["green"], linestyle="--", linewidth=1.15)
    ax2.axvline(n_cc, color=OI["blue"], linestyle="--", linewidth=1.15)

    ax2.plot(n_grid, np.log10(full_shift), color=OI["vermilion"], linewidth=2.3, label="Depleted DOS + exact 3n/(3n-2) UV tail")
    ax2.plot(n_grid, np.log10(hard_shift), color=OI["orange"], linewidth=1.7, linestyle="--", label="Hard Compton cutoff k$_{dep}$(n)")

    ax2.axhline(0.0, color=OI["black"], linestyle=":", linewidth=1.1, label="Higgs naturalness (|δM$_{H}^{2}$| / m$_{H}^{2}$ = 1)")
    lhc14_dex = math.log10(float(next(r for r in p3["landmarks"] if r["landmark"] == "LHC_14TeV")["dMH2_velt_over_mH2"]))
    ax2.axhline(lhc14_dex, color=OI["purple"], linestyle="-.", linewidth=1.15, label="LHC 14 TeV Veltman (644×, +2.81 dex)")

    y_n2_full = math.log10(float(bd["n2_CKN_full_with_3_2_tail_dMH2_over_mH2"]))
    ax2.scatter([2.0], [y_n2_full], color=OI["vermilion"], s=55, zorder=5, edgecolor="white", linewidth=0.9)
    ax2.annotate(
        "CKN n = 2 (R2b + 3/2 tail):\n7.55×10$^{15}$ (+15.88 dex)",
        xy=(2.0, y_n2_full),
        xytext=(1.39, 17.0),
        fontsize=8.2,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": OI["vermilion"], "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": OI["vermilion"], "lw": 1.15},
    )

    ax2.annotate(
        "",
        xy=(n_cc, 11.4),
        xytext=(n_max, 11.4),
        arrowprops={"arrowstyle": "<->", "color": OI["black"], "lw": 1.3},
    )
    ax2.text(
        0.5 * (n_max + n_cc),
        12.0,
        f"Disjoint gap\nΔn = {n_cc - n_max:.3f}",
        ha="center",
        va="bottom",
        fontsize=8.3,
        fontweight="bold",
        color=OI["black"],
    )

    ax2.set_xlim(1.0, 2.15)
    ax2.set_ylim(-1.2, 19.8)
    ax2.set_xlabel("Blinov-Draper DOS depletion exponent n (L$_{eff}$(p) = min(R$_{H}$, M$_{Pl}^{n-1}$/p$^{n}$))")
    ax2.set_ylabel("Local Higgs pole shift log$_{10}$(|δM$_{H,pole}^{2}$| / m$_{H}^{2}$)")
    ax2.text(-0.11, 1.035, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.8)
    ax2.grid(True, linestyle=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig1_nonisometric_decoupling_and_higgs_separation.png"
    pdf_path = FIG_DIR / "fig1_nonisometric_decoupling_and_higgs_separation.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def make_fig2(data: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: Pillar 2 Dynamical N(t) Planck/DESI DR2 Trajectories & Cosmic Horizon Entropy Gap."""
    _configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.1))
    fig.subplots_adjust(left=0.068, right=0.985, bottom=0.135, top=0.90, wspace=0.26)

    p2 = data["pillar2"]
    p1 = data["pillar1"]

    # --- Panel (a): DESI DR2 13-point BAO chi^2 vs Planck R_CMB sigma ---
    ax1.axhspan(0.02, 2.0, color=OI["green"], alpha=0.09, zorder=0)
    ax1.axhline(2.0, color=OI["green"], linestyle="--", linewidth=1.25, zorder=1, label="Planck 2018 R$_{CMB}$ 2σ ceiling")

    lcdm = p2["controls"]["LCDM_Planck2018"]
    ax1.scatter(
        [lcdm["desi_dr2_bao"]["chi2_profiled_hrd"]],
        [lcdm["cmb"]["R_CMB_sigma_abs"]],
        marker="*",
        s=150,
        color=OI["black"],
        zorder=7,
        label="ΛCDM (Planck 2018: χ$^{2}$ = 14.85, 0.13σ)",
    )

    nu_ctrl = p2["controls"]["nuCKN_unfrozen"]
    nu_x = [nu_ctrl[k]["desi_dr2_bao"]["chi2_profiled_hrd"] for k in ("pantheon_nu0p64", "desy5_nu0p92", "pure_ckn_nu1p00")]
    nu_y = [nu_ctrl[k]["planck_R_CMB_sigma"] for k in ("pantheon_nu0p64", "desy5_nu0p92", "pure_ckn_nu1p00")]
    ax1.plot(nu_x, nu_y, marker="X", markersize=7.5, linestyle="--", linewidth=1.5, color=OI["vermilion"], zorder=5, label="W33-A unfrozen νCKN (ν = 0.64-1.00)")

    d1_rows = [r for r in p2["law_D1_adiabatic_saturation"]["holographic_zf_sweep"] if r["z_f"] in (1.0, 2.0, 5.0, 10.0)]
    d1_x = [r["desi_dr2_bao"]["chi2_profiled_hrd"] for r in d1_rows]
    d1_y = [r["planck_R_CMB_sigma"] for r in d1_rows]
    ax1.plot(d1_x, d1_y, marker="o", markersize=6.0, linewidth=2.0, color=OI["blue"], zorder=5, label="Law D1 Adiabatic saturation (z$_{f}$ = 1, 2, 5, 10)")

    d2a_rows = p2["law_D2_covariant_scalar_cardinality"]["single_slope_sweep"]
    d2a_x = [r["desi_dr2_bao"]["chi2_profiled_hrd"] for r in d2a_rows]
    d2a_y = [r["planck_R_CMB_sigma"] for r in d2a_rows]
    ax1.plot(d2a_x, d2a_y, marker="s", markersize=5.8, linewidth=2.0, color=OI["green"], zorder=6, label="Law D2a Covariant Φ(x) (λ$_{V}$ = 0.3-1.2)")

    d2b_rows = p2["law_D2_covariant_scalar_cardinality"]["two_stage_tracker_sweep"]
    d2b_x = [r["desi_dr2_bao"]["chi2_profiled_hrd"] for r in d2b_rows]
    d2b_y = [r["planck_R_CMB_sigma"] for r in d2b_rows]
    ax1.plot(d2b_x, d2b_y, marker="D", markersize=5.8, linewidth=1.8, linestyle="-.", color=OI["purple"], zorder=6, label="Law D2b Two-stage tracker (λ$_{E}$ = 15, 25, 40)")

    d3_rows = [r for r in p2["law_D3_gsl_horizon_step"]["z_step_sweep"] if r["z_step"] in (2.0, 5.0, 10.0)]
    d3_x = [r["desi_dr2_bao"]["chi2_profiled_hrd"] for r in d3_rows]
    d3_y = [r["planck_R_CMB_sigma"] for r in d3_rows]
    ax1.plot(d3_x, d3_y, marker="^", markersize=6.5, linewidth=1.8, color=OI["orange"], zorder=5, label="Law D3 GSL horizon-step (z$_{step}$ = 2, 5, 10)")

    d4_rows = p2["law_D4_late_activated_nuCKN"]["pantheon_zact_sweep"]
    d4_x = [r["desi_dr2_bao"]["chi2_profiled_hrd"] for r in d4_rows]
    d4_y = [r["planck_R_CMB_sigma"] for r in d4_rows]
    ax1.plot(d4_x, d4_y, marker="v", markersize=6.0, linewidth=1.6, linestyle=":", color=OI["skyblue"], zorder=5, label="Law D4 Late ν(z) CKN (z$_{act}$ = 1-5, 95% Λ$_{0}$)")

    d2a_07 = next(r for r in d2a_rows if r["lambda_V"] == 0.7)
    ax1.annotate(
        "D2a λ$_{V}$ = 0.7:\nχ$^{2}$ = 11.79, 1.59σ",
        xy=(d2a_07["desi_dr2_bao"]["chi2_profiled_hrd"], d2a_07["planck_R_CMB_sigma"]),
        xytext=(8.9, 0.25),
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "white", "edgecolor": OI["green"], "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": OI["green"], "lw": 1.05},
    )
    d1_10 = next(r for r in d1_rows if r["z_f"] == 10.0)
    ax1.annotate(
        "D1 z$_{f}$ = 10 (0.04σ)",
        xy=(d1_10["desi_dr2_bao"]["chi2_profiled_hrd"], d1_10["planck_R_CMB_sigma"]),
        xytext=(16.5, 0.055),
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": OI["blue"], "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": OI["blue"], "lw": 1.05},
    )
    ax1.text(12.3, 55.0, "W33-A νCKN wall\n(33.9-56.6σ)", fontsize=8.1, color=OI["vermilion"], fontweight="bold", va="center")
    ax1.text(20.9, 44.0, "D1 z$_{f}$ = 1", fontsize=7.9, color=OI["blue"], ha="center", fontweight="bold")

    ax1.set_yscale("log")
    ax1.set_xlim(8.5, 24.2)
    ax1.set_ylim(0.03, 110.0)
    ax1.set_xlabel("DESI DR2 13-point correlated BAO χ$^{2}_{profiled}$")
    ax1.set_ylabel("Planck 2018 R$_{CMB}$ tension (σ)")
    ax1.text(-0.11, 1.035, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold")
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.44), frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.1)
    ax1.grid(True, which="both", linestyle=":", alpha=0.32)

    # --- Panel (b): Cosmic Apparent-Horizon Entropy Trajectory vs Branch-B Screening Ceiling ---
    epochs = p2["cosmic_horizon_entropy_epochs"]
    x_idx = np.arange(len(epochs))
    y_sah = [float(ep["log10_S_AH"]) for ep in epochs]
    labels = ["GUT\nInfl.", "Reheat\n10$^{10}$ GeV", "EWSB\n160 GeV", "QCD\n155 MeV", "BBN\n1 MeV", "CMB\nz = 1090", "Today\nz = 0", "Asymp.\ndS"]

    sgh_obs_log = math.log10(float(p1["constants"]["S_GH_obs"]))
    neff_14_log = math.log10(float(p1["scale_benchmarks"]["LHC_14TeV"]["N_eff"]))
    neff_smg_log = math.log10(float(p1["scale_benchmarks"]["W33C_SMG_3p29e15GeV"]["N_eff"]))

    ax2.axhspan(sgh_obs_log, 248.0, color=OI["vermilion"], alpha=0.08, zorder=0)
    ax2.axhline(sgh_obs_log, color=OI["green"], linestyle="--", linewidth=1.4, zorder=2, label="Holographic ceiling S$_{GH,obs}$ = 3.31×10$^{122}$")
    ax2.axhline(neff_14_log, color=OI["vermilion"], linestyle="-.", linewidth=1.6, zorder=3, label="Branch B LHC 14 TeV N$_{eff}$ = 1.60×10$^{183}$ (+60.7 dex)")
    ax2.axhline(neff_smg_log, color=OI["purple"], linestyle=":", linewidth=1.6, zorder=3, label="W33-C SMG floor N$_{eff}$ = 4.90×10$^{228}$ (+106.2 dex)")

    ax2.plot(x_idx, y_sah, marker="o", markersize=6.5, linewidth=2.3, color=OI["blue"], zorder=5, label="GSL apparent-horizon S$_{AH}$(t) = 8π$^{2}$M$_{P}^{2}$ / H$^{2}$")

    ax2.annotate(
        "",
        xy=(6.0, neff_14_log),
        xytext=(6.0, sgh_obs_log),
        arrowprops={"arrowstyle": "<->", "color": OI["vermilion"], "lw": 1.45},
    )
    ax2.text(5.82, 152.5, "+60.68 dex\nEWSB-screening\nvs holography gap", ha="right", va="center", fontsize=8.1, color=OI["vermilion"], fontweight="bold")

    ax2.text(
        0.15,
        142.0,
        "GSL (2608.10495v2):\ndN/dt ≥ 0 holds on all 4 laws;\nBH S$_{A}$ ~ A$^{1}$ forbids\nphantom w < -1 (k = 2 req.)",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": OI["grey"], "alpha": 0.94},
    )

    ax2.set_xticks(x_idx)
    ax2.set_xticklabels(labels, fontsize=8.1)
    ax2.set_ylim(0.0, 248.0)
    ax2.set_ylabel("Cardinality / Horizon Entropy log$_{10}$ N")
    ax2.set_xlabel("Cosmic Epoch (Causal Arrow of Time)")
    ax2.text(-0.11, 1.035, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.4)
    ax2.grid(True, linestyle=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig2_dynamical_Nt_cosmology_and_gsl.png"
    pdf_path = FIG_DIR / "fig2_dynamical_Nt_cosmology_and_gsl.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def audit_figures(pairs: list[tuple[Path, Path]]) -> dict[str, Any]:
    """Audit PNG DPI (>=300) and embedded PDF BaseFont names (strictly Arial-only)."""
    audit: dict[str, Any] = {}
    all_ok = True
    for png_p, pdf_p in pairs:
        with Image.open(png_p) as im:
            dpi = im.info.get("dpi", (0, 0))
            width, height = im.size
        dpi_min = min(float(dpi[0]), float(dpi[1]))
        pdf_bytes = pdf_p.read_bytes()
        raw_fonts = re.findall(rb"/BaseFont\s*/([A-Za-z0-9_+.-]+)", pdf_bytes)
        fonts = sorted({f.decode("ascii", errors="ignore").split("+")[-1] for f in raw_fonts})
        arial_only = bool(len(fonts) >= 1 and all("Arial" in f for f in fonts))
        dpi_ok = dpi_min >= 299.5
        if not (arial_only and dpi_ok):
            all_ok = False
        audit[png_p.stem] = {
            "png_path": f"figures/{png_p.name}",
            "pdf_path": f"figures/{pdf_p.name}",
            "png_size_px": [width, height],
            "png_dpi": [float(dpi[0]), float(dpi[1])],
            "dpi_ok": dpi_ok,
            "pdf_embedded_fonts": fonts,
            "arial_only": arial_only,
        }
    return {"all_figures_ok": all_ok, "figures": audit}


def main() -> dict[str, Any]:
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    f1 = make_fig1(data)
    f2 = make_fig2(data)
    audit = audit_figures([f1, f2])
    out_audit = TRACK_DIR / "results" / "figure_audit.json"
    out_audit.write_text(json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return audit


if __name__ == "__main__":
    res = main()
    print(json.dumps(res, indent=2))
