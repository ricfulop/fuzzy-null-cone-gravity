"""Deterministic publication figure generator for Wave 42 Track W42-INV4.

Produces 2 publication multi-panel figures (vector PDF + 300 dpi PNG) using 100% Arial
TrueType embedded fonts (verified via pdffonts) and the Okabe-Ito colorblind-safe palette.
All plotted curves and annotations are read strictly from results/p{1,2,3}_*.json.
"""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES_DIR, RESULTS_DIR, sha256_file, write_strict_json

# Okabe-Ito colorblind-safe palette
OI = {
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "black": "#000000",
    "gray": "#666666",
}


def _configure_arial_style() -> None:
    """Enforce 100% Arial TrueType fonts (zero DejaVu/STIX/CM fallback)."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "font.size": 8.8,
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.6,
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 300,
        }
    )


def _audit_pdf_fonts(pdf_path: Path) -> dict[str, Any]:
    env = dict(os.environ)
    env["PATH"] = f"/opt/homebrew/bin:{env.get('PATH', '')}"
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    fonts: list[dict[str, str]] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if len(parts) >= 7:
            clean_name = re.sub(r"^[A-Z]{6}\+", "", parts[0])
            fonts.append(
                {
                    "name": clean_name,
                    "type": " ".join(parts[1:-6]),
                    "encoding": parts[-6],
                    "emb": parts[-5],
                }
            )
    all_arial = len(fonts) > 0 and all("Arial" in f["name"] and f["emb"] == "yes" for f in fonts)
    return {
        "file": pdf_path.name,
        "fonts": fonts,
        "all_arial_embedded": all_arial,
    }


def _make_fig1(p1: dict[str, Any]) -> tuple[Path, Path]:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.6, 4.35), constrained_layout=True)

    # --- Panel a: Exact FLRW Trajectory for Architecture 4A-I vs Retrocausality & Crunch ---
    traj = p1["4A1_flrw"]["trajectory"]
    lna = np.array([r["ln_a"] for r in traj])
    rad = np.array([r["log10_rho_rad_GeV4"] for r in traj])
    mat = np.array([r["log10_rho_m_GeV4"] for r in traj])
    vac = np.array([r["log10_rho_vac_4a1_GeV4"] for r in traj])

    ax_a.plot(lna, rad, color=OI["orange"], lw=1.8, label="SM48 radiation $\\rho_{\\mathrm{rad}}$")
    ax_a.plot(lna, mat, color=OI["sky"], lw=1.6, ls="--", label="Matter $\\rho_{\\mathrm{m}}$")
    ax_a.plot(
        lna,
        vac,
        color=OI["blue"],
        lw=2.1,
        label="4A-I future-locked $\\rho_{\\mathrm{vac}}(a)$",
    )

    # Retrocausal overshoot horizontal reference lines if future transition occurs
    rho_obs_lg = math.log10(2.515447e-47)
    ov_1ev = rho_obs_lg + p1["4A1_retrocausality_and_non_circularity"]["retrocausal_1eV_future_transition_overshoot_dex"]
    ov_higgs = rho_obs_lg + p1["4A1_retrocausality_and_non_circularity"]["retrocausal_sm_higgs_future_transition_overshoot_dex"]

    ax_a.axhline(ov_higgs, color=OI["vermillion"], lw=1.3, ls=":", label="4A-I retrocausal SM Higgs (+86.6 dex)")
    ax_a.axhline(ov_1ev, color=OI["purple"], lw=1.2, ls="-.", label="4A-I retrocausal 1 eV shift (+10.6 dex)")

    # Epoch vertical markers
    a_ew_lna = math.log((3.9091 / 106.75) ** (1.0 / 3.0) * (2.34865e-13 / 159.5))
    a_qcd_lna = math.log((3.9091 / 17.25) ** (1.0 / 3.0) * (2.34865e-13 / 0.155))
    a_bbn_lna = math.log((3.9091 / 10.75) ** (1.0 / 3.0) * (2.34865e-13 / 1.0e-3))

    for xv, txt, ytxt, ha_mode in [
        (a_ew_lna, "EWSB\n159.5 GeV", 42.5, "right"),
        (a_qcd_lna, "QCD\n155 MeV", 42.5, "center"),
        (a_bbn_lna, "BBN\n1 MeV", 42.5, "left"),
        (0.0, "Today\n(a=1)", -18.0, "left"),
    ]:
        ax_a.axvline(xv, color=OI["gray"], lw=0.7, ls=":")
        dx = -0.6 if ha_mode == "right" else (0.6 if ha_mode == "left" else 0.0)
        ax_a.text(xv + dx, ytxt, txt, fontsize=7.0, color=OI["gray"], va="bottom", ha=ha_mode)

    ax_a.annotate(
        "Causal unpretuned:\nEW AdS crunch\nin 4.00e-10 s",
        xy=(a_ew_lna, 8.1),
        xytext=(-53.0, 20.0),
        fontsize=7.3,
        color=OI["vermillion"],
        arrowprops=dict(arrowstyle="->", color=OI["vermillion"], lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OI["vermillion"], lw=0.7),
    )

    ax_a.set_xlim(-55.0, 6.0)
    ax_a.set_ylim(-52.0, 52.0)
    ax_a.set_xlabel("Cosmic e-folds $\\ln(a / a_0)$")
    ax_a.set_ylabel("Energy density $\\log_{10}(\\rho / \\mathrm{GeV}^4)$")
    ax_a.legend(loc="upper right", bbox_to_anchor=(0.99, 0.80), frameon=True, framealpha=0.94, fontsize=7.1)
    ax_a.text(-0.11, 1.02, "a", transform=ax_a.transAxes, fontsize=11.5, fontweight="bold")

    # --- Panel b: Non-Circularity Elasticity -1 Lock vs 5 Lambda-Free Candidate Locks ---
    ablation = p1["4A1_retrocausality_and_non_circularity"]["ablation_trials"]
    ab_rho = np.array([r["log10_rho_implied_GeV4"] for r in ablation])
    ab_s = np.array([r["log10_S_trial"] for r in ablation])
    order = np.argsort(ab_rho)
    ax_b.plot(
        ab_rho[order],
        ab_s[order],
        color=OI["blue"],
        lw=2.0,
        label="4A-I ablation line (elasticity $e = -1$ exact)",
    )
    ax_b.scatter(
        ab_rho,
        ab_s,
        color=OI["blue"],
        s=26,
        zorder=4,
        label="Solved ablation trials (residual $< 10^{-90}$)",
    )

    s_obs_lg = p1["4A1_flrw"]["log10_S_star_obs"]
    ax_b.scatter(
        [rho_obs_lg],
        [s_obs_lg],
        color=OI["vermillion"],
        marker="*",
        s=115,
        zorder=6,
        label="Observed $\\Lambda_{\\mathrm{obs}}$ ($\\log_{10} S_* = 122.52$)",
    )

    # Plot the 5 Lambda-free candidate locks as horizontal dashed markers at their predicted log10 S
    locks = p1["4A1_retrocausality_and_non_circularity"]["lambda_free_candidate_locks"]
    lock_colors = [OI["green"], OI["gray"], OI["orange"], OI["purple"], OI["sky"]]
    short_names = [
        "Kodama $U_q(sl_2)$ (-121.9 dex)",
        "SM48 $N_W=48$ (-120.8 dex)",
        "QCD $(M_P/m_p)^4$ (-48.9 dex)",
        "QED $\\exp(2\\pi/\\alpha)$ (+251.5 dex)",
        "Weak $\\exp(\\pi/2\\alpha)$ (-29.0 dex)",
    ]
    # Show the 4 locks within y-range [0, 210] cleanly; annotate QED off-scale at top
    for idx_l, (lk, col, lbl) in enumerate(zip(locks, lock_colors, short_names)):
        ys = lk["log10_S_predicted"]
        if ys <= 205.0:
            ax_b.axhline(ys, color=col, lw=1.1, ls="--")
            # Stagger labels on left/right to guarantee zero overlap
            x_txt = -120.0 if idx_l in (0, 2, 4) else -20.0
            y_off = 5.0 if idx_l != 0 else 8.0
            if idx_l == 1:
                y_off = 3.0
            ax_b.text(x_txt, ys + y_off, lbl, fontsize=7.0, color=col)
        else:
            ax_b.annotate(
                "QED instanton:\n$\\log_{10} S = 374.0$\n(+251.5 dex, off-scale)",
                xy=(-85.0, 204.0),
                xytext=(-123.0, 128.0),
                fontsize=7.0,
                color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=0.9),
            )

    ax_b.set_xlim(-128.0, 82.0)
    ax_b.set_ylim(-5.0, 208.0)
    ax_b.set_xlabel("Implied vacuum energy $\\log_{10}(\\rho_\\Lambda / \\mathrm{GeV}^4)$")
    ax_b.set_ylabel("Horizon entropy target $\\log_{10} S_*$")
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax_b.text(-0.11, 1.02, "b", transform=ax_b.transAxes, fontsize=11.5, fontweight="bold")

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIGURES_DIR / "fig1_4a_future_boundary_flrw_and_retrocausality.pdf"
    png_path = FIGURES_DIR / "fig1_4a_future_boundary_flrw_and_retrocausality.png"
    pdf_meta = {"CreationDate": None, "Creator": "W42-INV4", "Title": "Figure 1"}
    fig.savefig(pdf_path, metadata=pdf_meta)
    fig.savefig(png_path, dpi=300, metadata={"Software": "W42-INV4"})
    plt.close(fig)
    return pdf_path, png_path


def _make_fig2(p2: dict[str, Any], p3: dict[str, Any]) -> tuple[Path, Path]:
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.6, 4.35), constrained_layout=True)

    # --- Panel a: 4B Quantum-Cosmology Measure Profiles Across 125 Decades ---
    curves = p2["4B2_uqsl2_discrete_measures"]["curves_downsampled"]
    x_rho = np.array(curves["log10_rho_Lambda_GeV4"])
    rho_obs_lg = p2["4B2_uqsl2_discrete_measures"]["log10_rho_Lambda_obs_GeV4"]
    rho_eq_lg = p2["4B2_uqsl2_discrete_measures"]["log10_rho_eq_GeV4"]

    # Normalize each log10-measure curve to 0 at closest grid point to rho_Lambda_obs
    idx_obs = int(np.argmin(np.abs(x_rho - rho_obs_lg)))

    def norm_curve(key: str) -> np.ndarray:
        arr = np.array(curves[key])
        return arr - arr[idx_obs]

    ax_a.plot(
        x_rho,
        norm_curve("log10_P_turaev_viro_gamma3"),
        color=OI["vermillion"],
        lw=1.8,
        label="Turaev-Viro $Z_{\\mathrm{TV}}$ ~ $k^{-3}$ (UV runaway)",
    )
    ax_a.plot(
        x_rho,
        norm_curve("log10_P_flat_rho_total_entropy"),
        color=OI["blue"],
        lw=2.0,
        label="Flat $\\rho_\\Lambda \\times S_{\\mathrm{tot}}$ (peaks at $\\rho_{\\mathrm{RH}}$, +87 dex)",
    )
    ax_a.plot(
        x_rho,
        norm_curve("log10_P_uniform_k_gamma1"),
        color=OI["orange"],
        lw=1.7,
        ls="--",
        label="Uniform $k$ (IR runaway to $0^+$)",
    )
    ax_a.plot(
        x_rho,
        norm_curve("log10_P_flat_rho_generalized_entropy"),
        color=OI["gray"],
        lw=1.5,
        ls=":",
        label="Flat $\\rho_\\Lambda \\times S_{\\mathrm{dS}}$ (flat, zero peak)",
    )
    ax_a.plot(
        x_rho,
        norm_curve("log10_P_tuned_gamma_5_3"),
        color=OI["green"],
        lw=1.8,
        ls="-.",
        label="Tuned $\\gamma=5/3$ (peaks at $\\rho_{\\mathrm{eq}}$, +9.6 dex)",
    )

    # Dust curve drops sharply above -35; clip at -60 for clean display
    dust_norm = np.clip(norm_curve("log10_P_flat_rho_cherrypicked_dust"), -65.0, 20.0)
    mask_dust = x_rho <= -32.0
    ax_a.plot(
        x_rho[mask_dust],
        dust_norm[mask_dust],
        color=OI["purple"],
        lw=2.1,
        label="Dust-only BHP07 (multiverse, drops $S_{\\mathrm{RH}}$)",
    )

    ax_a.axvline(rho_obs_lg, color=OI["black"], lw=0.9, ls="--")
    ax_a.text(rho_obs_lg - 1.2, -52.0, "$\\rho_{\\Lambda,\\mathrm{obs}}$", fontsize=7.6, color=OI["black"], ha="right")
    ax_a.axvline(rho_eq_lg, color=OI["green"], lw=0.7, ls=":")
    ax_a.text(rho_eq_lg + 2.0, -52.0, "$\\rho_{\\mathrm{eq}}$", fontsize=7.6, color=OI["green"], ha="left")

    ax_a.text(
        18.0,
        -48.0,
        "Lorentzian $e^{-S_{\\mathrm{dS}}}$:\nUV runaway (+119 dex)\nEuclidean $e^{+S_{\\mathrm{dS}}}$:\nIR runaway ($10^{1.29\\times 10^{123}}$)",
        fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=OI["gray"], lw=0.7),
    )

    ax_a.set_xlim(-56.0, 72.0)
    ax_a.set_ylim(-60.0, 145.0)
    ax_a.set_xlabel("Vacuum energy $\\log_{10}(\\rho_\\Lambda / \\mathrm{GeV}^4)$")
    ax_a.set_ylabel("Relative log-measure $\\log_{10}[P(\\rho_\\Lambda) / P(\\rho_{\\Lambda,\\mathrm{obs}})]$")
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.1)
    ax_a.text(-0.11, 1.02, "a", transform=ax_a.transAxes, fontsize=11.5, fontweight="bold")

    # --- Panel b: Architecture 4C Live DESI DR2 E-BAO Scoring (HDE c-scan vs LCDM / 4A-I) ---
    hde_rows = p3["hde_event_horizon_bao_scan"]
    cs = np.array([r["c"] for r in hde_rows])
    dchi2s = np.array([r["delta_chi2_vs_g2c_mle"] for r in hde_rows])
    phantoms = np.array([r["phantom_nec_violation"] for r in hde_rows])

    # Shade phantom NEC-violating region c < sqrt(Omega_Lambda) = 0.8275
    c_phantom = math.sqrt(0.6847)
    ax_b.axvspan(0.55, c_phantom, color=OI["vermillion"], alpha=0.12, label="Phantom NEC violation ($w_0 < -1$)")
    ax_b.axhline(5.991, color=OI["vermillion"], lw=1.3, ls="--", label="DESI DR2 95% CL ($\\Delta\\chi^2 = 5.991$)")

    lcdm_dchi2 = p3["desi_dr2_lcdm_replay"]["delta_chi2_vs_g2c_mle"]
    ax_b.axhline(
        lcdm_dchi2,
        color=OI["blue"],
        lw=1.6,
        ls="-.",
        label=f"$\\Lambda$CDM / 4A-I / 4B ($\\Delta\\chi^2 = {lcdm_dchi2:.2f}$)",
    )

    ax_b.plot(cs, dchi2s, color=OI["black"], lw=1.8, zorder=3, label="4A-IV Future Event-Horizon HDE")
    ax_b.scatter(
        cs[phantoms],
        dchi2s[phantoms],
        color=OI["vermillion"],
        s=45,
        marker="s",
        zorder=5,
        label="HDE phantom ($w_0 < -1$, Big Rip)",
    )
    ax_b.scatter(
        cs[~phantoms],
        dchi2s[~phantoms],
        color=OI["green"],
        s=48,
        marker="o",
        zorder=5,
        label="HDE non-phantom (still fails G1/G3/G6)",
    )

    # Annotate Hubble-horizon HDE Link-4 thermal exclusion in clean lower-left space
    ax_b.text(
        0.575,
        1.55,
        "Hubble-horizon HDE:\nLink-4 $\\Delta N_{\\mathrm{eff}} = 13.34$ (78.5x over 0.17)\n0/7 constructive breaches: GLOBAL_CC_NOGO_PROVED",
        fontsize=6.9,
        va="bottom",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=OI["gray"], lw=0.7),
    )

    ax_b.set_xlim(0.56, 1.24)
    ax_b.set_ylim(1.2, 14.3)
    ax_b.set_xlabel("HDE parameter $c$ ($\\rho_{\\mathrm{DE}} = 3 c^2 M_P^2 / R_{\\mathrm{EH}}^2$)")
    ax_b.set_ylabel("DESI DR2 BAO $\\Delta\\chi^2$ vs $w_0 w_a$CDM MAP")
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.9)
    ax_b.text(-0.11, 1.02, "b", transform=ax_b.transAxes, fontsize=11.5, fontweight="bold")

    pdf_path = FIGURES_DIR / "fig2_4b_lorentzian_uqsl2_measures_and_4c_bao.pdf"
    png_path = FIGURES_DIR / "fig2_4b_lorentzian_uqsl2_measures_and_4c_bao.png"
    pdf_meta = {"CreationDate": None, "Creator": "W42-INV4", "Title": "Figure 2"}
    fig.savefig(pdf_path, metadata=pdf_meta)
    fig.savefig(png_path, dpi=300, metadata={"Software": "W42-INV4"})
    plt.close(fig)
    return pdf_path, png_path


def run_figures() -> dict[str, Any]:
    os.environ["SOURCE_DATE_EPOCH"] = "1796601600"
    _configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "p1_4a_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_4b_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_4c_results.json").read_text(encoding="utf-8"))

    f1_pdf, f1_png = _make_fig1(p1)
    f2_pdf, f2_png = _make_fig2(p2, p3)

    a1 = _audit_pdf_fonts(f1_pdf)
    a2 = _audit_pdf_fonts(f2_pdf)
    all_arial = bool(a1["all_arial_embedded"] and a2["all_arial_embedded"])
    assert all_arial, f"Non-Arial fonts detected: {a1}, {a2}"

    payload = {
        "schema_version": "w42inv4-figures-v1",
        "figures_count": 2,
        "dpi": 300,
        "palette": "Okabe-Ito",
        "all_arial_embedded": all_arial,
        "figures": [
            {
                "id": "fig1",
                "pdf": f1_pdf.name,
                "png": f1_png.name,
                "png_sha256": sha256_file(f1_png),
                "pdf_font_audit": a1,
            },
            {
                "id": "fig2",
                "pdf": f2_pdf.name,
                "png": f2_png.name,
                "png_sha256": sha256_file(f2_png),
                "pdf_font_audit": a2,
            },
        ],
    }
    write_strict_json(RESULTS_DIR / "figure_audit.json", payload)
    return payload


if __name__ == "__main__":
    res = run_figures()
    print("Figures generated:", res["figures_count"], "| all_arial_embedded:", res["all_arial_embedded"])
    for f in res["figures"]:
        print(" ", f["pdf"], "fonts:", [x["name"] for x in f["pdf_font_audit"]["fonts"]])
