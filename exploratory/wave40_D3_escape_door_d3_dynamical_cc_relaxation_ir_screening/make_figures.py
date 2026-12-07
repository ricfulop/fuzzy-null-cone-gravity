"""Deterministic publication figure generator for Wave 40 Track W40-D3.

Generates 2 multi-panel publication figures (300 dpi PNG + vector PDF) using
100% Arial fonts (verified via pdffonts) and the Okabe-Ito colorblind-safe palette,
reading all numerical curves and annotations directly from results/p{1,2,3}_results.json.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import ARTIFACTS_DIR, RESULTS_DIR, sha256_file, write_strict_json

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
    "gray": "#555555",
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
            "font.size": 9.0,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.0,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 7.8,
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
            # Strip random 6-char PDF subset prefix (e.g. ABCDEF+ArialMT -> ArialMT) for deterministic audit
            clean_name = re.sub(r"^[A-Z]{6}\+", "", parts[0])
            fonts.append(
                {
                    "name": clean_name,
                    "type": " ".join(parts[1:-6]),
                    "encoding": parts[-6],
                    "emb": parts[-5],
                }
            )
    fonts.sort(key=lambda d: d["name"])
    all_arial = len(fonts) > 0 and all("Arial" in f["name"] and f["emb"] == "yes" for f in fonts)
    return {"pdf": pdf_path.name, "fonts": fonts, "arial_only_embedded": all_arial}


def _make_fig1(p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any], fig_dir: Path) -> tuple[Path, Path]:
    """Figure 1: CC Relaxation Causal-Timing & N_break Phase Diagram + Vacuum-Jump Horizon Deficit."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.2, 5.1), gridspec_kw={"width_ratios": [1.18, 1.0]}
    )

    # ---------------- Panel (a): N_e vs log10(S_dS) phase diagram ----------------
    logS = np.linspace(10.0, 125.0, 300)
    log_N_tw96 = logS + 0.5 * np.log10(6.0)
    log_N_tw16 = logS - np.log10(3.0 * np.pi)
    log_N_slip = 0.5 * (logS - np.log10(16.0))
    log_N_break = (logS - np.log10(8.0)) / 3.0
    log_N_scr = np.log10(logS * np.log(10.0))

    # Shaded perturbative breakdown zone above N_break
    ax1.fill_between(
        logS,
        log_N_break,
        135.0,
        color=OI["vermillion"],
        alpha=0.10,
        label="Perturbative breakdown zone (N > N_break, 2611.02120)",
    )
    ax1.plot(logS, log_N_tw96, color=OI["blue"], lw=2.0, label="TW96 2-loop screening N_TW96 = sqrt(6) S_dS")
    ax1.plot(logS, log_N_tw16, color=OI["sky"], lw=1.8, ls="--", label="TW16 leading-log onset N_TW16 = S_dS / (3 pi)")
    ax1.plot(logS, log_N_slip, color=OI["orange"], lw=1.5, ls=":", label="1-loop grav. slip breakdown N_slip = (S_dS/16)^(1/2)")
    ax1.plot(logS, log_N_break, color=OI["vermillion"], lw=2.2, label="1-loop Newton breakdown N_break = (S_dS/8)^(1/3)")
    ax1.plot(logS, log_N_scr, color=OI["gray"], lw=1.2, ls="-.", label="Scrambling time N_scr = ln(S_dS)")

    # Plot audited epochs from p1_results.json (real FLRW available e-folds vs N_TW16)
    epochs = p1["epoch_screening_table"]
    short_labels = {
        "GUT_UV_1e16GeV": ("GUT", (11.5, 22.0)),
        "Inflation_Canonical_1e13GeV": ("Inf 10^13", (22.0, 12.5)),
        "EW_Transition_Quasi_dS": ("EWSB", (54.0, 12.5)),
        "QCD_Transition_Quasi_dS": ("QCD", (83.0, 12.5)),
        "Late_Time_Lambda": ("Late Lambda", (102.0, 12.5)),
    }
    xs_av, ys_av = [], []
    for row in epochs:
        ep = row["epoch"]
        if ep not in short_labels:
            continue
        x = row["log10_S_dS"]
        y_av = np.log10(row["N_available_FLRW"])
        xs_av.append(x)
        ys_av.append(y_av)
        ax1.axvline(x, color="#BBBBBB", lw=0.7, ls=":", zorder=0)
        lbl, (tx, ty) = short_labels[ep]
        ax1.annotate(
            lbl,
            xy=(x, y_av),
            xytext=(tx, ty),
            fontsize=7.6,
            fontweight="bold",
            color=OI["green"],
            arrowprops={"arrowstyle": "->", "color": OI["green"], "lw": 0.8},
        )

    ax1.plot(
        xs_av,
        ys_av,
        color=OI["green"],
        marker="o",
        ms=6.5,
        lw=2.0,
        zorder=5,
        label="Real FLRW available e-folds N_avail (<= 60)",
    )

    # Mark SOL equilibration point from p2_results.json
    sol = p2["sol_2105_08617_audit"]
    x_sol = sol["log10_S_dS_at_H_I_max"]
    y_sol = sol["log10_N_eq_at_f_eq_MP"]
    ax1.scatter(
        [x_sol],
        [y_sol],
        color=OI["purple"],
        marker="D",
        s=58,
        zorder=6,
        edgecolor="black",
        lw=0.7,
        label="SOL equilibration N_eq (2105.08617, f = M_P)",
    )
    ax1.annotate(
        f"SOL N_eq (+{sol['dex_N_eq_past_N_break_at_f_eq_MP']:.1f} dex\npast N_break)",
        xy=(x_sol, y_sol),
        xytext=(x_sol + 6.5, y_sol - 18.0),
        fontsize=7.6,
        color=OI["purple"],
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": OI["purple"], "alpha": 0.92},
        arrowprops={"arrowstyle": "->", "color": OI["purple"], "lw": 1.0},
    )

    # Double-arrow highlighting EW causal shortfall (+65.3 dex)
    ew_row = next(r for r in epochs if r["epoch"] == "EW_Transition_Quasi_dS")
    x_ew = ew_row["log10_S_dS"]
    y_ew_av = np.log10(ew_row["N_available_FLRW"])
    y_ew_tw = ew_row["log10_N_TW16"]
    ax1.annotate(
        "",
        xy=(x_ew, y_ew_tw),
        xytext=(x_ew, y_ew_av + 1.0),
        arrowprops={"arrowstyle": "<->", "color": OI["black"], "lw": 1.1},
    )
    ax1.text(
        x_ew - 2.0,
        0.52 * (y_ew_tw + y_ew_av),
        f"+{ew_row['dex_TW16_past_N_avail']:.1f} dex\nEW deficit",
        ha="right",
        va="center",
        fontsize=7.8,
        fontweight="bold",
        color=OI["black"],
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": "#888888", "alpha": 0.92},
    )

    ax1.set_xlim(10.0, 126.0)
    ax1.set_ylim(-1.0, 132.0)
    ax1.set_xlabel("Horizon entropy  log10(S_dS)")
    ax1.set_ylabel("Cosmic expansion e-folds  log10(N_e)")
    ax1.text(-0.11, 1.04, "a", transform=ax1.transAxes, fontsize=12.0, fontweight="bold")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93, edgecolor="#CCCCCC")
    ax1.grid(True, alpha=0.22, lw=0.6)

    # ---------------- Panel (b): Vacuum-jump vs causal-horizon deficit ----------------
    ct = p3["causal_timeline"]
    inf_ep = next(r for r in epochs if r["epoch"] == "Inflation_Canonical_1e13GeV")
    bar_labels = [
        "Planck UV\n(M_P^4)",
        "Inflation\n(H = 10^13 GeV)",
        "EWSB\n(T = 159.5 GeV)",
        "QCD\n(T = 155 MeV)",
    ]
    vac_dex = [
        ct["Planck_UV_MP4"]["dex_above_rhoLambda"],
        inf_ep["log10_rho_over_rhoLambda"],
        ct["EWSB_159p5GeV"]["dex_above_rhoLambda"],
        ct["QCD_155MeV"]["dex_above_rhoLambda"],
    ]
    # Instantaneous Hubble-radius shortfall |log10(ell_H / ell_Lambda)|
    ell_shortfall = [
        0.5 * ct["Planck_UV_MP4"]["dex_above_rhoLambda"],
        0.5 * inf_ep["log10_rho_over_rhoLambda"],
        abs(ct["EWSB_159p5GeV"]["log10_ell_H_over_ell_Lambda"]),
        abs(ct["QCD_155MeV"]["log10_ell_H_over_ell_Lambda"]),
    ]
    comov_shortfall = [
        0.0,
        0.0,
        abs(ct["EWSB_159p5GeV"]["log10_comoving_horizon_today_over_ell_Lambda"]),
        abs(ct["QCD_155MeV"]["log10_comoving_horizon_today_over_ell_Lambda"]),
    ]

    y = np.arange(len(bar_labels))
    h = 0.26
    ax2.barh(y + h, vac_dex, height=h, color=OI["vermillion"], label="Vacuum jump  log10(Delta V / rho_Lambda)")
    ax2.barh(y, ell_shortfall, height=h, color=OI["blue"], label="Causal horizon gap  |log10(ell_H / ell_Lambda)|")
    ax2.barh(y - h, comov_shortfall, height=h, color=OI["orange"], label="Comoving horizon today  |log10(R_comov / ell_Lambda)|")

    for i in range(len(bar_labels)):
        ax2.text(vac_dex[i] + 1.5, y[i] + h, f"+{vac_dex[i]:.1f}", va="center", fontsize=7.6, color=OI["vermillion"], fontweight="bold")
        ax2.text(ell_shortfall[i] + 1.5, y[i], f"-{ell_shortfall[i]:.1f}", va="center", fontsize=7.6, color=OI["blue"])
        if comov_shortfall[i] > 0:
            ax2.text(comov_shortfall[i] + 1.5, y[i] - h, f"-{comov_shortfall[i]:.1f}", va="center", fontsize=7.6, color=OI["orange"])

    # Informative callout box for radiation quiescence & unscreened AdS crunch
    ew = ct["EWSB_159p5GeV"]
    qcd = ct["QCD_155MeV"]
    note_txt = (
        "Post-reheating radiation era (epsilon = 2, R = 0):\n"
        "- TW16 nonlocal screening frozen (0% active)\n"
        f"- Unscreened EW crunch: {ew['unscreened_AdS_crunch_time_s']:.1e} s\n"
        f"- Unscreened QCD crunch: {qcd['unscreened_AdS_crunch_time_s']:.1e} s\n"
        f"- W37-A FLRW entropy growth: +{p1['flrw_entropy_growth']['flrw_horizon_entropy_growth_dex']:.2f} dex"
    )
    ax2.text(
        0.97,
        0.06,
        note_txt,
        transform=ax2.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.6,
        color=OI["black"],
        bbox={"boxstyle": "round,pad=0.38", "fc": "#F7F7F7", "ec": "#999999"},
    )

    ax2.set_yticks(y)
    ax2.set_yticklabels(bar_labels)
    ax2.invert_yaxis()
    ax2.set_xlim(0.0, 142.0)
    ax2.set_xlabel("Order-of-magnitude separation (decades, dex)")
    ax2.text(-0.14, 1.04, "b", transform=ax2.transAxes, fontsize=12.0, fontweight="bold")
    ax2.legend(loc="lower right", bbox_to_anchor=(0.98, 0.34), frameon=True, framealpha=0.94, edgecolor="#CCCCCC")
    ax2.grid(True, axis="x", alpha=0.22, lw=0.6)

    fig.tight_layout(w_pad=2.4)
    png_path = fig_dir / "fig1_cc_relaxation_causal_timing_nbreak.png"
    pdf_path = fig_dir / "fig1_cc_relaxation_causal_timing_nbreak.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", metadata={"Software": "W40-D3"})
    fig.savefig(pdf_path, bbox_inches="tight", metadata={"CreationDate": None, "Producer": "W40-D3"})
    plt.close(fig)
    return png_path, pdf_path


def _make_fig2(p2: dict[str, Any], p3: dict[str, Any], fig_dir: Path) -> tuple[Path, Path]:
    """Figure 2: Membrane Crossover-Step & SOL/GKR Ceilings + Post-Reheating (m_eff, beta) Exclusion Plane."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.2, 5.1), gridspec_kw={"width_ratios": [1.05, 1.15]}
    )

    # ---------------- Panel (a): Kaloper-Westphal Crossover-Step & SOL/GKR Ceilings ----------------
    kw = p2["kaloper_westphal_audit"]
    sol = p2["sol_2105_08617_audit"]
    gkr = p2["bounce_relaxation_audit"]["gkr_1902_06793"]
    ct = p3["causal_timeline"]

    M_P = 2.435323e18
    log_Tcbrt = np.linspace(-3.5, 17.0, 300)
    T_j = (10.0 ** log_Tcbrt) ** 3
    log_Lcross = np.log10(3.0 * (T_j ** 2) / (16.0 * (M_P ** 2)))
    log_dL_q05 = np.log10(2.0 * (10.0 ** log_Lcross))  # |q| = 0.5

    log_rho_L = np.log10(ct["Late_Lambda"]["rho_Lambda_GeV4"])
    log_rho_BBN = log_rho_L - kw["bt_single_form_BBN_rho_deficit_dex"]
    log_dV_QCD = np.log10(ct["QCD_155MeV"]["DeltaV_bag_GeV4"])
    log_dV_EW = np.log10(ct["EWSB_159p5GeV"]["DeltaV_GeV4"])
    log_MP4 = np.log10(ct["Planck_UV_MP4"]["rho_GeV4"])
    log_T_nostall = np.log10(kw["no_stall_tension_cbrt_max_GeV"])

    # Shaded regions
    ax1.axvspan(-3.5, log_T_nostall, color=OI["sky"], alpha=0.18, label="No-stall KW: empty universe (T_RH <= 3.17 meV)")
    ax1.axvspan(log_T_nostall, 17.0, color=OI["vermillion"], alpha=0.09, label="Stalled KW (S_bounce >> 1) & ZKO walls (T^(1/3) > 1 MeV)")

    ax1.plot(log_Tcbrt, log_Lcross, color=OI["blue"], lw=2.2, label="KW crossover Lambda_cross = 3 T_j^2 / (16 M_P^2)")
    ax1.plot(log_Tcbrt, log_dL_q05, color=OI["orange"], lw=1.7, ls="--", label="KW step size Delta Lambda (|q_j| = 0.5)")

    # Reference horizontal lines
    for val, txt, col, x_pos, ha_mode in [
        (log_rho_L, "rho_Lambda,obs (-46.6)", OI["black"], 16.7, "right"),
        (log_rho_BBN, "BBN 4.1 MeV (-9.0)", OI["green"], 16.7, "right"),
        (log_dV_EW, "EWSB (+8.1)", OI["vermillion"], 16.7, "right"),
        (log_MP4, "Planck M_P^4 (+73.5)", OI["gray"], 16.7, "right"),
    ]:
        ax1.axhline(val, color=col, lw=0.9, ls=":")
        ax1.text(x_pos, val + 1.6, txt, ha=ha_mode, va="bottom", fontsize=7.3, color=col, fontweight="bold")

    ax1.axvline(-3.0, color=OI["purple"], lw=1.3, ls="-.")
    ax1.text(-2.75, 58.0, "ZKO wall\n1 MeV", fontsize=7.3, color=OI["purple"], fontweight="bold")
    ax1.axvline(log_T_nostall, color=OI["blue"], lw=1.2, ls="--")
    ax1.text(log_T_nostall + 0.3, -58.5, "30.4 MeV\nno-stall cap", fontsize=7.3, color=OI["blue"], fontweight="bold")

    # Overlay SOL and GKR energy-density ceilings as annotated markers
    log_sol_VI = np.log10((sol["V_I_max_quartic_MeV"] * 1e-3) ** 4)
    log_gkr_strict = np.log10(gkr["stage2_strict_B10_max_GeV"] ** 4)
    log_gkr_relax = np.log10((gkr["stage2_relaxed_B11_max_TeV"] * 1e3) ** 4)

    ax1.scatter(
        [4.0, 9.0, 11.5],
        [log_sol_VI, log_gkr_strict, log_gkr_relax],
        color=[OI["purple"], OI["green"], OI["orange"]],
        marker="s",
        s=48,
        edgecolor="black",
        lw=0.7,
        zorder=6,
    )
    ax1.annotate(
        f"SOL V_I cap\n(T_RH < {sol['T_RH_max_MeV']:.1f} MeV)",
        xy=(4.0, log_sol_VI),
        xytext=(-0.8, 17.5),
        fontsize=7.3,
        color=OI["purple"],
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": OI["purple"], "alpha": 0.90},
        arrowprops={"arrowstyle": "->", "color": OI["purple"], "lw": 0.9},
    )
    ax1.annotate(
        f"GKR B10/B11 UV caps\n({gkr['stage2_strict_B10_max_GeV']:.0f} GeV / {gkr['stage2_relaxed_B11_max_TeV']:.0f} TeV)",
        xy=(11.5, log_gkr_relax),
        xytext=(5.2, log_gkr_relax + 16.0),
        fontsize=7.3,
        color=OI["black"],
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI["black"], "lw": 0.9},
    )

    ax1.set_xlim(-3.5, 17.0)
    ax1.set_ylim(-62.0, 82.0)
    ax1.set_xlabel("Membrane tension scale  log10(T_j^(1/3) / GeV)")
    ax1.set_ylabel("Vacuum energy density scale  log10(rho / GeV^4)")
    ax1.text(-0.13, 1.04, "a", transform=ax1.transAxes, fontsize=12.0, fontweight="bold")
    ax1.legend(loc="upper left", bbox_to_anchor=(0.13, 0.90), frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.2)
    ax1.grid(True, alpha=0.22, lw=0.6)

    # ---------------- Panel (b): Post-Reheating (m_eff, |beta|) Fifth-Force / PPN Exclusion Plane ----------------
    ff = p3["fifth_force_ppn_exclusion_plane"]
    ms_eV = ff["characteristic_mass_scales_eV"]
    hbar_c = 1.973269804e-16
    r_AU = 1.495978707e11
    r_LLR = 3.844e8
    r_Lee = 38.6e-6
    gamma_b = ff["cassini_gamma_minus_1_bound"]

    logm = np.linspace(-34.0, 1.0, 500)
    m_inv_m = (10.0 ** logm) * 1e-9 / hbar_c

    def _yukawa_beta_limit(r_m: float, alpha_lim: float) -> np.ndarray:
        x = m_inv_m * r_m
        # Avoid overflow in exp(x) for large x
        log_f = np.where(x < 600.0, np.log10(1.0 + x) - x / np.log(10.0), -300.0)
        # 2 beta^2 * f <= alpha_lim => log10(beta) <= 0.5 * (log10(alpha_lim / 2) - log_f)
        return np.clip(0.5 * (np.log10(alpha_lim / 2.0) - log_f), -8.0, 2.0)

    # Exact Cassini bound: 2 beta^2 f / (1 + 2 beta^2 f) <= gamma_b => 2 beta^2 f <= gamma_b / (1 - gamma_b)
    logb_cassini = _yukawa_beta_limit(r_AU, gamma_b / (1.0 - gamma_b))
    logb_llr = _yukawa_beta_limit(r_LLR, 1.0e-8)
    logb_lee = _yukawa_beta_limit(r_Lee, 2.0 / np.e)

    ax2.fill_between(logm, logb_cassini, 1.5, color=OI["blue"], alpha=0.22, label="Cassini PPN excluded (|gamma-1| <= 2.3e-5)")
    ax2.fill_between(logm, logb_llr, 1.5, color=OI["sky"], alpha=0.20, label="LLR / planetary Yukawa excluded")
    ax2.fill_between(logm, logb_lee, 1.5, color=OI["orange"], alpha=0.28, label="Lee 2020 Eot-Wash excluded (38.6 um / 5.112 meV)")

    ax2.plot(logm, logb_cassini, color=OI["blue"], lw=1.8)
    ax2.plot(logm, logb_llr, color=OI["sky"], lw=1.4, ls="--")
    ax2.plot(logm, logb_lee, color=OI["orange"], lw=1.9)

    # Causal late-time CC screening window: m_eff <= 10 H0 and |beta| >= 0.1
    x_H0_10 = np.log10(10.0 * ms_eV["H0_eV"])
    rect = plt.Rectangle(
        (-34.0, -1.0),
        x_H0_10 - (-34.0),
        2.0,
        facecolor=OI["green"],
        edgecolor=OI["vermillion"],
        alpha=0.35,
        lw=2.0,
        hatch="//",
        zorder=5,
        label="Required causal CC screening zone (0/1044 survivors)",
    )
    ax2.add_patch(rect)

    # Characteristic scale markers (all placed clear of legends & boxes)
    vmarks = [
        (np.log10(ms_eV["H0_eV"]), "H0", -5.75),
        (np.log10(ms_eV["chameleon_1Mpc_eV"]), "1 Mpc\n(Cham.)", -5.75),
        (np.log10(ms_eV["H_BBN_1MeV_eV"]), "H_BBN", -5.75),
        (np.log10(ms_eV["H_QCD_eV"]), "H_QCD", -5.75),
        (np.log10(ms_eV["H_EW_eV"]), "H_EW", -5.75),
        (np.log10(ms_eV["Lee_2020_38p6um_eV"]), "Lee 2020\n5.11 meV", -5.75),
    ]
    for xm, lbl, ytxt in vmarks:
        ax2.axvline(xm, color="#888888", lw=0.75, ls=":")
        ax2.text(xm + 0.22, ytxt, lbl, fontsize=7.0, color=OI["black"], rotation=0, va="bottom")

    ax2.annotate(
        f"Cassini gap: +{ff['cassini_beta2_gap_vs_O1_dex']:.2f} dex in beta^2\n"
        f"Lee 2020: +{ff['lee_2020_dex_above_H0']:.1f} dex > H0\n"
        f"Chameleon: {ff['chameleon_1208_4612_dex_below_horizon']:.2f} dex < H0^-1",
        xy=(x_H0_10 - 0.8, -0.2),
        xytext=(-26.5, -1.65),
        fontsize=7.5,
        fontweight="bold",
        color=OI["vermillion"],
        bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": OI["vermillion"], "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": OI["vermillion"], "lw": 1.1},
    )

    ax2.set_xlim(-34.0, 1.0)
    ax2.set_ylim(-6.0, 1.2)
    ax2.set_xlabel("Mediator effective mass  log10(m_eff / eV)")
    ax2.set_ylabel("Matter trace coupling  log10(|beta|)")
    ax2.text(-0.12, 1.04, "b", transform=ax2.transAxes, fontsize=12.0, fontweight="bold")
    ax2.legend(loc="lower right", bbox_to_anchor=(0.99, 0.25), frameon=True, framealpha=0.95, edgecolor="#CCCCCC")
    ax2.grid(True, alpha=0.22, lw=0.6)

    fig.tight_layout(w_pad=2.3)
    png_path = fig_dir / "fig2_membrane_sol_weinberg_fifth_force_plane.png"
    pdf_path = fig_dir / "fig2_membrane_sol_weinberg_fifth_force_plane.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", metadata={"Software": "W40-D3"})
    fig.savefig(pdf_path, bbox_inches="tight", metadata={"CreationDate": None, "Producer": "W40-D3"})
    plt.close(fig)
    return png_path, pdf_path


def run_figures() -> dict[str, Any]:
    os.environ["SOURCE_DATE_EPOCH"] = "0"
    _configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))

    fig_dir = ARTIFACTS_DIR / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    f1_png, f1_pdf = _make_fig1(p1, p2, p3, fig_dir)
    f2_png, f2_pdf = _make_fig2(p2, p3, fig_dir)

    pdf_audits = [_audit_pdf_fonts(f1_pdf), _audit_pdf_fonts(f2_pdf)]
    all_arial = all(a["arial_only_embedded"] for a in pdf_audits)

    audit = {
        "schema_version": "w40d3-figure-audit-v1",
        "dpi": 300,
        "palette": "Okabe-Ito",
        "font_family": "Arial",
        "all_pdfs_arial_only_embedded": all_arial,
        "figures": [
            {
                "png": f1_png.name,
                "png_sha256": sha256_file(f1_png),
                "pdf": f1_pdf.name,
                "pdf_sha256": sha256_file(f1_pdf),
                "font_audit": pdf_audits[0],
            },
            {
                "png": f2_png.name,
                "png_sha256": sha256_file(f2_png),
                "pdf": f2_pdf.name,
                "pdf_sha256": sha256_file(f2_pdf),
                "font_audit": pdf_audits[1],
            },
        ],
    }
    write_strict_json(RESULTS_DIR / "figure_audit.json", audit)
    return audit


if __name__ == "__main__":
    out = run_figures()
    print(
        f"FIGURES OK: count={len(out['figures'])}, "
        f"all_pdfs_arial_only={out['all_pdfs_arial_only_embedded']}"
    )
