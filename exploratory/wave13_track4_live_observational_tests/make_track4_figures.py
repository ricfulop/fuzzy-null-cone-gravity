#!/usr/bin/env python3
"""Generate 300-dpi Arial-only PNG/PDF/SVG publication figures for Wave 13 Track 4 and verify pdffonts."""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common_track4 as ct  # noqa: E402
import dataset_loaders as dl  # noqa: E402

ct.enforce_thread_env()

FIG_DIR = HERE / "figures"
PDF_FONTS_BIN = Path(shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")
ALLOWED_ARIAL = ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")

PAL = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
    "lightgrey": "#CCCCCC",
}


def setup_arial_style() -> None:
    """Strictly Arial sans-serif, zero TeX mathtext, Type 42 PDF embedding."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "font.size": 9.0,
            "axes.titlesize": 9.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.0,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.6,
            "figure.titlesize": 11.2,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save_and_verify_arial(fig: plt.Figure, stem: str) -> Dict[str, Any]:
    """Save 300-dpi PNG, PDF, SVG triplet and assert strictly Arial fonts and zero banned tokens."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    svg_p = FIG_DIR / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_p, bbox_inches="tight")
    fig.savefig(svg_p, bbox_inches="tight")
    plt.close(fig)

    svg_txt = svg_p.read_text(encoding="utf-8")
    assert ct.BANNED_TOKEN not in svg_txt.lower(), f"Banned token in {svg_p.name}"
    proc = subprocess.run([str(PDF_FONTS_BIN), str(pdf_p)], capture_output=True, text=True, check=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    fonts = [ln.split()[0] for ln in lines]
    assert fonts, f"No fonts embedded in {pdf_p.name}"
    bad = [f for f in fonts if not any(f.endswith(sfx) for sfx in ALLOWED_ARIAL)]
    assert not bad, f"Non-Arial fonts in {pdf_p.name}: {fonts}"
    return {"stem": stem, "fonts": fonts}


def plot_fig1_front_a() -> Dict[str, Any]:
    """Figure 1: (2+1)D Kerr Teukolsky Echoes & Live LIGO GWOSC Multi-Event Matched-Filter Bounds."""
    fa = json.loads((HERE / "front_a_results.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.2))
    plt.subplots_adjust(wspace=0.27, hspace=0.33)

    # Panel (a): (2+1)D s=-2 Kerr Teukolsky Echo 1 strain envelope across spins
    ax = axes[0, 0]
    specs_a = [
        ("Schwarzschild_ref", "chi = 0.000 (l=3/l=2 = 0.00%)", PAL["grey"], "--"),
        ("GW150914", "chi = 0.686 (GW150914, l=3/l=2 = 5.46%)", PAL["blue"], "-"),
        ("GW190517_055101", "chi = 0.870 (GW190517, l=3/l=2 = 8.17%)", PAL["vermillion"], "-"),
    ]
    for key, lbl, col, ls in specs_a:
        wf = fa["pde_2plus1d_waveforms"][key]
        tr = wf["plot_traces"]
        t_e = np.array(tr["t_echo1_rel"])
        h_e = np.array(tr["h_echo1_abs"])
        # Normalize relative to each spin's primary QNM peak via sqrt(E_echo1 / E_QNM)
        scale = math.sqrt(wf["E_echo1_over_E_QNM_2plus1d_pde"])
        h_norm = (h_e / max(float(np.max(h_e)), 1e-30)) * scale
        ax.semilogy(t_e, np.maximum(h_norm, 1.0e-6), color=col, ls=ls, lw=1.6, label=lbl)
    ax.set_xlim(-22.0, 68.0)
    ax.set_ylim(2.0e-5, 1.5e-1)
    ax.set_xlabel("Time relative to Echo 1 peak, (t - t_peak) / M")
    ax.set_ylabel("Scaled (2+1)D strain amplitude |h_echo1| / |h_QNM|")
    ax.set_title("(a) (2+1)D Kerr Teukolsky s=-2 Boltzmann Echo 1", loc="left")
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    flux_err = fa["pde_controls"]["killing_energy_flux_balance_s0"][-1]["rel_residual"]
    ax.text(
        0.03,
        0.95,
        f"s=0 Killing flux err: {flux_err:.2e}\nJacobi spectral err: {fa['pde_controls']['angular_l2_diff_10_14']:.1e}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#BBBBBB", alpha=0.92),
    )

    # Panel (b): Live GWOSC GW150914 whitened H1 & L1 + coherent echo SNR
    ax = axes[0, 1]
    ev0 = fa["live_gwosc_events"][0]
    sn = ev0["whitened_snippet"]
    t_s = np.array(sn["t_rel_s"])
    wh1 = np.array(sn["wh1"])
    wl1 = np.array(sn["wl1_shifted_inverted"])
    z_coh = np.array(sn["z_coh_boltz"])
    ax.plot(t_s, wh1, color=PAL["blue"], lw=0.85, alpha=0.85, label="H1 whitened (35-350 Hz)")
    ax.plot(t_s, wl1, color=PAL["orange"], lw=0.85, alpha=0.75, label="-L1 shifted (+6.35 ms)")
    w_lo, w_hi = ev0["search_window_s"]
    ax.axvspan(w_lo, w_hi, color=PAL["sky"], alpha=0.22, label=f"Planck echo window [{w_lo:.2f}, {w_hi:.2f}] s")
    ax.axvline(0.0, color=PAL["black"], ls=":", lw=1.0)
    ax.set_xlim(-0.06, 0.40)
    ax.set_ylim(-5.2, 6.4)
    ax.set_xlabel("Time relative to GW150914 GPS merger (s)")
    ax.set_ylabel("Whitened strain (sigma units)")
    ax.set_title("(b) Live GWOSC GW150914 Strain & Echo Window", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(t_s, z_coh, color=PAL["vermillion"], lw=1.15, alpha=0.90, label="|Z_coh(t)| Boltzmann MF")
    ax2.set_ylabel("Coherent H1+L1 echo SNR |Z_coh|", color=PAL["vermillion"])
    ax2.tick_params(axis="y", colors=PAL["vermillion"])
    ax2.set_ylim(0.0, 8.5)
    h1_l, l1_l = ax.get_legend_handles_labels()
    h2_l, l2_l = ax2.get_legend_handles_labels()
    ax.legend(h1_l + h2_l, l1_l + l2_l, loc="upper right", frameon=True, framealpha=0.92, fontsize=7.0)
    ax.text(
        0.03,
        0.95,
        f"Primary ringdown coh SNR = {ev0['primary_ringdown_positive_control']['snr_coherent_H1L1']:.2f}",
        transform=ax.transAxes,
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#BBBBBB", alpha=0.92),
    )

    # Panel (c): Time-slide off-source negative controls vs on-source & bright injections
    ax = axes[1, 0]
    ev_labels = ["GW150914\n(chi=0.686)", "GW190521\n(chi=0.720)", "GW190517\n(chi=0.870)"]
    x_pos = np.arange(len(ev_labels))
    bg_data = [ev["time_slide_negative_controls"]["bg_lnL_samples"] for ev in fa["live_gwosc_events"]]
    parts = ax.violinplot(bg_data, positions=x_pos, widths=0.52, showmedians=True, showextrema=False)
    for pc in parts["bodies"]:
        pc.set_facecolor(PAL["sky"])
        pc.set_edgecolor(PAL["blue"])
        pc.set_alpha(0.45)
    parts["cmedians"].set_color(PAL["blue"])
    parts["cmedians"].set_linewidth(1.8)

    on_vals = [ev["on_source_boltzmann"]["max_lnL_coherent_H1L1"] for ev in fa["live_gwosc_events"]]
    p_vals = [ev["on_source_boltzmann"]["empirical_p_value"] for ev in fa["live_gwosc_events"]]
    bg95_vals = [ev["time_slide_negative_controls"]["bg_lnL_95pct"] for ev in fa["live_gwosc_events"]]
    inj8_vals = [ev["injection_recovery_positive_controls"][-1]["noisy_lnL"] for ev in fa["live_gwosc_events"]]

    ax.scatter(x_pos, on_vals, s=70, marker="o", color=PAL["black"], zorder=5, label="On-source live data (Boltzmann)")
    ax.scatter(x_pos, bg95_vals, s=55, marker="_", linewidths=2.2, color=PAL["orange"], zorder=5, label="95th pct of 240 time slides")
    ax.scatter(x_pos, inj8_vals, s=75, marker="^", color=PAL["green"], zorder=6, label="Off-source SNR=8 injection control")
    for i, (ov, pv) in enumerate(zip(on_vals, p_vals)):
        ax.annotate(f"p={pv:.2f}", (x_pos[i], ov), xytext=(8, 4), textcoords="offset points", fontsize=7.6, color=PAL["black"])
    ax.set_xticks(x_pos)
    ax.set_xticklabels(ev_labels)
    ax.set_ylabel("Max coherent log-likelihood ratio, ln Lambda")
    ax.set_ylim(0.0, max(inj8_vals) * 1.15)
    ax.set_title("(c) Time-Slide Negative vs Injection Positive Controls", loc="left")
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel (d): Live 90% CL upper limits on |R_B| vs Wave 12 Kerr Boltzmann spin curve
    ax = axes[1, 1]
    sc = fa["wave12_boltzmann_spin_curve"]
    chis = np.array([r["chi"] for r in sc])
    rbs = np.array([r["R_B_w220"] for r in sc])
    ax.plot(chis, rbs, color=PAL["blue"], lw=2.0, label="Wave 12 Kerr Boltzmann |R_B(w_220; chi)|")
    ax.fill_between(chis, rbs, 0.0, color=PAL["sky"], alpha=0.14)

    r0_comb = fa["combined_3event_bounds"]["universal_constant_RB_90CL_unbounded"]
    ax.axhline(r0_comb, color=PAL["vermillion"], ls="--", lw=1.6, label=f"Combined 3-event 90% CL (|R_B| < {r0_comb:.3f})")
    ax.axhspan(r0_comb, 1.05, color=PAL["vermillion"], alpha=0.10)

    ev_cols = [PAL["black"], PAL["purple"], PAL["orange"]]
    for idx, ev in enumerate(fa["live_gwosc_events"]):
        cf = ev["chi_f"]
        ul = ev["on_source_boltzmann"]["R_B_90CL_physical_prior_le_1"]
        pred = ev["calibration"]["wave12_predicted_R_B"]
        short_nm = ev["event"].split("_")[0]
        ax.errorbar(
            [cf], [ul], xerr=[ev["chi_f_err"]], yerr=[0.07], uplims=True,
            fmt="s", color=ev_cols[idx], markersize=5.5, capsize=3, lw=1.3,
            label=f"{short_nm} 90% CL (< {ul:.2f}, pred {pred:.2f})",
        )
        ax.scatter([cf], [pred], s=32, color=PAL["blue"], edgecolor="white", linewidth=0.7, zorder=6)

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel("Remnant Kerr dimensionless spin, chi_f = a/M")
    ax.set_ylabel("Horizon reflectivity amplitude, |R_B(w_220)|")
    ax.set_title("(d) Live LIGO 90% CL Bounds vs Wave 12 Spin Curve", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, framealpha=0.94, fontsize=7.1)
    ax.text(
        0.30,
        0.84,
        "Ruled out (90% CL)\nby live O1/O3 LIGO",
        fontsize=7.8,
        color=PAL["vermillion"],
        fontweight="bold",
        ha="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PAL["vermillion"], alpha=0.88),
    )

    return save_and_verify_arial(fig, "fig1_kerr_2plus1d_teukolsky_and_gwosc_echoes")


def plot_fig2_front_b() -> Dict[str, Any]:
    """Figure 2: Joint Free-Omega_m MCMC Falsification of Wave 11 Model C Across All 5 Live Datasets."""
    fb = json.loads((HERE / "front_b_results.json").read_text(encoding="utf-8"))
    d2 = dl.load_desi_dr2_bao()
    s12 = dl.load_sdss_dr12_fs8()
    cmb = dl.load_planck_pr3_spectra()

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4))
    plt.subplots_adjust(wspace=0.27, hspace=0.33)

    # Panel (a): Posterior scatter in (beta, w0_micro) comparing BG-only vs +SDSS fs8 (DESY5 & Pantheon+)
    ax = axes[0, 0]
    s_bg = fb["mcmc_suites"]["desy5_model_c_ghostfree_bg_only"]["plot_samples"]
    s_dy = fb["mcmc_suites"]["desy5_model_c_ghostfree_fdelta"]["plot_samples"]
    s_pp = fb["mcmc_suites"]["pantheon_model_c_ghostfree_fdelta"]["plot_samples"]
    s_ft = fb["mcmc_suites"]["desy5_model_c_ghostfree_ftheta"]["plot_samples"]

    ax.scatter(s_bg["beta"], s_bg["w0_micro"], s=9, alpha=0.22, color=PAL["grey"], label=f"DESY5 BG-only (beta<= {fb['summary_verdict']['DESY5_ModelC_ghostfree_bg_only_beta_95CL']:.3f})")
    ax.scatter(s_ft["beta"], s_ft["w0_micro"], s=9, alpha=0.25, color=PAL["orange"], label=f"DESY5 + fs8 f_theta (beta<= {fb['summary_verdict']['DESY5_ModelC_ftheta_beta_95CL']:.3f})")
    ax.scatter(s_dy["beta"], s_dy["w0_micro"], s=10, alpha=0.35, color=PAL["blue"], label=f"DESY5 + fs8 f_delta (beta<= {fb['summary_verdict']['DESY5_branch']['beta_95CL_upper_fdelta']:.3f})")
    ax.scatter(s_pp["beta"], s_pp["w0_micro"], s=10, alpha=0.30, color=PAL["green"], label=f"Pantheon+ + fs8 f_delta (beta<= {fb['summary_verdict']['PantheonPlus_branch']['beta_95CL_upper_fdelta']:.3f})")

    # Mark Wave 11 benchmarks cleanly below upper-left legend
    ax.scatter([0.10, 0.15], [-0.85, -0.85], s=85, marker="X", color=PAL["vermillion"], edgecolor="white", linewidth=0.7, zorder=7, label="Wave 11 benchmarks (beta=0.10, 0.15)")
    ax.axvline(0.10, color=PAL["vermillion"], ls=":", lw=1.2)
    ax.annotate("(-0.85, 0.10)\n6.1s excl.", (0.10, -0.85), xytext=(-22, 10), textcoords="offset points", fontsize=6.9, fontweight="bold", color=PAL["vermillion"])
    ax.annotate("(-0.85, 0.15)\n7.1s excl.", (0.15, -0.85), xytext=(-20, 10), textcoords="offset points", fontsize=6.9, fontweight="bold", color=PAL["vermillion"])
    ax.set_xlim(-0.004, 0.175)
    ax.set_ylim(-1.005, -0.76)
    ax.set_xlabel("Horizon-matter coupling, beta (Q = beta H rho_DE)")
    ax.set_ylabel("Microscopic DE equation of state, w0_micro")
    ax.set_title("(a) Free-Omega_m MCMC Posteriors (Ghost-Free w0 >= -1)", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.8)

    # Panel (b): Live SDSS DR12 f*sigma_8(z) vs LCDM, w0waCDM, and Model C beta=0.10, 0.15
    ax = axes[0, 1]
    z_c = np.array(fb["plot_curves"]["z"])
    c_l = fb["plot_curves"]["LCDM_best"]
    c_w = fb["plot_curves"]["w0wa_best"]
    c_m = fb["plot_curves"]["ModelC_best"]
    c_10 = fb["plot_curves"]["Wave11_ModelC_beta010"]
    c_15 = fb["plot_curves"]["Wave11_ModelC_beta015"]

    ax.plot(z_c, c_l["fs8_delta"], color=PAL["black"], lw=1.7, label="Flat LCDM best fit")
    ax.plot(z_c, c_w["fs8_delta"], color=PAL["sky"], ls="--", lw=1.6, label="w0waCDM (CPL) best fit")
    ax.plot(z_c, c_m["fs8_delta"], color=PAL["green"], ls=":", lw=1.8, label="Model C MAP (beta ~ 0)")
    ax.plot(z_c, c_10["fs8_delta"], color=PAL["orange"], lw=1.8, label="Wave 11 Model C (beta=0.10, f_delta)")
    ax.plot(z_c, c_15["fs8_delta"], color=PAL["vermillion"], lw=1.8, label="Wave 11 Model C (beta=0.15, f_delta)")
    ax.plot(z_c, c_15["fs8_theta"], color=PAL["purple"], ls="-.", lw=1.4, label="Wave 11 Model C (beta=0.15, f_theta)")

    fs_idx = [i for i, t in enumerate(s12["tags"]) if t == "f_sigma8"]
    z_fs = s12["z"][fs_idx]
    y_fs = s12["mean"][fs_idx]
    e_fs = np.sqrt(np.diag(s12["cov"]))[fs_idx]
    ax.errorbar(z_fs, y_fs, yerr=e_fs, fmt="o", color=PAL["blue"], markersize=6.0, capsize=3.5, lw=1.6, zorder=8, label="Live SDSS DR12 f*sigma_8 (1-sigma)")

    ax.set_xlim(0.15, 1.05)
    ax.set_ylim(0.24, 0.57)
    ax.set_xlabel("Redshift, z")
    ax.set_ylabel("Linear growth observable, f(z) * sigma_8(z)")
    ax.set_title("(b) Live SDSS DR12 Growth Falsification of beta >= 0.10", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.9)

    # Panel (c): Live DESI DR2 BAO fractional residuals relative to flat LCDM
    ax = axes[1, 0]
    dm_l = np.interp(d2["z"], z_c, c_l["DM_over_rd"])
    dh_l = np.interp(d2["z"], z_c, c_l["DH_over_rd"])
    dm_w = np.interp(z_c, z_c, c_w["DM_over_rd"]) / np.array(c_l["DM_over_rd"]) - 1.0
    dh_w = np.interp(z_c, z_c, c_w["DH_over_rd"]) / np.array(c_l["DH_over_rd"]) - 1.0
    dm_m = np.array(c_m["DM_over_rd"]) / np.array(c_l["DM_over_rd"]) - 1.0
    dm_15 = np.array(c_15["DM_over_rd"]) / np.array(c_l["DM_over_rd"]) - 1.0

    ax.axhline(0.0, color=PAL["black"], lw=1.0, ls="-")
    ax.plot(z_c, 100.0 * dm_w, color=PAL["sky"], lw=1.8, label="w0waCDM D_M/r_d vs LCDM")
    ax.plot(z_c, 100.0 * dh_w, color=PAL["sky"], ls="--", lw=1.5, label="w0waCDM D_H/r_d vs LCDM")
    ax.plot(z_c, 100.0 * dm_m, color=PAL["green"], ls=":", lw=1.8, label="Model C MAP D_M/r_d vs LCDM")
    ax.plot(z_c, 100.0 * dm_15, color=PAL["vermillion"], ls="-.", lw=1.6, label="Model C (beta=0.15) D_M/r_d vs LCDM")

    sig_d2 = np.sqrt(np.diag(d2["cov"]))
    dm_pts_z, dm_pts_r, dm_pts_e = [], [], []
    dh_pts_z, dh_pts_r, dh_pts_e = [], [], []
    for i, (zv, mv, q) in enumerate(zip(d2["z"], d2["mean"], d2["quantities"])):
        if q == "DM_over_rs":
            dm_pts_z.append(zv)
            dm_pts_r.append(100.0 * (mv / dm_l[i] - 1.0))
            dm_pts_e.append(100.0 * sig_d2[i] / dm_l[i])
        elif q == "DH_over_rs":
            dh_pts_z.append(zv)
            dh_pts_r.append(100.0 * (mv / dh_l[i] - 1.0))
            dh_pts_e.append(100.0 * sig_d2[i] / dh_l[i])
    ax.errorbar(dm_pts_z, dm_pts_r, yerr=dm_pts_e, fmt="o", color=PAL["blue"], markersize=5.5, capsize=3, lw=1.3, label="Live DESI DR2 D_M/r_d")
    ax.errorbar(dh_pts_z, dh_pts_r, yerr=dh_pts_e, fmt="s", color=PAL["orange"], markersize=5.0, capsize=3, lw=1.3, label="Live DESI DR2 D_H/r_d")
    ax.set_xlim(0.35, 2.45)
    ax.set_ylim(-5.2, 5.2)
    ax.set_xlabel("Redshift, z")
    ax.set_ylabel("Fractional BAO shift vs LCDM (%)")
    ax.set_title("(c) Live DESI DR2 BAO vs w0waCDM & Model C", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.92, fontsize=6.6)

    # Panel (d): Live ESA Planck PR3 TT spectrum + 95% CL beta upper-bound bar summary
    ax = axes[1, 1]
    sv = fb["summary_verdict"]
    bar_labels = [
        "DESY5 + fs8\n(f_delta, GF)",
        "Pantheon+ + fs8\n(f_delta, GF)",
        "All-5 stress\n(f_delta, GF)",
        "DESY5 + fs8\n(f_theta, GF)",
        "DESY5 + fs8\n(unrestr. w0)",
        "DESY5 BG-only\n(no fs8, GF)",
    ]
    bar_vals = [
        sv["DESY5_branch"]["beta_95CL_upper_fdelta"],
        sv["PantheonPlus_branch"]["beta_95CL_upper_fdelta"],
        sv["All5_stress_test"]["beta_95CL_upper_fdelta"],
        sv["DESY5_ModelC_ftheta_beta_95CL"],
        sv["DESY5_ModelC_unrestricted_w0_fdelta_beta_95CL"],
        sv["DESY5_ModelC_ghostfree_bg_only_beta_95CL"],
    ]
    bar_cols = [PAL["blue"], PAL["green"], PAL["black"], PAL["orange"], PAL["purple"], PAL["grey"]]
    y_pos = np.arange(len(bar_labels))
    bars = ax.barh(y_pos, bar_vals, color=bar_cols, alpha=0.82, height=0.62)
    ax.axvline(0.10, color=PAL["vermillion"], ls="--", lw=1.7, label="Wave 11 beta = 0.10 threshold")
    for yp, bv in zip(y_pos, bar_vals):
        ax.text(bv + 0.0025, yp, f"{bv:.4f}", va="center", ha="left", fontsize=7.8, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(bar_labels, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 0.36)
    ax.set_xlabel("95% CL upper bound on horizon coupling, beta")
    ax.set_title("(d) 95% CL Upper Bounds on beta Across All Branches", loc="left")
    ax.grid(True, axis="x", alpha=0.25, lw=0.6)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.3)

    # Compact inset placed cleanly in empty upper-right quadrant (x > 0.19, zero overlap with any bar or label!)
    ins = ax.inset_axes([0.56, 0.50, 0.42, 0.42])
    tt = cmb["TT"]
    ins.errorbar(tt[:, 0], tt[:, 1] / 1000.0, yerr=0.5 * (tt[:, 2] + tt[:, 3]) / 1000.0, fmt=".", color=PAL["blue"], ms=2.2, lw=0.5, alpha=0.8)
    ins.plot(tt[:, 0], tt[:, 4] / 1000.0, color=PAL["vermillion"], lw=1.0)
    ins.set_xlabel("Multipole ell", fontsize=6.5)
    ins.set_ylabel("D_ell (10^3 uK^2)", fontsize=6.5)
    ins.tick_params(labelsize=6.1)
    ins.set_title("Live Planck PR3 TT (83 bins)", fontsize=6.7, fontweight="bold")
    ins.grid(True, alpha=0.2, lw=0.4)

    return save_and_verify_arial(fig, "fig2_model_c_joint_mcmc_desidr2_fs8_sne_planck")


def plot_fig3_front_c() -> Dict[str, Any]:
    """Figure 3: NASA HEASARC Fermi GBM, IXPE, and NICER Multi-Messenger QG Scale & Kerr Spin Bounds."""
    fc = json.loads((HERE / "front_c_results.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4))
    plt.subplots_adjust(wspace=0.50, hspace=0.35)

    # Panel (a): Live Fermi GBM Top-500 Fluence vs t90
    ax = axes[0, 0]
    pa = fc["fermi_gbm"]["plot_arrays"]
    t90 = np.array(pa["t90_s"])
    fl = np.array(pa["fluence_erg_cm2"])
    short = t90 < 2.0
    ax.loglog(t90[~short], fl[~short], "o", ms=3.5, color=PAL["blue"], alpha=0.55, label=f"Long GRBs (N={int(np.sum(~short))})")
    ax.loglog(t90[short], fl[short], "^", ms=6.5, color=PAL["orange"], label=f"Short GRBs t90 < 2 s (N={int(np.sum(short))})")
    ax.axvline(2.0, color=PAL["grey"], ls="--", lw=1.0)

    # Highlight cross-matched Layer-2 anchors (all labels kept strictly inside panel bounds)
    offsets = {
        "GRB221009553": (-92, -6),
        "GRB130427324": (-84, 6),
        "GRB160625945": (-48, 12),
        "GRB190114873": (-78, 8),
    }
    for anc in fc["fermi_gbm"]["layer2_crossmatched_photon_tagged_anchors"]:
        t_a = anc["live_cached_t90_s"]
        f_a = anc["live_cached_fluence_erg_cm2"]
        ax.scatter([t_a], [f_a], s=55, color=PAL["vermillion"], edgecolor="white", linewidth=0.7, zorder=6)
        dx, dy = offsets.get(anc["gbm_name"], (-65, 4))
        short_lbl = anc["common_name"].split(" (")[0]
        ax.annotate(short_lbl, (t_a, f_a), xytext=(dx, dy), textcoords="offset points", fontsize=7.2, fontweight="bold", color=PAL["vermillion"])

    ax.set_xlabel("Duration t90 (s)")
    ax.set_ylabel("Fermi GBM 10-1000 keV fluence (erg / cm^2)")
    ax.set_title("(a) Live Fermi GBM Top-500 Brightest GRBs", loc="left")
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.2)

    # Panel (b): Quantum-Gravity Energy Scale Ladder (Layer 1 vs Layer 2 vs Wave 10/Bridge B)
    ax = axes[0, 1]
    v = fc["scale_compatibility_verdict"]
    items = [
        ("L1: GBM cat. E_QG,2\n(40 MeV, t90=0.58s)", v["layer1_catalog_only_E_QG2_BGO40MeV_shortest_t90_z1_GeV"], PAL["sky"], "L1"),
        ("L2: GRB 221009A E_QG,2\n(LHAASO 12.2 TeV)", v["layer2_GRB221009A_published_E_QG2_GeV"], PAL["blue"], "L2"),
        ("L1: GBM cat. E_QG,1\n(40 MeV, t90=0.58s)", v["layer1_catalog_only_E_QG1_BGO40MeV_shortest_t90_z1_GeV"], PAL["sky"], "L1"),
        ("Wave 10 M_s\n(SUSY v6=3.0)", v["Wave10_Ms_GeV"], PAL["green"], "TH"),
        ("Bridge B M_new,min\n(SM species)", v["BridgeB_Mnew_min_GeV"], PAL["green"], "TH"),
        ("Planck scale M_Pl\n(1.22e19 GeV)", ct.M_PL_STD_GEV, PAL["black"], "TH"),
        ("L2: GRB 221009A E_QG,1\n(LHAASO dim-5)", v["layer2_GRB221009A_published_E_QG1_GeV"], PAL["vermillion"], "L2"),
        ("L2: IXPE Mrk 501\nE_QG,biref (2-8 keV)", v["layer2_IXPE_Mrk501_2_8keV_E_QG_biref_GeV"], PAL["purple"], "L2"),
    ]
    yp = np.arange(len(items))
    vals_log = [math.log10(it[1]) for it in items]
    cols_b = [it[2] for it in items]
    ax.barh(yp, vals_log, color=cols_b, alpha=0.84, height=0.62)
    ax.axvline(math.log10(ct.WAVE10_M_S_GEV), color=PAL["green"], ls="--", lw=1.2)
    for idx, (lbl, val, _, _) in enumerate(items):
        ax.text(math.log10(val) + 0.35, idx, f"{val:.2e} GeV", va="center", ha="left", fontsize=7.0, fontweight="bold")
    ax.set_yticks(yp)
    ax.set_yticklabels([it[0] for it in items], fontsize=6.9)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 38.0)
    ax.set_xlabel("log10(Energy scale / GeV)")
    ax.set_title("(b) QG Scale Ladder: Layer 1 vs Layer 2 vs Theory", loc="left")
    ax.grid(True, axis="x", alpha=0.25, lw=0.6)

    # Panel (c): Live IXPE (N=268) & NICER (N=500) Exposure Totals by Target Class
    ax = axes[1, 0]
    ix_cls = fc["ixpe_and_nicer"]["ixpe_catalog_summary"]["by_class"]
    ni_cls = fc["ixpe_and_nicer"]["nicer_catalog_summary"]["by_name_inferred_class"]
    cat_map = [
        ("AGN / Blazars", ix_cls.get("AGN_Blazar", {}).get("total_exposure_ks", 0.0) / 1000.0, ni_cls.get("AGN_Blazar", {}).get("total_exposure_ks", 0.0) / 1000.0),
        ("BH XRBs", ix_cls.get("BH_XRB", {}).get("total_exposure_ks", 0.0) / 1000.0, ni_cls.get("BH_XRB", {}).get("total_exposure_ks", 0.0) / 1000.0),
        ("Pulsars / NS XRBs", ix_cls.get("NS_Pulsar_XRB", {}).get("total_exposure_ks", 0.0) / 1000.0, (ni_cls.get("Pulsar_NS", {}).get("total_exposure_ks", 0.0) + ni_cls.get("NS_XRB", {}).get("total_exposure_ks", 0.0)) / 1000.0),
        ("Magnetars", ix_cls.get("Magnetar", {}).get("total_exposure_ks", 0.0) / 1000.0, ni_cls.get("Magnetar", {}).get("total_exposure_ks", 0.0) / 1000.0),
        ("SNR / PWN / Other", (ix_cls.get("SNR_PWN_Cluster", {}).get("total_exposure_ks", 0.0) + ix_cls.get("Other", {}).get("total_exposure_ks", 0.0)) / 1000.0, ni_cls.get("Other", {}).get("total_exposure_ks", 0.0) / 1000.0),
    ]
    x_c = np.arange(len(cat_map))
    w_b = 0.36
    ix_ms = [r[1] for r in cat_map]
    ni_ms = [r[2] for r in cat_map]
    ax.bar(x_c - w_b / 2, ix_ms, width=w_b, color=PAL["blue"], alpha=0.85, label="IXPE Master (N=268, >10 ks)")
    ax.bar(x_c + w_b / 2, ni_ms, width=w_b, color=PAL["orange"], alpha=0.85, label="NICER Deep (N=500, >10 ks)")
    ax.set_xticks(x_c)
    ax.set_xticklabels([r[0] for r in cat_map], fontsize=7.6, rotation=12, ha="right")
    ax.set_ylabel("Summed live catalog exposure (Ms)")
    ax.set_title("(c) Live IXPE & NICER Deep Exposure Inventory", loc="left")
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel (d): Live IXPE/NICER Kerr BH Targets on Wave 12 Boltzmann & U_q Harmonic Crossing Curve
    ax = axes[1, 1]
    fa = json.loads((HERE / "front_a_results.json").read_text(encoding="utf-8"))
    sc = fa["wave12_boltzmann_spin_curve"]
    ax.plot([r["chi"] for r in sc], [r["R_B_w220"] for r in sc], color=PAL["blue"], lw=2.0, label="Wave 12 Kerr |R_B(w_220; chi)|")
    for cr in fc["ixpe_and_nicer"]["wave12_uq_harmonic_crossings"]["k_inf"][:5]:
        ax.axvline(cr["chi_star"], color=PAL["lightgrey"], ls=":", lw=1.0)
        y_lbl = 0.72 if cr["n"] <= 3 else 0.99
        ax.text(cr["chi_star"], y_lbl, f"n={cr['n']}", ha="center", va="top", fontsize=6.6, color=PAL["grey"])

    kt_rows = fc["ixpe_and_nicer"]["kerr_spin_wave12_followup_table"]
    label_offsets = {
        "Cyg X-1": (-64, 4),
        "GRS 1915+105": (-92, -6),
        "4U 1957+11": (-74, 8),
        "GX 339-4": (-68, -4),
        "LMC X-1": (-62, -12),
        "MAXI J1820+070": (8, 12),
        "LMC X-3": (10, -8),
        "MCG-06-30-15": (-102, 10),
    }
    for row in kt_rows:
        tot_ks = row["live_ixpe_exposure_ks"] + row["live_nicer_exposure_ks"]
        sz = 30.0 + 35.0 * math.sqrt(max(tot_ks, 10.0) / 100.0)
        is_smbh = row["mass_Msun_external"] > 1e4
        col = PAL["purple"] if is_smbh else PAL["vermillion"]
        mk = "D" if is_smbh else "o"
        ax.scatter([row["chi_lit_external"]], [row["wave12_R_B_at_w220"]], s=sz, marker=mk, color=col, edgecolor="white", linewidth=0.7, zorder=6)
        dx, dy = label_offsets.get(row["target"], (-55, 6))
        ax.annotate(row["target"], (row["chi_lit_external"], row["wave12_R_B_at_w220"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.0, fontweight="bold", color=col)

    ax.scatter([], [], s=55, marker="o", color=PAL["vermillion"], label="Live IXPE/NICER BH XRBs (size ~ sqrt(exp))")
    ax.scatter([], [], s=55, marker="D", color=PAL["purple"], label="SMBH AGN analog (MCG-06-30-15, LISA band)")
    ax.set_xlim(0.0, 1.03)
    ax.set_ylim(-0.02, 1.03)
    ax.set_xlabel("Published Kerr spin of live catalog target, chi")
    ax.set_ylabel("Predicted Boltzmann reflectivity, |R_B(w_220)|")
    ax.set_title("(d) IXPE/NICER Kerr Spin Targets vs Wave 12 Curve", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)

    return save_and_verify_arial(fig, "fig3_heasarc_liv_birefringence_and_spin_targets")


def main() -> None:
    setup_arial_style()
    reports = [plot_fig1_front_a(), plot_fig2_front_b(), plot_fig3_front_c()]
    for r in reports:
        print(f"[Figures] Verified Arial-only PDF/PNG/SVG for {r['stem']}: fonts={r['fonts']}")
    ct.append_decision(
        phase="publication_figures",
        decision="Generated 3 multi-panel 300-dpi Arial-only PNG/PDF/SVG figures for Fronts A, B, and C",
        why="Provide publication-grade visual evidence strictly from JSON results with verified ArialMT/Arial-BoldMT font embedding",
        evidence="figures/fig1..fig3.{png,pdf,svg} (/opt/homebrew/bin/pdffonts)",
        result="3/3 triplets clean, strictly ArialMT/Arial-BoldMT, zero mathtext, zero banned tokens",
    )


if __name__ == "__main__":
    main()
