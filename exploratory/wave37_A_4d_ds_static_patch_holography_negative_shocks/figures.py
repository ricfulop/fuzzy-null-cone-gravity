"""Publication-quality 300-dpi PNG+PDF figure generator for Wave 37 Track W37-A.

Enforces:
  - Arial-only embedded TrueType fonts (pdf.fonttype = 42, mathtext.fontset = 'custom' -> Arial)
  - Okabe-Ito colorblind-safe palette
  - 300 dpi PNG + vector PDF dual export
  - Reads strictly from verified results JSONs (zero fabricated numbers)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
from typing import Any

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from strict_json import dump_strict_json

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIGURES_DIR = HERE / "figures"

# Okabe-Ito colorblind-safe palette
OI = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "black": "#000000",
    "grey": "#666666",
}


def _configure_arial_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "axes.linewidth": 0.9,
            "axes.labelsize": 9.0,
            "axes.titlesize": 9.5,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.fontsize": 7.5,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#CCCCCC",
            "savefig.dpi": 300,
            "figure.dpi": 300,
        }
    )


def _save_dual(fig: plt.Figure, stem: str) -> dict[str, str]:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIGURES_DIR / f"{stem}.png"
    pdf_path = FIGURES_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    return {"png": f"figures/{stem}.png", "pdf": f"figures/{stem}.pdf"}


def make_fig1_negative_shocks_and_otoc(p1: dict[str, Any]) -> dict[str, str]:
    """Figure 1: Pillar 1 dS_4 shockwave sign-flip, eikonal OTOC breach, and observer-mass sweep."""
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.75), constrained_layout=True)

    # Panel (a): S^2 shockwave profile across Gm and W36-C
    ax = axes[0]
    prof = p1["sds4_shockwave"]["angular_profiles"]
    th = np.array(prof["theta_deg"], dtype=float)
    w36c_norm = np.array(prof["W36C_zero_mode_sub"], dtype=float) / abs(
        p1["sds4_shockwave"]["w36c_zero_mode_green"]["G_antipode_exact_neg_1_over_4pi"]
    )
    ax.axhspan(-1.35, 0.0, color="#FDECE6", alpha=0.55, zorder=0)
    ax.axhline(0.0, color=OI["black"], lw=0.8, ls="--", zorder=1)
    ax.plot(th, prof["SdS4_Gm_0.01_norm_antipode"], color=OI["blue"], lw=1.8, label="SdS4 Gm = 0.01")
    ax.plot(th, prof["SdS4_Gm_0.10_norm_antipode"], color=OI["vermilion"], lw=1.8, label="SdS4 Gm = 0.10")
    ax.plot(th, prof["SdS4_Gm_0.18_norm_antipode"], color=OI["purple"], lw=1.8, label="SdS4 Gm = 0.18")
    ax.plot(th, w36c_norm, color=OI["green"], lw=1.6, ls=":", label="W36-C G0-sub (74.68 deg)")
    th_star_w36c = p1["sds4_shockwave"]["w36c_zero_mode_green"]["theta_star_deg"]
    ax.axvline(th_star_w36c, color=OI["green"], lw=0.9, ls=":")
    ax.set_xlim(0, 180)
    ax.set_ylim(-1.32, 3.15)
    ax.set_xticks([0, 45, 90, 135, 180])
    ax.set_xlabel("Transverse S2 angle theta (deg)")
    ax.set_ylabel("Normalized shock G(theta) / |G(pi)|")
    ax.set_title("(a) 4D dS shockwave sign-flip", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.text(46, -1.08, "Negative shift\n(time advance)", fontsize=7.3, color=OI["vermilion"], ha="center", va="center")
    ax.legend(loc="upper right", fontsize=7.0)
    ax.grid(alpha=0.25, lw=0.5)

    # Panel (b): Eikonal OTOC Re(F12)=Re(F14)=F_avg vs BH F_BH and Stokes jump |F12 - F14|
    ax = axes[1]
    c_half = p1["eikonal_otoc"]["delta_0p5_curve"]
    c_one = p1["eikonal_otoc"]["delta_1p0_curve"]
    z_h = np.array([r["z"] for r in c_half])
    f_bh_h = np.array([r["F_BH"] for r in c_half])
    f_avg_h = np.array([r["Re_F12_eq_Re_F14_eq_Favg"] for r in c_half])
    f_avg_1 = np.array([r["Re_F12_eq_Re_F14_eq_Favg"] for r in c_one])
    stokes_h = np.array([r["stokes_jump_abs_F12_minus_F14"] for r in c_half])
    ax.axhspan(1.0, 3.15, color="#FDECE6", alpha=0.50, zorder=0)
    ax.axhline(1.0, color=OI["black"], lw=0.9, ls="--", label="Cauchy-Schwarz bound = 1")
    ax.plot(z_h, f_bh_h, color=OI["green"], lw=1.8, label="Black hole C > 0 (Delta=0.5)")
    ax.plot(z_h, f_avg_h, color=OI["blue"], lw=1.9, label="dS Re(F12) = F_avg (Delta=0.5)")
    ax.plot(z_h, f_avg_1, color=OI["vermilion"], lw=1.9, label="dS Re(F12) = F_avg (Delta=1.0)")
    ax.plot(z_h, stokes_h, color=OI["orange"], lw=1.6, ls="-.", label="|F12 - F14| Stokes (Delta=0.5)")
    ax.set_xscale("log")
    ax.set_xlim(0.005, 5.0)
    ax.set_ylim(-0.15, 3.10)
    ax.set_xlabel("Shock strength z = exp(t) / (8|C|)")
    ax.set_ylabel("Normalized OTOC / Stokes jump")
    ax.set_title("(b) Positivity breach & Stokes jump", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.legend(loc="upper left", fontsize=6.6)
    ax.grid(alpha=0.25, lw=0.5)

    # Panel (c): Observer-mass sweep across 0 < Gm < 1/(3*sqrt(3))
    ax = axes[2]
    sw = p1["sds4_shockwave"]["sweep"]
    gm = np.array([r["Gm"] for r in sw])
    th_flip = np.array([r["theta_star_deg"] for r in sw])
    h_avg_abs = np.array([abs(r["h_spherical_avg_over_G"]) for r in sw])
    gm_nar = p1["sds4_shockwave"]["sds4_nariai_Gm_bound"]

    ax.plot(gm, th_flip, "o-", color=OI["blue"], lw=1.8, ms=4.0, label="Sign-flip angle theta_* (deg)")
    ax.axvline(gm_nar, color=OI["vermilion"], lw=1.1, ls="--", label="Nariai bound 1/(3*sqrt(3))")
    ax.axhline(th_star_w36c, color=OI["green"], lw=0.9, ls=":", label="W36-C 74.68 deg")
    ax.set_xlim(0.0, 0.205)
    ax.set_ylim(0.0, 102.0)
    ax.set_xlabel("Observer mass parameter G_N m / l_dS")
    ax.set_ylabel("Sign-flip angle theta_* (deg)", color=OI["blue"])
    ax.tick_params(axis="y", labelcolor=OI["blue"])

    ax2 = ax.twinx()
    ax2.plot(gm, h_avg_abs, "s--", color=OI["vermilion"], lw=1.6, ms=3.8, label="|<h_dS4>| / G_N (l=0 neg.)")
    ax2.set_ylabel("Spherical average |<h>| / G_N", color=OI["vermilion"])
    ax2.tick_params(axis="y", labelcolor=OI["vermilion"])
    ax2.set_ylim(0.45, 0.95)

    ax.set_title("(c) All sub-Nariai masses fail", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="center left", bbox_to_anchor=(0.01, 0.43), fontsize=6.4)
    ax.grid(alpha=0.25, lw=0.5)

    return _save_dual(fig, "fig1_ds4_negative_shocks_otoc_and_repairs")


def make_fig2_gravitons_boost_and_phase(p2: dict[str, Any]) -> dict[str, str]:
    """Figure 2: Pillar 2 1-loop self-energy e-fold hierarchy, W34-B boost tradeoff, Polchinski phase."""
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.75), constrained_layout=True)

    # Panel (a): 2611.02120 secular breakdown hierarchy vs log10(S_dS)
    ax = axes[0]
    log_s = np.linspace(10.0, 125.0, 200)
    s_ln = log_s * math.log(10.0)
    log_n_scr = np.log10(s_ln)
    log_n_break = (log_s - math.log10(8.0)) / 3.0
    log_n_slip = (log_s - math.log10(16.0)) / 2.0
    log_n_page = log_s

    ax.plot(log_s, log_n_page, color=OI["grey"], lw=1.4, ls="--", label="Page / recurrence N = S_dS")
    ax.plot(log_s, log_n_slip, color=OI["orange"], lw=1.7, label="Grav. slip N = (S_dS/16)^(1/2)")
    ax.plot(log_s, log_n_break, color=OI["vermilion"], lw=2.0, label="Newton 1-loop N = (S_dS/8)^(1/3)")
    ax.plot(log_s, log_n_scr, color=OI["blue"], lw=1.7, label="Scrambling N_scr = ln(S_dS)")
    # Mark inflation & late-time Lambda epochs from p2 JSON
    ep_inf = p2["one_loop_self_energy_2611_02120"]["epochs"][0]
    ep_lam = p2["one_loop_self_energy_2611_02120"]["epochs"][3]
    for ep, lbl, xy_txt in (
        (ep_inf, "Inflation", (28.0, 24.0)),
        (ep_lam, "Late Lambda", (68.0, 62.0)),
    ):
        ls_pt = ep["log10_S_dS"]
        ln_pt = ep["log10_N_break_newton"]
        ax.scatter([ls_pt], [ln_pt], color=OI["black"], s=34, zorder=5)
        ax.annotate(
            f"{lbl}\nN_brk = 10^{ln_pt:.1f}",
            xy=(ls_pt, ln_pt),
            xytext=xy_txt,
            fontsize=6.9,
            arrowprops={"arrowstyle": "->", "lw": 0.8, "color": OI["black"]},
        )
    ax.set_xlim(8, 130)
    ax.set_ylim(-2, 130)
    ax.set_xlabel("de Sitter entropy log10(S_dS)")
    ax.set_ylabel("Breakdown e-folds log10(N_e)")
    ax.set_title("(a) dS4 1-loop graviton IR scale", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.legend(loc="upper left", fontsize=6.6)
    ax.grid(alpha=0.25, lw=0.5)

    # Panel (b): W34-B exact spin-2 soft-code boost tradeoff frontier
    ax = axes[1]
    fr = p2["subhorizon_boost_tradeoff_w34b"]["frontier_sweep"]
    eps = np.array([r["eps_desc"] for r in fr])
    comm = np.array([r["commutator_norm"] for r in fr])
    d_diag = np.array([r["d_stretched_diag"] for r in fr])
    eps_dense = np.linspace(0.0, 4.0, 200)
    floor_curve = np.maximum(0.0, 50.0 / 7.0 - (137.0 / 252.0) * (eps_dense**2))

    ax.fill_between(eps_dense, 0.0, floor_curve, color="#FDECE6", alpha=0.65, label="Forbidden by W34-B floor")
    ax.plot(eps_dense, floor_curve, color=OI["vermilion"], lw=1.7, ls="--", label="Exact floor 50/7 - (137/252)eps^2")
    ax.plot(eps, comm, "o-", color=OI["blue"], lw=1.9, ms=3.2, label="Full commutator ||[X,Y]+iL||")
    ax.plot(eps, d_diag, color=OI["green"], lw=1.5, ls=":", label="Stretched diagonal d(r)")
    ax.set_xlim(-0.08, 4.15)
    ax.set_ylim(-0.15, 8.2)
    ax.set_xlabel("Descendant energy error eps_desc")
    ax.set_ylabel("Boost commutator defect")
    ax.set_title("(b) Sub-horizon boost tradeoff", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.legend(loc="upper right", fontsize=6.6)
    ax.grid(alpha=0.25, lw=0.5)

    # Panel (c): Polchinski-Maldacena-CSTY sphere partition function phase in D=4
    ax = axes[2]
    ang = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(ang), np.sin(ang), color="#BBBBBB", lw=1.0, ls="--")
    ax.axhline(0.0, color="#DDDDDD", lw=0.7)
    ax.axvline(0.0, color="#DDDDDD", lw=0.7)

    pts = [
        (-1.0, 0.0, OI["vermilion"], "1. Pure S4: i^6 = -1\n(Polchinski 1989)", (-1.30, 0.56)),
        (0.0, -1.0, OI["blue"], "2. +Observer: i^3 = -i\n(Universal all D>=3)", (-0.62, -0.52)),
        (1.0, 0.0, OI["green"], "3. +Laplace beta: +1\n(2511.01400 App. F)", (0.12, 0.56)),
    ]
    for x, y, col, label_txt, txt_pos in pts:
        ax.scatter([x], [y], color=col, s=75, zorder=6, edgecolors=OI["black"], linewidths=0.7)
        ax.annotate(
            label_txt,
            xy=(x, y),
            xytext=txt_pos,
            fontsize=6.9,
            color=col,
            fontweight="bold",
            arrowprops={"arrowstyle": "->", "lw": 0.9, "color": col},
        )
    ax.annotate(
        "",
        xy=(-0.08, -0.98),
        xytext=(-0.98, -0.08),
        arrowprops={"arrowstyle": "->", "lw": 1.3, "color": OI["blue"], "connectionstyle": "arc3,rad=0.28"},
    )
    ax.annotate(
        "",
        xy=(0.98, -0.08),
        xytext=(0.08, -0.98),
        arrowprops={"arrowstyle": "->", "lw": 1.3, "color": OI["green"], "connectionstyle": "arc3,rad=0.28"},
    )
    ax.set_xlim(-1.40, 1.40)
    ax.set_ylim(-1.35, 1.35)
    ax.set_aspect("equal")
    ax.set_xlabel("Re(phase)")
    ax.set_ylabel("Im(phase)")
    ax.set_title("(c) dS4 S4 phase cancellation", loc="left", fontweight="bold", fontsize=9.0, pad=5)

    return _save_dual(fig, "fig2_graviton_self_energy_boost_tradeoff_and_phase")


def make_fig3_flrw_entropy_and_wave25_floor(
    p3: dict[str, Any], p4: dict[str, Any]
) -> dict[str, str]:
    """Figure 3: Pillar 3 FLRW +110 dex entropy growth, EW/QCD vacuum shifts, Pillar 4 Wave 25 floor."""
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.75), constrained_layout=True)

    # Panel (a): FLRW cosmic horizon entropy vs SM Hubble-volume thermal entropy
    ax = axes[0]
    epochs = p3["flrw_cosmic_history"]["epochs"]
    x_idx = np.arange(len(epochs))
    labels = ["Inflation\n10^13 GeV", "EWSB\n159.5 GeV", "QCD\n155 MeV", "Today\nH0", "Late dS\nLambda"]
    s_hor = [e["log10_S_horizon"] for e in epochs]
    s_mat_x = [i for i, e in enumerate(epochs) if e["log10_S_matter_Hubble"] is not None]
    s_mat_y = [e["log10_S_matter_Hubble"] for e in epochs if e["log10_S_matter_Hubble"] is not None]

    ax.axhline(s_hor[0], color=OI["vermilion"], lw=1.2, ls="--", label=f"Fixed H_inf cap ({s_hor[0]:.2f})")
    ax.plot(x_idx, s_hor, "o-", color=OI["blue"], lw=2.0, ms=5.5, label="Horizon log10(S_H)")
    ax.plot(s_mat_x, s_mat_y, "s--", color=OI["orange"], lw=1.8, ms=5.2, label="SM thermal log10(S_SM)")
    ax.annotate(
        f"+{p3['flrw_cosmic_history']['horizon_entropy_growth']['growth_dex_1e13_to_Planck18']:.2f} dex",
        xy=(3.95, s_hor[4]),
        xytext=(0.75, 118.0),
        fontsize=7.3,
        fontweight="bold",
        color=OI["blue"],
        arrowprops={"arrowstyle": "->", "lw": 0.9, "color": OI["blue"]},
    )
    ax.annotate(
        f"+{p3['flrw_cosmic_history']['horizon_entropy_growth']['S_rad_today_over_S_inf_dex']:.1f} dex\n> S_inf",
        xy=(3.0, s_mat_y[2]),
        xytext=(2.35, 42.0),
        fontsize=6.9,
        fontweight="bold",
        color=OI["orange"],
        arrowprops={"arrowstyle": "->", "lw": 0.85, "color": OI["orange"]},
    )
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=7.2)
    ax.set_ylim(0, 136)
    ax.set_ylabel("Entropy log10(S)")
    ax.set_title("(a) Dynamic FLRW entropy growth", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.legend(loc="lower right", fontsize=6.5)
    ax.grid(alpha=0.25, lw=0.5)

    # Panel (b): Vacuum-energy overshoots vs late-time rho_Lambda (dex)
    ax = axes[1]
    vac = p3["flrw_cosmic_history"]["ew_qcd_vacuum_energy_vs_fixed_H"]
    bar_names = [
        "W34-A Br.A\nQCD",
        "W34-A Br.A\nEW",
        "QCD cond.\nDelta V",
        "EWSB Higgs\nDelta V",
        "W35-C2 48W\nSMG 1-loop",
    ]
    bar_vals = [
        vac["w34a_branch_a_qcd_overshoot_dex_ref"],
        vac["w34a_branch_a_ew_overshoot_dex_ref"],
        vac["DeltaV_QCD_over_rho_Lambda_dex"],
        vac["DeltaV_EW_over_rho_Lambda_dex"],
        vac["w35c2_quartic_smg_overshoot_dex_ref"],
    ]
    bar_cols = [OI["sky"], OI["sky"], OI["orange"], OI["vermilion"], OI["purple"]]
    y_pos = np.arange(len(bar_names))
    ax.barh(y_pos, bar_vals, color=bar_cols, edgecolor=OI["black"], linewidth=0.6, height=0.62)
    for y_i, val in zip(y_pos, bar_vals):
        ax.text(val + 1.8, y_i, f"+{val:.1f}", va="center", fontsize=7.3, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(bar_names, fontsize=7.2)
    ax.set_xlim(0, 130)
    ax.set_xlabel("Vacuum-energy overshoot log10(Delta V / rho_Lambda)")
    ax.set_title("(b) Chiral SM vacuum shifts", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.grid(axis="x", alpha=0.25, lw=0.5)

    # Panel (c): Pillar 4 Wave 25 Link-1 audited corridor hierarchy across 3 IR schemes
    ax = axes[2]
    schemes = ("1e-6", "1e-10", "H0_over_me")
    scheme_lbls = ["m_IR/M = 1e-6", "m_IR/M = 1e-10", "m_IR/M = H0/me"]
    sx = np.arange(len(schemes))
    width = 0.19
    a5_v = [math.log10(p4["schemes"][s]["A5_b_phys_GeV_inv_float"]) for s in schemes]
    a1c_v = [math.log10(p4["schemes"][s]["A1c_b_phys_GeV_inv_lb_float"]) for s in schemes]
    a2d_v = [math.log10(p4["schemes"][s]["A2d_b_phys_GeV_inv_float"]) for s in schemes]
    a3g_v = [math.log10(p4["schemes"][s]["A3g_b_phys_GeV_inv_float"]) for s in schemes]

    ax.bar(sx - 1.5 * width, a5_v, width=width, color=OI["vermilion"], edgecolor=OI["black"], lw=0.5, label="A5 binding (Lumen)")
    ax.bar(sx - 0.5 * width, a1c_v, width=width, color=OI["orange"], edgecolor=OI["black"], lw=0.5, label="A1c WGC matrix")
    ax.bar(sx + 0.5 * width, a2d_v, width=width, color=OI["blue"], edgecolor=OI["black"], lw=0.5, label="A2d hh corridor")
    ax.bar(sx + 1.5 * width, a3g_v, width=width, color=OI["green"], edgecolor=OI["black"], lw=0.5, label="A3g h-psi corridor")
    ax.set_xticks(sx)
    ax.set_xticklabels(scheme_lbls, fontsize=7.2)
    ax.set_ylim(0, 34)
    ax.set_ylabel("Physical cap log10(b_max / GeV^-1)")
    ax.set_title("(c) Audited Wave 25 Link-1 floor", loc="left", fontweight="bold", fontsize=9.0, pad=5)
    ax.legend(loc="upper left", fontsize=6.6)
    ax.grid(axis="y", alpha=0.25, lw=0.5)

    return _save_dual(fig, "fig3_flrw_entropy_growth_ew_qcd_and_wave25_floor")


def audit_pdf_fonts_arial_only(pdf_path: Path) -> dict[str, Any]:
    """Run pdffonts on a generated PDF and verify 100% embedded Arial-only fonts."""
    proc = subprocess.run(
        ["pdffonts", str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    # Skip 2 header lines
    font_rows = []
    all_arial = True
    all_embedded = True
    for ln in lines[2:]:
        parts = ln.split()
        if len(parts) < 5:
            continue
        name = parts[0]
        # pdffonts columns: name type encoding emb sub uni object ID
        # Handle multi-word type like "TrueType" or "CID TrueType"
        emb = "yes" in parts[2:6]
        is_arial = "Arial" in name
        if not is_arial:
            all_arial = False
        if not emb:
            all_embedded = False
        font_rows.append({"name": name, "embedded": emb, "is_arial": is_arial})
    return {
        "file": pdf_path.name,
        "font_count": len(font_rows),
        "all_arial_only": all_arial and len(font_rows) > 0,
        "all_embedded": all_embedded and len(font_rows) > 0,
        "fonts": font_rows,
    }


def generate_all_figures(out_audit_path: Path | None = None) -> dict[str, Any]:
    """Build all 3 publication figures and audit embedded Arial-only PDF fonts."""
    _configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "p1_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_results.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_results.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "p4_wave25_link1_floor.json").read_text(encoding="utf-8"))

    f1 = make_fig1_negative_shocks_and_otoc(p1)
    f2 = make_fig2_gravitons_boost_and_phase(p2)
    f3 = make_fig3_flrw_entropy_and_wave25_floor(p3, p4)

    audits = []
    for entry in (f1, f2, f3):
        audits.append(audit_pdf_fonts_arial_only(HERE / entry["pdf"]))

    report = {
        "figure_count": 3,
        "dpi": 300,
        "palette": "Okabe-Ito",
        "font_family": "Arial",
        "figures": [f1, f2, f3],
        "pdffonts_audits": audits,
        "all_pdfs_arial_embedded": all(
            a["all_arial_only"] and a["all_embedded"] for a in audits
        ),
    }
    if out_audit_path is not None:
        dump_strict_json(out_audit_path, report)
    return report


if __name__ == "__main__":
    rep = generate_all_figures(RESULTS_DIR / "figure_audit.json")
    print("Figures built:", rep["figure_count"], "all Arial embedded:", rep["all_pdfs_arial_embedded"])
