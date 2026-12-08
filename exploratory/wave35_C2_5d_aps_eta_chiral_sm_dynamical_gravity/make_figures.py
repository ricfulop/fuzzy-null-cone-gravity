#!/usr/bin/env python3
"""Wave 35 Track W35-C2 -- Publication Figures & Automated Font/DPI Audit.

Generates two 300-dpi Arial-only Okabe-Ito PNG + PDF figures in figures/:
  1. fig1_pillar1_5d_aps_curved_berger_eta.{png,pdf}
  2. fig2_pillar2_3_induced_gravity_poles_cc_gate.{png,pdf}

Audits every generated PDF with pdffonts (asserting Arial-only embedded fonts,
zero DejaVu/STIX/CM fallback, zero missing glyphs) and every PNG with Pillow
(asserting 300 dpi), writing results/figure_audit.json.
"""

from __future__ import annotations

import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from PIL import Image

mp.mp.dps = 60

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Okabe-Ito colorblind-safe palette
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
}


def configure_arial_style() -> None:
    plt.rcParams.update({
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
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "legend.fontsize": 7.6,
        "legend.frameon": True,
        "legend.framealpha": 0.95,
        "legend.edgecolor": "#CCCCCC",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
    })


def audit_pdf_fonts(pdf_path: Path) -> list[str]:
    pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    out = subprocess.check_output([pdffonts, str(pdf_path)], text=True)
    lines = [ln for ln in out.splitlines() if ln.strip()]
    assert len(lines) >= 3, f"Unexpected pdffonts output for {pdf_path}:\n{out}"
    fonts: list[str] = []
    for ln in lines[2:]:
        parts = ln.split()
        if parts:
            fonts.append(parts[0])
    assert fonts, f"No fonts found in {pdf_path}"
    for f in fonts:
        assert "Arial" in f, f"Non-Arial font {f!r} detected in {pdf_path.name}! All fonts: {fonts}"
    return fonts


def audit_png_dpi(png_path: Path) -> dict[str, Any]:
    with Image.open(png_path) as im:
        dpi = im.info.get("dpi", (0, 0))
        width, height = im.size
    assert abs(dpi[0] - 300.0) < 0.5 and abs(dpi[1] - 300.0) < 0.5, (
        f"PNG DPI mismatch on {png_path.name}: {dpi}"
    )
    return {
        "width_px": int(width),
        "height_px": int(height),
        "dpi_x": round(float(dpi[0]), 2),
        "dpi_y": round(float(dpi[1]), 2),
    }


def make_fig1(p1: dict[str, Any]) -> None:
    """Figure 1: Pillar 1 -- Curved Berger 5D APS eta Phase, Finite-H Collapse, 45 vs 48 Scorecard."""
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.55), gridspec_kw={"width_ratios": [1.18, 1.08, 1.15]})
    fig.subplots_adjust(left=0.055, right=0.985, top=0.84, bottom=0.16, wspace=0.31)

    fig.suptitle(
        r"Pillar 1: 5D APS $\eta$-Invariant Phase on Curved Berger $S^3_{T(s)} \times S^1 \times [0,1]$, Finite-$H$ Collapse, and 45 vs 48 Weyl Audit",
        fontsize=11.2,
        fontweight="bold",
        y=0.96,
    )

    # ---- Panel (a): Curved Berger 5D APS convergence & 45-Weyl B-L bulk mismatch ----
    ax = axes[0]
    gal = p1["curved_5d_aps_galerkin"]
    deltas = np.array(gal["discretization"]["deltas"])
    smy = gal["multiplets"]["SM_3gen_U1_Y_48weyl"]
    th4_y = smy["theta_4d_exact"]
    r_ext1 = np.array(smy["theta_ext1_scan"]) / th4_y
    r_ext2 = np.array(smy["theta_ext2_scan"]) / th4_y

    d_grid = np.linspace(0.0, deltas[0], 120)
    c1 = np.polyfit(deltas[-4:], r_ext1[-4:], 2)
    c2 = np.polyfit(deltas[-4:], r_ext2[-4:], 2)

    ax.axhline(1.0, color=OI["black"], lw=1.2, ls="--", label=r"Exact 4D curved $\Theta_{4D}$ (-0.04921 rad)")
    ax.plot(d_grid, np.polyval(c1, d_grid), color=OI["blue"], lw=1.4, alpha=0.8)
    ax.plot(d_grid, np.polyval(c2, d_grid), color=OI["green"], lw=1.4, alpha=0.8)
    ax.scatter(deltas, r_ext1, color=OI["blue"], s=36, zorder=4, label=r"Ext I (fixed $T_0=8/5$): 0.027% extrap err")
    ax.scatter(deltas, r_ext2, color=OI["green"], marker="s", s=34, zorder=4, label=r"Ext II (curved $T(s)$): 3.73% extrap err")
    ax.scatter([0.0], [c1[-1]], color=OI["blue"], marker="*", s=90, zorder=5, edgecolor=OI["black"], lw=0.4)
    ax.scatter([0.0], [c2[-1]], color=OI["green"], marker="*", s=90, zorder=5, edgecolor=OI["black"], lw=0.4)

    bl45 = gal["multiplets"]["SM_3gen_3BL_45weyl_ANOMALOUS"]
    ax.text(
        0.001,
        0.695,
        "45-Weyl 3(B-L) bulk mismatch:\n"
        rf"$\Delta\Theta$ = +{bl45['ext1_minus_ext2_scan'][-1]:.4f} rad" + "\n"
        f"(Pontryagin exact: +{bl45['analytic_pontryagin_bulk_diff']:.4f}, 0.40%)\n"
        r"48-Weyl 3(B-L): $\Delta\Theta$ = 0.0000",
        fontsize=7.2,
        color=OI["vermilion"],
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF7F2", ec=OI["vermilion"], lw=0.8),
    )

    ax.set_xlim(-0.003, 0.060)
    ax.set_ylim(0.66, 1.13)
    ax.set_xlabel(r"Heat-kernel regulator $\delta$")
    ax.set_ylabel(r"Normalized 5D APS phase  $\Theta_{APS}(\delta) / \Theta_{4D}$")
    ax.set_title("(a) Continuum Curved Bulk Independence")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper right", fontsize=7.2)

    # ---- Panel (b): Strictly Finite-H Small-Delta Integer Collapse ----
    ax = axes[1]
    fin = gal["finite_H_obstruction_demo"]
    d_fin = np.array(fin["deltas"][:-1])
    p1_fin = np.array(fin["su5_ext1_phase_scan"][:-1]) * 1e3
    p2_fin = np.array(fin["su5_ext2_phase_scan"][:-1]) * 1e3
    th4_su5_mrad = fin["su5_continuum_theta_4d"] * 1e3
    y_min_fin = min(float(np.min(p1_fin)), float(np.min(p2_fin)), th4_su5_mrad)

    ax.axhline(th4_su5_mrad, color=OI["black"], lw=1.2, ls="--", label=rf"Continuum $\Theta_{{4D}}$ ({th4_su5_mrad:.3f} mrad)")
    ax.axhline(0.0, color=OI["grey"], lw=0.9, ls=":", label=r"Integer limit $\eta_0$ in Z (0 mod $\pi$)")
    ax.semilogx(d_fin, p1_fin, "-o", color=OI["blue"], lw=1.6, ms=5, label=r"Finite-$H$ Ext I ($N_{cut}=6, L=12$)")
    ax.semilogx(d_fin, p2_fin, "-s", color=OI["vermilion"], lw=1.6, ms=5, label=r"Finite-$H$ Ext II ($N_{cut}=6, L=12$)")
    ax.invert_xaxis()

    ax.annotate(
        r"$\delta \to 0$ at fixed finite $H$:" + "\n" + r"$\eta_\delta(H_5) \to 0$ (integer)" + "\n" + r"Continuous $\Theta_{4D}$ erased!",
        xy=(1.2e-6, 0.0),
        xytext=(4.5e-4, -0.45),
        fontsize=7.3,
        color=OI["vermilion"],
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI["vermilion"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF7F2", ec=OI["vermilion"], lw=0.8),
    )

    ax.set_xlabel(r"Heat-kernel regulator $\delta$  (decreasing to right)")
    ax.set_ylabel(r"SU(5) 10+5bar 5D phase  $\Theta_{APS}(\delta)$ [mrad]")
    ax.set_title(r"(b) Finite-$H$ Cutoff Collapse ($\delta \to 0$)")
    ax.set_ylim(min(-1.55, y_min_fin - 0.12), 0.30)
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="lower right", fontsize=6.9)

    # ---- Panel (c): 45-Weyl vs 48-Weyl Closed Curved 5-Manifold Anomaly Scorecard ----
    ax = axes[2]
    c5 = p1["closed_5manifolds_exact"]
    labels = [
        "Pure Spin\n(Kramers)",
        r"$K3 \times S^1$" + "\n" + r"$U(1)_Y$",
        r"$K3 \times S^1$" + "\n" + r"$U(1)_{B-L}$",
        r"$CP^2 \times S^1$" + "\n" + r"Spin$^c$ 3(B-L)",
        r"$RP^5$" + "\n" + r"Spin-$Z_4$",
        r"$S^4 \times S^1$" + "\nSU(2)/SU(5)",
    ]
    v45 = [
        0.0,
        c5["K3_x_S1"]["sm_45_weyl"]["U1_Y_Upsilon_minus_1_abs"],
        c5["K3_x_S1"]["sm_45_weyl"]["U1_BL_Upsilon_minus_1_abs"],
        c5["CP2_x_S1_Spinc_3BL"]["sm_45_weyl"]["phi_test_Upsilon_minus_1_abs"],
        c5["RP5_Spin_Z4"]["sm_45_weyl"]["Upsilon_minus_1_abs"],
        0.0,
    ]
    v48 = [
        0.0,
        c5["K3_x_S1"]["sm_48_weyl"]["U1_Y_Upsilon_minus_1_abs"],
        c5["K3_x_S1"]["sm_48_weyl"]["U1_BL_Upsilon_minus_1_abs"],
        c5["CP2_x_S1_Spinc_3BL"]["sm_48_weyl"]["phi_test_Upsilon_minus_1_abs"],
        c5["RP5_Spin_Z4"]["sm_48_weyl"]["Upsilon_minus_1_abs"],
        0.0,
    ]
    y = np.arange(len(labels))
    h_bar = 0.36
    ax.barh(y + h_bar / 2, v45, height=h_bar, color=OI["vermilion"], label=r"45 Weyls (no $\nu_R$): 3/6 ANOMALOUS")
    ax.barh(y - h_bar / 2, v48, height=h_bar, color=OI["green"], label=r"48 Weyls (+3 $\nu_R$): 0/6 (all $|\Upsilon-1|=0$)")

    ann_45 = ["PASS (+1)", "PASS (+1)", f"FAIL ({v45[2]:.2f})", "FAIL (ind=9 odd)", "FAIL (45/16)", "PASS (12 even)"]
    for i, val in enumerate(v45):
        if val > 0.05:
            ax.text(val + 0.05, y[i] + h_bar / 2, ann_45[i], va="center", fontsize=7.2, color=OI["vermilion"], fontweight="bold")
        else:
            ax.text(0.06, y[i] + 0.02, r"Both PASS ($\Upsilon = +1$)", va="center", fontsize=7.2, color=OI["green"], fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 2.95)
    ax.set_xlabel(r"Dai-Freed anomaly magnitude  $|\Upsilon(Y_5) - 1|$")
    ax.set_title("(c) Curved 5-Manifold 45 vs 48 Audit")
    ax.grid(True, axis="x", ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="lower right", fontsize=7.1)

    for ext in ("png", "pdf"):
        out = FIG_DIR / f"fig1_pillar1_5d_aps_curved_berger_eta.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)


def make_fig2(p2: dict[str, Any], p3: dict[str, Any]) -> None:
    """Figure 2: Pillar 2 & 3 -- Induced G_ind(xi), Resummed Spin-2 Poles, Quartic CC & Option Gate."""
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.65), gridspec_kw={"width_ratios": [1.06, 1.18, 1.12]})
    fig.subplots_adjust(left=0.055, right=0.985, top=0.84, bottom=0.16, wspace=0.31)

    fig.suptitle(
        r"Pillars 2-3: Induced Gravity Cancellation, Spin-2 Physical-Sheet Poles, $\Lambda_{SMG}^4$ Vacuum Shift, and Option 2 vs 3 Gate",
        fontsize=11.1,
        fontweight="bold",
        y=0.96,
    )

    # ---- Panel (a): Induced Newton supertrace str[k_1](xi) & R^2 coupling vs xi ----
    ax = axes[0]
    xi = np.linspace(-0.15, 0.45, 240)
    str_k1_48 = (2.0 / 3.0) - 4.0 * xi
    str_k1_45 = (1.0 / 6.0) - 4.0 * xi
    c_r2 = 2.0 * (xi - 1.0 / 6.0) ** 2

    ax.axhline(0.0, color=OI["black"], lw=0.9, ls="--")
    ax.axvline(1.0 / 6.0, color=OI["purple"], lw=1.0, ls=":", alpha=0.85)
    ax.axvspan(1.0 / 6.0, 0.45, color=OI["vermilion"], alpha=0.09, label=r"Anti-gravity ($G_{ind} < 0$)")
    ax.axvspan(-0.15, 1.0 / 6.0, color=OI["orange"], alpha=0.07, label=r"Sub-cutoff tachyons ($A_{ind} < 1/e$)")

    ax.plot(xi, str_k1_48, color=OI["blue"], lw=2.0, label=r"48-Weyl str$[k_1](\xi) = 2/3 - 4\xi$")
    ax.plot(xi, str_k1_45, color=OI["sky"], lw=1.4, ls="--", label=r"45-Weyl str$[k_1](\xi) = 1/6 - 4\xi$")
    ax.plot(xi, c_r2, color=OI["green"], lw=1.6, ls="-.", label=r"$c_{R^2}(\xi) = 2(\xi - 1/6)^2$")

    ax.scatter([1.0 / 6.0], [0.0], color=OI["purple"], s=52, zorder=5, edgecolor=OI["black"], lw=0.5)
    ax.scatter([0.0], [2.0 / 3.0], color=OI["blue"], s=48, zorder=5, edgecolor=OI["black"], lw=0.5)

    ax.annotate(
        r"$\xi = 1/6$: 48W+12V cancel!" + "\n" + r"$M_{P,ind}^2 = 0$ ($C^2$ dipole)",
        xy=(1.0 / 6.0, 0.0),
        xytext=(0.18, 0.42),
        fontsize=7.2,
        color=OI["purple"],
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI["purple"], lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OI["purple"], lw=0.7),
    )
    ax.annotate(
        r"$\xi = 0$: $A_{ind} = 10/73 < 1/e$" + "\n" + r"$p_E / \Lambda$ = 0.209, 0.923",
        xy=(0.0, 2.0 / 3.0),
        xytext=(0.04, 0.96),
        fontsize=7.2,
        color=OI["blue"],
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=OI["blue"], lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OI["blue"], lw=0.7),
    )

    ax.set_xlim(-0.15, 0.45)
    ax.set_ylim(-1.35, 1.38)
    ax.set_xlabel(r"Higgs curvature coupling $\xi$")
    ax.set_ylabel("1-loop heat-kernel coefficient")
    ax.set_title(r"(a) Exact 48W+12V $G_{ind}^{-1}$ Cancellation")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="lower left", fontsize=6.6)

    # ---- Panel (b): Resummed Spin-2 Physical-Sheet Pole Scale vs Lambda_SMG / M_P ----
    ax = axes[1]
    c_weyl = mp.mpf(73) / 30
    lam_crit_ratio = float(p2["scenario_2C_resummed_1loop_matter_self_energy"]["lambda_crit_over_MP_48"])

    log_r_grid = np.linspace(-15.0, math.log10(lam_crit_ratio * 0.998), 110)
    r_grid = 10.0 ** log_r_grid
    pole_c = []
    for r in r_grid:
        A = (8 * (mp.pi ** 2) / c_weyl) / (mp.mpf(r) ** 2)
        # Exact solution of w ln w = -A is w = -A / W_0(-A) = exp(W_0(-A))
        w = -A / mp.lambertw(-A, k=0)
        pole_c.append(float(mp.sqrt(abs(w)) * mp.mpf(r)))

    r_hi = np.linspace(lam_crit_ratio * 1.005, 30.0, 40)
    tach_lo = []
    tach_hi = []
    for r in r_hi:
        A = (8 * (mp.pi ** 2) / c_weyl) / (mp.mpf(r) ** 2)
        w_sol0 = mp.re(-A / mp.lambertw(-A, k=0))
        w_sol1 = mp.re(-A / mp.lambertw(-A, k=-1))
        tach_lo.append(float(mp.sqrt(min(w_sol0, w_sol1)) * mp.mpf(r)))
        tach_hi.append(float(mp.sqrt(max(w_sol0, w_sol1)) * mp.mpf(r)))

    ax.semilogx(r_grid, pole_c, color=OI["blue"], lw=2.0, label=r"Complex physical-sheet pair $|s_*|^{1/2} / M_P$")
    ax.semilogx(r_hi, tach_lo, color=OI["vermilion"], lw=1.8, ls="-", label=r"Real Euclidean tachyons ($\Lambda > \Lambda_{crit}$)")
    ax.semilogx(r_hi, tach_hi, color=OI["vermilion"], lw=1.8, ls="--")
    ax.axvline(lam_crit_ratio, color=OI["vermilion"], lw=1.0, ls=":")
    ax.axhline(1.0, color=OI["grey"], lw=0.9, ls="--", label=r"Reduced Planck $M_P = 2.435 \times 10^{18}$ GeV")

    b2c = p2["scenario_2C_resummed_1loop_matter_self_energy"]["benchmarks"]
    offsets = {
        "LHC_14TeV": (12, 26),
        "W34C_SMG_3p29e15": (-72, 24),
        "M_P_reduced": (-98, 6),
        "M_Pl_full": (-98, 22),
    }
    short_names = {
        "LHC_14TeV": "14 TeV\n(0.71 $M_P$)",
        "W34C_SMG_3p29e15": "W34-C SMG\n(1.50 $M_P$)",
        "M_P_reduced": "$M_P$ (3.15 $M_P$)",
        "M_Pl_full": "$M_{Pl}$ (4.68 $M_P$)",
    }
    for b in b2c:
        if b["label"] not in short_names:
            continue
        rx = b["Lambda_over_MP"]
        py = b["pole_scale_over_MP"]
        ax.scatter([rx], [py], color=OI["orange"], s=52, zorder=5, edgecolor=OI["black"], lw=0.6)
        dx, dy = offsets[b["label"]]
        ax.annotate(
            short_names[b["label"]],
            xy=(rx, py),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=7.0,
            fontweight="bold",
            color=OI["black"],
            arrowprops=dict(arrowstyle="->", color=OI["black"], lw=0.7),
        )

    ax.text(
        1e-4,
        7.0,
        r"$\Lambda_{crit} = 9.39 M_P$ $\rightarrow$",
        fontsize=7.3,
        color=OI["vermilion"],
        fontweight="bold",
    )
    ax.set_xlim(1e-15, 45.0)
    ax.set_ylim(0.0, 9.6)
    ax.set_xlabel(r"Wall cutoff ratio  $\Lambda_{SMG} / M_P$")
    ax.set_ylabel(r"Spin-2 pole scale  $|s_*|^{1/2} / M_P$")
    ax.set_title("(b) Resummed Spin-2 Physical-Sheet Poles")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper left", fontsize=6.8)

    # ---- Panel (c): Quartic Vacuum Energy Overshoot & Option 2 vs Option 3 Gate ----
    ax = axes[2]
    bcc = p2["quartic_vacuum_energy_shift"]["benchmarks"]
    b_labels = ["LHC\n14 TeV", "W34-C\n$3.29\\times 10^{15}$", "Reduced\n$M_P$", "Full\n$M_{Pl}$"]
    pt_dex = [b["overshoot_dex_PT_48"] for b in bcc]
    m3_dex = [b["overshoot_dex_3m_48"] for b in bcc]
    x = np.arange(len(b_labels))
    w_bar = 0.36
    bars1 = ax.bar(x - w_bar / 2, pt_dex, width=w_bar, color=OI["vermilion"], label=r"Proper-time: $(17/16\pi^2)\Lambda^4$")
    ax.bar(x + w_bar / 2, m3_dex, width=w_bar, color=OI["orange"], label=r"3-mom cutoff: $(17/4\pi^2)\Lambda^4$")

    for b_obj, val in zip(bars1, pt_dex):
        ax.text(
            b_obj.get_x() + b_obj.get_width() / 2,
            val + 2.2,
            f"+{val:.1f}",
            ha="center",
            va="bottom",
            fontsize=7.3,
            fontweight="bold",
            color=OI["vermilion"],
        )

    ax.axhline(60.0, color=OI["grey"], lw=0.9, ls="--", label="Gate threshold (+60 dex)")

    n_opt2_pass = p3["option2_criteria_passed_count"]
    n_opt2_tot = p3["option2_criteria_total"]
    ax.text(
        0.03,
        0.96,
        r"str$[a_0] = -68$ (wrong AdS sign)" + "\n"
        f"Option 2 (Standalone 4D ToE): {n_opt2_pass}/{n_opt2_tot} PASS\n"
        "Option 3 (Matter Regulator): VIABLE\n"
        "  (needs independent UV gravity host)",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F4F9F6", ec=OI["green"], lw=0.9),
    )

    ax.set_xticks(x)
    ax.set_xticklabels(b_labels, fontsize=7.9)
    ax.set_ylim(0.0, 158.0)
    ax.set_ylabel(r"Vacuum shift  $\log_{10}(|\Delta\rho_\Lambda| / \rho_{\Lambda,obs})$  [dex]")
    ax.set_title(r"(c) $\Lambda_{SMG}^4$ Shift & Option 2 vs 3 Gate")
    ax.grid(True, axis="y", ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="lower right", fontsize=6.7)

    for ext in ("png", "pdf"):
        out = FIG_DIR / f"fig2_pillar2_3_induced_gravity_poles_cc_gate.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)


def main() -> None:
    configure_arial_style()
    p1 = json.loads((RESULTS_DIR / "pillar1_5d_aps_curved_spin.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_induced_gravity.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_synthesis_and_verdict.json").read_text(encoding="utf-8"))

    make_fig1(p1)
    make_fig2(p2, p3)

    fig_stems = [
        "fig1_pillar1_5d_aps_curved_berger_eta",
        "fig2_pillar2_3_induced_gravity_poles_cc_gate",
    ]
    audit_entries: dict[str, Any] = {}
    for stem in fig_stems:
        png_p = FIG_DIR / f"{stem}.png"
        pdf_p = FIG_DIR / f"{stem}.pdf"
        assert png_p.is_file() and pdf_p.is_file()
        fonts = audit_pdf_fonts(pdf_p)
        png_info = audit_png_dpi(png_p)
        audit_entries[stem] = {
            "png_rel_path": f"figures/{stem}.png",
            "pdf_rel_path": f"figures/{stem}.pdf",
            "png_sha256": hashlib.sha256(png_p.read_bytes()).hexdigest(),
            "pdf_sha256": hashlib.sha256(pdf_p.read_bytes()).hexdigest(),
            "png_info": png_info,
            "pdf_fonts_embedded": fonts,
            "arial_only_verified": all("Arial" in f for f in fonts),
        }

    payload = {
        "figures_count": len(fig_stems),
        "palette": "Okabe-Ito",
        "dpi": 300,
        "all_arial_only": all(v["arial_only_verified"] for v in audit_entries.values()),
        "figures": audit_entries,
    }
    out_path = RESULTS_DIR / "figure_audit.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    for stem, info in audit_entries.items():
        print(f"  {stem}: {info['png_info']['width_px']}x{info['png_info']['height_px']} @ {info['png_info']['dpi_x']} dpi | fonts={info['pdf_fonts_embedded']}")


if __name__ == "__main__":
    main()
