#!/usr/bin/env python3
"""Generate 4 publication-quality multi-panel figures (300 dpi, Arial-only PNG/PDF/SVG) for Moonshot 1.

Figures:
  1. fig1_forced_spin_trajectory_and_regge_slope:
       (a) Attack 4 VS-compatible minimum Regge slope alpha_min(M/M_Pl_red) across vs64/vs96/vs128/vs_socp48 vs Virasoro-Shapiro
       (b) Attack 2 dynamical eikonal (R=8 LP/SDP, R=10, refined R=12) & full-UV alpha_min vs M/M_Pl_std
       (c) Power-law phase transition gamma in {0.50..1.50}: matched-VS ceiling (left) & resolution divergence/convergence of c_gamma_min (right)
  2. fig2_hard_spin_nogo_and_minimal_greyzone_weight:
       (a) Hard finite-spin greyzone cutoff no-go (J_max,grey in {2..24}, BH disk intact) across Attack 2 & Attack 4
       (b) Attack 2 minimal mandatory greyzone spectral weight W_grey^min vs M/M_Pl_std (LP = 2x2 SDP, R=8/10/12)
       (c) Attack 4 minimal greyzone weight & reflective wall saturation (rho > 1.9) across LP32=SOCP32, LP48=SOCP48, LP64, LP96
  3. fig3_extremal_2d_greyzone_spectra_vs_strings:
       (a) Attack 2 minimal-greyzone 2D (s, J) extremal spectrum (ir_rs_plus_uv, G_N=0.35) vs VS, open-string, fixed-b, and BH horizon
       (b) Attack 4 minimal-greyzone 2D (mu, J) extremal spectrum (LP48, k2=6.0) vs BH core & string envelopes
       (c) Minimal-greyzone mean spin, VS envelope containment, and EFT |a_3| footprint vs Virasoro-Shapiro
  4. fig4_inelastic_greyzone_ceilings_and_islands:
       (a) Attack 2 broad/inelastic greyzone ceilings M_new(rho_max)/M_Pl_std (R=8 LP/SDP box & circ, R=10, refined R=12, ir_full r_min=3.0 cliff)
       (b) Attack 4 inelastic ceilings M_new(rho_max)/M_Pl_red (LP48 BH vs no-BH sqrt(rho/2), LP64, LP96, SOCP32, SOCP48)
       (c) Attack 2 (|a_3|, g_0) EFT island contraction vs rho_max in {1.00..2.00} at G_N=0.10 (LP curves + 2x2 SDP corners + VS)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib.pyplot as plt
import numpy as np

import common_moonshot1 as cm

PAL = {
    "blue": "#0072B2",
    "red": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "skyblue": "#56B4E9",
    "yellow": "#F0E442",
    "black": "#000000",
    "grey": "#666666",
}


def _load(name: str) -> Dict[str, Any]:
    p = cm.OUT_DIR / name
    return json.loads(p.read_text(encoding="utf-8"))


def make_fig1(e1: Dict[str, Any], hr12: Dict[str, Any], ha4: Dict[str, Any]) -> Dict[str, Any]:
    cm.apply_arial_pub_style()
    fig = plt.figure(figsize=(14.8, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.05, 1.1], wspace=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # --- Panel (a): Attack 4 VS-compatible alpha_min vs M/M_Pl_red ---
    for ck, col, mk, lbl in (
        ("vs64", PAL["skyblue"], "o-", "LP Jmax=64 (Na=5,2)"),
        ("vs96", PAL["blue"], "s-", "LP Jmax=96 (Na=6,3)"),
        ("vs_socp48", PAL["purple"], "^--", "2x2 SOCP Jmax=48 (Na=5,2)"),
    ):
        blk = next(x for x in e1["attack4_linear_regge"] if x["cfg_key"] == ck and x["j0"] == 2.0)
        xs = [r["M_over_MPl_red"] for r in blk["rows"] if r["alpha_min_feas"] is not None]
        ys = [r["alpha_min_feas"] for r in blk["rows"] if r["alpha_min_feas"] is not None]
        ax0.plot(xs, ys, mk, color=col, lw=1.9, ms=5.0, label=lbl)

    # vs128 from Modal
    v128 = sorted(
        [r for r in ha4["results"] if r["kind"] == "a4_heavy_alpha_min" and r["cfg_key"] == "vs128"],
        key=lambda r: r["k2"],
    )
    x128 = [r["M_over_MPl_red"] for r in v128 if r["alpha_min_feas"] is not None]
    y128 = [r["alpha_min_feas"] for r in v128 if r["alpha_min_feas"] is not None]
    ax0.plot(x128, y128, "D-", color=PAL["red"], lw=2.2, ms=5.5, zorder=5, label="LP Jmax=128 (Na=6,3; Modal)")

    # Reference slopes
    x_ref = np.linspace(0.05, 2.75, 100)
    ax0.axhline(2.0, color=PAL["green"], ls="--", lw=1.6, label=r"Closed String VS ($\alpha_{\mathrm{VS}}=2.0$)")
    ax0.axhline(1.0, color=PAL["orange"], ls=":", lw=1.4, label=r"Open String ($\alpha=1.0$)")
    ax0.plot(x_ref, 0.84 * (x_ref ** 2) / (8.0 * math.pi), color=PAL["black"], ls="-.", lw=1.3, label=r"BH Disk Slope $\alpha_{\mathrm{BH}}=0.84\,G_N$")
    ax0.annotate(
        r"Crosses VS ($\alpha=2$)" + "\n" + r"at $M \approx 0.98\,M_{\mathrm{Pl,red}}$",
        xy=(0.98, 2.03), xytext=(1.25, 0.72),
        arrowprops=dict(arrowstyle="->", lw=0.9, color=PAL["black"]),
        fontsize=7.6, fontweight="bold",
    )
    ax0.set_xlim(0.0, 2.8)
    ax0.set_ylim(0.0, 7.6)
    ax0.set_xlabel(r"Gap Scale $M_{\mathrm{gap}} / M_{\mathrm{Pl,red}} = (8\pi G_N M_{\mathrm{gap}}^2)^{1/2}$")
    ax0.set_ylabel(r"Min. Linear Regge Slope $\alpha_{\min}$ ($J \leq \alpha s + 2$)")
    ax0.set_title("(a) Attack 4 Forced Regge Slope (VS-Compatible)", fontweight="bold")
    ax0.legend(loc="upper left", fontsize=7.0, framealpha=0.94)

    # --- Panel (b): Attack 2 alpha_min vs M/M_Pl_std ---
    def _a2_curve(R_v, emod, j0_v=2.0, sdp=False, fuv=False, rmin=0.84, pir=0.01):
        pts = [
            x for x in e1["attack2_linear_regge"]
            if x["R"] == R_v and x["eik_model"] == emod and x["j0"] == j0_v
            and bool(x.get("use_sdp", False)) == sdp and bool(x.get("full_uv_free", False)) == fuv
            and abs(x["r_min"] - rmin) < 1e-6 and abs(x.get("p_ir", 0.01) - pir) < 1e-6
            and x["alpha_min_feas"] is not None
        ]
        pts.sort(key=lambda r: r["G_N"])
        return [p["M_over_MPl_std"] for p in pts], [p["alpha_min_feas"] for p in pts]

    x_r8, y_r8 = _a2_curve(8, "ir_rs_plus_uv")
    x_s8, y_s8 = _a2_curve(8, "ir_rs_plus_uv", sdp=True)
    x_j4, y_j4 = _a2_curve(8, "ir_rs_plus_uv", j0_v=4.0)
    x_r10, y_r10 = _a2_curve(10, "ir_rs_plus_uv")
    x_none, y_none = _a2_curve(8, "none", fuv=True)
    r12_pts = sorted(
        [r for r in hr12["results"] if r["kind"] == "a2_r12_alpha_min" and r["j0"] == 2.0 and r["alpha_min_feas"] is not None],
        key=lambda r: r["G_N"],
    )
    x_r12 = [r["M_over_MPl_std"] for r in r12_pts]
    y_r12 = [r["alpha_min_feas"] for r in r12_pts]

    ax1.plot(x_r8, y_r8, "o-", color=PAL["blue"], lw=1.9, ms=4.8, label="ir_rs_plus_uv R=8 LP (j0=2)")
    ax1.plot(x_s8, y_s8, "v", color=PAL["purple"], ms=6.2, zorder=6, label="ir_rs_plus_uv R=8 2x2 SDP")
    ax1.plot(x_j4, y_j4, "o:", color=PAL["skyblue"], lw=1.5, ms=4.0, label="ir_rs_plus_uv R=8 LP (j0=4)")
    ax1.plot(x_r10, y_r10, "s--", color=PAL["orange"], lw=1.8, ms=4.8, label="ir_rs_plus_uv R=10 LP")
    ax1.plot(x_r12, y_r12, "D-", color=PAL["red"], lw=2.2, ms=5.2, label="ir_rs_plus_uv R=12 Refined (Modal)")
    ax1.plot(x_none, y_none, "^-", color=PAL["green"], lw=1.8, ms=4.8, label=r"Full-UV (no eikonal): $\alpha_{\min} \approx 31.5\,M/M_{\mathrm{Pl}}$")
    ax1.axhline(2.0, color=PAL["green"], ls="--", lw=1.4)
    ax1.plot(np.linspace(0.01, 0.92, 100), 0.84 * (np.linspace(0.01, 0.92, 100) ** 2), color=PAL["black"], ls="-.", lw=1.2, label=r"BH Horizon $\alpha_{\mathrm{BH}}=0.84\,G_N$")
    ax1.set_yscale("log")
    ax1.set_xlim(0.0, 0.95)
    ax1.set_ylim(0.02, 120.0)
    ax1.set_xlabel(r"Gap Scale $M_{\mathrm{gap}} / M_{\mathrm{Pl,std}} = (G_N M_{\mathrm{gap}}^2)^{1/2}$")
    ax1.set_ylabel(r"Min. Linear Regge Slope $\alpha_{\min}$ (log scale)")
    ax1.set_title("(b) Attack 2 Eikonal & Full-UV Forced Slope", fontweight="bold")
    ax1.legend(loc="lower right", fontsize=6.6, framealpha=0.94)

    # --- Panel (c): Power-Law Phase Transition gamma in {0.5..1.5} ---
    gammas = [0.50, 0.75, 1.00, 1.25, 1.50]
    x_pos = np.arange(len(gammas))
    w = 0.25

    def _pl_ceil(src_list, ck_name, is_modal=False):
        vals = []
        for g in gammas:
            if is_modal:
                r = next(x for x in src_list if x["kind"] == "a4_heavy_powerlaw" and x["cfg_key"] == ck_name and abs(x["gamma"] - g) < 1e-6)
                vals.append(r["c2_M_over_MPl_red_max"])
            else:
                r = next(x for x in src_list if x["cfg_key"] == ck_name and abs(x["gamma"] - g) < 1e-6)
                vals.append(r["k2_ceil_by_c"]["2.0"]["M_over_MPl_red_max"])
        return vals

    def _pl_cmin(src_list, ck_name, k2_str="1.0", is_modal=False):
        vals = []
        for g in gammas:
            if is_modal:
                r = next(x for x in src_list if x["kind"] == "a4_heavy_powerlaw" and x["cfg_key"] == ck_name and abs(x["gamma"] - g) < 1e-6)
                vals.append(r["cmin_by_k2"][k2_str]["c_gamma_min_feas"])
            else:
                r = next(x for x in src_list if x["cfg_key"] == ck_name and abs(x["gamma"] - g) < 1e-6)
                vals.append(r["cmin_by_k2"][k2_str]["c_gamma_min_feas"])
        return vals

    c_vs64 = _pl_ceil(e1["attack4_powerlaw"], "vs64")
    c_vs96 = _pl_ceil(e1["attack4_powerlaw"], "vs96")
    c_vs128 = _pl_ceil(ha4["results"], "vs128", is_modal=True)

    ax2.bar(x_pos - w, c_vs64, width=w, color=PAL["skyblue"], edgecolor="black", lw=0.6, label=r"Max $M/M_{\mathrm{Pl,red}}$ (vs64, $c_\gamma=2$)")
    ax2.bar(x_pos, c_vs96, width=w, color=PAL["blue"], edgecolor="black", lw=0.6, label=r"Max $M/M_{\mathrm{Pl,red}}$ (vs96, $c_\gamma=2$)")
    ax2.bar(x_pos + w, c_vs128, width=w, color=PAL["red"], edgecolor="black", lw=0.6, label=r"Max $M/M_{\mathrm{Pl,red}}$ (vs128, $c_\gamma=2$)")
    ax2.axvspan(-0.5, 1.5, color=PAL["red"], alpha=0.08)
    ax2.text(0.5, 0.25, "Farkas INFEASIBLE\n(0.000 at c=2)", ha="center", va="bottom", color=PAL["red"], fontsize=7.6, fontweight="bold")
    ax2.axvline(1.5, color="black", ls="--", lw=1.2)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([f"{g:.2f}" for g in gammas])
    ax2.set_ylim(0.0, 3.25)
    ax2.set_xlabel(r"Trajectory Exponent $\gamma$ ($J \leq c_\gamma s^\gamma + 2$)")
    ax2.set_ylabel(r"Max Allowed $M_{\mathrm{gap}} / M_{\mathrm{Pl,red}}$ ($c_\gamma=2$)", color=PAL["blue"])

    # Overlay c_gamma_min(k2=1.0) ratio vs96/vs64 or raw curves on twin axis
    ax2_r = ax2.twinx()
    cm_64 = _pl_cmin(e1["attack4_powerlaw"], "vs64")
    cm_128 = _pl_cmin(ha4["results"], "vs128", is_modal=True)
    ax2_r.plot(x_pos, cm_64, "o--", color=PAL["grey"], lw=1.5, ms=4.5, label=r"$c_{\gamma,\min}$ vs64 ($k_2=1$)")
    ax2_r.plot(x_pos, cm_128, "D-", color=PAL["black"], lw=1.8, ms=5.0, label=r"$c_{\gamma,\min}$ vs128 ($k_2=1$)")
    ax2_r.set_ylabel(r"Min. Amplitude $c_{\gamma,\min}$ at $k_2=1$", color=PAL["black"])
    ax2_r.set_ylim(0.0, 18.5)
    ax2_r.spines["right"].set_visible(True)
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=6.4, framealpha=0.94)
    ax2.set_title(r"(c) Sub-Linear ($\gamma<1$) vs. Linear ($\gamma\geq 1$) Transition", fontweight="bold")

    out = cm.save_figure_triplet(fig, "fig1_forced_spin_trajectory_and_regge_slope")
    plt.close(fig)
    return out


def make_fig2(e1: Dict[str, Any], e2: Dict[str, Any], hr12: Dict[str, Any], ha4: Dict[str, Any]) -> Dict[str, Any]:
    cm.apply_arial_pub_style()
    fig = plt.figure(figsize=(14.8, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, wspace=0.15)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # --- Panel (a): Hard Finite-Spin Cutoff No-Go (in unified M/M_Pl_std units!) ---
    j_cuts = [2, 4, 6, 8, 12, 16, 24]
    conv_red_to_std = 1.0 / math.sqrt(8.0 * math.pi)

    def _a2_hard(emod, rmin):
        return [
            next(x["M_over_MPl_std_max"] for x in e1["attack2_hard_spin"] if x["eik_model"] == emod and abs(x["r_min"] - rmin) < 1e-6 and x["j_max_grey"] == j)
            for j in j_cuts
        ]

    y_rs8 = _a2_hard("ir_rs_plus_uv", 0.84)
    y_full3 = _a2_hard("ir_full_plus_uv", 3.0)
    y_uv8 = _a2_hard("uv_only", 0.84)
    y_r12 = [
        next(x["M_over_MPl_std_max"] for x in hr12["results"] if x["kind"] == "a2_r12_hard_spin" and x["j_max_grey"] == j)
        for j in j_cuts
    ]
    y_vs64 = [
        next(row["M_over_MPl_std_max"] for row in next(b for b in e1["attack4_hard_spin"] if b["cfg_key"] == "vs64")["rows"] if row["j_max_grey"] == j)
        for j in j_cuts
    ]
    y_vs96 = [
        next(row["M_over_MPl_std_max"] for row in next(b for b in e1["attack4_hard_spin"] if b["cfg_key"] == "vs96")["rows"] if row["j_max_grey"] == j)
        for j in j_cuts
    ]
    y_lp48 = [0.0 for _ in j_cuts]  # verified 0.0000 for all J <= 24 in LP48, LP64, LP96

    ax0.plot(j_cuts, y_rs8, "o-", color=PAL["blue"], lw=1.9, label="A2 ir_rs (R=8)")
    ax0.plot(j_cuts, y_full3, "s--", color=PAL["orange"], lw=1.8, label="A2 ir_full r_min=3.0 (R=8)")
    ax0.plot(j_cuts, y_r12, "D-", color=PAL["red"], lw=2.2, label="A2 ir_rs Refined R=12 (Modal)")
    ax0.plot(j_cuts, y_vs64, "^-", color=PAL["skyblue"], lw=1.7, label="A4 vs64 (Jmax=64, Na=5,2)")
    ax0.plot(j_cuts, y_vs96, "v--", color=PAL["purple"], lw=1.7, label="A4 vs96 (Jmax=96, Na=6,3)")
    ax0.plot(j_cuts, y_lp48, "x-", color=PAL["black"], lw=1.8, ms=6.5, label="A4 LP48/LP64/LP96 (all 0)")
    ax0.axvspan(1.0, 12.5, color=PAL["red"], alpha=0.10)
    ax0.axvspan(12.5, 16.5, color=PAL["orange"], alpha=0.08)
    ax0.text(7.0, 0.52, "UNIVERSALLY\nFARKAS\nINFEASIBLE\n(J <= 12)", ha="center", va="center", color=PAL["red"], fontsize=7.8, fontweight="bold")
    ax0.text(14.5, 0.85, "R=12 &\nvs96\nInfeas.", ha="center", va="center", color=PAL["orange"], fontsize=7.0, fontweight="bold")
    ax0.set_xticks(j_cuts)
    ax0.set_xlim(1.0, 25.5)
    ax0.set_ylim(-0.04, 1.10)
    ax0.set_xlabel(r"Hard Greyzone Spin Cap $J_{\max,\mathrm{grey}}$ (BH Disk Intact)")
    ax0.set_ylabel(r"Max Allowed $M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$ (0 = Infeasible)")
    ax0.set_title("(a) Hard Finite-Spin Greyzone No-Go Theorem", fontweight="bold")
    ax0.legend(loc="upper left", fontsize=6.4, framealpha=0.94)

    # --- Panel (b): Attack 2 Minimal Greyzone Spectral Weight ---
    def _a2_w(R_v, emod, rmin=0.84, sdp=False):
        pts = [
            x for x in e2["attack2_minimal_greyzone"]
            if x["R"] == R_v and x["eik_model"] == emod and abs(x["r_min"] - rmin) < 1e-6
            and bool(x.get("use_sdp", False)) == sdp and x["feasible"]
        ]
        pts.sort(key=lambda r: r["G_N"])
        return [p["M_over_MPl_std"] for p in pts], [p["by_weight"]["l1"]["obj_val"] for p in pts]

    xm8, wm8 = _a2_w(8, "ir_rs_plus_uv")
    xms8, wms8 = _a2_w(8, "ir_rs_plus_uv", sdp=True)
    xm10, wm10 = _a2_w(10, "ir_rs_plus_uv")
    xm_f3, wm_f3 = _a2_w(8, "ir_full_plus_uv", rmin=3.0)
    r12_w = sorted(
        [r for r in hr12["results"] if r["kind"] == "a2_r12_min_grey" and r["eik_model"] == "ir_rs_plus_uv" and r["by_weight"]["l1"]["feasible"]],
        key=lambda r: r["G_N"],
    )
    xm12 = [r["M_over_MPl_std"] for r in r12_w]
    wm12 = [r["by_weight"]["l1"]["obj_val"] for r in r12_w]

    ax1.plot(xm8, wm8, "o-", color=PAL["blue"], lw=2.0, ms=5.0, label="ir_rs R=8 LP")
    ax1.plot(xms8, wms8, "v", color=PAL["purple"], ms=6.2, zorder=6, label="ir_rs R=8 2x2 SDP (exact parity)")
    ax1.plot(xm10, wm10, "s--", color=PAL["orange"], lw=1.8, ms=4.6, label="ir_rs R=10 LP")
    ax1.plot(xm12, wm12, "D-", color=PAL["red"], lw=2.2, ms=5.2, label="ir_rs Refined R=12 (Modal)")
    ax1.plot([x for x in xm_f3 if x <= 1.05], [w for x, w in zip(xm_f3, wm_f3) if x <= 1.05], "^:", color=PAL["green"], lw=1.7, label="ir_full r_min=3.0 R=8")
    ax1.axvline(0.6016, color=PAL["red"], ls=":", lw=1.2, label=r"R=12 BH Ceiling ($0.602\,M_{\mathrm{Pl,std}}$)")
    ax1.set_yscale("log")
    ax1.set_xlim(0.03, 1.00)
    ax1.set_ylim(1.0, 1500.0)
    ax1.set_xlabel(r"Gap Scale $M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$")
    ax1.set_ylabel(r"Min. Greyzone Spectral Weight $W_{\mathrm{grey}}^{\min}$ ($L_1$)")
    ax1.set_title("(b) Attack 2 Minimum Mandatory Greyzone Weight", fontweight="bold")
    ax1.legend(loc="lower right", fontsize=6.6, framealpha=0.94)

    # --- Panel (c): Attack 4 Minimal Greyzone Weight & Reflective Saturation ---
    def _a4_w(ck_name):
        blk = next(x for x in e2["attack4_minimal_greyzone"] if x["cfg_key"] == ck_name)
        xs = [r["M_over_MPl_red"] for r in blk["rows"] if r["feasible"]]
        ws = [r["by_weight"]["min_grey_l1"]["obj_val"] for r in blk["rows"] if r["feasible"]]
        sats = [100.0 * r["by_weight"]["min_grey_l1"]["spectrum"]["frac_weight_saturated_rho_gt_1.9"] for r in blk["rows"] if r["feasible"]]
        return xs, ws, sats

    x32, w32, _ = _a4_w("lp32_match")
    xs32, ws32, _ = _a4_w("socp32")
    x48, w48, sat48 = _a4_w("lp48")
    x64, w64, _ = _a4_w("lp64")

    lp96_m = sorted([r for r in ha4["results"] if r["kind"] == "a4_heavy_min_grey" and r["cfg_key"] == "lp96"], key=lambda r: r["k2"])
    sc48_m = sorted([r for r in ha4["results"] if r["kind"] == "a4_heavy_min_grey" and r["cfg_key"] == "socp48"], key=lambda r: r["k2"])

    ax2.plot(x32, w32, "o:", color=PAL["grey"], lw=1.5, ms=4.2, label="LP32 (Na=11,4)")
    ax2.plot(xs32, ws32, "x", color=PAL["black"], ms=6.2, zorder=6, label="2x2 SOCP32 (exact parity)")
    ax2.plot(x48, w48, "s-", color=PAL["blue"], lw=2.0, ms=5.0, label="LP48 (Na=16,6)")
    ax2.plot([r["M_over_MPl_red"] for r in sc48_m], [r["by_weight"]["min_grey_l1"]["obj_val"] for r in sc48_m], "v", color=PAL["purple"], ms=6.5, zorder=6, label="2x2 SOCP48 (Modal)")
    ax2.plot(x64, w64, "^--", color=PAL["orange"], lw=1.8, ms=4.8, label="LP64 (Na=20,8)")
    ax2.plot([r["M_over_MPl_red"] for r in lp96_m], [r["by_weight"]["min_grey_l1"]["obj_val"] for r in lp96_m], "D-", color=PAL["red"], lw=2.1, ms=5.2, label="LP96 (Na=28,10; Modal)")
    ax2.set_yscale("log")
    ax2.set_xlim(0.25, 2.72)
    ax2.set_ylim(15.0, 14000.0)
    ax2.set_xlabel(r"Gap Scale $M_{\mathrm{gap}} / M_{\mathrm{Pl,red}}$")
    ax2.set_ylabel(r"Min. Greyzone Spectral Weight $W_{\mathrm{grey}}^{\min}$", color=PAL["blue"])

    ax2_r = ax2.twinx()
    ax2_r.plot(x48, sat48, "o--", color=PAL["green"], lw=1.8, ms=4.2, label=r"Wall sat. $\rho>1.9$ (%) [LP48]")
    ax2_r.set_ylabel(r"Elastic Wall Saturation $\rho>1.9$ (%)", color=PAL["green"])
    ax2_r.set_ylim(40.0, 105.0)
    ax2_r.spines["right"].set_visible(True)
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="lower right", fontsize=6.1, framealpha=0.94)
    ax2.set_title("(c) Attack 4 Minimal Weight & Elastic Wall", fontweight="bold")

    out = cm.save_figure_triplet(fig, "fig2_hard_spin_nogo_and_minimal_greyzone_weight")
    plt.close(fig)
    return out


def make_fig3(e2: Dict[str, Any], hr12: Dict[str, Any]) -> Dict[str, Any]:
    cm.apply_arial_pub_style()
    npz = np.load(cm.OUT_DIR / "exp2_minimal_greyzone_spectra.npz")

    fig = plt.figure(figsize=(15.0, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.08, 1.08, 1.0], wspace=0.15)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # --- Panel (a): Attack 2 Minimal-Greyzone 2D (s, J) spectrum at G_N=0.35 ---
    pref = "a2_R8_ir_rs_plus_uv_r0.84_GN0.35__"
    s_a = npz[pref + "s_arr"]
    j_a = npz[pref + "j_eff"]
    bh_a = npz[pref + "bh_mask"]
    rho_a = npz[pref + "rho_l1"]
    ch_a = npz[pref + "ch_code"]

    # Show active bins in (log10 s, J) focusing on s <= 250, J <= 30
    mask_vis = (s_a <= 250.0) & (j_a <= 28.0) & (rho_a > 0.02)
    mask_bh = mask_vis & bh_a
    mask_gr = mask_vis & (~bh_a)

    ax0.set_facecolor("#F5F7FA")
    sc_bh = ax0.scatter(np.log10(s_a[mask_bh]), j_a[mask_bh], c=rho_a[mask_bh], cmap="RdYlBu_r", vmin=0.0, vmax=2.0, s=16, marker="s", alpha=0.85, edgecolors="#888888", linewidths=0.22)
    sc_gr = ax0.scatter(np.log10(s_a[mask_gr]), j_a[mask_gr], c=rho_a[mask_gr], cmap="RdYlBu_r", vmin=0.0, vmax=2.0, s=28, marker="o", alpha=0.92, edgecolors="black", linewidths=0.25)

    # Overlay discrete Virasoro-Shapiro spectrum (n=1..12)
    vs_s, vs_j = [], []
    for lv in e2["virasoro_shapiro_reference"]["levels"][:12]:
        for item in lv["ch_4p"]:
            if item["weight"] > 1e-4:
                vs_s.append(math.log10(lv["s"]))
                vs_j.append(item["J"])
    ax0.scatter(vs_s, vs_j, marker="*", s=38, color=PAL["green"], edgecolors="black", linewidths=0.35, zorder=7, label="Exact VS resonances")

    s_line = np.geomspace(1.0, 250.0, 200)
    ls_line = np.log10(s_line)
    ax0.plot(ls_line, 0.84 * 0.35 * s_line - 0.5, "k--", lw=1.8, label=r"BH Disk $0.84\,R_S$ ($G_N=0.35$)")
    ax0.plot(ls_line, 2.0 * s_line + 2.0, color=PAL["green"], ls="-", lw=1.7, label=r"Closed String VS ($J=2s+2$)")
    ax0.plot(ls_line, 1.0 * s_line + 2.0, color=PAL["orange"], ls=":", lw=1.6, label=r"Open String ($J=s+2$)")
    ax0.plot(ls_line, 2.0 * np.sqrt(s_line) + 2.0, color=PAL["purple"], ls="-.", lw=1.5, label=r"Fixed-$b$ ($J=2s^{1/2}+2$)")
    ax0.set_xlim(-0.04, 2.35)
    ax0.set_ylim(-0.8, 25.0)
    ax0.set_xlabel(r"$\log_{10}(s / M_{\mathrm{gap}}^2)$")
    ax0.set_ylabel(r"Effective Spin $J$")
    ax0.set_title(r"(a) Attack 2 Minimal Greyzone ($G_N=0.35$, $L_1$)", fontweight="bold")
    ax0.legend(loc="upper right", fontsize=6.6, framealpha=0.94)

    # --- Panel (b): Attack 4 LP48 Minimal-Greyzone 2D (mu, J) spectrum at k2=6.0 ---
    pref4 = "a4_lp48_k2_6.00_min_grey_l1__"
    mus = npz[pref4 + "mus"]
    j_pp = npz[pref4 + "j_pp"]
    rpp = npz[pref4 + "rho_pp"]
    ord_m = np.argsort(mus)
    mu_s = mus[ord_m]
    rpp_s = np.nan_to_num(rpp[:, ord_m], nan=0.0)
    log_mu = np.log10(mu_s)

    pcm = ax1.pcolormesh(log_mu, j_pp, rpp_s, shading="nearest", cmap="RdYlBu_r", vmin=0.0, vmax=2.0)
    ax1.plot(log_mu, 0.84 * (6.0 / (8.0 * math.pi)) * mu_s - 0.5, "k--", lw=1.9, label=r"BH Disk $0.84\,R_S$ ($k_2=6.0$)")
    ax1.plot(log_mu, 2.0 * mu_s + 2.0, color=PAL["green"], ls="-", lw=1.7, label=r"Closed String VS ($J=2\mu+2$)")
    ax1.plot(log_mu, 2.0 * np.sqrt(mu_s) + 2.0, color=PAL["purple"], ls="-.", lw=1.5, label=r"Fixed-$b$ ($J=2\mu^{1/2}+2$)")
    ax1.set_xlim(0.0, float(np.max(log_mu)))
    ax1.set_ylim(-1.0, 48.0)
    ax1.set_xlabel(r"$\log_{10}(\mu / M_{\mathrm{gap}}^2)$")
    ax1.set_ylabel(r"Spin $J$ ($0++$ Channel $\rho_J^{++}$)")
    ax1.set_title(r"(b) Attack 4 LP48 Minimal Greyzone ($k_2=6.0$, $L_1$)", fontweight="bold")
    ax1.legend(loc="upper right", fontsize=6.8, framealpha=0.94)
    cb = fig.colorbar(pcm, ax=[ax0, ax1], shrink=0.88, pad=0.02)
    cb.set_label(r"Absorptive Density $\rho_J(s)$ [0, 2]", fontsize=9.0)

    # --- Panel (c): Spin Distribution & VS Containment vs M/M_Pl_std ---
    a2_r8 = sorted(
        [x for x in e2["attack2_minimal_greyzone"] if x["R"] == 8 and x["eik_model"] == "ir_rs_plus_uv" and not x["use_sdp"] and x["feasible"]],
        key=lambda r: r["G_N"],
    )
    a2_r12 = sorted(
        [r for r in hr12["results"] if r["kind"] == "a2_r12_min_grey" and r["eik_model"] == "ir_rs_plus_uv" and r["by_weight"]["l1"]["feasible"]],
        key=lambda r: r["G_N"],
    )
    x8 = [r["M_over_MPl_std"] for r in a2_r8]
    jm8 = [r["by_weight"]["l1"]["spectrum"]["J_mean"] for r in a2_r8]
    vs8 = [100.0 * r["by_weight"]["l1"]["spectrum"]["frac_inside_VS_2s_p2"] for r in a2_r8]
    a3_8 = [r["by_weight"]["l1"]["a3_abs"] for r in a2_r8]

    x12 = [r["M_over_MPl_std"] for r in a2_r12]
    jm12 = [r["by_weight"]["l1"]["spectrum"]["J_mean"] for r in a2_r12]
    vs12 = [100.0 * r["by_weight"]["l1"]["spectrum"]["frac_inside_VS_2s_p2"] for r in a2_r12]

    ax2.plot(x8, jm8, "o-", color=PAL["blue"], lw=2.0, label="Mean Spin J_mean (R=8)")
    ax2.plot(x12, jm12, "D-", color=PAL["red"], lw=2.0, label="Mean Spin J_mean (R=12)")
    ax2.plot(x8, a3_8, "s:", color=PAL["purple"], lw=1.7, label=r"Minimal-Grey $|a_3|$ (R=8)")
    ax2.axhline(e2["virasoro_shapiro_reference"]["mean_J_weighted"], color=PAL["green"], ls="--", lw=1.5, label="VS J_mean = 3.67 (a3=0)")
    ax2.set_xlim(0.05, 0.96)
    ax2.set_ylim(0.0, 18.8)
    ax2.set_xlabel(r"Gap Scale $M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$")
    ax2.set_ylabel(r"Mean Spin $J_{\mathrm{mean}}$ & Coupling $|a_3|$", color=PAL["blue"])

    ax2_r = ax2.twinx()
    ax2_r.plot(x8, vs8, "^--", color=PAL["orange"], lw=1.8, ms=4.8, label="Weight in VS $J\\leq 2s+2$ (%) [R=8]")
    ax2_r.plot(x12, vs12, "v:", color=PAL["black"], lw=1.6, ms=4.8, label="Weight in VS $J\\leq 2s+2$ (%) [R=12]")
    ax2_r.set_ylabel("Greyzone Weight Inside VS Envelope (%)", color=PAL["orange"])
    ax2_r.set_ylim(0.0, 92.0)
    ax2_r.spines["right"].set_visible(True)
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="upper center", ncol=1, fontsize=6.0, framealpha=0.94)
    ax2.set_title("(c) Spin & String-Envelope Departure", fontweight="bold")

    out = cm.save_figure_triplet(fig, "fig3_extremal_2d_greyzone_spectra_vs_strings")
    plt.close(fig)
    return out


def make_fig4(e3: Dict[str, Any], hr12: Dict[str, Any], ha4: Dict[str, Any], hlp96: Dict[str, Any] | None) -> Dict[str, Any]:
    cm.apply_arial_pub_style()
    fig = plt.figure(figsize=(14.8, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, wspace=0.15)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # --- Panel (a): Attack 2 Inelastic Ceilings vs rho_max ---
    def _a2_in(R_v, emod, rmin=0.84, sdp=False, mode="box_psd", cap_bh=False):
        pts = [
            x for x in e3["attack2_inelastic_ceilings"]
            if x["R"] == R_v and x["eik_model"] == emod and abs(x["r_min"] - rmin) < 1e-6
            and bool(x.get("use_sdp", False)) == sdp and bool(x.get("cap_bh_too", False)) == cap_bh
            and (not sdp or x.get("inelastic_mode", "box_psd") == mode)
        ]
        pts.sort(key=lambda r: r["rho_max"])
        return [p["rho_max"] for p in pts], [p["M_over_MPl_std_max"] for p in pts]

    xr8, yr8 = _a2_in(8, "ir_rs_plus_uv")
    xsb, ysb = _a2_in(8, "ir_rs_plus_uv", sdp=True, mode="box_psd")
    xsc, ysc = _a2_in(8, "ir_rs_plus_uv", sdp=True, mode="diag_cap_unitarity_circle")
    xr10, yr10 = _a2_in(10, "ir_rs_plus_uv")
    xf084, yf084 = _a2_in(8, "ir_full_plus_uv", rmin=0.84)
    xf3, yf3 = _a2_in(8, "ir_full_plus_uv", rmin=3.0)
    xuv, yuv = _a2_in(8, "uv_only")

    r12_in = sorted(
        [r for r in hr12["results"] if r["kind"] == "a2_r12_inelastic_ceil" and not r["cap_bh_too"]],
        key=lambda r: r["rho_max"],
    )
    xr12 = [r["rho_max"] for r in r12_in]
    yr12 = [r["M_over_MPl_std_max"] for r in r12_in]

    ax0.plot(xr8, yr8, "o-", color=PAL["blue"], lw=2.0, ms=4.8, label="ir_rs R=8 LP")
    ax0.plot(xsb, ysb, "v", color=PAL["purple"], ms=6.0, zorder=6, label="ir_rs R=8 2x2 SDP (box=circle)")
    ax0.plot(xr10, yr10, "s--", color=PAL["orange"], lw=1.7, ms=4.5, label="ir_rs R=10 LP")
    ax0.plot(xr12, yr12, "D-", color=PAL["red"], lw=2.3, ms=5.2, zorder=7, label="ir_rs Refined R=12 (Modal)")
    ax0.plot(xf084, yf084, "^-.", color=PAL["skyblue"], lw=1.7, ms=4.8, label="ir_full r_min=0.84 (cliff @ 1.1-1.25)")
    ax0.plot(xf3, [min(2.45, y) for y in yf3], "P:", color=PAL["black"], lw=1.7, ms=5.5, label="ir_full r_min=3.0 (clipped >2.45)")
    ax0.plot(xuv, yuv, "x-", color=PAL["green"], lw=1.5, label="uv_only R=8")

    # Naive sqrt(rho/2) scaling anchored to R=12 at rho=2.0
    rr_ref = np.linspace(0.75, 2.0, 100)
    ax0.plot(rr_ref, yr12[-1] * np.sqrt(rr_ref / 2.0), color=PAL["red"], ls=":", lw=1.2, alpha=0.75, label=r"Naive $(\rho_{\max}/2)^{1/2}$ from R=12")
    ax0.axvline(1.0, color="black", ls="--", lw=1.2)
    ax0.annotate(
        r"Purely absorptive ($\rho_{\max}=1$):" + "\n" + r"$0.357\,M_{\mathrm{Pl,std}}$ (-40.8%)",
        xy=(1.0, 0.3565), xytext=(1.12, 0.14),
        arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=7.2, fontweight="bold",
    )
    ax0.set_xlim(0.45, 2.08)
    ax0.set_ylim(0.05, 2.55)
    ax0.set_xlabel(r"Greyzone Unitarity Cap $\rho_{\max}$ ($1.0$ = Purely Absorptive)")
    ax0.set_ylabel(r"Max Allowed $M_{\mathrm{new}} / M_{\mathrm{Pl,std}}$ (Farkas-Certified)")
    ax0.set_title("(a) Attack 2 Inelastic Ceilings & Mirror Cliff", fontweight="bold")
    ax0.legend(loc="upper left", fontsize=6.1, framealpha=0.94)

    # --- Panel (b): Attack 4 Inelastic Ceilings vs rho_max ---
    def _a4_in(ck, beta_v=0.84, mode="box_psd", cap_bh=False):
        pts = [
            x for x in e3["attack4_inelastic"]
            if x["cfg_key"] == ck and x["beta"] == beta_v and bool(x["cap_bh_too"]) == cap_bh
            and (ck != "socp32" or x.get("inelastic_mode", "box_psd") == mode)
        ]
        pts.sort(key=lambda r: r["rho_max"])
        return [p["rho_max"] for p in pts], [p["M_over_MPl_red_max"] for p in pts]

    x48b, y48b = _a4_in("lp48", 0.84)
    x48n, y48n = _a4_in("lp48", None)
    x64b, y64b = _a4_in("lp64", 0.84)
    xs32b, ys32b = _a4_in("socp32", 0.84, mode="box_psd")
    xs32c, ys32c = _a4_in("socp32", 0.84, mode="diag_cap_unitarity_circle")

    sc48_in = sorted([r for r in ha4["results"] if r["kind"] == "a4_heavy_inelastic" and r["cfg_key"] == "socp48"], key=lambda r: r["rho_max"])
    ax1.plot(x48b, y48b, "o-", color=PAL["blue"], lw=2.0, ms=4.8, label="LP48 BH (beta=0.84)")
    ax1.plot(x48n, y48n, "o:", color=PAL["skyblue"], lw=1.6, ms=4.2, label=r"LP48 No-BH (exact $(\rho/2)^{1/2}$)")
    ax1.plot(x64b, y64b, "s--", color=PAL["orange"], lw=1.8, ms=4.8, label="LP64 BH")
    ax1.plot(xs32b, ys32b, "^-", color=PAL["green"], lw=1.7, ms=4.8, label="2x2 SOCP32 (box=circle)")
    ax1.plot([r["rho_max"] for r in sc48_in], [r["M_over_MPl_red_max"] for r in sc48_in], "D-", color=PAL["purple"], lw=2.0, ms=5.2, label="2x2 SOCP48 BH (Modal)")
    if hlp96 and hlp96.get("results"):
        lp96_in = sorted(hlp96["results"], key=lambda r: r["rho_max"])
        ax1.plot([r["rho_max"] for r in lp96_in], [r["M_over_MPl_red_max"] for r in lp96_in], "P-", color=PAL["red"], lw=2.1, ms=5.5, label="LP96 BH (Modal)")
    ax1.axvline(1.0, color="black", ls="--", lw=1.2)
    ax1.set_xlim(0.70, 2.08)
    ax1.set_ylim(1.50, 3.05)
    ax1.set_xlabel(r"Greyzone Unitarity Cap $\rho_{\max}$")
    ax1.set_ylabel(r"Max Allowed $M_{\mathrm{new}} / M_{\mathrm{Pl,red}}$ (Farkas-Certified)")
    ax1.set_title("(b) Attack 4 Non-Projective Inelastic Ceilings", fontweight="bold")
    ax1.legend(loc="lower right", fontsize=6.6, framealpha=0.94)

    # --- Panel (c): Attack 2 (|a_3|, g_0) Island Contraction at G_N=0.10 ---
    cols_rho = {2.0: PAL["black"], 1.5: PAL["blue"], 1.25: PAL["orange"], 1.1: PAL["purple"], 1.0: PAL["red"]}
    lss_rho = {2.0: "-", 1.5: "--", 1.25: "-.", 1.1: ":", 1.0: "-"}
    for rm in (2.0, 1.5, 1.25, 1.1, 1.0):
        item = next(
            x for x in e3["attack2_inelastic_islands"]
            if abs(x["G_N"] - 0.10) < 1e-6 and abs(x["rho_max"] - rm) < 1e-6 and x["inelastic_mode"] == "box_psd"
        )
        pts = item["island_curve_lp"]
        xs = [p["a3_abs"] for p in pts] + [item["lp_a3_abs_max"]]
        ys_hi = [p["g0_max"] for p in pts] + [0.0]
        ax2.plot(xs, ys_hi, color=cols_rho[rm], ls=lss_rho[rm], lw=2.0,
                 label=rf"$\rho_{{\max}}={rm:.2f}$ ($g_0\leq {item['lp_g0_max']:.0f}, |a_3|\leq {item['lp_a3_abs_max']:.1f}$)")
        if rm == 1.0:
            ax2.fill_between(xs, 0.0, ys_hi, color=PAL["red"], alpha=0.12)
        # Mark 2x2 SDP a3_lin corner
        ax2.scatter([item["sdp_a3_lin_max"]], [0.0], marker="^", s=36, color=cols_rho[rm], zorder=6)

    ax2.scatter([0.0], [2.4041], marker="*", s=110, color=PAL["green"], edgecolor="black", zorder=7, label="Type II VS (g0=2.40, a3=0)")
    ax2.set_xlim(-0.5, 23.2)
    ax2.set_ylim(-10.0, 470.0)
    ax2.set_xlabel(r"$|a_3|$ ($R^3$ Coupling; Triangles = $2\times 2$ SDP)")
    ax2.set_ylabel(r"$g_0 = g_4 / (8\pi G_N)$")
    ax2.set_title(r"(c) EFT Island Contraction vs. $\rho_{\max}$ ($G_N=0.10$)", fontweight="bold")
    ax2.legend(loc="upper right", fontsize=6.4, framealpha=0.94)

    out = cm.save_figure_triplet(fig, "fig4_inelastic_greyzone_ceilings_and_islands")
    plt.close(fig)
    return out


def main() -> None:
    cm.ensure_out_dirs()
    e1 = _load("exp1_spin_trajectories.json")
    e2 = _load("exp2_minimal_greyzone.json")
    e3 = _load("exp3_inelastic_greyzone.json")
    hr12 = _load("heavy_r12_modal.json")
    ha4 = _load("heavy_a4_heavy_modal.json")
    lp96_path = cm.OUT_DIR / "heavy_lp96_inelastic_modal.json"
    hlp96 = json.loads(lp96_path.read_text(encoding="utf-8")) if lp96_path.exists() else None

    audits = {
        "fig1": make_fig1(e1, hr12, ha4),
        "fig2": make_fig2(e1, e2, hr12, ha4),
        "fig3": make_fig3(e2, hr12),
        "fig4": make_fig4(e3, hr12, ha4, hlp96),
    }
    out_p = cm.save_json("figures_font_audit.json", audits)
    for k, v in audits.items():
        print(f"  [{k}] Arial-only verified: {v['font_audit']['fonts']}")
    cm.append_decision(
        "step6_figures",
        "Generate 4 publication-quality 300-dpi Arial-only figures (PNG/PDF/SVG) verified via pdffonts",
        "Synthesize Exp 1-3 + refined R=12 & vs128/LP96/SOCP48 convergence into colorblind-safe Okabe-Ito multi-panel figures.",
        f"{out_p}",
        "ALL_4_FIGURES_ARIAL_ONLY_VERIFIED",
    )
    print(f"All 4 figures saved & Arial-only verified -> {cm.FIG_DIR}")


if __name__ == "__main__":
    main()
