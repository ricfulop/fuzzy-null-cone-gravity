#!/usr/bin/env python3
"""Generate 4 publication-quality 300-dpi Arial-only PNG, PDF, and SVG figures for Moonshot 2.

Strict Arial-only rendering: zero LaTeX/mathtext, pdf.fonttype=42, ps.fonttype=42,
svg.fonttype='none' (verified via /opt/homebrew/bin/pdffonts).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from core_moonshot2 import OUT_DIR

FIG_DIR = OUT_DIR / "figures"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.unicode_minus": False,
    "text.usetex": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.8,
})


def _fmt_sci(y: float, _pos: int | None = None) -> str:
    if y <= 0:
        return "0"
    exp = int(np.floor(np.log10(y)))
    mant = y / (10.0 ** exp)
    if abs(mant - 1.0) < 0.05:
        return f"1e{exp:+d}".replace("+", "")
    return f"{y:.1e}"


def _save_all(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"{stem}.{ext}"
        kw = {"dpi": 300, "bbox_inches": "tight"} if ext == "png" else {"bbox_inches": "tight"}
        fig.savefig(p, **kw)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 1: Prong A Positive Controls & Exact Level-2 K_2 Theorem
# ---------------------------------------------------------------------------


def make_fig1(u1: Dict[str, Any], pa: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.3))
    fig.subplots_adjust(wspace=0.32)

    # Panel A: Multi-line W_{12|345} Cauchy convergence on VS - EH (zero n=0 poles!)
    ax = axes[0]
    lines_data = u1["vs_minus_eh_multiline_cauchy"]["lines"]
    colors = {"L12": "#1b4f72", "L34": "#1e8449", "L23": "#b03a2e"}
    markers = {"L12": "o", "L34": "s", "L23": "^"}
    for ln in ("L12", "L34", "L23"):
        conv = lines_data[ln]["convergence"]
        ns = [r["N_max"] for r in conv]
        ce_e = [r["once_sub_Ce_rel_err"] for r in conv]
        co_e = [r["twice_sub_Co_rel_err"] for r in conv]
        ax.semilogy(ns, ce_e, marker=markers[ln], lw=1.7, ms=4.5, color=colors[ln], label=f"{ln} Ce (tail={lines_data[ln]['tail_extrap_Ce_rel_err']:.1e})")
        ax.semilogy(ns, co_e, ls="--", lw=1.1, alpha=0.65, color=colors[ln])
    ax.axhline(0.884, color="#7f8c8d", ls=":", lw=1.4, label="Front 1 Hurwitz fail (0.884)")
    ax.axhline(1e-3, color="#2c3e50", ls="-.", lw=1.0, label="Positive-control gate (1e-3)")
    ax.set_xlabel("Cauchy truncation level N_max")
    ax.set_ylabel("Relative error on VS - EH (solid: Ce, dashed: Co)")
    ax.set_title("A. W_{12|345} Multi-Line Cauchy Control", fontweight="bold", loc="left")
    ax.set_ylim(3e-6, 3.0)
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="lower left")

    # Panel B: Exact Double-Residue Polynomial Recovery across all 3 double-pole orbits
    ax = axes[1]
    dr = pa["exp_A1_double_residue_and_1D_cauchy"]["double_residue_polynomial_control"]
    labels, full_ce, full_co, spin_ce = [], [], [], []
    for orb, pairs in dr.items():
        for nm, rec in pairs.items():
            labels.append(f"{orb.replace('D_', '')}\n{nm}")
            full_ce.append(max(rec["Ce_FullDegen_OOS"], 1e-16))
            full_co.append(max(rec["Co_FullDegen_OOS"], 1e-16))
            spin_ce.append(max(rec["Ce_SpinCap_OOS"], 1e-16))
    x = np.arange(len(labels))
    w = 0.27
    ax.bar(x - w, full_ce, w, color="#1b4f72", label="FullDegen Ce (exact poly)")
    ax.bar(x, full_co, w, color="#2e86c1", label="FullDegen Co (exact poly)")
    ax.bar(x + w, spin_ce, w, color="#c0392b", label="SpinCap J <= 2n-4 (rejected)")
    ax.set_yscale("log")
    ax.axhline(1e-10, color="#1e8449", ls="-.", lw=1.2, label="Residue gate (1e-10)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(1e-17, 10.0)
    ax.set_ylabel("Held-out OOS relative error on VS - EH")
    ax.set_title("B. Exact Double-Residue Polynomial Gate", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="center right")

    # Panel C: K_2 exact minimal scalar-graviton vs Front 1 J_45 = 2m - 2 leakage
    ax = axes[2]
    k2 = pa["exp_A2_level2_minimal_K2_theorem"]
    f1_ms = [r["m"] for r in k2["front1_delta_R2_leading_regge_J45_leakage"]]
    f1_c = [abs(r["leading_coeff"]) for r in k2["front1_delta_R2_leading_regge_J45_leakage"]]
    ax.semilogy(f1_ms, f1_c, "s-", color="#c0392b", lw=1.8, ms=6.0, label="Front 1 delta R_2: J_45=2m-2 leak")
    # Plot K_2 exact checks as horizontal / marker benchmarks
    k2_pts_m = [1, 2, 3, 4]
    k2_vals = [
        max(k2["m1_pole_residual"], 1e-22),
        max(k2["K2_double_residue_D22_SpinCap_Ce_OOS"], 1e-22),
        max(k2["m3_pole_residual"], 1e-22),
        max(k2["m4_pole_residual"], 1e-22),
    ]
    ax.semilogy(k2_pts_m, k2_vals, "o-", color="#1e8449", lw=1.8, ms=6.0, label="K_2 minimal: m!=2 poles & D22 SpinCap err")
    ax.annotate(f"D22 SpinCap Ce\nerr = {k2['K2_double_residue_D22_SpinCap_Ce_OOS']:.2e}", xy=(2, k2_vals[1]), xytext=(2.45, 3e-13),
                arrowprops={"arrowstyle": "->", "color": "#1e8449", "lw": 1.0}, fontsize=7.6, color="#145a32")
    ax.annotate("Zero m=1,3,4 poles\n(<= 5.3e-21)", xy=(3, k2_vals[2]), xytext=(3.6, 1e-18),
                arrowprops={"arrowstyle": "->", "color": "#1e8449", "lw": 1.0}, fontsize=7.6, color="#145a32")
    ax.set_xticks([1, 2, 3, 4, 5, 6])
    ax.set_ylim(1e-23, 1.0)
    ax.set_xlabel("Subchannel mass level m")
    ax.set_ylabel("|Leading-Regge leakage| or K_2 residual")
    ax.set_title("C. Exact Level-2 K_2 vs Front 1 Leakage", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="center right", bbox_to_anchor=(0.99, 0.62))

    _save_all(fig, "fig1_prongA_positive_control_and_K2")


# ---------------------------------------------------------------------------
# Figure 2: Prong A Global Multi-Line Cauchy Bootstrap Verdict & Open Boundary
# ---------------------------------------------------------------------------


def make_fig2(pa: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    fig.subplots_adjust(wspace=0.32)

    a3 = pa["exp_A3_global_multi_line_cauchy_bootstrap"]
    regs = a3["regimes"]

    # Panel A: 4-regime comparison (in-sample max rel err & OOS bnd) for VS - EH, S_{2,4}, H_3^(2), Combo
    ax = axes[0]
    reg_keys = ["FullDegen_AllowN1", "FullDegen_NoN1", "SpinCap_AllowN1", "SpinCap_NoN1"]
    reg_labs = ["FullDegen\nAllowN1", "FullDegen\nNoN1", "SpinCap\nAllowN1", "SpinCap\nNoN1"]
    fams_a = [
        ("VS_minus_EH", "VS - EH (control)", "#1b4f72", "o"),
        ("S_2_4", "S_{2,4}", "#1e8449", "s"),
        ("H_3_m2", "H_3^(2)", "#d35400", "^"),
        ("Combo_Opt_S24_H123", "Optimal Combo", "#7d3c98", "D"),
    ]
    x = np.arange(len(reg_keys))
    for fk, flab, col, mk in fams_a:
        vals = []
        for rk in reg_keys:
            rec = regs[rk]["families"][fk]
            v = rec.get("in_max_rel", max(rec["in_bnd_rel"], rec["in_res12_rel"], rec["in_crs_rel"], rec["in_dp_rel"]))
            vals.append(v)
        ax.semilogy(x, vals, marker=mk, lw=1.8, ms=6.0, color=col, label=flab)
    ax.axhline(1e-3, color="#2c3e50", ls="-.", lw=1.1, label="1e-3 consistency gate")
    ax.set_xticks(x)
    ax.set_xticklabels(reg_labs, fontsize=8.0)
    ax.set_ylim(1e-5, 4.0)
    ax.set_ylabel("Max in-sample relative error (bnd, res12, crs, dp)")
    ax.set_title("A. Global 4-Regime Cauchy Bootstrap", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="center right", bbox_to_anchor=(0.98, 0.50))

    # Panel B: SpinCap_NoN1 (2509 rows vs 428 cols, 5.86x overdetermined) Positive/Negative Controls vs Candidates
    ax = axes[1]
    sc_fams = regs["SpinCap_NoN1"]["families"]
    order_b = [
        ("VS_minus_EH", "VS-EH\n(ctrl)"),
        ("NEG_DoublePole_n2", "NEG\nDblPole"),
        ("NEG_Spin2_n2_viol", "NEG\nSpin2"),
        ("S_2_4", "S_{2,4}"),
        ("H_1_m2", "H_1^(2)"),
        ("H_2_m2", "H_2^(2)"),
        ("H_3_m2", "H_3^(2)"),
        ("Combo_Opt_S24_H123", "Opt\nCombo"),
    ]
    xb = np.arange(len(order_b))
    w = 0.27
    in_max = [sc_fams[k].get("in_max_rel", max(sc_fams[k]["in_bnd_rel"], sc_fams[k]["in_res12_rel"], sc_fams[k]["in_crs_rel"], sc_fams[k]["in_dp_rel"])) for k, _ in order_b]
    oos_b = [sc_fams[k]["oos_bnd_rel"] for k, _ in order_b]
    dual_lb = [sc_fams[k]["exact_dual_Linf_LB"] for k, _ in order_b]
    ax.bar(xb - w, in_max, w, color="#1b4f72", label="In-sample max rel")
    ax.bar(xb, oos_b, w, color="#2e86c1", label="Held-out OOS bnd")
    ax.bar(xb + w, dual_lb, w, color="#c0392b", label="Exact dual L_inf LB")
    ax.set_yscale("log")
    ax.axhline(1e-3, color="#2c3e50", ls="-.", lw=1.0)
    ax.axvline(2.5, color="#7f8c8d", ls="--", lw=1.0)
    ax.text(1.0, 2.2, "Rejected controls", ha="center", fontsize=7.6, color="#922b21", fontweight="bold")
    ax.text(5.2, 2.2, "Regime-II survive (n<=2 + tail)", ha="center", fontsize=7.6, color="#145a32", fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels([lab for _, lab in order_b], fontsize=7.3)
    ax.set_ylim(1e-5, 5.0)
    ax.set_ylabel("Relative residual / Exact dual LB")
    ax.set_title("B. SpinCap_NoN1 (5.86x Overdetermined)", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="lower left")

    # Panel C: Pure-Level-2 zero-tail audit (why K_2 alone requires infinite tower n >= 3!)
    ax = axes[2]
    pl2 = a3["pure_level2_zero_tail_audit"]
    degs = [0, 1, 2, 3, 4]
    dlbs = [pl2[f"deg_poly={d}"]["exact_dual_Linf_LB"] for d in degs]
    bnds = [pl2[f"deg_poly={d}"]["bnd_rel"] for d in degs]
    mths = [pl2[f"deg_poly={d}"]["max_abs_theta"] for d in degs]

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l1 = ax.semilogy(degs, bnds, "o-", color="#1b4f72", lw=1.8, ms=5.5, label="Boundary rel err")
    l2 = ax.semilogy(degs, dlbs, "s--", color="#c0392b", lw=1.8, ms=5.5, label="Exact dual L_inf LB")
    l3 = ax2.semilogy(degs, mths, "^:", color="#d35400", lw=1.6, ms=5.5, label="max |theta| (right axis)")
    ax.set_xticks(degs)
    ax.set_xlabel("Subchannel polynomial degree deg_poly (zero n>=3 tail)")
    ax.set_ylabel("Pure-Level-2 SpinCap residual / Dual LB")
    ax2.set_ylabel("Parameter norm max |theta|", color="#a04000")
    ax2.tick_params(axis="y", labelcolor="#a04000")
    ax.set_ylim(1e-5, 5e-2)
    ax2.set_ylim(10.0, 5e3)
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax2.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.set_title("C. Pure Level-2 Zero-Tail Obstruction", fontweight="bold", loc="left")
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    lns = l1 + l2 + l3
    ax.legend(lns, [l.get_label() for l in lns], frameon=True, framealpha=0.92, loc="center left")

    _save_all(fig, "fig2_prongA_global_cauchy_bootstrap")


# ---------------------------------------------------------------------------
# Figure 3: Prong B1 Finite-Width & Second-Sheet 5-Gate Audit
# ---------------------------------------------------------------------------


def make_fig3(b1: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    fig.subplots_adjust(wspace=0.33)

    # Panel A: FW-A Obstructions (beta=3/2 physical-sheet tachyon & beta=1/2 Phragmen-Lindelof blowup)
    ax = axes[0]
    fwa = b1["mechanism_FW_A_nonlinear_trajectories"]
    pl_scan = fwa["beta_1_2_herglotz_PL_obstruction"]["phragmen_lindelof_scan_t_m037"]
    Rs = [r["R"] for r in pl_scan]
    alpha_eff = [r["eff_power_logM_over_logR"] for r in pl_scan]
    # Tree VS effective power at same R (using log_abs_M4_VS_tree / log(R))
    alpha_vs = [r["log_abs_M4_VS_tree"] / np.log(r["R"]) for r in pl_scan]
    ax.plot(Rs, alpha_eff, "s-", color="#c0392b", lw=1.9, ms=6.0, label="FW-A beta=1/2 Herglotz (PL blowup)")
    ax.plot(Rs, alpha_vs, "o-", color="#1e8449", lw=1.7, ms=5.5, label="Tree Type II VS (Regge < 2)")
    ax.axhline(2.0, color="#2c3e50", ls="--", lw=1.2, label="Phragmen-Lindelof bound alpha = 2")
    ax.set_xscale("log", base=2)
    ax.set_xticks(Rs)
    ax.set_xticklabels([str(r) for r in Rs])
    ax.set_ylim(0.7, 5.0)
    ax.set_xlabel("Complex radius R = |s| at arg(s) = pi/2, t = -0.37")
    ax.set_ylabel("Effective growth exponent log|M_4| / log R")
    ax.set_title("A. FW-A Trajectory Obstructions", fontweight="bold", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    # Inset note for beta=3/2 tachyon
    t01 = [r for r in fwa["beta_3_2_physical_sheet_obstruction"] if abs(r["c_Gamma"] - 0.1) < 1e-6][0]
    ax.text(
        4.2, 4.30,
        f"FW-A beta=3/2 (c_G=0.10):\n1st-sheet tachyon s = {t01['physical_sheet_tachyon_s_n1']:.1f}\nCauchy winding = {t01['cauchy_winding_around_tachyon']:.3f}",
        fontsize=7.4, bbox={"boxstyle": "round,pad=0.35", "facecolor": "#fdedec", "edgecolor": "#c0392b", "lw": 0.8},
    )
    ax.legend(frameon=True, framealpha=0.92, loc="lower right")

    # Panel B: FW-B Second-Sheet Ghost Persistence vs 5-Gate Survival across c_Gamma = 0.01..1.20
    ax = axes[1]
    fwb = b1["mechanism_FW_B_crossing_symmetric_smearing"]["fw_b_7family_unitarity_and_eft_sweep"]
    cgs = [r["c_Gamma"] for r in fwb["TypeII_VS"]["sweep"]]
    # Plot max 8pi G_N M^2 for ghost-free families vs worst negative Im a_J magnitude for ghosted families!
    ax.plot(cgs, [r["max_8piG_M2_for_Im_aJ_le_2"] for r in fwb["TypeII_VS"]["sweep"]], "o-", color="#1b4f72", lw=1.8, ms=5.0, label="Type II VS (5/5 gates, 0 ghosts)")
    ax.plot(cgs, [r["max_8piG_M2_for_Im_aJ_le_2"] for r in fwb["VS_plus_1.5_S24"]["sweep"]], "s--", color="#2471a3", lw=1.6, ms=4.8, label="VS + 1.5 S_{2,4} (5/5 gates, 0 ghosts)")
    ax.plot(cgs, [r["max_8piG_M2_for_Im_aJ_le_2"] for r in fwb["VS_plus_5.0_H3"]["sweep"]], "^-", color="#1e8449", lw=1.9, ms=5.5, label="VS + 5.0 H_3^(2) (5/5 gates, 8piG=4.53)")
    ax.axhline(6.18, color="#7f8c8d", ls=":", lw=1.2, label="Attack 4 non-projective wall (6.18)")
    ax.set_xscale("log")
    ax.set_xticks(cgs)
    ax.set_xticklabels([f"{c:g}" for c in cgs], fontsize=8.0)
    ax.set_ylim(0.0, 7.0)
    ax.set_xlabel("Second-sheet width parameter c_Gamma")
    ax.set_ylabel("Unitarity ceiling max (8*pi*G_N M^2)")
    ax.set_title("B. FW-B Ghost-Free 5-Gate Survivors", fontweight="bold", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.text(
        0.012, 0.35,
        "2nd-Sheet Ghost Persistence (ALL c_G <= 1.20):\n"
        "  Coon q=0.85: min Im a_J(d44) = -4.19e-5 (FAIL)\n"
        "  Curved n^0.85: min Im a_J(d44) = -7.17e-2 (FAIL)\n"
        "  CHR lam=0.5: j=2.94, min Re delta=-0.65 (FAIL)",
        fontsize=7.2, bbox={"boxstyle": "round,pad=0.35", "facecolor": "#fef9e7", "edgecolor": "#b7950b", "lw": 0.8},
    )
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")

    # Panel C: FW-C Gravitational Width Gamma_n = c_G G_N M_n^3 Phase Diagram (8pi G M^2 vs c_Gamma)
    ax = axes[2]
    fwc = b1["mechanism_FW_C_gravitational_herglotz_width"]["fw_c_gravitational_width_audit"]
    sw_vs = fwc["VS_plus_5.0_H3"]["sweep"]
    cg_vals = sorted({r["c_Gamma"] for r in sw_vs})
    k2_vals = sorted({r["kappa2_8piG"] for r in sw_vs})
    grid = np.zeros((len(cg_vals), len(k2_vals)))
    for r in sw_vs:
        i = cg_vals.index(r["c_Gamma"])
        j = k2_vals.index(r["kappa2_8piG"])
        grid[i, j] = 1.0 if r["pass_full_unitarity"] else 0.0
    # Show max|f_J| contour/heatmap with pass/fail markers!
    fmax_grid = np.zeros_like(grid)
    for r in sw_vs:
        i = cg_vals.index(r["c_Gamma"])
        j = k2_vals.index(r["kappa2_8piG"])
        fmax_grid[i, j] = min(r["max_abs_fJ"], 2.0)
    im = ax.imshow(fmax_grid, origin="lower", aspect="auto", cmap="RdYlGn_r", vmin=0.1, vmax=1.5)
    for i in range(len(cg_vals)):
        for j in range(len(k2_vals)):
            ok = grid[i, j] > 0.5
            txt = f"{fmax_grid[i,j]:.2f}\n{'PASS' if ok else 'FAIL'}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.2,
                    color="black" if fmax_grid[i, j] < 1.15 else "white", fontweight="bold" if ok else "normal")
    ax.set_xticks(range(len(k2_vals)))
    ax.set_xticklabels([f"{v:g}" for v in k2_vals])
    ax.set_yticks(range(len(cg_vals)))
    ax.set_yticklabels([f"{v:g}" for v in cg_vals])
    ax.axhline(0.5, color="#1b4f72", ls="--", lw=1.4)
    ax.text(2.0, 0.55, "Exact elastic BW wall: c_Gamma >= 0.25", ha="center", va="bottom", fontsize=7.4, color="#1b4f72", fontweight="bold")
    ax.set_xlabel("Gravitational coupling 8*pi*G_N M^2")
    ax.set_ylabel("Width coefficient c_Gamma (Gamma_n = c_G G_N M_n^3)")
    ax.set_title("C. FW-C max|f_J| (VS+5 H_3; Herglotz w=0)", fontweight="bold", loc="left")

    _save_all(fig, "fig3_prongB1_finite_width_5gate_audit")


# ---------------------------------------------------------------------------
# Figure 4: Prong B2 Intrinsically 4D Helicity-Split & w_{1+infty} Windows
# ---------------------------------------------------------------------------


def make_fig4(b2: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4))
    fig.subplots_adjust(wspace=0.33)

    e1 = b2["exp_B2_1_coupled_3helicity_2x2_psd"]
    models = e1["coupled_2x2_models_audit"]

    # Panel A: Attack 1 Coupled (g_0, f_0) Island + Intrinsically 4D Helicity-Split UV Models
    ax = axes[0]
    # Attack 1 exact allowed rectangle: g_0 in [0, 5.8553] (no-j0) / [0, 5.404+] and |f_0| <= 5.0395 (std), |f_0| <= 7.054 (pg_gap4)
    ax.axvspan(0, 5.8553, ymin=0, ymax=5.0395 / 6.2, color="#d5f5e3", alpha=0.45, label="Attack 1 std island (|f_0| <= 5.04)")
    ax.axhline(5.0395, color="#1e8449", ls="--", lw=1.2)
    ax.axvline(5.8553, color="#1b4f72", ls=":", lw=1.2, label="Attack 1 no-j0 ceiling (g_0 <= 5.86)")
    ax.plot([0, 6.0], [0, 6.0], "--", color="#7f8c8d", lw=0.9, label="Parity-even diagonal f_0 = g_0")

    pts_spec = [
        ("VS_plus_5.0_H3_parity_split_allplus", "VS+5 H_3\n(parity-split)", "#1e8449", "o", (-0.35, 0.60)),
        ("Heterotic_plus_1.5_S24_parity_split", "Het+1.5 S24\n(parity-split)", "#2471a3", "s", (-0.35, 0.85)),
        ("Heterotic_plus_0.2_gS24_a3_0", "Het+0.2 gS24\n(a3=0, M_-+++!=0)", "#8e44ad", "D", (0.28, -0.58)),
        ("Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65", "Bos h=0.5+S24+gS24\n(all 3 hel, a3=0.65)", "#d35400", "^", (-2.15, 0.72)),
        ("Bosonic_parity_even_a3_0.7", "Bos parity-even\n(outside std f_0)", "#566573", "v", (-2.15, 0.05)),
        ("VS_plus_gS24_a3_0_OBSTRUCTED", "VS+gS24\n(OBSTRUCTED)", "#c0392b", "X", (-0.35, 0.52)),
    ]
    for mk_key, label, col, marker, (dx, dy) in pts_spec:
        m = models[mk_key]
        g0, f0 = m["EFT_g0"], m["EFT_f0"]
        ax.scatter([g0], [f0], s=68, color=col, marker=marker, zorder=5, edgecolors="black", linewidths=0.5)
        ax.annotate(label, xy=(g0, f0), xytext=(g0 + dx, f0 + dy),
                    arrowprops={"arrowstyle": "->", "color": col, "lw": 0.9}, fontsize=7.2, color=col, fontweight="bold")
    ax.set_xlim(1.8, 6.2)
    ax.set_ylim(-0.4, 6.2)
    ax.set_xlabel("EFT Wilson coefficient g_0 = M_4(--++) R^4")
    ax.set_ylabel("EFT Wilson coefficient f_0 = M_4(++++) R^4")
    ax.set_title("A. 4D Helicity-Split Models vs Attack 1", fontweight="bold", loc="left")
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="lower right")

    # Panel B: Exact 80-digit Non-10D Deformation Amplitude Windows (|c_max|)
    ax = axes[1]
    w_labels = [
        "All-Plus\nS_{2,4}\n(a_3=0)",
        "All-Plus\nH_3^(2)\n(a_3=0)",
        "1-Minus\nHet+gS24\n(a_3=0)",
        "1-Minus\nVS+gS24\n(FAIL)",
        "R^3\nVS+a_3\n(FAIL)",
    ]
    w_vals = [
        e1["parity_split_allplus_windows"]["S_2_4"]["pure_allplus_dF_max_abs_chd_at_cf0"],
        e1["parity_split_allplus_windows"]["H_3_m2"]["pure_allplus_dF_max_abs_chd_at_cf0"],
        e1["heterotic_massive_single_minus_gS24_max_abs_cg"],
        0.0,
        0.0,
    ]
    w_cols = ["#1b4f72", "#1e8449", "#8e44ad", "#c0392b", "#c0392b"]
    xb = np.arange(len(w_labels))
    bars = ax.bar(xb, w_vals, width=0.56, color=w_cols, edgecolor="black", linewidth=0.6)
    for b, v in zip(bars, w_vals):
        txt = f"{v:.2f}" if v > 0 else "0.00\n(FAIL)"
        ax.text(b.get_x() + b.get_width() / 2, v + 0.25, txt, ha="center", va="bottom",
                fontsize=7.8, fontweight="bold", color="#145a32" if v > 0 else "#922b21")
    ax.set_xticks(xb)
    ax.set_xticklabels(w_labels, fontsize=7.6)
    ax.set_ylim(0, 11.8)
    ax.set_ylabel("Max allowed 80-digit 2x2 PSD coupling |c_max|")
    ax.set_title("B. Exact 80-Digit Non-10D UV Windows", fontweight="bold", loc="left")
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.text(
        3.1, 8.6,
        f"Bosonic n=1 J=4 Rank-1 control:\nratio = 1.000000000000\nerr = {e1['bosonic_2x2_normalization_control']['ratio_err_from_exact_factor']:.2e}",
        ha="center", fontsize=7.2, bbox={"boxstyle": "round,pad=0.35", "facecolor": "#ebf5fb", "edgecolor": "#1b4f72", "lw": 0.8},
    )

    # Panel C: 5-Point Anti-Holomorphic [12] = 0 Pole vs Holomorphic <12> = 0 + w_{1+infty} Jacobi
    ax = axes[2]
    e2 = b2["exp_B2_2_winfty_celestial_algebra"]
    e3 = b2["exp_B2_3_5pt_s12_antiholo_pole"]
    cats = ["[12]=1e-6\nR3/EH", "[12]=1e-8\nR3/EH", "<12>=1e-6\n|EH|", "w1+inf\na3=0", "R^3\nO(a3)", "R^3\nO(a3^2)"]
    vals_c = [
        e3["anti_holomorphic_eps_1e-6"]["ratio_R3_over_EH"],
        e3["anti_holomorphic_eps_1e-8"]["ratio_R3_over_EH"],
        e3["holomorphic_eps_1e-6"]["abs_M5_EH"],
        1e-45,  # exact symbolic 0
        21.0 / 8.0,
        3003.0 / 32.0,
    ]
    cols_c = ["#8e44ad", "#6c3483", "#1b4f72", "#1e8449", "#c0392b", "#922b21"]
    xc = np.arange(len(cats))
    ax.bar(xc, vals_c, width=0.56, color=cols_c, edgecolor="black", linewidth=0.5)
    ax.set_yscale("log")
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=7.4)
    ax.set_ylim(1e-48, 1e16)
    ax.set_ylabel("Amplitude ratio or symbolic Jacobi magnitude")
    ax.set_title("C. 5-pt [12]=0 Pole & w_{1+infty} Algebra", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.text(1.5, 5e10, f"100x scaling = {e3['pole_1_over_sq12_scaling_ratio_100x']:.4f}\nres err = {e3['residue_constancy_rel_err']:.2e}",
            ha="center", fontsize=7.3, color="#6c3483", fontweight="bold")
    ax.text(3.0, 1e-36, "Exact\n0", ha="center", fontsize=7.5, color="#145a32", fontweight="bold")

    _save_all(fig, "fig4_prongB2_4d_helicity_winfty")


def main() -> None:
    u1 = json.loads((OUT_DIR / "unitA1_W_basis_positive_control.json").read_text())
    pa = json.loads((OUT_DIR / "prongA_cauchy_bootstrap_results.json").read_text())
    b1 = json.loads((OUT_DIR / "prongB1_finite_width_results.json").read_text())
    b2 = json.loads((OUT_DIR / "prongB2_4d_helicity_winfty_results.json").read_text())

    make_fig1(u1, pa)
    make_fig2(pa)
    make_fig3(b1)
    make_fig4(b2)
    print(f"Generated all 4 figures (PNG/PDF/SVG) in {FIG_DIR}")


if __name__ == "__main__":
    main()
