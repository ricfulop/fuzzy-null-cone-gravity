#!/usr/bin/env python3
"""Generate publication-quality Arial-only figures for Wave 9 Wall 1B."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import wave9_common as wc  # noqa: E402

# Okabe-Ito colorblind-safe palette
PAL = {
    "blue": "#0072B2",
    "orange": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "amber": "#E69F00",
    "slate": "#4D5656",
    "charcoal": "#1C2833",
    "red": "#B03A2E",
}


def _configure_arial_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.0,
        "legend.fontsize": 8.3,
        "figure.facecolor": "white",
    })


def _save_all_formats(fig: plt.Figure, stem: str) -> Dict[str, Any]:
    fig_repo = wc.REPO_DIR / "figures"
    fig_scr = wc.SCRATCH_DIR / "figures"
    fig_repo.mkdir(parents=True, exist_ok=True)
    fig_scr.mkdir(parents=True, exist_ok=True)

    saved: Dict[str, Any] = {}
    for ext in ("png", "pdf", "svg"):
        p_repo = fig_repo / f"{stem}.{ext}"
        p_scr = fig_scr / f"{stem}.{ext}"
        kw = {"dpi": 250} if ext == "png" else {}
        fig.savefig(p_repo, bbox_inches="tight", **kw)
        fig.savefig(p_scr, bbox_inches="tight", **kw)
        if ext == "svg":
            svg_txt = p_repo.read_text(encoding="utf-8")
            wc.check_clean_and_finite(svg_txt, f"{stem}.svg")
        saved[f"{ext}_repo"] = str(p_repo)
        saved[f"{ext}_scratch"] = str(p_scr)

    saved["pdf_font_audit"] = wc.verify_pdf_arial_only(fig_repo / f"{stem}.pdf")
    plt.close(fig)
    return saved


def _extract_closed_polygon(
    isl: Dict[str, Any],
    slices_key: str,
    lo_key: str,
    hi_key: str,
) -> Tuple[np.ndarray, np.ndarray]:
    pts = isl.get(slices_key, [])
    if not pts:
        return np.array([]), np.array([])
    g_lo = float(isl["g0_min"])
    g_hi = float(isl["g0_max"])
    gs = [g_lo] + [float(p["g0"]) for p in pts] + [g_hi]
    hi_vals = [0.5 * (float(pts[0][hi_key]) + float(pts[0][lo_key]))] + [float(p[hi_key]) for p in pts] + [0.5 * (float(pts[-1][hi_key]) + float(pts[-1][lo_key]))]
    lo_vals = [0.5 * (float(pts[0][hi_key]) + float(pts[0][lo_key]))] + [float(p[lo_key]) for p in pts] + [0.5 * (float(pts[-1][hi_key]) + float(pts[-1][lo_key]))]
    xs = np.array(gs + list(reversed(gs)), dtype=np.float64)
    ys = np.array(hi_vals + list(reversed(lo_vals)), dtype=np.float64)
    return xs, ys


def build_figure1(d1: Dict[str, Any]) -> Dict[str, Any]:
    """Generate Fig 1: Strongly-coupled unitarity islands, area shrinkage & Farkas intervals."""
    _configure_arial_style()
    fig, axes = plt.subplots(2, 2, figsize=(16.4, 11.6))
    plt.subplots_adjust(left=0.06, right=0.98, top=0.90, bottom=0.07, hspace=0.33, wspace=0.46)

    ra = d1["regime_a_unbounded_linear"]
    eik_r10 = {round(float(r["M_new_over_MPl_std"]), 2): r for r in d1["regime_b_eikonal_R10"] if r.get("feasible")}
    eik_r12 = {round(float(r["M_new_over_MPl_std"]), 2): r for r in d1["regime_b_eikonal_R12"] if r.get("feasible")}
    bh_r12 = {round(float(r["M_new_over_MPl_std"]), 2): r for r in d1["regime_c_bh_eik_R12_absorbed"] if r.get("feasible")}

    # Panel (a): (g_0, f_0) Islands
    ax = axes[0, 0]
    xs, ys = _extract_closed_polygon(ra["R10_p0995_full6"], "g0_f0_slices", "f0_min", "f0_max")
    ax.fill(xs, ys, color="#D5D8DC", alpha=0.55, edgecolor=PAL["slate"], linewidth=1.4, label="Regime (a): Unbounded (Attack 1 R=10, 6-curve)")
    f0_vals = list(ys)

    curve_specs = [
        (0.10, eik_r10, PAL["sky"], "-", "Regime (b) Eikonal R=10 (Q_keep), M/M_Pl = 0.10"),
        (0.20, eik_r10, PAL["blue"], "-", "Regime (b) Eikonal R=10 (Q_keep), M/M_Pl = 0.20"),
        (0.35, eik_r10, PAL["green"], "-", "Regime (b) Eikonal R=10 (Q_keep), M/M_Pl = 0.35"),
        (0.50, eik_r10, PAL["amber"], "-", "Regime (b) Eikonal R=10 (Q_keep), M/M_Pl = 0.50"),
    ]
    for xv, mp_dict, col, ls, lbl in curve_specs:
        if xv in mp_dict:
            px, py = _extract_closed_polygon(mp_dict[xv], "g0_f0_slices", "f0_min", "f0_max")
            ax.plot(px, py, color=col, linestyle=ls, linewidth=1.9, label=lbl)
            ax.fill(px, py, color=col, alpha=0.08)
            f0_vals.extend(py.tolist())

    if 0.35 in bh_r12:
        bx, by = _extract_closed_polygon(bh_r12[0.35], "g0_f0_slices", "f0_min", "f0_max")
        ax.plot(bx, by, color=PAL["red"], linestyle="--", linewidth=2.0, label="Regime (c) BH Core + Eikonal R=12 (Q_keep), M/M_Pl = 0.35")
        f0_vals.extend(by.tolist())

    ax.scatter([2.4041138], [0.0], marker="*", s=160, color=PAL["orange"], edgecolor="black", zorder=10, label="Type II VS (2*zeta(3), 0)")
    ax.scatter([3.4041138], [0.0], marker="D", s=65, color=PAL["purple"], edgecolor="black", zorder=10, label="Heterotic (2*zeta(3)+1, 0)")
    f_lo_lim = min(-34.0, min(f0_vals) - 6.0)
    f_hi_lim = max(56.0, max(f0_vals) + 28.0)
    ax.set_ylim(f_lo_lim, f_hi_lim)
    ax.set_title("(a) (g_0, f_0) Positivity vs Unitarity-Capped Islands (0 <= Im f_J <= 2)")
    ax.set_xlabel("g_0 (R^4 coefficient)")
    ax.set_ylabel("f_0 (parity-odd / all-plus R^4 coefficient)")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.94)

    # Panel (b): (g_0, a_3) Islands
    ax = axes[0, 1]
    xs, ys = _extract_closed_polygon(ra["R10_p0995_full6"], "g0_a3_slices", "a3_min", "a3_max")
    ax.fill(xs, ys, color="#D5D8DC", alpha=0.55, edgecolor=PAL["slate"], linewidth=1.4, label="Regime (a): Unbounded (Attack 1 R=10, 6-curve)")
    a3_vals = list(ys)
    for xv, mp_dict, col, ls, lbl in curve_specs:
        if xv in mp_dict:
            px, py = _extract_closed_polygon(mp_dict[xv], "g0_a3_slices", "a3_min", "a3_max")
            ax.plot(px, py, color=col, linestyle=ls, linewidth=1.9, label=lbl)
            ax.fill(px, py, color=col, alpha=0.08)
            a3_vals.extend(py.tolist())
    if 0.35 in bh_r12:
        bx, by = _extract_closed_polygon(bh_r12[0.35], "g0_a3_slices", "a3_min", "a3_max")
        ax.plot(bx, by, color=PAL["red"], linestyle="--", linewidth=2.0, label="Regime (c) BH Core R=12 (Q_keep), M/M_Pl = 0.35")
        a3_vals.extend(by.tolist())
        bh_a3_max = max(abs(float(bh_r12[0.35]["a3_max"])), abs(float(bh_r12[0.35]["a3_min"])))
        bh_area_ga = max(1e-9, float(bh_r12[0.35]["area_g0_a3"]))
        g_mid = 0.5 * (float(bh_r12[0.35]["g0_min"]) + float(bh_r12[0.35]["g0_max"]))
        if 0.35 in eik_r12:
            collapse_r12 = float(eik_r12[0.35]["area_g0_a3"]) / bh_area_ga
            ann_txt = f"R=12 BH abs: |a_3| <= {bh_a3_max:.3f}\n({collapse_r12:.1f}x collapse vs R=12 Eikonal)"
        else:
            ann_txt = f"R=12 BH abs: |a_3| <= {bh_a3_max:.3f}"
        ax.annotate(
            ann_txt,
            xy=(g_mid, bh_a3_max), xytext=(105.0, -10.5),
            fontsize=7.8, color=PAL["red"], fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=1.2),
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PAL["red"], alpha=0.92),
        )
    ax.scatter([2.4041138], [0.0], marker="*", s=160, color=PAL["orange"], edgecolor="black", zorder=10, label="Type II VS (a_3 = 0)")
    a_lo_lim = min(-29.0, min(a3_vals) - 6.0)
    a_hi_lim = max(44.0, max(a3_vals) + 22.0)
    ax.set_ylim(a_lo_lim, a_hi_lim)
    ax.set_title("(b) (g_0, a_3) Spin-Flip R^3 Island Contraction")
    ax.set_xlabel("g_0 (R^4 coefficient)")
    ax.set_ylabel("a_3 (R^3 helicity-flip coefficient)")
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.94)

    # Panel (c): Matched Q_keep Island Area Contraction vs M_new / M_Pl,std
    ax = axes[1, 0]
    series = [
        ("Regime (b) Eikonal R=10 (Q_keep)", d1["regime_b_eikonal_R10"], PAL["blue"], "-^"),
        ("Regime (b) Eikonal R=12 (Q_keep)", d1["regime_b_eikonal_R12"], PAL["sky"], "-s"),
        ("Regime (c) BH Abs R=10 (Q_keep)", d1["regime_c_bh_eik_R10_absorbed"], PAL["amber"], "--o"),
        ("Regime (c) BH Abs R=12 (Q_keep)", d1["regime_c_bh_eik_R12_absorbed"], PAL["red"], "-D"),
    ]
    for lbl, rows, col, fmt in series:
        xs_v = [float(r["M_new_over_MPl_std"]) for r in rows if r.get("feasible")]
        ar_v = [max(1e-3, float(r["area_g0_f0"])) for r in rows if r.get("feasible")]
        if xs_v:
            ax.semilogy(xs_v, ar_v, fmt, color=col, linewidth=1.9, markersize=6, label=lbl)

    x_can = float(d1["canonical_8piG_1_point"]["M_new_over_MPl_std"])
    ax.axvline(x_can, color=PAL["charcoal"], linestyle=":", linewidth=1.4, label=f"8*pi*G = 1 (x = {x_can:.4f})")
    area_unb = float(ra["R10_p0995_full6"]["area_g0_f0"])
    ax.axhline(area_unb, color=PAL["slate"], linestyle="-.", linewidth=1.3, label=f"Regime (a) 6-curve Area = {area_unb:.1f}")
    ax.set_title("(c) Matched Q_keep (g_0, f_0) Island Area vs M_new / M_Pl,std")
    ax.set_xlabel("M_new / M_Pl,std")
    ax.set_ylabel("Island Area in (g_0, f_0) Plane (log scale)")
    ax.set_xlim(0.0, 0.70)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (d): Farkas-Certified Feasible Intervals [M_min, M_max] / M_Pl,std
    ax = axes[1, 1]
    ceils_b = d1["regime_b_ceilings_M_max"]
    ceils_c = d1["regime_c_ceilings_M_max"]
    bar_specs = [
        ("Pure BH (No Eikonal)", 0.0, 0.0, PAL["charcoal"], True),
        ("Regime (b) Pure J<=40 (no-B3)", 0.0, float(ceils_b["pure_J40"]["M_new_max_std"]), PAL["purple"], False),
        ("Regime (b) Pure J<=60 (no-B3)", 0.0, float(ceils_b["pure_J60"]["M_new_max_std"]), PAL["purple"], False),
        ("Regime (b) Pure J<=80 (no-B3)", 0.0, float(ceils_b["pure_J80"]["M_new_max_std"]), PAL["sky"], False),
        ("Regime (b) Full-b (no-B3)", 0.0, float(ceils_b["pure_full_b"]["M_new_max_std"]), PAL["sky"], False),
        (
            "Regime (b) Eikonal R=10 (Q_keep)",
            float(ceils_b["R10_eik_r3"].get("M_new_min_std", 0.0) or 0.0),
            float(ceils_b["R10_eik_r3"]["M_new_max_std"]),
            PAL["blue"],
            False,
        ),
        (
            "Regime (c) BH Abs R=12 (Q_keep)",
            float(ceils_c["R12_bh_absorbed_084"].get("M_new_min_std", 0.0) or 0.0),
            float(ceils_c["R12_bh_absorbed_084"]["M_new_max_std"]),
            PAL["red"],
            False,
        ),
        (
            "Regime (c) BH Abs R=10 (Q_keep)",
            float(ceils_c["R10_bh_absorbed_084"].get("M_new_min_std", 0.0) or 0.0),
            float(ceils_c["R10_bh_absorbed_084"]["M_new_max_std"]),
            PAL["orange"],
            False,
        ),
        (
            "Regime (c) BH Std R=10 (Q_keep)",
            float(ceils_c["R10_bh_std_r084"].get("M_new_min_std", 0.0) or 0.0),
            float(ceils_c["R10_bh_std_r084"]["M_new_max_std"]),
            PAL["amber"],
            False,
        ),
    ]
    bar_labels = [s[0] for s in bar_specs]
    bar_los = [s[1] for s in bar_specs]
    bar_his = [s[2] for s in bar_specs]
    bar_widths = [max(0.0, s[2] - s[1]) for s in bar_specs]
    bar_cols = [s[3] for s in bar_specs]
    y_pos = np.arange(len(bar_specs))
    bars = ax.barh(y_pos, bar_widths, left=bar_los, color=bar_cols, alpha=0.88, edgecolor="black", linewidth=0.7)
    ax.axvline(x_can, color=PAL["charcoal"], linestyle=":", linewidth=1.4, label=f"8*pi*G = 1 ({x_can:.3f})")
    for bar, (lbl, lo, hi, _, is_zero) in zip(bars, bar_specs):
        if is_zero or hi == 0.0:
            txt = "0.000 (Farkas)"
        elif lo > 0.0:
            txt = f"[{lo:.3f}, {hi:.3f}]"
        else:
            txt = f"{hi:.4f}"
        ax.text(hi + 0.014, bar.get_y() + bar.get_height() / 2.0, txt, va="center", fontsize=8.4)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(bar_labels, fontsize=8.5)
    ax.set_xlim(0.0, max(bar_his) + 0.25)
    ax.set_title("(d) Farkas-Certified Continuum Windows [M_min, M_max] / M_Pl,std")
    ax.set_xlabel("Feasible Window in M_new / M_Pl,std")
    ax.legend(loc="lower right", frameon=True)

    fig.suptitle(
        "Wave 9 Wall 1B Prong 1: Non-Meromorphic Unitarity-Capped 4D Graviton Continuum Bootstrap",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    return _save_all_formats(fig, "fig1_strongly_coupled_unitarity_islands")


def build_figure2(d2: Dict[str, Any]) -> Dict[str, Any]:
    """Generate Fig 2: 6-pt Hodges, P_123^2 SVD, double-soft, Win2 SDP N<=20 & Level-4 Cauchy."""
    _configure_arial_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.6, 11.4))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.90, bottom=0.10, hspace=0.36, wspace=0.26)

    pa = d2["part_a_6pt_hodges"]
    w2 = d2["part_b1_win2_het_sdp_n20"]
    l4 = d2["part_b3_level4_cauchy"]

    # Panel (a): 6-Pt MHV Hodges Invariants, 3-Pt Pole Vanishing & Rank-1 SVD Separation
    ax = axes[0, 0]
    svd = pa["p123_factorization_2x2_svd"]
    inv = pa["invariance"]
    labels_a = [
        "Ref/Minor/Bose Invar.",
        "Max 3-Pt Pole (Pure EH)",
        "R^3 2x2 SVD (s2/s1)",
        "S_2,4 2x2 SVD (s2/s1)",
        "sig2^2 H3 Paired SVD",
        "Non-Fact. Defect SVD",
    ]
    vals_a = [
        max(1e-55, max(inv["ref_spinor_rel_err"], inv["max_minor_rel_err"], inv["max_bose_S2xS4_rel_err"])),
        max(1e-35, float(pa["max_EH_3pt_pole_residue"])),
        max(1e-35, float(svd["R3_tree_svd_s2_over_s1"])),
        max(1e-35, float(svd["S24_nonstring_svd_s2_over_s1"])),
        max(1e-35, float(svd["sig2sq_H3_paired_svd_s2_over_s1"])),
        float(svd["nonfactorizing_contact_defect_svd_s2_over_s1"]),
    ]
    cols_a = [PAL["green"], PAL["sky"], PAL["blue"], PAL["blue"], PAL["purple"], PAL["red"]]
    x_pos = np.arange(len(labels_a))
    bars = ax.bar(x_pos, vals_a, color=cols_a, edgecolor="black", linewidth=0.7, alpha=0.88)
    ax.set_yscale("log")
    ax.set_ylim(1e-58, 1e3)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels_a, rotation=22, ha="right", fontsize=8.5)
    for b, v in zip(bars, vals_a):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 2.2, f"{v:.1e}", ha="center", va="bottom", fontsize=8.0)
    ax.set_title("(a) 6-Pt MHV Hodges Invariance, 3-Pt Pole Vanishing & Rank-1 SVD")
    ax.set_ylabel("Magnitude / Singular Ratio (log10 scale)")

    # Panel (b): Simultaneous Double-Soft Scaling & Single-Soft S^(0) vs S^(0)+S^(1)
    ax = axes[0, 1]
    ds_rows = pa["simultaneous_double_soft"]["same_helicity_5p6p_scaling"]
    eps_ds = [float(r["eps"]) for r in ds_rows]
    err_ds = [max(1e-60, float(r["rel_diff_S0_prod"])) for r in ds_rows]
    ax.loglog(eps_ds, err_ds, "-o", color=PAL["blue"], linewidth=2.0, markersize=7, label="6-pt Double-Soft |M_6 / (S_0(5) S_0(6) M_4) - 1|")

    ss_rows = pa["single_soft_6plus"]
    eps_ss = [float(r["eps"]) for r in ss_rows]
    err_s0 = [max(1e-60, float(r["S0_rel_err"])) for r in ss_rows]
    err_s1 = [max(1e-60, float(r["S0_plus_S1_rel_err"])) for r in ss_rows]
    ax.loglog(eps_ss, err_s0, "--s", color=PAL["amber"], linewidth=1.8, markersize=6, label="6^+ Single-Soft S^(0) Remainder")
    ax.loglog(eps_ss, err_s1, "-.^", color=PAL["green"], linewidth=2.0, markersize=7, label="6^+ Single-Soft After Cachazo-Strominger S^(1)")

    dc8 = float(pa["simultaneous_double_soft"]["commutator_Delta_1e8"])
    dc10 = float(pa["simultaneous_double_soft"]["commutator_Delta_1e10"])
    oh_v = float(pa["simultaneous_double_soft"]["opposite_helicity_2m5p_EH_to_R3_ratio_at_1e10"])
    ax.text(
        0.04, 0.14,
        f"Double-soft Delta_comm(1e-8)={dc8:.2e}, (1e-10)={dc10:.2e}\nOpposite-hel (2^-,5^+) EH/R^3 ratio (1e-10): {oh_v:.2e}",
        transform=ax.transAxes, fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9F9", edgecolor="#AAAAAA"),
    )
    ax.invert_xaxis()
    ax.set_title("(b) 65-Digit Simultaneous Double-Soft & Subleading Soft Scaling")
    ax.set_xlabel("Soft Scaling Parameter eps (right = deeper soft limit)")
    ax.set_ylabel("Relative Factorization Residual (log10)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (c): Wave 8 Window (ii) Heterotic (c_g, c_h) SDP Ellipses (N_cut = 8 vs 20)
    ax = axes[1, 0]
    ell = w2["joint_cg_ch_ellipses"]
    for key, col, ls, lbl in (
        ("N_8", PAL["sky"], "--", "Heterotic 2x2 SDP N_cut=8 (c_g(c_h=0)=2.3036; joint=2.3836)"),
        ("N_20", PAL["blue"], "-", "Heterotic 2x2 SDP N_cut=20 (c_g(c_h=0)=2.3036; joint=2.3836)"),
    ):
        pts = ell[key]["boundary"]
        cgs = [float(p["c_g"]) for p in pts] + [float(pts[0]["c_g"])]
        chs = [float(p["c_h"]) for p in pts] + [float(pts[0]["c_h"])]
        ax.plot(cgs, chs, linestyle=ls, color=col, linewidth=2.1, label=lbl)
        if key == "N_20":
            ax.fill(cgs, chs, color=col, alpha=0.10)

    cg_n40 = float(d2["part_b2_helicity_split_n40"]["heterotic_massive_single_minus_gS24_max_abs_cg"])
    ax.scatter([0.0], [0.0], marker="*", s=140, color=PAL["orange"], edgecolor="black", zorder=10, label="Heterotic Base (c_g=0, c_h=0) / VS Win2 Obstructed")
    ax.set_ylim(-15.5, 21.0)
    ax.text(
        0.03, 0.04,
        f"Type II VS Win2 c_g = 0 (n=2, J=4 obstructed)\n"
        f"n <= 40 (80-digit) Heterotic |c_g| bound = {cg_n40:.4f}",
        transform=ax.transAxes, fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9F9", edgecolor="#AAAAAA"),
    )
    ax.set_title("(c) Wave 8 Window (ii) Joint (c_g, c_h) Clarabel SDP Through N_cut = 20")
    ax.set_xlabel("c_g (Single-minus (stu)^2 S_2,4 coupling)")
    ax.set_ylabel("c_h (All-plus sigma_2^2 H_3^(2) coupling)")
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92)

    # Panel (d): Level-4 (n_exact = 4) Global Cauchy Dispersion Exclusion
    ax = axes[1, 1]
    runs = l4["runs"]
    reg_order = [
        ("SpinCap_NoN1_nExact2", "SpinCap\nNoN1 n=2"),
        ("SpinCap_NoN1_nExact3", "SpinCap\nNoN1 n=3"),
        ("SpinCap_NoN1_nExact4", "SpinCap\nNoN1 n=4"),
        ("SpinCap_AllowN1_nExact4", "SpinCap\nAllowN1 n=4"),
        ("FullDegen_NoN1_nExact4", "FullDegen\nNoN1 n=4"),
        ("FullDegen_AllowN1_nExact4", "FullDegen\nAllowN1 n=4"),
    ]
    fams = [
        ("VS_minus_EH", "Type II VS - EH", PAL["green"]),
        ("S_2_4", "S_2,4 (non-string)", PAL["blue"]),
        ("H_3_m2", "H_3^(2) (non-string)", PAL["orange"]),
        ("NEG_Spin2_n2_viol", "NEG Spin-2 Viol. n=2", PAL["red"]),
    ]
    x_reg = np.arange(len(reg_order))
    width = 0.20
    for fi, (fk, flbl, fcol) in enumerate(fams):
        vals = [max(1e-9, float(runs[rk]["families"][fk]["in_max_rel"])) for rk, _ in reg_order]
        ax.bar(x_reg + (fi - 1.5) * width, vals, width=width, color=fcol, edgecolor="black", linewidth=0.5, label=flbl, alpha=0.88)
    ax.axhline(1e-3, color=PAL["charcoal"], linestyle="--", linewidth=1.2, label="1e-3 Pass Threshold")
    ax.set_yscale("log")
    ax.set_ylim(1e-9, 80.0)
    ax.set_xticks(x_reg)
    ax.set_xticklabels([lbl for _, lbl in reg_order], fontsize=8.3)
    ax.set_title("(d) Level-4 (n_exact = 4) Global Cauchy Dispersion Exclusion Audit")
    ax.set_ylabel("Max In-Sample Relative Residual (log10)")
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92)

    fig.suptitle(
        "Wave 9 Wall 1B Prong 2: 6-Pt MHV Hodges Audit, Double-Soft Limits & N<=20 / n<=40 / Level-4 Closure",
        fontsize=12.2, fontweight="bold", y=0.985,
    )
    return _save_all_formats(fig, "fig2_6pt_hodges_and_level4_closure")


def main() -> None:
    p1 = wc.REPO_DIR / "prong1_nonmeromorphic_results.json"
    p2 = wc.REPO_DIR / "prong2_6pt_level4_results.json"
    d1 = json.loads(p1.read_text(encoding="utf-8"))
    d2 = json.loads(p2.read_text(encoding="utf-8"))
    f1_info = build_figure1(d1)
    f2_info = build_figure2(d2)
    wc.append_decision(
        "figures",
        "Generated Arial-only Fig 1 and Fig 2 in PNG/PDF/SVG across repo and scratch",
        "Visualize unitarity-capped continuum island collapse, Farkas ceilings, 6-pt Hodges/double-soft, and N<=20/Level-4 closure",
        f"{f1_info['pdf_repo']}, {f2_info['pdf_repo']}",
        f"PASS: fig1 fonts={f1_info['pdf_font_audit']['fonts']}, fig2 fonts={f2_info['pdf_font_audit']['fonts']}",
    )
    print("Figures generated & Arial-verified:", json.dumps({"fig1": f1_info["pdf_font_audit"], "fig2": f2_info["pdf_font_audit"]}, indent=2))


if __name__ == "__main__":
    main()
