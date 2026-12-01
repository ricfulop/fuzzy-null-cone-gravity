#!/usr/bin/env python3
"""Generate publication-quality 300-dpi Arial-only PNG, PDF, and SVG figures for Sprint 2 Front 1."""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from core_5pt_mp import ART_DIR

FIG_DIR = ART_DIR / "figures"

# Strict Arial-only settings (zero mathtext / zero Type 3 / zero Cmex10)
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
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
})


def _fmt_sci(y: float, _pos: int | None = None) -> str:
    if y <= 0:
        return "0"
    exp = int(np.floor(np.log10(y)))
    mant = y / (10.0 ** exp)
    if abs(mant - 1.0) < 0.05:
        return f"1e{exp:+d}".replace("+", "")
    return f"{y:.1e}"


def _save_all_formats(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"{stem}.{ext}"
        kw = {"dpi": 300, "bbox_inches": "tight"} if ext == "png" else {"bbox_inches": "tight"}
        fig.savefig(p, **kw)
    plt.close(fig)


def make_fig1(u_data: dict, n3_data: dict) -> None:
    """Figure 1: Basis-independent spin truncation, VS 2x2 Gram baseline, and Cauchy-Schwarz bounds."""
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))
    fig.subplots_adjust(wspace=0.32)

    # Panel A: Exact |delta G11(n, J) / G11^VS(n, J)| at n=2..6 for S_{2,4} and H_1, H_3
    ax = axes[0]
    sym_tab = {row["n"]: row for row in u_data["unit1_spin_degree"]["sympy_exact_table_n1_to_6"]}
    fams = [("S_2_4", "S_{2,4}", "#1b4f72", "o"), ("H_1_m2", "H_1^(2)", "#b03a2e", "s"), ("H_3_m2", "H_3^(2)", "#1e8449", "^")]
    # Plot J=0 and J=2n-4 and leading Regge J=2n-2 (exact 0 plotted at 1e-110 floor from 110d GJ!)
    ns = np.array([2, 3, 4, 5, 6])
    for fkey, label, col, mk in fams:
        vals_j0 = [abs(float(Fraction(sym_tab[int(n)]["families"][fkey]["ratio_to_VS_exact"]["0"]))) for n in ns]
        ax.semilogy(ns, vals_j0, marker=mk, lw=1.8, ms=5.5, color=col, label=f"{label} (J = 0)")
    # Leading Regge J = 2n-2 exact zero (110d residual < 4e-110)
    ax.semilogy(ns, [3.99e-110] * len(ns), "--", color="#555555", lw=1.4, label="Leading Regge J = 2n-2 (exact 0)")
    ax.axhspan(1e-120, 1e-100, color="#eaecee", alpha=0.6)
    ax.text(3.9, 1e-95, "Exact SymPy zero (110-d GJ <= 3.99e-110)", ha="center", va="bottom", fontsize=7.8, color="#333333")
    ax.set_xticks(ns)
    ax.set_ylim(1e-122, 1e8)
    ax.set_xlabel("Mass level n")
    ax.set_ylabel("|delta G11(n, J) / G11^VS(n, J)|")
    ax.set_title("A. Exact 4-pt Partial-Wave Spin Shift", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="center right")

    # Panel B: VS 2x2 Gram eigenvalue spectrum (n=2..8, 110d)
    ax = axes[1]
    g2_rows = u_data["unit2_vs_positive_control"]["vs_2x2_gram_n2_to_8"]
    sub_n, sub_v, lead_n, lead_v = [], [], [], []
    for r in g2_rows:
        if r["J"] == 0:
            continue  # 1x1 block
        if r["is_leading_regge"]:
            lead_n.append(r["n"])
            lead_v.append(max(abs(r["det_rel"]), 1e-115))
        else:
            sub_n.append(r["n"])
            sub_v.append(r["lmin_rel"])
    ax.semilogy(sub_n, sub_v, "o", color="#1b4f72", ms=5.0, alpha=0.85, label="Subleading 2 <= J <= 2n-4 (min=0.8872)")
    ax.semilogy(lead_n, lead_v, "D", color="#c0392b", ms=5.5, label="Leading Regge J = 2n-2 |det_rel| (<=7.25e-108)")
    ax.axhline(0.8871923, color="#1b4f72", ls=":", lw=1.1)
    ax.set_xticks(range(2, 9))
    ax.set_ylim(1e-122, 1e8)
    ax.set_xlabel("Mass level n")
    ax.set_ylabel("Normalized 2x2 Gram metric (110 digits)")
    ax.set_title("B. Virasoro-Shapiro Coupled 2x2 Gram PSD", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="center right")

    # Panel C: 2x2 Cauchy-Schwarz geometry at leading Regge J=2n-2 vs interior c margin
    ax = axes[2]
    fams_c = ["S_2_4", "H_1_m2", "H_3_m2"]
    labels_c = ["S_{2,4}", "H_1^(2)", "H_3^(2)"]
    pts_order = [("pos_half", "0.5 c_max", "#2471a3"), ("neg_half", "0.5 c_min", "#1e8449"), ("pos_95pct", "0.95 c_max", "#c0392b")]
    x_idx = np.arange(len(fams_c))
    w = 0.25
    gmap = n3_data["exp3_model_independent_gram"]["gram_2x2_regimes_interior_n2_to_8"]
    for j, (pkey, plab, col) in enumerate(pts_order):
        vals = []
        for f in fams_c:
            rec = [r for r in gmap[f] if r["point"] == pkey][0]
            vals.append(rec["min_G11_over_VS"])
        bars = ax.bar(x_idx + (j - 1) * w, vals, width=w, color=col, alpha=0.9, label=plab)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.018, f"{v:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels_c)
    ax.set_ylim(0, 0.92)
    ax.set_ylabel("min_{n<=8, J} G11 / G11^VS")
    ax.set_title("C. Interior Window Margins (Regime II Open)", fontweight="bold", loc="left")
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")

    _save_all_formats(fig, "fig1_spin_shift_and_2x2_gram")


def make_fig2(bi_data: dict) -> None:
    """Figure 2: Basis-independent Cauchy dispersion positive controls (EH + VS-EH) and Level-2 J=0."""
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))
    fig.subplots_adjust(wspace=0.33)

    # Panel A: Exact M5^EH Cauchy n=0 pole orders & residual verification
    ax = axes[0]
    eh = bi_data["eh_exact_cauchy_dispersion"]
    poles = ["s12=0", "s35=0", "s13=0", "s25=0"]
    m2_e = [max(eh["poles"][p]["order_m2_even_abs"], 1e-18) for p in poles]
    m1_e = [max(eh["poles"][p]["order_m1_even_abs"], 1e-18) for p in poles]
    x = np.arange(len(poles))
    w = 0.34
    ax.bar(x - w / 2, m2_e, width=w, color="#8e44ad", label="Double-pole |c_{-2}| in A_even^EH")
    ax.bar(x + w / 2, m1_e, width=w, color="#2980b9", label="Simple-pole |c_{-1}| in A_even^EH")
    ax.set_yscale("log")
    ax.set_ylim(1e-18, 1e6)
    ax.set_xticks(x)
    ax.set_xticklabels(poles)
    ax.set_ylabel("Laurent coefficient magnitude")
    ax.set_title("A. EH n=0 Pole Structure & Cauchy Test", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.text(
        0.5, 0.95,
        f"Exact n=0 Cauchy check:\n1-sub dA_even err = {eh['once_sub_A_even_rel_err']:.2e}\n"
        f"unsub A_odd err = {eh['unsub_A_odd_sb_rel_err']:.2e}",
        transform=ax.transAxes, ha="center", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9f9", edgecolor="#bdc3c7"),
    )
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="lower left")

    # Panel B: Positive control convergence for VS - EH Cauchy dispersion N_max=0..8
    ax = axes[1]
    conv = bi_data["vs_minus_eh_cauchy_positive_control"]["convergence"]
    ns = [r["N_max"] for r in conv]
    e_even = [r["once_sub_dA_even_rel_err"] for r in conv]
    e_oa = [r["unsub_dA_odd_sa_rel_err"] for r in conv]
    e_ob = [r["unsub_dA_odd_sb_rel_err"] for r in conv]
    ax.semilogy(ns, e_even, "o-", color="#1b4f72", lw=2.0, ms=5.5, label="1-sub dA_even(s_b) - dA_even(s_a)")
    ax.semilogy(ns, e_oa, "s--", color="#c0392b", lw=1.6, ms=5.0, label="Unsub dA_odd(s_a)")
    ax.semilogy(ns, e_ob, "^:", color="#1e8449", lw=1.8, ms=5.2, label="Unsub dA_odd(s_b)")
    ax.set_xticks(ns)
    ax.set_ylim(5e-5, 12.0)
    ax.set_xlabel("Pole truncation N_max (including n=0 poles)")
    ax.set_ylabel("Relative Cauchy dispersion error")
    ax.set_title("B. Positive Control: VS - EH Convergence", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")

    # Panel C: Level-2 pure J12=0 single-channel crossing construction fixed-s34 Regge decay
    ax = axes[2]
    lvl2 = bi_data["level2_single_channel_pure_J0"]
    Rs = [4, 16, 64]
    mags = lvl2["fixed_s34_regge_decay_R_4_16_64"]
    ax.loglog(Rs, mags, "o-", color="#b7950b", lw=2.0, ms=6.0, label="|delta R_2^(12) / P| (fixed s34=-0.31)")
    ax.set_ylim(5e-10, 5e-2)
    ax.set_xticks(Rs)
    ax.get_xaxis().set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)}"))
    ax.set_xlabel("|s45| along complex ray arg=0.5 rad")
    ax.set_ylabel("|delta R_2^(12) / P| magnitude")
    ax.set_title("C. Level-2 Pure J=0 Local Construction", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.text(
        0.96, 0.95,
        f"s34->0 vs 16*delta_R2: {lvl2['massless_s34_0_rel_err']:.2e}\n"
        f"s45=1 pole (delta G12=0): {lvl2['m1_double_pole_residue_s45_1']:.2e}\n"
        f"S3(3,4,5) Bose err: {lvl2['s3_345_bose_rel_err']:.2e}",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef9e7", edgecolor="#d4ac0d"),
    )
    ax.grid(True, which="major", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="lower left")

    _save_all_formats(fig, "fig2_basis_independent_cauchy")


def make_fig3(n3_data: dict) -> None:
    """Figure 3: Finite-basis 144-element Hurwitz LP residuals, VS_minus_EH control, and Regimes I-III."""
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.6))
    fig.subplots_adjust(wspace=0.45)

    # Panel A: Exp 2 in-sample & OOS across S_2_4, H_1, H_2, H_3, VS_minus_EH
    ax = axes[0]
    e2 = n3_data["exp2_constructive_144_basis"]["by_family"]
    fams = ["S_2_4", "H_1_m2", "H_2_m2", "H_3_m2", "VS_minus_EH"]
    flabs = ["S_{2,4}", "H_1^(2)", "H_2^(2)", "H_3^(2)", "VS - EH\n(control)"]
    x = np.arange(len(fams))
    w = 0.25
    v_poles = [e2[f]["min_inf_err_poles_only"] / max(1e-12, e2[f]["b_linf_norm"]) for f in fams]
    v_c10 = [e2[f]["by_regge_bound"]["10"]["in_sample_rel_err"] for f in fams]
    v_oos = [e2[f]["oos_rel_err_stage3_C10"] for f in fams]

    ax.bar(x - w, v_poles, width=w, color="#5499c7", label="Poles + Soft only (in-sample rel)")
    ax.bar(x, v_c10, width=w, color="#1b4f72", label="Poles + Spin + Regge C=10 (in-sample rel)")
    ax.bar(x + w, v_oos, width=w, color="#c0392b", label="Stage 3 OOS rel error (scale=0.78)")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1e7)
    ax.axhline(1.0, color="#7f8c8d", ls="--", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(flabs)
    ax.set_ylabel("Normalized LP infinity residual")
    ax.set_title("A. 144-Element Hurwitz LP & VS-EH Control Failure", fontweight="bold", loc="left")
    ax.yaxis.set_major_formatter(FuncFormatter(_fmt_sci))
    ax.text(
        0.5, 0.97,
        f"4-cand combo (Regge C=10): min rel err = {n3_data['exp2_constructive_144_basis']['arbitrary_linear_combo_regge_C10_min_rel_inf']:.3f}",
        transform=ax.transAxes, ha="center", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8f9f9", edgecolor="#bdc3c7"),
    )
    ax.grid(True, axis="y", alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="upper left", bbox_to_anchor=(0.01, 0.90))

    # Panel B: Regimes I / II / IIb / IIIa / IIIb / IIIc LP ablation heatmap (log10 min_inf_residual)
    ax = axes[1]
    abl = n3_data["exp4_ablation_and_farkas"]["ablation_and_farkas_by_family"]
    regimes = [
        ("Regime_I_Rank1_NoReggeCut", "I: Rank-1 (no Regge)"),
        ("Regime_I_Rank1_Full", "I: Rank-1 + Regge"),
        ("Regime_II_Level2Degen_NoReggeCut", "II: Lvl-2 Degen (no Regge)"),
        ("Regime_II_Level2Degen_Full", "II: Lvl-2 Degen + Regge"),
        ("Regime_IIb_AllDegen_Full", "IIb: All Degen + Regge"),
        ("Regime_IIIa_Level2Degen_Regge_s4", "IIIa: Relaxed Regge s^4"),
        ("Regime_IIIb_Allow_M4_mp3_Degen", "IIIb: Allow M4(-+++)!=0"),
        ("Regime_IIIc_9MasslessPoles_Only", "IIIc: 9 Poles Only (underdet.)"),
    ]
    mat = np.zeros((len(regimes), len(fams)))
    for j, f in enumerate(fams):
        rmap = {r["regime"]: r["min_inf_residual"] for r in abl[f]}
        for i, (rkey, _) in enumerate(regimes):
            mat[i, j] = np.log10(max(rmap[rkey], 1e-12))

    im = ax.imshow(mat, cmap="viridis_r", aspect="auto", vmin=-9.0, vmax=1.0)
    ax.set_xticks(np.arange(len(fams)))
    ax.set_xticklabels(flabs)
    ax.set_yticks(np.arange(len(regimes)))
    ax.set_yticklabels([rlab for _, rlab in regimes], fontsize=8.3)
    for i in range(len(regimes)):
        for j in range(len(fams)):
            val = 10.0 ** mat[i, j]
            txt_col = "white" if mat[i, j] > -3.5 else "black"
            ax.text(j, i, f"{val:.1e}", ha="center", va="center", color=txt_col, fontsize=7.6)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("log10(min ||A x - b||_inf)")
    ax.set_title("B. Finite-Basis Ablation Across Regimes I-III", fontweight="bold", loc="left")

    _save_all_formats(fig, "fig3_nonklt_144_lp_and_ablation")


def main() -> int:
    u_data = json.loads((ART_DIR / "unit1_unit2_results.json").read_text())
    bi_data = json.loads((ART_DIR / "basis_independent_results.json").read_text())
    n3_data = json.loads((ART_DIR / "nonklt_5pt_solve_results.json").read_text())

    make_fig1(u_data, n3_data)
    make_fig2(bi_data)
    make_fig3(n3_data)
    print(f"Generated 3 figures (PNG/PDF/SVG) in {FIG_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
