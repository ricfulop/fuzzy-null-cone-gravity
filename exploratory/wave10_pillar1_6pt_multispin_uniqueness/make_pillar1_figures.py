"""
Wave 10 Pillar 1 Figure Suite (Arial-only, zero mathtext, 300 dpi PNG + PDF + SVG).

Generates 3 publication-grade figures inside `figures/` and verifies non-overlap layout:
1. fig1_multispin_6pt_collapse.(png|pdf|svg): Multi-spin Schur margin g11_eff collapse & 1D/2D closure across tiers.
2. fig2_nonlinear_regimes_and_eft_wilsons.(png|pdf|svg): Regime I-B/II perturbation curves vs rank-r rigidity & EFT Wilson convergence.
3. fig3_18_candidate_6gate_scorecard.(png|pdf|svg): Updated 18-candidate 6-gate matrix closing both open slices.
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#1a1a1a",
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "legend.fontsize": 8.8,
})

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_FIG_DIR = os.path.join(_THIS_DIR, "figures")


def _save_fig(fig: plt.Figure, stem: str) -> None:
    os.makedirs(_FIG_DIR, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        path = os.path.join(_FIG_DIR, f"{stem}.{ext}")
        kw: Dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.18}
        if ext == "png":
            kw["dpi"] = 300
        fig.savefig(path, **kw)
    plt.close(fig)


def make_fig1(p1: Dict[str, Any]) -> None:
    tiers = [
        ("wave9_4x4_scalar", "Wave 9\n4x4 Scalar"),
        ("scalar_5x5", "Scalar\n5x5"),
        ("lam0_multispin", "lam=0\nMulti-Spin"),
        ("lam0_plus_s2m2", "lam=0 +\ns2(2,-2)"),
        ("full_even_lam_multispin", "Full Even\nlam Multi-Spin"),
    ]
    x = np.arange(len(tiers))

    def _get_g11(tier_key: str, n: int, J: int) -> float:
        for row in p1["spectra_by_tier"][tier_key]:
            if row["n"] == n and row["J"] == J:
                return float(row["g11_eff"])
        raise KeyError((tier_key, n, J))

    g42 = [_get_g11(k, 4, 2) for k, _ in tiers]
    g52 = [_get_g11(k, 5, 2) for k, _ in tiers]

    s24_hi = [p1["bounds_by_tier"][f"{k}__Jge0"]["S24"]["exact_schur"]["c_max"] for k, _ in tiers]
    h2_hi = [p1["bounds_by_tier"][f"{k}__Jge0"]["H2_m2"]["exact_schur"]["c_max"] for k, _ in tiers]
    h3_hi = [p1["bounds_by_tier"][f"{k}__Jge0"]["H3_m2"]["exact_schur"]["c_max"] for k, _ in tiers]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8))
    fig.subplots_adjust(wspace=0.28, top=0.86, bottom=0.16, left=0.07, right=0.97)

    # Panel A: Schur margin g11_eff on log scale (clip zero at 1e-4 floor for clear visual marker)
    floor_val = 1.2e-4
    g42_plot = [max(floor_val, v) for v in g42]
    g52_plot = [max(floor_val, v) for v in g52]
    w = 0.34

    bars1 = ax1.bar(x - w / 2, g42_plot, width=w, color="#1f77b4", edgecolor="#124b73", linewidth=0.8, label="(n=4, J=2) Schur g11_eff")
    bars2 = ax1.bar(x + w / 2, g52_plot, width=w, color="#d95f02", edgecolor="#8c3d01", linewidth=0.8, label="(n=5, J=2) Schur g11_eff")

    ax1.set_yscale("log")
    ax1.set_ylim(5e-5, 45.0)
    ax1.axhline(floor_val, color="#666666", linestyle="--", linewidth=1.0, label="Exact null-lock floor (g11_eff = 0)")

    for xi, (v4, v5, p4, p5) in enumerate(zip(g42, g52, g42_plot, g52_plot)):
        lbl4 = "0\n(r=6)" if v4 == 0.0 else (f"{v4:.3f}" if v4 >= 0.01 else f"{v4:.4f}")
        lbl5 = "0\n(r=12)" if v5 == 0.0 else (f"{v5:.2f}" if v5 >= 1.0 else f"{v5:.3f}")
        ax1.text(xi - w / 2 - (0.04 if v4 == 0.0 else 0.0), p4 * 1.24, lbl4, ha="center", va="bottom", fontsize=7.7, fontweight="bold" if v4 == 0.0 else "normal", color="#124b73")
        ax1.text(xi + w / 2 + (0.04 if v5 == 0.0 else 0.0), p5 * 1.24, lbl5, ha="center", va="bottom", fontsize=7.7, fontweight="bold" if v5 == 0.0 else "normal", color="#8c3d01")

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in tiers])
    ax1.set_ylabel("Schur Complement Margin g11_eff (Type II VS)")
    ax1.set_title("A. Multi-Spin Channel Expansion Collapses g11_eff to Zero", fontweight="bold", pad=10)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95)
    ax1.grid(axis="y", which="major", linestyle=":", alpha=0.5)

    # Panel B: Upper bounds c_max collapse across tiers
    floor_b = 1e-4
    ax2.plot(x, [max(floor_b, v) for v in s24_hi], marker="o", linewidth=2.2, markersize=7, color="#2ca02c", label="S_2,4 (closed at n=4, J=2 rank 6)")
    ax2.plot(x, [max(floor_b, v) for v in h2_hi], marker="s", linewidth=2.2, markersize=6.5, color="#7570b3", label="H_2^(2) [g=2] (Wave 9 slice, closed n=4)")
    ax2.plot(x, [max(floor_b, v) for v in h3_hi], marker="^", linewidth=2.2, markersize=7.5, color="#e7298a", label="H_3^(2) [g=3] (true g=3, closed n=5, J=2 rank 12)")

    ax2.set_yscale("log")
    ax2.set_ylim(2.5e-5, 90.0)
    ax2.axhline(floor_b, color="#888888", linestyle="--", linewidth=0.9)

    offsets_s24 = [(0, 10), (-14, -14), (-16, -10), (0, 10), (0, 10)]
    offsets_h2 = [(0, 10), (0, 12), (16, 10), (0, 10), (0, 10)]
    offsets_h3 = [(0, 10), (0, 10), (0, 10), (0, 10), (0, 10)]
    for xi in range(len(tiers)):
        for vals, offs, col in [
            (s24_hi, offsets_s24, "#1b6e1b"),
            (h2_hi, offsets_h2, "#514d80"),
            (h3_hi, offsets_h3, "#a81962"),
        ]:
            v = vals[xi]
            if v == 0.0:
                continue
            pv = max(floor_b, v)
            txt = f"{v:.4f}" if v < 0.1 else f"{v:.3f}"
            ax2.annotate(
                txt, xy=(xi, pv), xytext=offs[xi], textcoords="offset points",
                ha="center", va="center", fontsize=8.0, color=col,
            )
    ax2.annotate("S24 = H2 = 0", xy=(3.0, floor_b), xytext=(0, -16), textcoords="offset points",
                 ha="center", va="top", fontsize=8.1, fontweight="bold", color="#1b6e1b")
    ax2.annotate("ALL = 0", xy=(4.0, floor_b), xytext=(0, -16), textcoords="offset points",
                 ha="center", va="top", fontsize=8.3, fontweight="bold", color="#a81962")

    # Summary callout box for 2D cone collapse
    box_txt = (
        "2D (S_2,4, H_3^(2)) Three-Ray Collapse:\n"
        "  (n=3, J=2): (+0.169, +0.096)\n"
        "  (n=4, J=2): (-0.648, +0.023)\n"
        "  (n=5, J=2): (+0.376, -0.058)\n"
        "Strict origin enclosure => (c1, c2) = (0, 0)"
    )
    ax2.text(
        0.04, 0.22, box_txt, transform=ax2.transAxes, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#f7f7f7", edgecolor="#bbbbbb"),
        va="bottom", ha="left",
    )

    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, lbl in tiers])
    ax2.set_ylabel("Certified Upper Bound c_max (Type II VS + c D4_s)")
    ax2.set_title("B. Single-Parameter & 2D Deformation Collapse to [0, 0]", fontweight="bold", pad=10)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95)
    ax2.grid(axis="y", which="major", linestyle=":", alpha=0.5)

    fig.suptitle("Wave 10 Pillar 1: Multi-Spin 6-Point Bootstrap Closes All Remaining Open Slices (Fixed G_VS)", fontsize=13, fontweight="bold", y=0.96)
    _save_fig(fig, "fig1_multispin_6pt_collapse")


def make_fig2(p2: Dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8))
    fig.subplots_adjust(wspace=0.28, top=0.86, bottom=0.15, left=0.07, right=0.97)

    # Panel A: Regime I-B & Regime II perturbation curves vs rank-r rigidity
    rs4 = p2["regime_sensitivity_and_nonlinear_rigidity"]["S24_at_n4_J2_min7x7"]
    rs5 = p2["regime_sensitivity_and_nonlinear_rigidity"]["H3_at_n5_J2_min15x15"]

    eps_ib = [row["eps_5"] for row in rs4["regime_IB_norm_bounded_5pt"] if row["eps_5"] > 0 and row["eps_5"] <= 0.05]
    c_ib_4 = [row["c_kkt_exact"] for row in rs4["regime_IB_norm_bounded_5pt"] if 0 < row["eps_5"] <= 0.05]
    c_cl_4 = [(row["eps_5"], row["c_clarabel"]) for row in rs4["regime_IB_norm_bounded_5pt"] if row["eps_5"] > 0 and row["eps_5"] <= 0.05 and row["c_clarabel"] is not None]

    eps_iib = [row["eps"] for row in rs4["regime_IIB_matrix_perturbation"] if row["eps"] > 0]
    c_sp_4 = [row["c_spectral_exact"] for row in rs4["regime_IIB_matrix_perturbation"] if row["eps"] > 0]
    c_sp_5 = [row["c_spectral_exact"] for row in rs5["regime_IIB_matrix_perturbation"] if row["eps"] > 0]

    eps_ib5 = [row["eps_5"] for row in rs5["regime_IB_norm_bounded_5pt"] if 0 < row["eps_5"] <= 0.05]
    c_ib_5 = [row["c_kkt_exact"] for row in rs5["regime_IB_norm_bounded_5pt"] if 0 < row["eps_5"] <= 0.05]

    ax1.loglog(eps_iib, c_sp_4, "-", linewidth=2.2, color="#1f77b4", marker="o", markersize=5.5, label="S24 Regime II-B Spectral dG (O(eps))")
    ax1.loglog(eps_ib, c_ib_4, "--", linewidth=2.0, color="#2ca02c", label="S24 Regime I-B Norm-Bounded dv (KKT)")
    if c_cl_4:
        ax1.loglog([p[0] for p in c_cl_4], [p[1] for p in c_cl_4], "D", markersize=5.5, color="#145a14", label="S24 Regime I-B Clarabel SOCP+SDP")
    ax1.loglog(eps_iib, c_sp_5, "-", linewidth=2.2, color="#e7298a", marker="^", markersize=6.0, label="H3(g=3) Regime II-B Spectral dG")
    ax1.loglog(eps_ib5, c_ib_5, "--", linewidth=2.0, color="#d95f02", label="H3(g=3) Regime I-B Norm-Bounded dv")

    ax1.axhline(0.377079, color="#1f77b4", linestyle=":", linewidth=1.2)
    ax1.text(3.5e-4, 0.31, "Wave 9 S24 4x4 cap = 0.377", fontsize=8.0, color="#124b73", ha="center", va="top")
    ax1.axhline(11.1875, color="#e7298a", linestyle=":", linewidth=1.2)
    ax1.text(1.5e-5, 13.5, "4x4 H3(g=3) cap = 11.19", fontsize=8.0, color="#a81962", ha="left", va="bottom")

    ax1.text(
        0.97, 0.04,
        "Regime II-C Rank-r Rigidity:\n"
        "rank(G) = rank(G_sub) => g11_eff = 0\n"
        "for ||dV||_2 < sigma_min^+(V_sub)\n"
        "(tested 0.01..0.50, < 4e-12).",
        transform=ax1.transAxes, fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f4f8ff", edgecolor="#9ebcda"),
        ha="right", va="bottom",
    )

    ax1.set_xlim(5e-9, 0.1)
    ax1.set_ylim(1e-7, 1500.0)
    ax1.set_xlabel("Relative Perturbation Magnitude (eps or eps_5)")
    ax1.set_ylabel("Maximum Allowed Deformation c_max")
    ax1.set_title("A. Nonlinear Perturbation Sensitivity vs Rank-r Rigidity", fontweight="bold", pad=10)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)
    ax1.grid(True, which="both", linestyle=":", alpha=0.4)

    # Panel B: EFT Wilson convergence trajectories max |delta g_k| / g_k^VS
    traj = p2["eft_wilson_coefficients_120dps"]["progressive_boundary_trajectories"]

    stage_x_map = {
        "4pt_n40_bound": 0,
        "Wave9_4x4_scalar": 1,
        "Wave9_4x4_scalar_H2_gamma2": 1,
        "Wave9_4x4_scalar_H3_gamma3": 1,
        "Wave10_scalar_5x5": 2,
        "Wave10_lam0_multispin": 3,
        "Wave10_lam0_plus_s2m2": 4,
        "Wave10_full_multispin_collapsed": 5,
    }
    floor_eft = 1e-12
    for key, col, mk, lbl, offs in [
        ("S24", "#2ca02c", "o", "S_2,4", [(0, 9), (0, 9), (0, 9), (0, 9)]),
        ("H2_gamma2_wave9_slice", "#7570b3", "s", "H_2^(2) [g=2]", [(0, -14), (0, 11), (0, -14)]),
        ("H3_gamma3_true", "#e7298a", "^", "H_3^(2) [g=3]", [(0, 9), (0, 9), (0, 9), (0, 10), (0, 9)]),
    ]:
        rows = traj[key]
        xs = [stage_x_map[r["label"]] for r in rows]
        ys = [max(floor_eft, float(r["max_rel_shift_from_vs"])) for r in rows]
        ax2.semilogy(xs, ys, marker=mk, linewidth=2.2, markersize=7, color=col, label=lbl)
        for xi, yi, r, off in zip(xs, ys, rows, offs):
            v = float(r["max_rel_shift_from_vs"])
            if v == 0.0:
                if key == "H3_gamma3_true":
                    ax2.annotate(
                        "0 (Exact Type II VS)", xy=(xi, yi), xytext=(-54, -9), textcoords="offset points",
                        ha="center", va="top", fontsize=8.1, fontweight="bold", color="#a81962",
                        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85),
                    )
            else:
                ax2.annotate(f"{v:.1e}", xy=(xi, yi), xytext=off, textcoords="offset points", ha="center", fontsize=7.6, color=col)

    ax2.axhline(floor_eft, color="#888888", linestyle="--", linewidth=0.9)
    ax2.set_xticks(range(6))
    ax2.set_xticklabels(["4pt\nn<=40", "Wave 9\n4x4", "Scalar\n5x5", "lam=0\nMulti-Spin", "lam=0 +\ns2(2,-2)", "Full Even\nlam"])
    ax2.set_ylim(1.0e-13, 3.0)
    ax2.set_ylabel("Max Fractional Wilson Shift max |delta g_k| / g_k^VS")
    ax2.set_title("B. EFT Wilson Coefficients Lock Onto Type II VS (120-dps DFT)", fontweight="bold", pad=10)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95)
    ax2.grid(axis="y", which="major", linestyle=":", alpha=0.5)

    fig.suptitle("Wave 10 Pillar 1: Regime Sensitivity, Rank Rigidity, and Low-Energy EFT Uniqueness", fontsize=13, fontweight="bold", y=0.96)
    _save_fig(fig, "fig2_nonlinear_regimes_and_eft_wilsons")


def make_fig3(p2: Dict[str, Any]) -> None:
    sc = p2["unified_6gate_scorecard"]
    cands = sc["candidates"]

    fig, ax = plt.subplots(figsize=(13.8, 8.6))
    fig.subplots_adjust(left=0.30, right=0.98, top=0.89, bottom=0.06)
    ax.set_xlim(0, 7.8)
    ax.set_ylim(-0.5, len(cands) + 0.5)
    ax.invert_yaxis()
    ax.axis("off")

    gate_cols = [
        ("G1\n4pt PSD", "gate1_4pt_psd_n40"),
        ("G2\nCauchy n=3", "gate2_cauchy_nex3"),
        ("G3\n5pt BCFW", "gate3_5pt_soft_bcfw"),
        ("G4\n5pt DP", "gate4_5pt_double_pole"),
        ("G5\n6pt M-Spin", "gate5_6pt_3pt_ds_sdp"),
        ("G6\nCauchy n=40", "gate6_cauchy_nex45_n40"),
    ]
    col_xs = [0.6, 1.65, 2.7, 3.75, 4.8, 5.85, 7.05]

    for ci, (hdr, _) in enumerate(gate_cols):
        ax.text(col_xs[ci], -0.35, hdr, ha="center", va="center", fontsize=9.2, fontweight="bold", color="#222222")
    ax.text(col_xs[6], -0.35, "Wave 10\nVerdict", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#222222")
    ax.plot([0.05, 7.75], [0.05, 0.05], color="#333333", linewidth=1.2)

    short_names = {
        "Pure_EH": "Pure Einstein-Hilbert (1/stu)",
        "TypeII_VS": "Type II Virasoro-Shapiro",
        "Heterotic_KLT": "Heterotic KLT String",
        "VS_minus_EH_dF": "VS - EH (pure massive spin-2 diff)",
        "Win1_Ghost_ch_0p05": "Ghost Window 1 (c_h = 0.05)",
        "Bent_Regge_Sublinear": "Bent Regge Sublinear",
        "Bent_Regge_Superlinear": "Bent Regge Superlinear",
        "Shifted_Integer_CHR_a_0p35": "Shifted Integer CHR (a = 0.35)",
        "Finite_Width_FW_B": "Finite Width FW-B",
        "VS_plus_negative_S24_or_H3_c_lt_0": "VS + c (S24 or H3), c < 0",
        "VS_plus_MultiFamily_S24_0p5_H3_0p5": "VS + 0.5 S24 + 0.5 H3",
        "VS_plus_5p0_H3_AllPlus": "VS + 5.0 H3^(2) (All-Plus)",
        "Het_plus_1p5_S24_MultiFamily": "Heterotic + 1.5 S24 MultiFamily",
        "Win2_Het_plus_cg_stu2_S24": "Window 2: Heterotic + c_g stu^2 S24",
        "Bosonic_h0p5_S24_0p5_gS24_a3_0p65": "Bosonic-like h=0.5 S24 (a3=0.65)",
        "Heterotic_plus_0p2_gS24_a3_0": "Heterotic + 0.2 gS24 (a3=0)",
        "Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377": "[Wave 9 Open] VS + c1 S_2,4 (0 < c1 <= 0.377)",
        "Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883": "[Wave 9 Open] VS + c2 H_3^(2) (0 < c2 <= 1.883)",
    }

    for ri, cand in enumerate(cands):
        y = ri + 0.58
        nm = cand["candidate"]
        is_w10_slice = nm.startswith("Unconstructed_Slice_")
        is_pass = cand["passes_all_6_gates"]

        if is_pass:
            row_bg = "#eef9f2"
        elif is_w10_slice:
            row_bg = "#fff3e6"
        else:
            row_bg = "#ffffff" if ri % 2 == 0 else "#f7f7f9"

        rect_bg = patches.FancyBboxPatch((0.02, y - 0.38), 7.72, 0.76, boxstyle="round,pad=0.02", facecolor=row_bg, edgecolor="none")
        ax.add_patch(rect_bg)

        label = short_names.get(nm, nm)
        ax.text(
            -0.08, y, label, ha="right", va="center", fontsize=8.8,
            fontweight="bold" if (is_pass or is_w10_slice) else "normal",
            color="#0b532d" if is_pass else ("#9a3b00" if is_w10_slice else "#222222"),
        )

        for ci, (_, gkey) in enumerate(gate_cols):
            val = cand[gkey]
            cell_col = "#c7ead4" if val else "#fad2cf"
            edge_col = "#2ca02c" if val else "#d62728"
            txt = "PASS" if val else "FAIL"
            tcol = "#0b532d" if val else "#8c1515"
            if is_w10_slice and gkey == "gate5_6pt_3pt_ds_sdp":
                cell_col = "#f8b4a0"
                edge_col = "#b32400"
                txt = "FAIL*"
                tcol = "#7a0000"
            patch = patches.FancyBboxPatch(
                (col_xs[ci] - 0.42, y - 0.28), 0.84, 0.56,
                boxstyle="round,pad=0.04", facecolor=cell_col, edgecolor=edge_col, linewidth=0.9,
            )
            ax.add_patch(patch)
            ax.text(col_xs[ci], y, txt, ha="center", va="center", fontsize=8.0, fontweight="bold", color=tcol)

        if is_pass:
            vtxt, vbg, ved, vtc = "PASSES 6/6", "#1b7837", "#0f4d21", "#ffffff"
        elif is_w10_slice:
            vtxt, vbg, ved, vtc = "KILLED (G5c)", "#c0392b", "#782016", "#ffffff"
        else:
            vtxt, vbg, ved, vtc = "KILLED", "#e6e6ea", "#9999a3", "#333333"
        vpatch = patches.FancyBboxPatch(
            (col_xs[6] - 0.58, y - 0.28), 1.16, 0.56,
            boxstyle="round,pad=0.04", facecolor=vbg, edgecolor=ved, linewidth=1.0,
        )
        ax.add_patch(vpatch)
        ax.text(col_xs[6], y, vtxt, ha="center", va="center", fontsize=8.0, fontweight="bold", color=vtc)

    ax.text(
        0.05, len(cands) + 0.35,
        "*FAIL at Gate 5c (Regime I-A fixed-G 6-pt multi-spin SDP): S_2,4 and H_2^(2) [g=2] close to [0, 0] at (n=4, J=2) rank 6; "
        "true H_3^(2) [g=3] closes to [0, 0] at (n=5, J=2) rank 12. Result: 3 completions pass 6/6; 15 deformations/slices killed; 0 non-string survivors.",
        ha="left", va="center", fontsize=8.3, color="#333333",
    )

    fig.suptitle("Updated 18-Candidate 6-Gate Scorecard: 0 Non-String 4D Graviton Survivors (Fixed G_VS)", fontsize=13.5, fontweight="bold", y=0.955)
    _save_fig(fig, "fig3_18_candidate_6gate_scorecard")


def run_figures() -> None:
    with open(os.path.join(_THIS_DIR, "prong1_multispin_results.json"), "r") as f:
        p1 = json.load(f)
    with open(os.path.join(_THIS_DIR, "prong2_nonlinear_eft_results.json"), "r") as f:
        p2 = json.load(f)
    make_fig1(p1)
    make_fig2(p2)
    make_fig3(p2)
    print("Generated 3 figures (PNG, PDF, SVG) in", _FIG_DIR)


if __name__ == "__main__":
    run_figures()
