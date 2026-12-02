#!/usr/bin/env python3
"""
Generate 3 publication-quality Arial-only figure triplets (.png 300 dpi, .pdf, .svg)
for Wave 11 Pillar 3 inside exploratory/wave11_pillar3_coupled_5pt_6pt_uniqueness/figures/.
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# Strict Arial typography & vector font embedding
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",
    "mathtext.default": "regular",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
})

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_FIG_DIR = os.path.join(_THIS_DIR, "figures")
os.makedirs(_FIG_DIR, exist_ok=True)


def _save_triplet(fig: plt.Figure, stem: str) -> None:
    for ext in ("png", "pdf", "svg"):
        out = os.path.join(_FIG_DIR, f"{stem}.{ext}")
        kwargs = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out, bbox_inches="tight", pad_inches=0.12, **kwargs)
    plt.close(fig)


def make_fig1(p1: dict) -> None:
    tiers = [
        ("tier0_wave10_n5", "Tier 0\n(Wave 10 n<=5)"),
        ("tier1_oddlam_higherJ", "Tier 1\n(+J=3,4,6, odd lam)"),
        ("tier2a_n6_m4", "Tier 2a\n(+n=6, m<=4)"),
        ("tier2b_n6_m5", "Tier 2b\n(+n=6, m<=5)"),
    ]
    pt = p1["polytope_tiers"]
    x = np.arange(len(tiers))

    poly_j0 = [pt[k]["Jge0"]["polytope_volume_4d"] for k, _ in tiers]
    box_j0 = [pt[k]["Jge0"]["box_volume"] for k, _ in tiers]
    poly_j2 = [pt[k]["Jge2"]["polytope_volume_4d"] for k, _ in tiers]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))
    fig.subplots_adjust(wspace=0.26)

    # Panel A: Progressive 4D Volume & Box Volume Collapse
    ax1.semilogy(x, poly_j2, "^:", color="#F28E2B", lw=2.1, ms=7.8, label="4D Polytope Vol (J >= 2): 9.27x collapse")
    ax1.semilogy(x, box_j0, "s--", color="#4E79A7", lw=2.1, ms=7.5, label="4D Box Vol (J >= 0): 356.6x collapse")
    ax1.semilogy(x, poly_j0, "o-", color="#E15759", lw=2.5, ms=8.5, label="4D Polytope Vol (J >= 0): 2750.9x collapse")

    for xi, yv in zip(x, poly_j0):
        ax1.annotate(
            f"{yv:.3g}", xy=(xi, yv), xytext=(0, -14), textcoords="offset points",
            ha="center", va="top", fontsize=9.0, fontweight="bold", color="#B22222",
        )
    for xi, yv in zip(x, box_j0):
        offset_y = -15 if xi in (0, 1) else 9
        va_align = "top" if offset_y < 0 else "bottom"
        ax1.annotate(
            f"{yv:,.0f}" if yv >= 1000 else f"{yv:.1f}",
            xy=(xi, yv), xytext=(0, offset_y), textcoords="offset points",
            ha="center", va=va_align, fontsize=8.5, fontweight="bold", color="#2C5282",
        )
    for xi, yv in zip(x, poly_j2):
        offset_y = 9 if xi in (0, 1) else -14
        va_align = "bottom" if offset_y > 0 else "top"
        ax1.annotate(
            f"{yv:,.0f}", xy=(xi, yv), xytext=(0, offset_y), textcoords="offset points",
            ha="center", va=va_align, fontsize=8.5, fontweight="bold", color="#B75E09",
        )

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in tiers], fontsize=9.2)
    ax1.set_ylabel("4D Region Volume (log scale)", fontsize=10.5, fontweight="bold")
    ax1.set_title("A. Progressive 4D Volume Collapse (110-dps LP / SDP)", fontsize=11.5, fontweight="bold", pad=10)
    ax1.set_xlim(-0.35, 3.35)
    ax1.set_ylim(1e-2, 6e6)
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=8.6, frameon=True, framealpha=0.96)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Coordinate Interval Shrinkage under J >= 0 (Tier 0 vs Tier 2b)
    coords = [("S24", "S_{2,4}"), ("H1_m2", "H_1^(2)"), ("H2_m2", "H_2^(2)"), ("H3_m2", "H_3^(2)")]
    yc = np.arange(len(coords))[::-1]
    t0_cr = pt["tier0_wave10_n5"]["Jge0"]["coordinate_ranges"]
    t2_cr = pt["tier2b_n6_m5"]["Jge0"]["coordinate_ranges"]

    for yi, (ck, _clabel) in zip(yc, coords):
        lo0, hi0 = t0_cr[ck]["lp_range"]
        lo2, hi2 = t2_cr[ck]["lp_range"]
        ax2.plot([lo0, hi0], [yi + 0.14, yi + 0.14], color="#9EB8D9", lw=7.0, solid_capstyle="butt",
                 label="Tier 0 (Wave 10 n<=5)" if yi == 3 else None)
        ax2.plot([lo2, hi2], [yi - 0.14, yi - 0.14], color="#D64045", lw=7.0, solid_capstyle="butt",
                 label="Tier 2b (n=6, m<=5, odd lam)" if yi == 3 else None)
        sh = (hi0 - lo0) / max(1e-12, hi2 - lo2)
        lo2_d = 0.0 if abs(lo2) < 5e-3 else lo2
        hi2_d = 0.0 if abs(hi2) < 5e-3 else hi2
        ax2.text(max(hi0, hi2) + 1.2, yi, f"[{lo2_d:.2f}, {hi2_d:.2f}] ({sh:.2f}x tighter)",
                 va="center", ha="left", fontsize=8.8, fontweight="bold", color="#222222")

    ax2.axvline(0.0, color="#333333", lw=1.0, ls="--")
    ax2.set_yticks(yc)
    ax2.set_yticklabels([lbl for _, lbl in coords], fontsize=10.5, fontweight="bold")
    ax2.set_xlabel("Deformation Coordinate Value (J >= 0)", fontsize=10.5, fontweight="bold")
    ax2.set_title("B. Simultaneous 4D Coordinate Ranges (L2 radius: 54.16 -> 13.28)", fontsize=11.5, fontweight="bold", pad=10)
    ax2.set_xlim(-46, 58)
    ax2.set_ylim(-0.65, 3.65)
    ax2.grid(True, axis="x", ls=":", alpha=0.45)
    ax2.legend(loc="lower left", fontsize=8.8, frameon=True, framealpha=0.96)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Wave 11 Pillar 3 (Prong 1): 4D Non-String Polytope Shrinkage from Higher-Spin & n=6 Constraints",
                 fontsize=13, fontweight="bold", y=1.01)
    _save_triplet(fig, "fig1_4d_polytope_collapse_n6_oddlam")


def make_fig2(p2: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))
    fig.subplots_adjust(wspace=0.26)

    # Panel A: 1D Regime I-B eps_5 sweep
    eps_vals = np.array([1e-4, 1e-3, 1e-2])
    tsum = p2["coupled_1d_tightening_vs_wave10"]
    w10_ub = [r["wave10_uncoupled_S24_ub"] for r in tsum]
    nc_clar = [r["c_uncoupled_clarabel"] for r in p2["negative_control_wave10_uncoupled_min7x7"]["uncoupled_S24_vs_wave10"][1:]]
    blk42_c = [r["TierC_c_max"] for r in p2["negative_control_wave10_uncoupled_min7x7"]["single_block_n4_J2_15x15_coupled"][1:]]
    tier_b = [max(abs(r["coupled_TierB_S24_max_abs"]), 1e-12) for r in tsum]
    tier_c = [max(abs(r["coupled_TierC_S24_max_abs"]), 1e-12) for r in tsum]
    h3_c = [max(abs(r["coupled_TierC_H3_max_abs"]), 1e-12) for r in tsum]

    ax1.loglog(eps_vals, w10_ub, "s-", color="#7F7F7F", lw=2.3, ms=8.5, label="Wave 10 uncoupled (n=4,J=2 min7x7)")
    ax1.loglog(eps_vals, nc_clar, "x", color="#111111", ms=8.5, mew=2.0, label="Wave 11 Clarabel negative control")
    ax1.loglog(eps_vals, blk42_c, "^--", color="#F28E2B", lw=2.0, ms=7.5, label="Single-block (n=4,J=2) Tier C (DP allowed)")
    ax1.loglog(eps_vals, tier_b, "D-", color="#4E79A7", lw=2.2, ms=7.2, label="Coupled n=3..6 Tier B (VS-modulated, 11 modes)")
    ax1.loglog(eps_vals, h3_c, "v:", color="#59A14F", lw=2.1, ms=7.5, label="Coupled n=3..6 Tier C H3^(2) (Full 34 modes)")
    ax1.loglog(eps_vals, tier_c, "o-", color="#E15759", lw=2.5, ms=7.8, label="Coupled n=3..6 Tier C S24 (Full 34 modes)")

    ax1.annotate("2.35e8x tightening\nat eps_5 = 1%", xy=(1e-2, tier_c[-1]), xytext=(6.0e-3, 3.5e-5),
                 arrowprops=dict(arrowstyle="->", color="#B22222", lw=1.4),
                 fontsize=9.0, fontweight="bold", color="#B22222", ha="center")
    ax1.annotate("0.2296", xy=(1e-2, 0.2296), xytext=(-8, 8), textcoords="offset points",
                 fontsize=8.8, fontweight="bold", color="#444444", ha="right")

    ax1.set_xlabel("Relative 5-Point Perturbation Budget eps_5", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Max Allowed |c| in 1D Regime I-B (log scale)", fontsize=10.5, fontweight="bold")
    ax1.set_title("A. Physical 5-pt Crossing + Weinberg Soft Collapse of Regime I-B", fontsize=11.3, fontweight="bold", pad=10)
    ax1.set_xlim(6e-5, 1.8e-2)
    ax1.set_ylim(1e-12, 2.5)
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    # Place legend cleanly in the empty left-center band well away from the right-side annotation
    ax1.legend(loc="center left", bbox_to_anchor=(0.015, 0.56), fontsize=7.4, frameon=True, framealpha=0.96)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Simultaneous 4D Box Volume Across Coupled Regime I-B Tiers
    c4 = p2["coupled_4d_polytope_regime_IB"]
    labels = [
        "Tier A\n(eps_5=0)",
        "Tier B\n(eps_5=1%)",
        "Tier C\n(1e-4)",
        "Tier C\n(1e-3)",
        "Tier C\n(1%)",
        "Tier C+\nA_poly (1%)",
    ]
    keys = [
        "TierA_soft0_b0_eps0e00",
        "TierB_VSmod_eps1e-02",
        "TierC_Full_eps1e-04",
        "TierC_Full_eps1e-03",
        "TierC_Full_eps1e-02",
        "TierC_plus_Apoly_eps1e-02",
    ]
    vols = [max(c4[k]["box_volume"], 1e-12) for k in keys]
    colors = ["#4E79A7", "#59A14F", "#76B7B2", "#EDC948", "#F28E2B", "#E15759"]
    xb = np.arange(len(labels))
    bars = ax2.bar(xb, vols, color=colors, edgecolor="#222222", linewidth=0.9, width=0.62)

    ax2.axhline(1023.29, color="#666666", ls="--", lw=1.1)
    ax2.text(1.45, 1060, "273x below Wave 10 Tier 0 (279,830)", fontsize=8.8, color="#444444", ha="center", fontweight="bold")
    for b_rect, vv in zip(bars, vols):
        txt = f"{vv:.1f}" if vv > 1.0 else "< 1e-8"
        ax2.text(b_rect.get_x() + b_rect.get_width() / 2.0, vv + 25, txt,
                 ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#222222")

    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels, fontsize=8.6)
    ax2.set_ylabel("Simultaneous 4D Coordinate Box Volume", fontsize=10.5, fontweight="bold")
    ax2.set_title("B. Simultaneous 4D Stability vs Crossing Tier & eps_5", fontsize=11.3, fontweight="bold", pad=10)
    ax2.set_ylim(0, 1260)
    ax2.grid(True, axis="y", ls=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Wave 11 Pillar 3 (Prong 2): Coupled 4-pt / 5-pt-Crossing-Soft / 6-pt SDP Tightening",
                 fontsize=13, fontweight="bold", y=1.01)
    _save_triplet(fig, "fig2_coupled_5pt_crossing_soft_tightening")


def make_fig3(p2: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.5), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.subplots_adjust(wspace=0.27)

    # Panel A: 18-candidate x 7-gate heatmap
    sc = p2["unified_7gate_scorecard"]
    cands = sc["candidates"]
    gcols = sc["gate_names"]
    gshort = ["G1\n4pt PSD", "G2\nCauchy3", "G3\n5pt Soft", "G4\n5pt DP", "G5\n6pt SDP", "G6\nC45", "G5d\nCpld 4D"]
    mat = np.zeros((len(cands), len(gcols)), dtype=float)
    for i, c in enumerate(cands):
        for j, gk in enumerate(gcols):
            mat[i, j] = 1.0 if c[gk] else 0.0

    cmap = mpl.colors.ListedColormap(["#E15759", "#59A14F"])
    ax1.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=1)
    ax1.set_xticks(np.arange(len(gcols)))
    ax1.set_xticklabels(gshort, fontsize=8.5, fontweight="bold")
    short_names = [
        "1. Pure EH", "2. Type II VS", "3. Heterotic KLT", "4. VS - EH dF",
        "5. Win1 Ghost", "6. Bent Regge Sub", "7. Bent Regge Sup", "8. Shifted CHR",
        "9. Finite Width", "10. VS + neg c", "11. VS + 0.5 S24+H3", "12. VS + 5.0 H3",
        "13. Het + 1.5 S24", "14. Win2 Het+S24", "15. Bosonic a3=0.65",
        "16. Het + 0.2 gS24", "17. Slice VS+c S24", "18. Slice VS+c H3",
    ]
    ax1.set_yticks(np.arange(len(cands)))
    ax1.set_yticklabels(short_names, fontsize=8.4)
    for i in range(len(cands)):
        for j in range(len(gcols)):
            ax1.text(j, i, "PASS" if mat[i, j] > 0.5 else "FAIL", ha="center", va="center",
                     fontsize=7.0, fontweight="bold", color="white")
    ax1.axhline(2.5, color="#111111", lw=2.2)
    ax1.set_title("A. 7-Gate Ledger: 3 String Completions vs 15 Killed Models", fontsize=11.3, fontweight="bold", pad=10)

    # Panel B: 120-digit EFT Wilson Max Relative Shift (%) from Type II VS
    ir = p2["eft_wilson_coefficients_120dps"]["intervals_by_regime"]
    regimes = [
        ("Wave10_Tier0_4D_Jge0_32dir_outer", "Wave 10 Tier 0 (4D 32-dir outer)"),
        ("Wave11_Prong2_Coupled_TierC_4D_eps1e-2_exact", "Wave 11 Prong 2 (Coupled Tier C, 1%)"),
        ("Wave11_Prong1_Tier2b_4D_Jge0_exact", "Wave 11 Prong 1 (Tier 2b n=6, eps=0)"),
    ]
    wcols = [("g_0", "g_0 (D^4 R^4)"), ("g_2", "g_2 (D^8 R^4)"), ("g_3", "g_3 (D^10 R^4)"), ("g_4", "g_4 (D^12 R^4)")]
    xr = np.arange(len(wcols))
    width = 0.24
    rcolors = ["#7F7F7F", "#F28E2B", "#4E79A7"]
    for idx_r, (rkey, rlabel) in enumerate(regimes):
        vals = [ir[rkey][wk]["max_rel_shift_from_vs"] * 100.0 for wk, _ in wcols]
        pos = xr + (idx_r - 1.0) * width
        b_list = ax2.bar(pos, vals, width=width, color=rcolors[idx_r], edgecolor="#222222", lw=0.8, label=rlabel)
        for rect, vv in zip(b_list, vals):
            ax2.text(rect.get_x() + rect.get_width() / 2.0, vv * 1.12,
                     f"{vv:.2f}%" if vv >= 0.1 else f"{vv:.3f}%",
                     ha="center", va="bottom", fontsize=7.6, rotation=90, color="#222222", fontweight="bold")

    ax2.text(
        2.35, 1.85,
        "Coupled 1D Regime I-B (eps_5 <= 1%):\ncollapsed (< 1e-7% numeric; 0.0% ideal)",
        ha="center", va="center", fontsize=8.0, fontweight="bold", color="#1B5E20",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#E8F5E9", edgecolor="#2E7D32", lw=1.0),
    )

    ax2.set_yscale("log")
    ax2.set_ylim(5e-3, 25.0)
    ax2.set_xticks(xr)
    ax2.set_xticklabels([wl for _, wl in wcols], fontsize=9.2, fontweight="bold")
    ax2.set_ylabel("Max Relative Shift vs Type II VS (%)", fontsize=10.2, fontweight="bold")
    ax2.set_title("B. 120-Digit EFT Wilson Tightening Relative to Type II VS", fontsize=11.3, fontweight="bold", pad=10)
    ax2.grid(True, axis="y", which="major", ls=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.96)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Wave 11 Pillar 3 Summary: 7-Gate Uniqueness & Low-Energy EFT Wilson Precision",
                 fontsize=13, fontweight="bold", y=0.99)
    _save_triplet(fig, "fig3_7gate_scorecard_and_eft_island")


def main() -> None:
    with open(os.path.join(_THIS_DIR, "prong1_results.json"), "r") as f:
        p1 = json.load(f)
    with open(os.path.join(_THIS_DIR, "prong2_results.json"), "r") as f:
        p2 = json.load(f)
    make_fig1(p1)
    make_fig2(p2)
    make_fig3(p2)
    print(f"Generated 3 Arial figure triplets in {_FIG_DIR}")


if __name__ == "__main__":
    main()
