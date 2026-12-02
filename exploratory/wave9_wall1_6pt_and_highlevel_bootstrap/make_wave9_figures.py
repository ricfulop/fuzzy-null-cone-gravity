"""Publication-grade Arial-only figure generator (PDF, PNG, SVG) for Wave 9 Wall 1.

Generates 3 figures mirrored in both repo `figures/` and scratch `figures/`:
  1. fig1_wave9_6pt_channel_bounds_and_double_soft
  2. fig2_wave9_highlevel_cauchy_and_n40_asymptotics
  3. fig3_wave9_unified_6gate_scorecard
"""

from __future__ import annotations

import json
import os
import shutil
from typing import Any, Dict, List

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_FIG_DIR = os.path.join(_THIS_DIR, "figures")
_SCRATCH_FIG_DIR = "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall1-6pt-bootstrap-2026-12-01/figures"


def _save_all_formats(fig: plt.Figure, stem: str) -> None:
    os.makedirs(_REPO_FIG_DIR, exist_ok=True)
    os.makedirs(_SCRATCH_FIG_DIR, exist_ok=True)
    for ext, kw in (("pdf", {"dpi": 300}), ("png", {"dpi": 300}), ("svg", {})):
        repo_path = os.path.join(_REPO_FIG_DIR, f"{stem}.{ext}")
        scr_path = os.path.join(_SCRATCH_FIG_DIR, f"{stem}.{ext}")
        fig.savefig(repo_path, bbox_inches="tight", **kw)
        shutil.copy2(repo_path, scr_path)


def make_fig1(p1: Dict[str, Any]) -> None:
    pc = p1["part_c_6pt_massive_sdp"]
    pb = p1["part_b_consecutive_double_soft"]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7), constrained_layout=True)

    # Panel A: 3x3 vs 4x4 lowest interior & J=2n-4 eigenvalues at n=4, 5
    ax = axes[0]
    spec3 = {(r["n"], r["J"]): r["lmin_rel_G11"] for r in pc["spectrum_3x3_n3_to_8"]}
    spec4 = {(r["n"], r["J"]): r["lmin_rel_G11"] for r in pc["spectrum_4x4_n4_to_5"]}
    labels_a = ["n=4,J=2\n(interior)", "n=4,J=4\n(2n-4)", "n=5,J=4\n(interior)", "n=5,J=6\n(2n-4)"]
    pts_a = [(4, 2), (4, 4), (5, 4), (5, 6)]
    y3 = [max(1e-16, abs(spec3[p])) for p in pts_a]
    y4 = [max(1e-16, abs(spec4[p])) for p in pts_a]
    x = np.arange(len(pts_a))
    w = 0.35
    ax.bar(x - w / 2, y3, width=w, color="#2b6cb0", label="3x3 {|hh>, |hs1>, |hs2>}")
    ax.bar(x + w / 2, y4, width=w, color="#c53030", label="4x4 (+ |hs3>)")
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 25.0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels_a)
    ax.set_ylabel("|lambda_min| / G_11 (110-digit)")
    ax.set_title("A. 6-Pt Gram Eigenvalue Collapse (n=4, 5)")
    ax.axhline(1e-14, color="#718096", linestyle=":", linewidth=0.9)
    ax.text(
        1.0, 6.0e-14, "Null-locked (~1e-111)", fontsize=7.6, color="#4a5568", ha="center",
        bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none", "pad": 1.2},
    )
    ax.text(0 - w / 2, y3[0] * 1.6, f"{y3[0]:.2f}", fontsize=7.5, color="#1e40af", ha="center", weight="bold")
    ax.text(0 + w / 2 + 0.04, y4[0] * 1.7, f"{y4[0]:.3f}", fontsize=7.5, color="#9b2c2c", ha="center", weight="bold")
    ax.text(2 - w / 2, y3[2] * 1.6, f"{y3[2]:.2f}", fontsize=7.5, color="#1e40af", ha="center", weight="bold")
    ax.text(2 + w / 2 + 0.04, y4[2] * 1.7, f"{y4[2]:.3f}", fontsize=7.5, color="#9b2c2c", ha="center", weight="bold")
    ax.legend(frameon=False, loc="upper right")

    # Panel B: Parameter window collapse 2x2 -> 3x3 -> 4x4
    ax = axes[1]
    bnd = pc["bounds_2x2_3x3_4x4"]
    tiers = ["2x2_n1_to_8_Jge2", "2x2_n1_to_8_Jge0", "3x3_n1_to_8_Jge0", "4x4_n1_to_8_Jge0"]
    tier_lbls = ["2x2 J>=2", "2x2 J>=0", "3x3 J>=0", "4x4 J>=0"]
    y_pos = np.arange(len(tiers))
    for i, tk in enumerate(tiers):
        s_lo = bnd[tk]["S24_exact_schur"]["c_min"]
        s_hi = bnd[tk]["S24_exact_schur"]["c_max"]
        h_lo = bnd[tk]["H3_exact_schur"]["c_min"]
        h_hi = bnd[tk]["H3_exact_schur"]["c_max"]
        ax.hlines(i + 0.14, s_lo, s_hi, color="#1a365d", linewidth=5.0, label="S(2,4) [c1]" if i == 0 else None)
        ax.hlines(i - 0.14, h_lo, h_hi, color="#d97706", linewidth=5.0, label="H3(2) [c2]" if i == 0 else None)
        x_txt_s = max(s_hi + 1.0, 6.2) if i >= 2 else s_hi + 1.0
        x_txt_h = max(h_hi + 1.0, 6.2) if i >= 2 else h_hi + 1.0
        ax.text(x_txt_s, i + 0.14, f"[{s_lo:.2f}, {s_hi:.3f}]", va="center", fontsize=7.6, color="#1a365d")
        ax.text(x_txt_h, i - 0.14, f"[{h_lo:.2f}, {h_hi:.3f}]", va="center", fontsize=7.6, color="#92400e")
    ax.axvline(0.0, color="#111827", linestyle="-", linewidth=0.9)
    ax.axvline(0.5, color="#dc2626", linestyle="--", linewidth=1.0, label="VS+Multi c1=0.5 (killed)")
    ax.axvline(5.0, color="#9333ea", linestyle="-.", linewidth=1.0, label="VS+5 H3 c2=5.0 (killed)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(tier_lbls)
    ax.set_xlim(-42, 65)
    ax.set_xlabel("Allowed Deformation Coefficient")
    ax.set_title("B. Window Contraction Across Gram Channels")
    ax.invert_yaxis()
    ax.legend(frameon=False, loc="lower left", fontsize=7.5)

    # Panel C: Consecutive Double-Soft Commutator [S_5, S_6] scaling
    ax = axes[2]
    pp = pb["same_helicity_5p_6p_MHV"]
    mp_d = pb["mixed_helicity_5m_6p_NMHV"]
    metrics = ["Seq Diff\n(1e-12)", "Delta_comm\n(eps=1e-6)", "Delta_comm\n(eps=1e-8)", "Ratio NL\n(eps=1e-8)"]
    v_pp = [pp["seq_leading_order_diff_1e12"], pp["commutator_Delta_1e6"], pp["commutator_Delta_1e8"], pp["ratio_nonlinearity_1e8"]]
    v_mp = [mp_d["seq_leading_order_diff_1e12"], mp_d["commutator_Delta_1e6"], mp_d["commutator_Delta_1e8"], mp_d["ratio_nonlinearity_1e8"]]
    xm = np.arange(len(metrics))
    ax.plot(xm, v_pp, "o-", color="#0d9488", linewidth=2.0, markersize=6, label="Same-hel (5+,6+) MHV: commutes")
    ax.plot(xm, v_mp, "s--", color="#be123c", linewidth=2.0, markersize=6, label="Mixed-hel (5-,6+) NMHV: O(1) gap")
    ax.set_yscale("log")
    ax.set_ylim(1e-13, 12.0)
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics)
    ax.set_ylabel("Dimensionless Residual")
    ax.set_title("C. Consecutive Double-Soft [S_5, S_6]")
    ax.annotate(f"O(eps)={v_pp[2]:.1e}", xy=(2, v_pp[2]), xytext=(1.55, 8e-11), fontsize=7.6, color="#0f766e")
    ax.annotate(f"O(1)={v_mp[2]:.3f}", xy=(2, v_mp[2]), xytext=(1.7, 2.3), fontsize=7.8, color="#9f1239", weight="bold")
    ax.legend(frameon=False, loc="lower right", fontsize=7.6)

    _save_all_formats(fig, "fig1_wave9_6pt_channel_bounds_and_double_soft")
    plt.close(fig)


def make_fig2(p1: Dict[str, Any], p2: Dict[str, Any]) -> None:
    p2a = p2["part_2a_highlevel_cauchy"]
    p2b = p2["part_2b_n16_coupled_3x3_4x4"]
    p2c = p2["part_2c_n40_helicity_scan"]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7), constrained_layout=True)

    # Panel A: Nested Global Cauchy L2 <= L3 <= L4 <= L5 monotonicity (SpinCap_NoN1)
    ax = axes[0]
    nst = p2a["nested_fixed_basis_SpinCap_NoN1_nex5"]
    lvls = [2, 3, 4, 5]
    fam_styles = [
        ("VS_minus_EH", "#dc2626", "o-", "VS - EH (excluded)"),
        ("NEG_Spin2_n2_viol", "#7c3aed", "s-", "NEG Spin2_n2 (excluded)"),
        ("NEG_DoublePole_n2", "#d97706", "^-", "NEG DoublePole_n2 (excluded)"),
        ("S_2_4", "#2563eb", "d--", "S(2,4) (linear Cauchy open)"),
        ("H_3_m2", "#059669", "v:", "H3(2) (linear Cauchy open)"),
    ]
    for fam, col, sty, lbl in fam_styles:
        vals = [nst[f"L{k}"]["families"][fam]["l2_resid_norm"] for k in lvls]
        ax.plot(lvls, vals, sty, color=col, linewidth=1.9, markersize=5.5, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(1e-14, 5e2)
    ax.set_xticks(lvls)
    ax.set_xticklabels([f"L{k}" for k in lvls])
    ax.set_xlabel("Nested Exact Level Set (Fixed Basis n_max=36)")
    ax.set_ylabel("Optimal L2 Residual Norm ||r||_2")
    ax.set_title("A. Nested Cauchy Monotonicity L2 <= ... <= L5")
    ax.legend(frameon=False, loc="lower right", fontsize=7.4)

    # Panel B: n = 3..16 Interior Eigenvalue Trajectory (2x2 vs 3x3 vs true 4x4 interior J<=2n-6)
    ax = axes[1]
    dec = p2b["per_level_interior_decay"]
    ns2 = [r["n"] for r in dec if "2x2_min_lmin_rel_G11" in r]
    y2 = [r["2x2_min_lmin_rel_G11"] for r in dec if "2x2_min_lmin_rel_G11" in r]
    ns3 = [r["n"] for r in dec if "3x3_min_lmin_rel_G11" in r]
    y3 = [r["3x3_min_lmin_rel_G11"] for r in dec if "3x3_min_lmin_rel_G11" in r]
    spec4 = [r for r in p1["part_c_6pt_massive_sdp"]["spectrum_4x4_n4_to_5"] if r["J"] <= 2 * r["n"] - 6]
    ns4_int = [r["n"] for r in spec4]
    y4_int = [r["lmin_rel_G11"] for r in spec4]
    # Keep min per n for 4x4 interior
    n4_uniq = sorted(set(ns4_int))
    y4_min = [min(r["lmin_rel_G11"] for r in spec4 if r["n"] == nn) for nn in n4_uniq]

    ax.plot(ns2, y2, "o-", color="#475569", linewidth=1.8, markersize=4.5, label="2x2 interior (J<=2n-4)")
    ax.plot(ns3, y3, "s-", color="#2563eb", linewidth=2.0, markersize=5.0, label="3x3 interior (J<=2n-6)")
    ax.plot(n4_uniq, y4_min, "D", color="#dc2626", markersize=6.8, label="4x4 n=4,5 interior (J<=2n-6)")
    n_ref = np.array([5, 8, 12, 16], dtype=float)
    ax.plot(n_ref, 1.15 / n_ref, ":", color="#64748b", linewidth=1.2, label="~1.15 / n guide")
    ax.annotate("4x4 (0.0128, 0.0060)", xy=(5, y4_min[1]), xytext=(6.2, 0.025),
                arrowprops={"arrowstyle": "->", "color": "#b91c1c", "lw": 0.9}, fontsize=7.5, color="#991b1b")
    ax.set_xlabel("Mass Level n (J <= 30, 110-digit)")
    ax.set_ylabel("min(lambda_min / G_11)")
    ax.set_title("B. Coupled Interior Spectrum Through n=16")
    ax.set_ylim(0.0, 1.08)
    ax.legend(frameon=False, loc="center right", fontsize=7.5)

    # Panel C: n = 1..40 80-Digit Helicity-Split Heterotic |c_g| Curve (J <= 84)
    ax = axes[2]
    hcurve = p2c["heterotic_gS24_per_n_1_to_40"]
    ns_h = [r["n"] for r in hcurve if r["het_level_max_abs_cg"] is not None]
    lvl_h = [r["het_level_max_abs_cg"] for r in hcurve if r["het_level_max_abs_cg"] is not None]
    run_h = [r["het_running_min_abs_cg"] for r in hcurve if r["het_running_min_abs_cg"] is not None]
    ax.plot(ns_h, lvl_h, "o-", color="#94a3b8", linewidth=1.3, markersize=3.5, label="Per-level |c_g|(n) upper bound")
    ax.plot(ns_h, run_h, "-", color="#b45309", linewidth=2.2, label=f"Running min |c_g| = {run_h[-1]:.4f}")
    ax.set_yscale("log")
    ax.set_ylim(2.0, 5e3)
    ax.set_xlabel("Mass Level n (J <= 84, 80-digit)")
    ax.set_ylabel("Heterotic + c_g g(S24) Max |c_g|")
    ax.set_title("C. Asymptotic n=1..40 Helicity-Split Bound")
    ax.annotate("Driver: n=4, J=4\n(|c_g|<=3.2578; killed at Gate 3/5a)", xy=(4, 3.2578), xytext=(12, 8.0),
                arrowprops={"arrowstyle": "->", "color": "#b45309", "lw": 1.0}, fontsize=7.6, color="#92400e")
    ax.legend(frameon=False, loc="upper left", fontsize=7.6)

    _save_all_formats(fig, "fig2_wave9_highlevel_cauchy_and_n40_asymptotics")
    plt.close(fig)


def make_fig3(p2: Dict[str, Any]) -> None:
    sc = p2["unified_6gate_scorecard"]
    cands = sc["candidates"]

    gate_cols = [
        ("gate1_4pt_psd_n40", "Gate 1\n4pt n<=40"),
        ("gate2_cauchy_nex3", "Gate 2\nCauchy n=3"),
        ("gate3_5pt_soft_bcfw", "Gate 3\n5pt Soft/BCFW"),
        ("gate4_5pt_double_pole", "Gate 4\n5pt DP"),
        ("gate5_6pt_3pt_ds_sdp", "Gate 5\n6pt 3pt/DS/SDP"),
        ("gate6_cauchy_nex45_n40", "Gate 6\nCauchy 4,5 & n<=40"),
    ]

    mat = np.zeros((len(cands), len(gate_cols)), dtype=float)
    row_labels: List[str] = []
    verdicts: List[str] = []
    for i, c in enumerate(cands):
        row_labels.append(c["candidate"])
        verdicts.append(c["status_verdict"])
        for j, (gk, _) in enumerate(gate_cols):
            if c["status_verdict"] == "UNCONSTRUCTED_POSITIVE_SLICE" and c[gk]:
                mat[i, j] = 2.0
            else:
                mat[i, j] = 1.0 if c[gk] else 0.0

    fig, ax = plt.subplots(figsize=(11.4, 7.8), constrained_layout=True)
    color_map = {0.0: "#fee2e2", 1.0: "#dcfce7", 2.0: "#fef3c7"}
    txt_map = {0.0: ("FAIL", "#991b1b"), 1.0: ("PASS", "#166534"), 2.0: ("OPEN*", "#92400e")}

    for i in range(len(cands)):
        for j in range(len(gate_cols)):
            v = mat[i, j]
            rect = mpatches.Rectangle((j, i), 1.0, 1.0, facecolor=color_map[v], edgecolor="#cbd5e1", linewidth=0.8)
            ax.add_patch(rect)
            t_str, t_col = txt_map[v]
            ax.text(j + 0.5, i + 0.5, t_str, ha="center", va="center", fontsize=8.0, weight="bold", color=t_col)

        vd = verdicts[i]
        v_col = "#166534" if vd == "PASSES_ALL_6_GATES" else ("#92400e" if vd == "UNCONSTRUCTED_POSITIVE_SLICE" else "#991b1b")
        v_txt = "PASSES ALL 6" if vd == "PASSES_ALL_6_GATES" else ("OPEN SLICE" if vd == "UNCONSTRUCTED_POSITIVE_SLICE" else "KILLED")
        ax.text(len(gate_cols) + 0.12, i + 0.5, v_txt, ha="left", va="center", fontsize=8.0, weight="bold", color=v_col)

    ax.set_xlim(0, len(gate_cols) + 1.4)
    ax.set_ylim(0, len(cands))
    ax.invert_yaxis()
    ax.set_xticks(np.arange(len(gate_cols)) + 0.5)
    ax.set_xticklabels([lbl for _, lbl in gate_cols], fontsize=8.6)
    ax.set_yticks(np.arange(len(cands)) + 0.5)
    ax.set_yticklabels(row_labels, fontsize=8.4)
    ax.tick_params(length=0)
    for sp_name in ("left", "right", "top", "bottom"):
        ax.spines[sp_name].set_visible(False)
    ax.set_title("Wave 9 Wall 1: Unified 6-Gate Non-String 4D Gravitation Scorecard (Gates 1-6)", pad=12, fontsize=11.0)
    fig.text(
        0.01, -0.02,
        "*OPEN SLICE: c in (0, 0.3771] (S(2,4)) or (0, 1.8831] (H3(2)) passes 4-pt n<=40, 6-pt 4x4 SDP, & finite linear Cauchy, with no constructed 5-pt/6-pt completion.",
        fontsize=7.8, color="#475569",
    )

    _save_all_formats(fig, "fig3_wave9_unified_6gate_scorecard")
    plt.close(fig)


def main() -> None:
    with open(os.path.join(_THIS_DIR, "prong1_6pt_results.json")) as f:
        p1 = json.load(f)
    with open(os.path.join(_THIS_DIR, "prong2_highlevel_results.json")) as f:
        p2 = json.load(f)

    make_fig1(p1)
    make_fig2(p1, p2)
    make_fig3(p2)
    print("Generated fig1, fig2, fig3 (PDF, PNG, SVG) in repo and scratch figures/ directories.")


if __name__ == "__main__":
    main()
