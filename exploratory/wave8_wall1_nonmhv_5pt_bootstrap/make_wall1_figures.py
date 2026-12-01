#!/usr/bin/env python3
"""Generate publication-quality Arial figures for Wave 8 Track W1 (Wall 1)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall1-nonmhv-5pt-2026-12-01"
)
FIG_REPO = REPO_DIR / "figures"
FIG_SCR = SCRATCH_DIR / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
)


def _save_both(fig: plt.Figure, stem: str) -> None:
    FIG_REPO.mkdir(parents=True, exist_ok=True)
    FIG_SCR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        out_r = FIG_REPO / f"{stem}.{ext}"
        fig.savefig(out_r, bbox_inches="tight", dpi=300)
        shutil.copy2(out_r, FIG_SCR / f"{stem}.{ext}")
    plt.close(fig)


def make_fig1(d1: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4))
    fig.subplots_adjust(wspace=0.33, top=0.83, bottom=0.14)
    fig.suptitle(
        "Non-MHV 5-Point Gravitation Audit: String Controls vs Window (i) and Window (ii)",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: Positive Controls (Pure EH, Type II VS, Heterotic KLT)
    ax = axes[0]
    pc = d1["positive_controls"]
    models = ["Pure_EH", "TypeII_VS", "Heterotic_KLT"]
    m_lbls = ["Pure EH", "Type II VS", "Heterotic KLT"]
    col_mp = [max(1e-25, pc["collinear_10_channels"][m]["max_holo_mp_pure_graviton_rel_err"]) for m in models]
    anti_res = [max(1e-25, pc["collinear_10_channels"][m]["max_antiholo_abs_res"]) for m in models]
    soft_s0 = [max(1e-25, pc["soft_theorems"][m]["max_S0_rel_err_nonzero_legs"]) for m in models]
    soft_s01 = [max(1e-25, pc["soft_theorems"][m]["max_S01_rel_err_nonzero_legs"]) for m in models]

    x = np.arange(len(models))
    bw = 0.19
    ax.bar(x - 1.5 * bw, col_mp, width=bw, color="#1b4f72", label="6 (-+) holo rel err")
    ax.bar(x - 0.5 * bw, anti_res, width=bw, color="#117864", label="10 antiholo max |s M5|")
    ax.bar(x + 0.5 * bw, soft_s0, width=bw, color="#ca6f1e", label="Soft S^(0) rel err")
    ax.bar(x + 1.5 * bw, soft_s01, width=bw, color="#7d3c98", label="Soft S^(0)+S^(1) rel err")
    ax.set_yscale("log")
    ax.set_ylim(1e-25, 1e-4)
    ax.set_xticks(x)
    ax.set_xticklabels(m_lbls)
    ax.set_ylabel("Relative error / residual (log scale)")
    ax.set_title("A. 5-Pt MHV Positive Controls (Collinear & Soft)")
    ax.grid(True, axis="y", which="both", alpha=0.22)
    dil = pc["collinear_10_channels"]["Heterotic_KLT"]["pp_dilaton_scale4_check"]
    ax.text(
        1.85,
        3e-6,
        f"Het (3,4) dilaton\nscale^8: {dil['ratio_0p225_over_0p45']:.5f}\n(exact 1/256=0.00391)",
        ha="center",
        va="top",
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#fef9e7", "edgecolor": "#b7950b"},
    )
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel B: Window (i) M5(-++++) audit across 4 kernels
    ax = axes[1]
    w1 = d1["window_i_nonmhv_mpppp"]
    ks = ["R4_local_1", "D4R4_local_sig2", "D6R4_local_stu", "Win1_H3_m2"]
    klbls = ["R4\n(local)", "D4 R4\n(sig2)", "D6 R4\n(stu)", "Win1\nH3^(2)"]
    shift_v = [max(1e-52, w1[k]["bcfw_shift_variance_across_q2345"]) for k in ks]
    xi_v = [max(1e-52, w1["cov_4ch_reference_xi_dependence"][k]) for k in ks]
    s1_v = [max(1e-52, w1[k]["soft_leg1_minus"]["cov_S01_rel"]) for k in ks]

    xw = np.arange(len(ks))
    bw2 = 0.24
    ax.bar(xw - bw2, shift_v, width=bw2, color="#922b21", label="BCFW shift variance")
    ax.bar(xw, xi_v, width=bw2, color="#d35400", label="Ref-spinor xi variance")
    ax.bar(xw + bw2, s1_v, width=bw2, color="#1f618d", label="Soft leg 1- S^(0)+S^(1) err")
    ax.set_yscale("log")
    ax.set_ylim(1e-52, 50.0)
    ax.axhline(1e-12, color="#7f8c8d", ls="--", lw=1.1, label="Exact invariance ref (1e-12)")
    ax.set_xticks(xw)
    ax.set_xticklabels(klbls)
    ax.set_ylabel("Obstruction magnitude (log scale)")
    ax.set_title("B. Window (i) M5(1- 2+ 3+ 4+ 5+) Audit")
    ax.grid(True, axis="y", which="both", alpha=0.22)
    ax.annotate(
        f"Win1 H3^(2):\nshift_var = {w1['Win1_H3_m2']['bcfw_shift_variance_across_q2345']:.2e}",
        xy=(3 - bw2, w1["Win1_H3_m2"]["bcfw_shift_variance_across_q2345"]),
        xytext=(0.15, 1e-24),
        ha="center",
        arrowprops={"arrowstyle": "->", "color": "#922b21", "lw": 1.2, "connectionstyle": "arc3,rad=-0.18"},
        fontsize=7.9,
        color="#922b21",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#fdedec", "edgecolor": "#922b21"},
    )
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel C: Window (ii) vs String Controls — BCFW beta & 5-pt obstructions
    ax = axes[2]
    w2 = d1["window_ii_single_minus_s24"]
    b_keys = ["[1,2>", "<1,2]", "[2,3>"]
    xb = np.arange(len(b_keys))
    bw3 = 0.25
    b_eh = [pc["bcfw_large_z_beta"]["Pure_EH"][k] for k in b_keys]
    b_het = [pc["bcfw_large_z_beta"]["Heterotic_KLT"][k] for k in b_keys]
    b_w2 = [w2["bcfw_large_z_beta_cov"][k] for k in b_keys]

    ax.bar(xb - bw3, b_eh, width=bw3, color="#1b4f72", label="Pure EH (ctrl)")
    ax.bar(xb, b_het, width=bw3, color="#117864", label="Heterotic KLT (ctrl)")
    ax.bar(xb + bw3, b_w2, width=bw3, color="#b03a2e", label="Win2 (stu)^2 S24 (Cov-7ch)")
    ax.axhline(0.0, color="#7f8c8d", lw=0.9, ls=":")
    ax.text(
        2.0,
        -11.9,
        f"Win2 5-pt obstructions:\nshift_var = {w2['bcfw_shift_variance_02_vs_03']:.3f}\nxi_dep = {w2['cov_7ch_reference_xi_dependence']:.3f}\nleg1- S01 = {w2['soft_leg1_minus']['cov_S01_rel']:.2e}",
        ha="center",
        va="bottom",
        fontsize=7.9,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#fdedec", "edgecolor": "#b03a2e"},
    )
    ax.set_xticks(xb)
    ax.set_xticklabels(["BCFW [1,2>", "BCFW <1,2]", "BCFW [2,3>"])
    ax.set_ylabel("Large-z scaling exponent β")
    ax.set_ylim(-13.2, 3.2)
    ax.set_title("C. Window (ii) Large-z & Shift Obstructions")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper center", ncol=2, fontsize=7.5, frameon=True, framealpha=0.92)

    _save_both(fig, "fig1_nonmhv_5pt_bcfw_and_soft")


def make_fig2(d2: Dict[str, Any]) -> None:
    fig = plt.figure(figsize=(18.6, 5.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.95], wspace=0.72, top=0.82, bottom=0.14)
    fig.suptitle(
        "Massive Spin-Cap Unitarity, Heterotic Coupled SDP & 4-Gate Non-String 4D Search",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    pa = d2["part_a_massive_poles_and_sdp"]
    pb = d2["part_b_nonstring_4gate_search"]

    # Panel A: Heterotic Coupled 2x2 Clarabel SDP (c_g, c_h) feasible ellipse + Type II VS c_h=c_g=0 obstruction
    ax = fig.add_subplot(gs[0, 0])
    ell = pa["heterotic_joint_cg_ch_ellipse_N8"]
    cgs = [r["c_g"] for r in ell] + [ell[0]["c_g"]]
    chs = [r["c_h"] for r in ell] + [ell[0]["c_h"]]
    ax.fill(cgs, chs, color="#2e86c1", alpha=0.22, label="Heterotic N<=8 Clarabel 2x2 PSD region")
    ax.plot(cgs, chs, "o-", color="#1b4f72", lw=2.0, ms=4.5, label="16-ray SDP boundary")
    cg_h0 = pa["win2_heterotic_sdp_by_N"][-1]["cg_max_clarabel"]
    ax.scatter([-cg_h0, cg_h0], [0, 0], color="#117864", s=65, zorder=6, label=f"Win2 h=0 cap: |c_g| <= {cg_h0:.3f}")
    ax.scatter([0], [0], marker="*", color="#c0392b", s=160, zorder=7, label="Type II VS collapsed: c_g = c_h = 0")
    ax.annotate(
        "VS n=2, J=4 ghost:\nc_(2,4)(sig2^2 H3) = 1/525\nvs VS 0 => c_h = c_g = 0",
        xy=(0.0, 0.0),
        xytext=(0.1, -9.2),
        arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.2},
        fontsize=7.9,
        color="#922b21",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#fdedec", "edgecolor": "#c0392b"},
    )
    ax.axhline(0.0, color="#7f8c8d", lw=0.8, ls="--")
    ax.axvline(0.0, color="#7f8c8d", lw=0.8, ls="--")
    ax.set_xlabel("Win2 single-minus coupling c_g  [(stu)^2 S24]")
    ax.set_ylabel("Win1 all-plus coupling c_h  [sig2^2 H3^(2)]")
    ax.set_title("A. Coupled 2x2 SDP: Heterotic Ellipse vs VS Collapse")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-15.5, 21.5)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper center", ncol=1, fontsize=7.6, frameon=True, framealpha=0.94)

    # Panel B: Bent Regge (alpha in [0.85, 1.10]) Sharp Unitarity & Crossing Pinning at alpha=1.00
    ax = fig.add_subplot(gs[0, 1])
    bent = pb["family2_bent_regge_alpha"]
    alphas = [r["alpha"] for r in bent]
    min_d22 = [r["min_c_D4_d22"] for r in bent]
    cross_d = [r["gate3_disp_and_crossing"]["crossing_defect_st_vs_ts"] for r in bent]

    ax.axhline(0.0, color="#7f8c8d", lw=1.0, ls="--")
    ax.plot(alphas, min_d22, "o-", color="#1b4f72", lw=2.0, ms=6.0, label="min D4_d22 partial wave (n<=20)")
    for xi, yi in zip(alphas, min_d22):
        if yi < 0:
            ax.scatter([xi], [yi], color="#c0392b", s=70, zorder=6)
    ax.set_xlabel("Regge trajectory exponent α  (m_n² = n^α)")
    ax.set_ylabel("min c_{n,J} in D4_d22 (< 0 is ghost)", color="#1b4f72")
    ax.tick_params(axis="y", labelcolor="#1b4f72")
    ax.set_ylim(-0.0017, 0.00095)
    ax.set_title("B. Bent Regge Cliff: Linear α = 1.00 Uniquely Pinned")
    ax.grid(True, alpha=0.25)

    ax2 = ax.twinx()
    ax2.semilogy(alphas, cross_d, "s--", color="#a93226", lw=1.9, ms=5.8, label="4-pt crossing defect |F(s,t)-F(t,s)|/|F|")
    ax2.set_ylabel("4-pt crossing defect (log scale)", color="#a93226")
    ax2.tick_params(axis="y", labelcolor="#a93226")
    ax2.set_ylim(2e-8, 3e-2)
    ax2.annotate(
        "α = 1.00 (VS):\n9.07e-08",
        xy=(1.00, cross_d[3]),
        xytext=(0.915, 2.2e-6),
        ha="center",
        arrowprops={"arrowstyle": "->", "color": "#117864", "lw": 1.3},
        fontsize=8.0,
        color="#117864",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "#eafaf1", "edgecolor": "#117864"},
    )
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    # Panel C: 4-Gate Scorecard Matrix
    ax = fig.add_subplot(gs[0, 2])
    sc = pb["four_gate_scorecard"]
    cand_names = [
        "Type II VS (Ctrl)",
        "Het KLT (Ctrl)",
        "VS + Multi-Fam",
        "Het + Multi-Fam",
        "Win1: VS + H3",
        "Win2: Het + S24",
        "Bent α=0.85,0.9",
        "Bent α=1.05,1.1",
        "FW-B (VS / H3)",
        "Shifted / CHR",
    ]
    mat = np.array(
        [
            [
                int(r["gate1_4pt_unitarity"]),
                int(r["gate2_attack1_island"]),
                int(r["gate3_cemz_causality"]),
                int(r["gate4_5pt_consistency"]),
            ]
            for r in sc
        ],
        dtype=float,
    )
    cmap = matplotlib.colors.ListedColormap(["#f5b7b1", "#abebc6"])
    ax.imshow(mat, cmap=cmap, aspect="auto", vmin=0.0, vmax=1.0)
    n_rows, n_cols = mat.shape
    for i in range(n_rows):
        for j in range(n_cols):
            passed = mat[i, j] > 0.5
            txt = "PASS" if passed else "FAIL"
            col = "#145a32" if passed else "#78281f"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.2, fontweight="bold", color=col)
    for xline in np.arange(-0.5, n_cols, 1.0):
        ax.axvline(xline, color="white", lw=1.8)
    for yline in np.arange(-0.5, n_rows, 1.0):
        ax.axhline(yline, color="white", lw=1.8)
    ax.axhline(1.5, color="#1c2833", lw=2.2)
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels(["Gate 1\nUnitarity", "Gate 2\nAttack 1", "Gate 3\nCEMZ/Cross", "Gate 4\n5-Pt Cons."], fontsize=8.2)
    ax.set_yticks(np.arange(n_rows))
    ax.set_yticklabels(cand_names, fontsize=8.3)
    ax.set_title("C. 4-Gate Non-String Scorecard")

    _save_both(fig, "fig2_double_pole_unitarity_and_nonstring_search")


def main() -> None:
    d1 = json.loads((REPO_DIR / "prong1_nonmhv_5pt_results.json").read_text(encoding="utf-8"))
    d2 = json.loads((REPO_DIR / "prong2_nonstring_search_results.json").read_text(encoding="utf-8"))
    make_fig1(d1)
    make_fig2(d2)
    print("Generated Wall 1 figures cleanly in repo and scratch.")


if __name__ == "__main__":
    main()
