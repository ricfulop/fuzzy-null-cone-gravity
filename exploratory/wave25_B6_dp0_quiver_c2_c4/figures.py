"""Generate 3-panel 300-dpi Arial-only summary figure for Wave 25 B6 dP0/dP1/F0 Quiver C2+C4 Gate."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b6_common import HERE, load_strict_json, sha256_file

FIG_DIR = HERE / "figures"
PNG_PATH = FIG_DIR / "b6_dp0_quiver_c2_c4_summary.png"
PDF_PATH = FIG_DIR / "b6_dp0_quiver_c2_c4_summary.pdf"


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#1A1A1A",
            "font.size": 9.3,
            "axes.titlesize": 10.3,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.3,
        }
    )


def build_figure() -> dict[str, Any]:
    _configure_arial()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    q1 = load_strict_json(HERE / "q1_involution_classification.json")
    q2 = load_strict_json(HERE / "q2_dp0_quivers.json")
    q4 = load_strict_json(HERE / "q4_freed_witten_torsion.json")

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
    fig.subplots_adjust(left=0.055, right=0.975, top=0.83, bottom=0.145, wspace=0.38)

    # ------------------------------------------------------------------
    # PANEL A: Exact Case I vs Case II Census on All 9 B1-PASS Survivors
    # ------------------------------------------------------------------
    ax = axes[0]
    cats = ["G3 Orientifolds\n(9 B1-PASS)", "Case II\n(s_is_o7=False,\n1 O7 + 1 O3)", "Case I\n(s_is_o7=True,\nisolated O3)", "Pure-D3 Case II\nAnom.-Free\n(N,N0 <= 24)"]
    vals = [
        q1["summary"]["total_g3_passing_orientifolds"],
        q1["summary"]["case_ii_s_is_o7_false_o7_hitting_S_count"],
        q1["summary"]["case_i_s_is_o7_true_count"],
        q2["case_ii_s_is_o7_false"]["pure_d3_solutions_in_N_N0_0_to_24"]["SO_projection_3_N_minus_N0_plus_4"],
    ]
    colors = ["#56B4E9", "#0072B2", "#D55E00", "#B22222"]
    x = np.arange(len(cats))
    bars = ax.bar(x, vals, width=0.58, color=colors, edgecolor="#222222", linewidth=0.7)
    for idx, (bar, v) in enumerate(zip(bars, vals)):
        lbl = f"{v}" if v > 0 else "0"
        col = "#1A1A1A" if v > 0 else "#B22222"
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 0.35, lbl, ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=col)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.1)
    ax.set_ylim(0, 14.2)
    ax.set_ylabel("Count")
    ax.set_title("A. B1-PASS Local dP0 Involution Census (Q1)")
    ax.text(
        0.97,
        0.94,
        "All 9/9 survivors obey v1+v2+v3 = 3*vS\nAll 11/11 G3 orientifolds are Case II:\n(z1,z2,z3) -> (-z1, +z2, +z3)\nB2 SU(7)xSO(3) anomaly = 16 / 8 != 0",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF6F4", edgecolor="#E6A199", linewidth=0.8),
    )

    # ------------------------------------------------------------------
    # PANEL B: C2 + C4 Quiver Gate Matrix across Surfaces & Involutions
    # ------------------------------------------------------------------
    ax = axes[1]
    rows_lbl = [
        "dP0 Case II (s_is_o7=False)\nPure D3 [B1-PASS 11/11]",
        "dP0 Case II + SO(8) D7\n[KS_59 / KS_75]",
        "dP0 Case I (s_is_o7=True)\nSU(5) / SU(7)xSO(3)",
        "F0 Compact-O7 (1210.7799)\nPure D3 [Phase I/II]",
        "dP1 Compact-O7 (1210.7799)\nTheory A/B [N=5]",
        "Exchanged dP0 (h11_>=1)\n(2,3,2) LR [B5 Target]",
    ]
    cols_lbl = ["Anom.\nFree", "3 Fam.", "0 Sym.\nExotic", "Tree\nNo-RPV", "Higgs"]
    # 1 = PASS, 0 = OBSTRUCTED/FAIL, 0.5 = CONDITIONAL
    grid = np.array(
        [
            [0.0, 0.0, 0.0, 0.0, 0.0],  # dP0 Case II pure D3
            [1.0, 0.0, 0.0, 0.0, 0.5],  # dP0 Case II + SO(8)
            [1.0, 1.0, 1.0, 0.0, 0.0],  # dP0 Case I (SU5/SU7xSO3)
            [1.0, 0.0, 0.0, 0.5, 0.0],  # F0 compact O7
            [1.0, 1.0, 0.5, 0.0, 0.0],  # dP1 compact O7
            [1.0, 1.0, 1.0, 1.0, 1.0],  # Exchanged dP0 (2,3,2) LR
        ]
    )
    cell_text = [
        ["NO", "NO", "NO", "NO", "NO"],
        ["YES", "<=2 A", "1-2 S", "NO", "D7"],
        ["YES", "3", "YES", "O(1)!", "0/mix"],
        ["YES", "2k!=3", "2 S", "OPEN", "NO"],
        ["YES", "3", "Z=Sym", "O(1)!", "0"],
        ["YES", "3", "0", "B-L!", "3 H"],
    ]
    cmap = matplotlib.colors.ListedColormap(["#F4C7C3", "#FCE8B2", "#C8E6C9"])
    bounds = [-0.1, 0.25, 0.75, 1.1]
    norm = matplotlib.colors.BoundaryNorm(bounds, cmap.N)
    ax.imshow(grid, cmap=cmap, norm=norm, aspect="auto")
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            tcol = "#8B1A1A" if grid[i, j] == 0.0 else ("#1B5E20" if grid[i, j] == 1.0 else "#795548")
            ax.text(j, i, cell_text[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color=tcol)
    ax.set_xticks(np.arange(len(cols_lbl)))
    ax.set_xticklabels(cols_lbl, fontsize=8.1)
    ax.set_yticks(np.arange(len(rows_lbl)))
    ax.set_yticklabels(rows_lbl, fontsize=7.8)
    ax.set_xticks(np.arange(-0.5, len(cols_lbl), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows_lbl), 1), minor=True)
    ax.grid(which="minor", color="#FFFFFF", linewidth=1.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title("B. Route-b C2 + C4 Quiver Gate Matrix (Q2, Q3)")

    # ------------------------------------------------------------------
    # PANEL C: Champion Divisor & Freed-Witten Accounting (Q4)
    # ------------------------------------------------------------------
    ax = axes[2]
    c59 = q4["champions"]["KS_59_3_02"]
    c75 = q4["champions"]["KS_75_3_08"]
    labels = ["KS_59_3_02\n(h11=59, L=32,\nBr=Z2)", "KS_75_3_08\n(h11=75, L=40,\nBr=Z2)"]
    x2 = np.arange(len(labels))
    w = 0.25
    e3_vals = [c59["b1_reported_e3_condensers"], c75["b1_reported_e3_condensers"]]
    so8_vals = [c59["b1_reported_so8_condensers"], c75["b1_reported_so8_condensers"]]
    tot_o7 = [c59["o7_components_count"], c75["o7_components_count"]]

    b1 = ax.bar(x2 - w, e3_vals, width=w, color="#0072B2", label="E3 condensers (non-O7)")
    b2 = ax.bar(x2, so8_vals, width=w, color="#009E73", label="SO(8) condensers (O7)")
    b3 = ax.bar(x2 + w, tot_o7, width=w, color="#E69F00", label="Total disjoint O7s")
    for grp in (b1, b2, b3):
        for bar in grp:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, h + 1.0, f"{int(h)}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(x2)
    ax.set_xticklabels(labels, fontsize=8.6)
    ax.set_ylim(0, 96)
    ax.set_ylabel("Divisor Count")
    ax.set_title("C. Champion Freed-Witten & Torsion Audit (Q4)")
    ax.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=7.6)
    ax.text(
        0.025,
        0.96,
        "B* = (1/2)[R] (2611.05480v1 Thm 1):\n- All 13/17 O7s: eta* = K_D (integral)\n- P2 E3: chi=3 => [R]|P2 = H, eta* = -H\n  (E3 cap O7 = P1 zero modes OPEN)\n- Br(X)=Z2 torsion remains OPEN",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F7F9FC", edgecolor="#B0C4DE", linewidth=0.8),
    )

    fig.suptitle(
        "Wave 25 B6: Link 3 Route-b dP0/dP1/F0 C2+C4 Quiver & Freed-Witten Gate — Verdict: CONDITIONAL_ESCAPE_HATCH_OPEN",
        fontsize=11.8,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.5,
        0.90,
        "Exact Case II obstruction on 11/11 B1-PASS dP0 orientifolds (Q1-Q2), h^{1,1}_- >= 1 exchanged (2,3,2) LR escape hatch (Q3), Freed-Witten + Br=Z2 (Q4), & 22 Lean 4.36.0 thms (Q5)",
        ha="center",
        fontsize=8.6,
        color="#444444",
    )

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    return {
        "png_path": str(PNG_PATH.relative_to(HERE)),
        "pdf_path": str(PDF_PATH.relative_to(HERE)),
        "png_sha256": sha256_file(PNG_PATH),
        "pdf_sha256": sha256_file(PDF_PATH),
    }


def main() -> None:
    info = build_figure()
    print(f"Figure built: png={info['png_sha256'][:16]} pdf={info['pdf_sha256'][:16]}")


if __name__ == "__main__":
    main()
