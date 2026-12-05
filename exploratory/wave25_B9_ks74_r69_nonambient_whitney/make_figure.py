"""Generate 300-dpi Arial-only 4-panel overview figure for Wave 25 Lane B9."""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np


HERE = Path(__file__).resolve().parent


def build_figure() -> dict[str, str]:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
        }
    )

    w1 = json.loads((HERE / "results/w1_whitney_cox_ring.json").read_text(encoding="utf-8"))
    w2 = json.loads((HERE / "results/w2_nikulin_k3_gluing.json").read_text(encoding="utf-8"))
    w3 = json.loads((HERE / "results/w3_gauge_instanton_tadpole.json").read_text(encoding="utf-8"))
    w4 = json.loads((HERE / "results/w4_cross_geometry_controls.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=300)
    fig.patch.set_facecolor("white")

    # -------------------------------------------------------------------------
    # Panel A: Cox-Ring Global Section Growth & Degree-2 Newton Polygon Dichotomy
    # -------------------------------------------------------------------------
    ax = axes[0, 0]
    degs = np.array([1, 2, 4, 6, 8])
    h0_r69 = np.array([w1["r69_d96_h0_counts"][str(k)] for k in degs])
    h0_r11 = np.array(
        [
            w4["controls"]["KS_74_4_04_CASE1_R11_782c8242"]["h0_counts"][str(k)]
            for k in degs
        ]
    )
    h0_r11_ev = np.array(
        [
            w4["controls"]["KS_74_4_04_CASE1_R11_782c8242"]["rel_even_counts"][str(k)]
            for k in degs
        ]
    )
    h0_r69_ev = np.array(
        [w1["cox_ring_r69"]["by_degree"][str(k)]["rel_even_count"] for k in degs]
    )

    ax.plot(
        degs,
        h0_r11,
        "o-",
        color="#C44E52",
        lw=2.2,
        ms=6.5,
        label="R11/R13 D99 total: (k/2+1)^2 (non-K3, K_min != 0)",
    )
    ax.plot(
        degs,
        h0_r11_ev,
        "s--",
        color="#DD8452",
        lw=1.8,
        ms=5.5,
        label="R11/R13 D99 sigma-even (3-gen: u^2, v^2, w)",
    )
    ax.plot(
        degs,
        h0_r69,
        "D-",
        color="#2B5C8F",
        lw=2.3,
        ms=6.5,
        label="R69 D96 & KS_106 D140 total: k+1 (K3 / blown-up K3)",
    )
    ax.plot(
        degs,
        h0_r69_ev,
        "^:",
        color="#4C9A7F",
        lw=1.8,
        ms=5.8,
        label="R69 D96 & KS_106 D140 sigma-even (binary -> factorizes)",
    )
    for x, y1, y2 in zip(degs, h0_r11, h0_r69):
        ax.annotate(
            f"{int(y1)}",
            (x, y1),
            textcoords="offset points",
            xytext=(0, 6),
            ha="center",
            fontsize=8.5,
            fontweight="bold",
            color="#9B2C2C",
        )
        dx2, dy2 = (10, -3) if x <= 2 else (0, -13)
        ax.annotate(
            f"{int(y2)}",
            (x, y2),
            textcoords="offset points",
            xytext=(dx2, dy2),
            ha="center",
            fontsize=8.5,
            fontweight="bold",
            color="#1E4268",
        )

    ax.set_title(
        "A. Exact Cox-Ring Sections H^0(X, k D_O7): Forced Factorization Dichotomy",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel("Linear-System Multiple k (Whitney Brane at k = 8)", fontsize=9.5)
    ax.set_ylabel("Exact Dimension dim H^0(X, O_X(k D_O7))", fontsize=9.5)
    ax.set_xticks(degs)
    ax.set_ylim(-1.0, 29.0)
    ax.grid(True, alpha=0.25, ls="--")
    ax.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    # -------------------------------------------------------------------------
    # Panel B: 80-Element Nikulin Discriminant Form q(a0, a1) mod 2 on R69 L_min
    # -------------------------------------------------------------------------
    ax = axes[0, 1]
    q_tab = w2["gluing_and_witnesses"]["q_table_2x40_mod2"]
    q_grid = np.array([[float(Fraction(q_tab[r][c])) for c in range(40)] for r in range(2)])
    im = ax.imshow(
        q_grid,
        aspect="auto",
        cmap="viridis",
        vmin=0.0,
        vmax=2.0,
        interpolation="nearest",
    )
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("q_{L_min}(a0, a1) mod 2", fontsize=8.5)
    cbar.ax.tick_params(labelsize=8)

    # Highlight the ONLY TWO isotropic elements: (0, 0) and (0, 20) = [(1/2) F_I10]
    for col, lbl, dx, dy in [
        (0, "(0,0)\ntrivial", 4.5, 0.52),
        (20, "(0,20) = [(1/2) F_I10]\nUNIQUE nontrivial iso", 0.0, 0.52),
    ]:
        rect = patches.Rectangle(
            (col - 0.5, -0.5),
            1.0,
            1.0,
            linewidth=2.2,
            edgecolor="#FF3B30",
            facecolor="none",
            zorder=5,
        )
        ax.add_patch(rect)
        ax.annotate(
            lbl,
            xy=(col, 0.0),
            xytext=(col + dx, dy),
            ha="center",
            va="top",
            fontsize=8.2,
            fontweight="bold",
            color="white",
            bbox=dict(boxstyle="round,pad=0.25", fc="#B22222", ec="white", lw=0.9, alpha=0.93),
            arrowprops=dict(arrowstyle="->", color="white", lw=1.2),
        )

    ax.set_yticks([0, 1])
    ax.set_yticklabels(["a0 = 0", "a0 = 1"], fontsize=9)
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30, 35, 39])
    ax.set_xlabel("Cyclic Generator Coordinate a1 in Z/40 (A_{L_min} = Z/2 x Z/40)", fontsize=9.2)
    ax.set_title(
        "B. R69 D96 Discriminant Form (80 Elements): Automatic Primitivity Proved",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    ax.text(
        0.5,
        -0.21,
        "L_min -> Lambda_K3 automatically primitive => L_perp = <+8> + <+10> + E8(-1); 4 orthogonal F_a (Gram = -2 I_4)",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=7.9,
        color="#222222",
        style="italic",
    )

    # -------------------------------------------------------------------------
    # Panel C: KS_74_4_28 R69 w[2] Case I D3-Tadpole Ledger (Quotient Units)
    # -------------------------------------------------------------------------
    ax = axes[1, 0]
    labels = [
        "L_all\n(bulk O7/O3)",
        "Case I L_net\n(SU(7)xSO(3))",
        "w[2] Q_PFV\n(g_s=0.11945)",
        "D96 Non-Amb.\n4 Pairs Flux",
        "w[2] Net\nHeadroom",
        "#2x2 Control\n(Q=38 + 4)",
    ]
    vals = [40.0, 36.5, 19.0, 4.0, 13.5, -5.5]
    colors = ["#6E7F91", "#2B5C8F", "#3B8EA5", "#E07A5F", "#2A9D8F", "#C44E52"]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, vals, color=colors, width=0.62, edgecolor="#222222", linewidth=0.8)
    ax.axhline(0.0, color="#222222", linewidth=1.0)
    ax.axhline(36.5, color="#2B5C8F", linewidth=1.1, ls="--", alpha=0.7)
    ax.text(5.32, 37.3, "Case I cap 73/2 = 36.5", ha="right", fontsize=8.0, color="#1E4268", fontweight="bold")

    exact_tags = ["40", "73/2\n(36.5)", "19", "4\n(8 cover)", "+27/2\n(+13.5)", "-11/2\n(-5.5)"]
    for bar, v, tag in zip(bars, vals, exact_tags):
        y_txt = v + 0.9 if v >= 0 else v - 0.9
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            y_txt,
            tag,
            ha="center",
            va="bottom" if v >= 0 else "top",
            fontsize=8.2,
            fontweight="bold",
            color="#111111",
        )

    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8.1)
    ax.set_ylim(-14.5, 46.5)
    ax.set_ylabel("D3-Brane Charge (Orientifold Quotient Units)", fontsize=9.5)
    ax.set_title(
        "C. KS_74_4_28 w[2] Case I Tadpole Budget: 73/73 Rank Cleared (+13.5 Spare)",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    ax.grid(True, axis="y", alpha=0.25, ls="--")

    # -------------------------------------------------------------------------
    # Panel D: Cross-Geometry Link 3 Dichotomy Summary Table (Visual Matrix)
    # -------------------------------------------------------------------------
    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title(
        "D. Link 3 Non-Rigid O7 Escape Comparison Across Pinned Geometries",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )

    col_labels = ["Property / Gate", "KS_74_4_28 R69\n(D_96, PRIMARY)", "KS_74_4_04 R11/13\n(D_99, Control)", "KS_106_4_17 R19/30\n(D_140, Control)"]
    rows = [
        ["Surface Topology", "Blown-up K3 (4 m1)\nD^3=-4, chi=28", "Non-K3 (K_min != 0)\nD^3=-4, chi=28", "Smooth K3 fiber\nD^3=0, chi=24"],
        ["dim H^0(X, 8 D_O7)", "9 (5 even, binary)\nFORCED FACTORIZED", "25 (15 even, 3-gen)\nNon-factorized", "9 (5 even, binary)\nFORCED FACTORIZED"],
        ["Whitney dQ_D3", "0 (forbidden)", "Base curves / D^3=-4", "0 (parallel fibers)"],
        ["Delta=0 Bulk Rank", "69/73 (4 E3 deficit)", "70/73 (3 E3 deficit)", "105/105 (19 hit K3)"],
        ["Delta!=0 Recovery", "73/73 FULL RANK\n(0 E_82 obstruction)", "E_82 Wu obstructed\non 3/3 shifts", "Not needed (Delta=0\nfull rank)"],
        ["Non-Amb. NL Flux", "PROVED (L_perp, -2I_4)\nQ_flux=4, +13.5 spare", "Obstructed by E_82", "19 K3-E3 Pfaffian\ncheck OPEN"],
        ["Kahler Spread m*", "107/39 (2.74x)\n12.3x tighter vs R11", "101/3 (33.67x)", "23/6 (3.83x)"],
    ]

    tbl = ax.table(
        cellText=rows,
        colLabels=col_labels,
        cellLoc="center",
        loc="center",
        bbox=[0.0, 0.02, 1.0, 0.94],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.9)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CCCCCC")
        cell.set_linewidth(0.7)
        if r == 0:
            cell.set_facecolor("#1E4268")
            cell.set_text_props(color="white", fontweight="bold")
        else:
            if c == 0:
                cell.set_facecolor("#F2F5F8")
                cell.set_text_props(fontweight="bold", color="#222222")
            elif c == 1:
                cell.set_facecolor("#EAF6F2" if r in (5, 6, 7) else "#FBF6EC")
            elif c == 2:
                cell.set_facecolor("#FBEAEA" if r in (5, 6, 7) else "#F9F9F9")
            else:
                cell.set_facecolor("#EEF4FA")

    fig.suptitle(
        "Wave 25 Lane B9: KS_74_4_28 R69 w[2] — Whitney Forced Factorization & Constructive Non-Ambient K3 Flux Escape",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.06, right=0.97, top=0.91, bottom=0.08, wspace=0.24, hspace=0.42)

    fig_dir = HERE / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    png_path = fig_dir / "b9_r69_nonambient_whitney_overview.png"
    pdf_path = fig_dir / "b9_r69_nonambient_whitney_overview.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return {"png": str(png_path), "pdf": str(pdf_path)}


if __name__ == "__main__":
    paths = build_figure()
    print("FIGURES WRITTEN:", paths)
