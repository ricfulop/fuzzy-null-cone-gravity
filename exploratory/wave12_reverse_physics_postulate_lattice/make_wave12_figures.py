#!/usr/bin/env python3
"""
Generate publication-grade Arial-only figures for Wave 12 Reverse-Physics Lattice.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS_JSON = HERE / "wave12_lattice_results.json"
FIG_DIR = HERE / "figures"

# Strict Arial-only + Type 42 PDF font embedding
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
})

# Okabe-Ito colorblind-safe palette
PAL = {
    "blue": "#0072B2",
    "orange": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "amber": "#E69F00",
    "slate": "#4B5563",
    "light_gray": "#F3F4F6",
    "border_gray": "#D1D5DB",
}


def save_all_formats(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        out = FIG_DIR / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(out, **kwargs)
    plt.close(fig)


def draw_node(ax, x, y, w, h, title, subtitle, facecolor, edgecolor, lw=1.3):
    box = FancyBboxPatch(
        (x - w / 2.0, y - h / 2.0),
        w,
        h,
        boxstyle="round,pad=0.015,rounding_size=0.025",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=3,
    )
    ax.add_patch(box)
    ax.text(
        x, y + h * 0.16, title,
        ha="center", va="center", fontsize=8.5, fontweight="bold",
        color="#111827", family="Arial", zorder=4,
    )
    ax.text(
        x, y - h * 0.22, subtitle,
        ha="center", va="center", fontsize=7.0,
        color="#374151", family="Arial", zorder=4,
    )


def make_figure1(data: dict) -> None:
    fig = plt.figure(figsize=(16.0, 7.2), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.14, 1.0], wspace=0.42)

    # Panel (a): Reverse-Physics Postulate Dependency Lattice
    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")
    ax.set_title(
        "(a) Formal Lean 4 Reverse-Physics Postulate Lattice over [B]4DQG",
        fontsize=10.5, fontweight="bold", loc="left", pad=10, family="Arial",
    )

    # Shaded equivalence band for 1D UV ring
    eq_band = FancyBboxPatch(
        (0.03, 0.34), 0.94, 0.23,
        boxstyle="round,pad=0.01,rounding_size=0.03",
        facecolor="#EFF6FF", edgecolor=PAL["blue"], linewidth=1.1, linestyle="--", zorder=1,
    )
    ax.add_patch(eq_band)
    ax.text(
        0.50, 0.545,
        "Exact Bijection / 1D Equivalence Class (<->): P2 <-> P4 <-> M_s <-> (g_s / v_6) on 4-way closure",
        ha="center", va="center", fontsize=7.6, fontweight="bold", color=PAL["blue"], family="Arial", zorder=2,
    )

    # Top row: Base & Derived Eliminations
    draw_node(ax, 0.23, 0.87, 0.38, 0.11,
              "Base [B]4DQG + [B]FINENT",
              "GR + BY + U_q + Type II_1 ([B]COBS/[B]WDQ)",
              "#ECFDF5", PAL["green"], lw=1.6)
    draw_node(ax, 0.74, 0.87, 0.42, 0.11,
              "P1 Eliminated & QSTO:V DEB Proven",
              "2*j_max = k_BY derived; 0 <= S <= A_*/(4G hbar)",
              "#D1FAE5", PAL["green"], lw=1.4)

    # Upper-middle: P3 equivalence & alpha_CS
    draw_node(ax, 0.23, 0.67, 0.36, 0.10,
              "P3 <-> Extensive Tiling",
              "Omega_c(R_*) invariant <-> gamma_eff ~ R_*^2",
              "#EFF6FF", PAL["blue"], lw=1.2)
    draw_node(ax, 0.74, 0.67, 0.42, 0.10,
              "alpha_CS / g_0 <-> Myers Stiffness",
              "0 < gamma_eta1 <-> alpha_CS != 0 (needs 10D parity)",
              "#FFF7ED", PAL["orange"], lw=1.2)

    # Equivalence ring nodes (y = 0.44)
    draw_node(ax, 0.13, 0.44, 0.175, 0.105,
              "P2 (k_BY)",
              "HP corner gap",
              "#DBEAFE", PAL["blue"])
    draw_node(ax, 0.37, 0.44, 0.175, 0.105,
              "P4 (M_gap)",
              "Regge gap = 2 M_s",
              "#DBEAFE", PAL["blue"])
    draw_node(ax, 0.61, 0.44, 0.175, 0.105,
              "M_s Scale",
              "1.87-3.09e17 GeV",
              "#DBEAFE", PAL["blue"])
    draw_node(ax, 0.85, 0.44, 0.175, 0.105,
              "g_s / v_6",
              "1D scaling orbit",
              "#DBEAFE", PAL["blue"])

    # Bottom row: Strictly Independent Countermodels & Single Lock
    draw_node(ax, 0.13, 0.19, 0.19, 0.125,
              "gamma_BI (Indep)",
              "Torsion-free GR allows\ngamma=1 vs 2",
              "#FEF3C7", PAL["amber"], lw=1.3)
    draw_node(ax, 0.37, 0.19, 0.19, 0.125,
              "k_cl (Indep)",
              "Gamma clock width\nk_cl=16 vs 32",
              "#FEF3C7", PAL["amber"], lw=1.3)
    draw_node(ax, 0.61, 0.19, 0.19, 0.125,
              "Moduli (Indep)",
              "Breaks 1D orbit\n(IIA orientifold)",
              "#FEF3C7", PAL["amber"], lw=1.3)
    draw_node(ax, 0.85, 0.19, 0.195, 0.125,
              "k_dS (Single Lock)",
              "k_dS <-> Lambda <-> N^2\n1 microstate lock E_IR",
              "#FCE7F3", PAL["purple"], lw=1.5)

    # Directed arrows cleanly terminating at box borders (zero text overlap)
    arrow_kw = dict(arrowstyle="-|>", color="#4B5563", lw=1.2, mutation_scale=11)
    bi_arrow = dict(arrowstyle="<->", color=PAL["blue"], lw=1.4, mutation_scale=11)
    ax.annotate("", xy=(0.515, 0.87), xytext=(0.435, 0.87), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.515, 0.67), xytext=(0.425, 0.67), arrowprops=bi_arrow)
    ax.annotate("", xy=(0.268, 0.44), xytext=(0.232, 0.44), arrowprops=bi_arrow)
    ax.annotate("", xy=(0.508, 0.44), xytext=(0.472, 0.44), arrowprops=bi_arrow)
    ax.annotate("", xy=(0.748, 0.44), xytext=(0.712, 0.44), arrowprops=bi_arrow)
    ax.annotate("", xy=(0.13, 0.372), xytext=(0.13, 0.268),
                arrowprops=dict(arrowstyle="-|>", color=PAL["amber"], lw=1.2, ls="--", mutation_scale=10))
    ax.annotate("", xy=(0.61, 0.372), xytext=(0.61, 0.268),
                arrowprops=dict(arrowstyle="-|>", color=PAL["amber"], lw=1.2, ls="--", mutation_scale=10))
    ax.annotate("", xy=(0.85, 0.112), xytext=(0.13, 0.112),
                arrowprops=dict(arrowstyle="-|>", color=PAL["purple"], lw=1.2, ls=":",
                                connectionstyle="arc3,rad=0.11", mutation_scale=10))
    ax.text(0.49, 0.065, "gamma_BI + single holographic lock E_IR fix k_dS (~1.191e123)",
            ha="center", va="center", fontsize=7.0, fontweight="bold",
            color=PAL["purple"], family="Arial",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none"))

    # Legend for Panel (a)
    legend_handles = [
        Patch(facecolor="#D1FAE5", edgecolor=PAL["green"], label="Derived from Base"),
        Patch(facecolor="#DBEAFE", edgecolor=PAL["blue"], label="Equivalent (<->)"),
        Patch(facecolor="#FEF3C7", edgecolor=PAL["amber"], label="Strictly Independent Countermodel"),
        Patch(facecolor="#FCE7F3", edgecolor=PAL["purple"], label="Minimal Single Lock / 4-Wall Escape"),
    ]
    ax.legend(
        handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.055),
        ncol=2, frameon=True, fontsize=7.6, framealpha=0.95,
    )

    # Panel (b): Postulate vs Regulator Separation Matrix
    ax2 = fig.add_subplot(gs[0, 1])
    nodes = data["postulate_lattice"]["nodes"]
    row_labels = [
        "P1 (a_min, j_max)",
        "P3 (N_punc ~ R_*^2)",
        "P2 (k_BY corner gap)",
        "P4 (M_gap = 2 M_s)",
        "M_s (string scale)",
        "g_s / v_6 (moduli)",
        "gamma_BI (Immirzi)",
        "k_dS / Lambda_obs",
        "alpha_CS / g_0 (Myers)",
        "k_cl (Type II_1 Gamma)",
        "QSTO:V + DEB (Type II_1)",
    ]
    regulators = [
        "Paper I\nFSG",
        "Paper I\nredTT_HMC",
        "Paper II\nPV6",
        "Paper II\nBY+Uq+II_1",
        "Paper IV\nS-matrix",
        "D=10 IKKT /\nIIA Orient.",
    ]

    # Status codes: 0=Outside/Falsified, 1=Derived/Shielded, 2=Equivalent(<->), 3=Independent, 4=Single Lock/Escape
    mat = np.array([
        [0, 0, 0, 1, 0, 0],  # P1 derived in BY+Uq+II_1
        [0, 0, 0, 2, 0, 2],  # P3 <-> extensive tiling / Myers
        [0, 0, 0, 2, 2, 2],  # P2 <-> P4
        [0, 0, 0, 2, 2, 2],  # P4 <-> P2, M_s
        [0, 0, 0, 2, 2, 2],  # M_s <-> g_s/v_6
        [0, 0, 0, 0, 0, 3],  # g_s/v_6 independent without orientifold
        [0, 0, 0, 3, 0, 0],  # gamma_BI independent of torsion-free GR
        [0, 0, 0, 4, 0, 0],  # k_dS single dynamical lock
        [0, 0, 0, 2, 0, 4],  # alpha_CS <-> Myers, needs 4-wall escape in IKKT
        [0, 0, 0, 3, 0, 0],  # k_cl independent clock shape
        [0, 0, 0, 1, 0, 0],  # QSTO:V + Type II_1 DEB proven in BY+Uq+II_1
    ], dtype=int)

    code_colors = {
        0: "#F3F4F6",  # Not encoded / separated
        1: "#A7F3D0",  # Derived
        2: "#BFDBFE",  # Equivalent <->
        3: "#FDE68A",  # Independent countermodel
        4: "#FBCFE8",  # Minimal lock / 4-wall escape
    }
    code_text = {
        0: "Sep / N/A",
        1: "Derived",
        2: "Equiv (<->)",
        3: "Indep",
        4: "1-Lock",
    }

    ax2.set_xlim(-0.5, len(regulators) - 0.5)
    ax2.set_ylim(len(row_labels) - 0.5, -0.5)
    for r in range(len(row_labels)):
        for c in range(len(regulators)):
            val = int(mat[r, c])
            rect = plt.Rectangle(
                (c - 0.48, r - 0.46), 0.96, 0.92,
                facecolor=code_colors[val], edgecolor="#9CA3AF", linewidth=0.6,
            )
            ax2.add_patch(rect)
            ax2.text(
                c, r, code_text[val],
                ha="center", va="center", fontsize=7.2,
                fontweight="bold" if val != 0 else "normal",
                color="#111827" if val != 0 else "#6B7280",
                family="Arial",
            )

    ax2.set_xticks(range(len(regulators)))
    ax2.set_xticklabels(regulators, fontsize=7.6, family="Arial")
    ax2.xaxis.tick_top()
    ax2.set_yticks(range(len(row_labels)))
    ax2.set_yticklabels(row_labels, fontsize=7.8, family="Arial")
    ax2.tick_params(length=0)
    for spine in ax2.spines.values():
        spine.set_visible(False)
    ax2.set_title(
        "(b) Regulator-Tagged Classification Matrix (Distinct Nonlinear Regulators)",
        fontsize=10.5, fontweight="bold", loc="left", pad=28, family="Arial",
    )

    _ = nodes
    save_all_formats(fig, "fig1_reverse_physics_postulate_lattice")


def make_figure2(data: dict) -> None:
    mc = data["mathematical_checks"]
    deb = mc["double_entropic_bound_vs_volume_law"]
    qv = mc["qsto_v_typeII1_witness"]
    nc = mc["negative_controls"]

    fig = plt.figure(figsize=(15.2, 4.9), dpi=300)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.0], wspace=0.30)

    # Panel (a): Double Entropic Bound vs Aidala Volume Law
    ax1 = fig.add_subplot(gs[0, 0])
    radii = np.array(deb["radii_lP"])
    s_holo = np.array(deb["s_holo"])
    s_vol = np.array(deb["s_vol_bit"])

    ax1.loglog(radii, s_vol, color=PAL["orange"], lw=2.1, ls="--",
               label="Aidala volume-law #DOFs ~ (R/l_P)^3")
    ax1.loglog(radii, s_holo, color=PAL["blue"], lw=2.3,
               label="Paper II Double Entropic Bound S <= A_*/(4G hbar)")
    ax1.fill_between(radii, 1.0, s_holo, color=PAL["blue"], alpha=0.10)

    rcross = deb["R_cross_holo_lP_bit"]
    ax1.axvline(rcross, color=PAL["green"], lw=1.2, ls=":")
    ax1.scatter([rcross], [math.pi * rcross**2], color=PAL["green"], s=45, zorder=5)
    ax1.annotate(
        f"R_cross = {rcross:.3f} l_P\n(All macro spheres violate vol law)",
        xy=(rcross, math.pi * rcross**2),
        xytext=(3e16, 1e10),
        arrowprops=dict(arrowstyle="->", color=PAL["green"], lw=1.1),
        fontsize=7.6, color="#065F46", fontweight="bold", family="Arial",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec=PAL["green"], lw=0.7),
    )
    ax1.annotate(
        f"dS horizon gap:\n+{deb['log10_vol_over_holo_at_dS']:.1f} dec (vol vs holo)\n+241.4 dec (S^4_n vs k_dS)",
        xy=(radii[-1], s_holo[-1]),
        xytext=(1e20, 1e142),
        arrowprops=dict(arrowstyle="->", color=PAL["orange"], lw=1.1),
        fontsize=7.6, color="#9A3412", family="Arial",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF7ED", ec=PAL["orange"], lw=0.8),
    )

    ax1.set_xlim(1.0, 3e62)
    ax1.set_ylim(1.0, 1e190)
    ax1.set_xlabel("Causal-diamond / horizon radius R / l_P", fontsize=8.8, family="Arial")
    ax1.set_ylabel("Entropy / state bound S (nats)", fontsize=8.8, family="Arial")
    ax1.set_title("(a) Double Entropic Bound vs Volume Law", fontsize=10.0, fontweight="bold", loc="left", family="Arial")
    ax1.grid(True, which="major", alpha=0.25)
    ax1.legend(loc="upper left", fontsize=7.4, frameon=True)

    # Panel (b): QSTO:V + Type II_1 [B]FINENT vs QSTO:H Divergence
    ax2 = fig.add_subplot(gs[0, 1])
    taus = np.array(qv["tau_densities"])
    s_ii1 = np.array(qv["S_II1_values"])
    ax2.plot(taus, s_ii1, "o-", color=PAL["blue"], lw=2.0, ms=3.8,
             label="Type II_1 tracial entropy S_II1 = ln(t) <= 0")
    ax2.axhline(0.0, color=PAL["green"], lw=1.3, ls="--",
                label="[B]FINENT ceiling (S_II1 <= 0, no pure rank-1)")
    ax2.fill_between(taus, s_ii1, 0.0, color=PAL["blue"], alpha=0.10)

    # Show 4x4 boost defect inset text cleanly
    ax2.text(
        0.52, -2.55,
        f"4x4 [B]WDQ Boost Defect ||Delta_K V||:\n"
        f"  QSTO:V + headroom = {qv['defect_qsto_v_clean']:.1e}\n"
        f"  Missing headroom tamper = {qv['defect_no_headroom_tamper']:.3f}\n"
        f"Paper II M=4->16 radiation check:\n"
        f"  Bare S_QSTO:H = 4.09 -> 15.53 (3.79x)\n"
        f"  Dressed Delta S_II1 = -0.08854 (bounded)",
        fontsize=7.3, family="Arial", color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", fc="#F9FAFB", ec="#9CA3AF", lw=0.8),
    )
    ax2.set_xlabel("Type II_1 subprojection trace tau(P_t) = t", fontsize=8.8, family="Arial")
    ax2.set_ylabel("Type II_1 tracial entropy S_II1 (nats)", fontsize=8.8, family="Arial")
    ax2.set_title("(b) Type II_1 [B]FINENT & QSTO:V Headroom", fontsize=10.0, fontweight="bold", loc="left", family="Arial")
    ax2.set_xlim(0.02, 1.03)
    ax2.set_ylim(-3.25, 0.35)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True)

    # Panel (c): Four Explicit Independence Countermodels & Negative Controls
    ax3 = fig.add_subplot(gs[0, 2])
    labels = [
        "gamma=1 vs 2\nE_max diff",
        "Static IKKT\nalpha_CS forced",
        "FLRW 100x sweep\nk_IR shift factor",
        "Non-ext. P3\nOmega^2 ratio",
    ]
    # Plot explicit observed divergence/zero metrics cleanly
    x_pos = np.arange(len(labels))
    vals = [
        nc[0]["E_max_rel_diff"],
        nc[1]["alpha_CS_forced"],
        nc[2]["k_IR_ratio_10x"],
        nc[3]["omega_sq_ratio"],
    ]
    colors = [PAL["amber"], PAL["orange"], PAL["purple"], PAL["blue"]]
    bars = ax3.bar(x_pos, vals, color=colors, width=0.56, edgecolor="#1F2937", linewidth=0.8)
    ax3.set_yscale("symlog", linthresh=0.1)
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels(labels, fontsize=7.6, family="Arial")
    ax3.set_ylabel("Measured countermodel witness value", fontsize=8.8, family="Arial")
    ax3.set_title("(c) Audited Independence Countermodels", fontsize=10.0, fontweight="bold", loc="left", family="Arial")
    ax3.set_ylim(-0.02, 450.0)
    ax3.grid(True, axis="y", alpha=0.25)

    annots = ["0.0 (indep)", "0.0 (4 walls)", "100.0x shift", "4.0x drift"]
    for bar, txt in zip(bars, annots):
        h = bar.get_height()
        ax3.text(
            bar.get_x() + bar.get_width() / 2.0,
            max(h, 0.02) * 1.25 + 0.02,
            txt,
            ha="center", va="bottom", fontsize=7.5, fontweight="bold", family="Arial", color="#111827",
        )

    save_all_formats(fig, "fig2_double_entropic_bound_and_dependency_matrix")


def main() -> int:
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    make_figure1(data)
    make_figure2(data)
    print("[wave12-figures] Saved fig1 and fig2 in PDF/PNG/SVG under", FIG_DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
