"""Publication-grade 300-dpi Arial-only Okabe-Ito figures for Wave 39 Track W39-C.

Generates 3 PNG+PDF figure pairs directly from live Pillar 1-4 JSON outputs,
and audits every generated PDF with `pdffonts` (Arial-only) and every PNG
with Pillow (>= 300 dpi), writing results/figure_audit.json.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from PIL import Image

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIGURES_DIR = TRACK_DIR / "figures"

# Strict Okabe-Ito colorblind-safe palette
OI_GREEN = "#009E73"     # PASS
OI_SKY = "#56B4E9"       # PARTIAL
OI_ORANGE = "#E69F00"    # OPEN
OI_VERMILION = "#D55E00" # FAIL
OI_BLUE = "#0072B2"      # Primary data accent
OI_PURPLE = "#CC79A7"    # Secondary accent / Doors
OI_YELLOW = "#F0E442"    # Highlight
CHARCOAL = "#1F2933"
MUTED_GRAY = "#616E7C"
LIGHT_BG = "#F8FAFC"
GRID_GRAY = "#D9E2EC"


def _configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": CHARCOAL,
            "axes.linewidth": 0.9,
            "xtick.color": CHARCOAL,
            "ytick.color": CHARCOAL,
            "text.color": CHARCOAL,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def make_fig1_master_16x6_matrix(p1: dict[str, Any]) -> str:
    """Figure 1: Machine-Audited 16-Paradigm x 6-Gate Master ToE Obstruction Matrix."""
    stem = "fig1_master_16x6_toe_obstruction_matrix"
    paradigms = p1["paradigms"]
    gates = ["G1", "G2", "G3", "G4", "G5", "G6"]
    gate_labels = [
        "G1\n4D Spin-2\nGR",
        "G2\nLorentzian\nUnitarity",
        "G3\n48-Weyl\nChiral SM",
        "G4\nModuli / BBN\n38.6 um",
        "G5\nCC Control\nEW / QCD",
        "G6\nFLRW +109.85\ndex S_H",
    ]
    status_colors = {
        "PASS": OI_GREEN,
        "PARTIAL": OI_SKY,
        "OPEN": OI_ORANGE,
        "FAIL": OI_VERMILION,
    }
    status_text_color = {
        "PASS": "white",
        "PARTIAL": CHARCOAL,
        "OPEN": CHARCOAL,
        "FAIL": "white",
    }

    fig = plt.figure(figsize=(12.8, 9.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[5.3, 2.5], height_ratios=[16.0, 3.6], wspace=0.06, hspace=0.18)
    ax = fig.add_subplot(gs[0, 0])
    ax_right = fig.add_subplot(gs[0, 1])
    ax_bot = fig.add_subplot(gs[1, 0])
    ax_leg = fig.add_subplot(gs[1, 1])

    n_rows = len(paradigms)
    n_cols = len(gates)

    # Family separator lines
    family_breaks = []
    for i in range(1, n_rows):
        if paradigms[i]["family"] != paradigms[i - 1]["family"]:
            family_breaks.append(i)

    # Draw categorical cells
    for r, row in enumerate(paradigms):
        y = n_rows - 1 - r
        for c, gid in enumerate(gates):
            st = row["gates"][gid]
            rect = mpatches.FancyBboxPatch(
                (c + 0.05, y + 0.08),
                0.90,
                0.84,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                facecolor=status_colors[st],
                edgecolor="white",
                linewidth=1.2,
            )
            ax.add_patch(rect)
            ax.text(
                c + 0.5,
                y + 0.5,
                st,
                ha="center",
                va="center",
                fontsize=8.3,
                fontweight="bold",
                color=status_text_color[st],
            )

    for brk in family_breaks:
        y_sep = n_rows - brk
        ax.axhline(y_sep, color=CHARCOAL, linewidth=1.3, linestyle="--", alpha=0.55)

    ax.set_xlim(0, n_cols)
    ax.set_ylim(0, n_rows)
    ax.set_xticks([c + 0.5 for c in range(n_cols)])
    ax.set_xticklabels(gate_labels, fontsize=8.8, fontweight="bold")
    ax.xaxis.tick_top()
    ax.set_yticks([n_rows - 1 - r + 0.5 for r in range(n_rows)])
    ax.set_yticklabels(
        [f"{row['id']}  {row['name']}" for row in paradigms],
        fontsize=8.6,
        fontweight="bold",
    )
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # Right panel: score summary + wave provenance + escape door tag
    ax_right.set_xlim(0, 1)
    ax_right.set_ylim(0, n_rows)
    ax_right.axis("off")
    ax_right.text(0.02, n_rows + 0.45, "PASS / FAIL   |   Source Tracks & Door", fontsize=8.8, fontweight="bold", va="bottom")
    for r, row in enumerate(paradigms):
        y = n_rows - 1 - r + 0.5
        pc = row["gate_counts"]["PASS"]
        fc = row["gate_counts"]["FAIL"]
        tracks = ",".join(row["source_tracks"][:3])
        if len(row["source_tracks"]) > 3:
            tracks = f"{row['source_tracks'][0]}..{row['source_tracks'][-1]}"
        door = row["escape_door"]
        door_tag = ""
        if door == "D1":
            door_tag = " [Door D1]"
        elif door == "D2":
            door_tag = " [Door D2]"
        elif door == "D3":
            door_tag = " [Door D3]"
        elif door == "D2_and_D3":
            door_tag = " [D2,D3]"
        color_txt = OI_BLUE if door_tag else CHARCOAL
        ax_right.text(
            0.02,
            y,
            f"{pc}/6 P, {fc}/6 F  |  {tracks}{door_tag}",
            fontsize=8.0,
            va="center",
            color=color_txt,
            fontweight="bold" if door_tag else "normal",
        )
    for brk in family_breaks:
        y_sep = n_rows - brk
        ax_right.axhline(y_sep, color=CHARCOAL, linewidth=1.0, linestyle="--", alpha=0.35)

    # Bottom panel: per-gate stacked PASS/PARTIAL/OPEN/FAIL bar chart
    x_pos = np.arange(n_cols) + 0.5
    bottoms = np.zeros(n_cols)
    for st in ("PASS", "PARTIAL", "OPEN", "FAIL"):
        vals = np.array([p1["gate_histogram"][g][st] for g in gates], dtype=float)
        ax_bot.bar(x_pos, vals, width=0.62, bottom=bottoms, color=status_colors[st], edgecolor="white", linewidth=0.8)
        for c_idx, v in enumerate(vals):
            if v >= 2:
                ax_bot.text(
                    x_pos[c_idx],
                    bottoms[c_idx] + v / 2.0,
                    f"{int(v)}",
                    ha="center",
                    va="center",
                    fontsize=7.8,
                    fontweight="bold",
                    color=status_text_color[st],
                )
        bottoms += vals
    ax_bot.set_xlim(0, n_cols)
    ax_bot.set_ylim(0, 17.5)
    ax_bot.set_xticks(x_pos)
    ax_bot.set_xticklabels(gates, fontsize=8.8, fontweight="bold")
    ax_bot.set_ylabel("Paradigms\n(out of 16)", fontsize=8.4, fontweight="bold")
    ax_bot.set_yticks([0, 8, 16])
    ax_bot.tick_params(labelsize=8.0)
    ax_bot.spines["top"].set_visible(False)
    ax_bot.spines["right"].set_visible(False)
    ax_bot.set_title("Per-Gate Breakdown (G5 = 16/16 FAIL; G3, G4, G5, G6 = 0/16 PASS)", fontsize=8.6, fontweight="bold", pad=4)

    # Legend & headline summary box (strictly non-overlapping)
    ax_leg.axis("off")
    handles = [
        mpatches.Patch(color=status_colors["PASS"], label="PASS (10/96)"),
        mpatches.Patch(color=status_colors["PARTIAL"], label="PARTIAL (21/96)"),
        mpatches.Patch(color=status_colors["OPEN"], label="OPEN (5/96)"),
        mpatches.Patch(color=status_colors["FAIL"], label="FAIL (60/96)"),
    ]
    ax_leg.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 1.08),
        ncol=2,
        frameon=True,
        facecolor=LIGHT_BG,
        edgecolor=GRID_GRAY,
        fontsize=7.6,
        columnspacing=0.9,
        handlelength=1.2,
    )
    ax_leg.text(
        0.02,
        0.02,
        "Joint 6-gate survivors: 0 / 16\nEven with CC oracle (G5=PASS): 0 / 16\nMin hard FAILs: 2 (P04, P05)",
        fontsize=7.9,
        fontweight="bold",
        color=CHARCOAL,
        va="bottom",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": LIGHT_BG, "edgecolor": GRID_GRAY, "linewidth": 0.9},
    )

    fig.subplots_adjust(left=0.295, right=0.985, top=0.89, bottom=0.05)
    fig.savefig(FIGURES_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIGURES_DIR / f"{stem}.pdf", dpi=300, metadata={"CreationDate": None})
    plt.close(fig)
    return stem


def make_fig2_scale_ladder_and_lean_audit(p2: dict[str, Any], lean_w39c: dict[str, Any]) -> str:
    """Figure 2: (a) 122-Decade Quantitative Scale-Obstruction Ladder, (b) Waves 31-39 Lean 4.36.0 Audit."""
    stem = "fig2_scale_obstruction_ladder_and_lean_audit"
    ladder = p2["scale_obstruction_ladder"]
    lean_tracks = [t for t in p2["cross_wave_lean_audit"]["tracks"] if t["wave_group"] == "w31_38"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 7.2), gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.30})

    # Panel (a): 122-decade horizontal bar / stem scale ladder
    y_idx = np.arange(len(ladder))
    log_e = np.array([item["log10_energy_GeV"] for item in ladder], dtype=float)
    labels_a = [f"{item['id']}: {item['label']}" for item in ladder]

    # Color by primary affected gate category
    bar_colors = []
    for item in ladder:
        ga = item["gates_affected"]
        if ga.startswith("G5"):
            bar_colors.append(OI_VERMILION)
        elif ga.startswith("G3"):
            bar_colors.append(OI_BLUE)
        elif ga.startswith("G6") or item["id"] in ("L01", "L05", "L12"):
            bar_colors.append(OI_PURPLE)
        elif ga.startswith("G4"):
            bar_colors.append(OI_ORANGE)
        else:
            bar_colors.append(OI_GREEN)

    ax1.axvline(0.0, color=MUTED_GRAY, linewidth=0.9, linestyle=":")
    for i, (val, col) in enumerate(zip(log_e, bar_colors)):
        ax1.plot([0.0, val], [i, i], color=col, linewidth=2.6, solid_capstyle="round")
        ax1.scatter([val], [i], color=col, s=52, zorder=4, edgecolors="white", linewidth=0.8)
        offset = 1.6 if val >= 0 else -1.6
        ha = "left" if val >= 0 else "right"
        ax1.text(val + offset, i, f"{val:+.1f}", va="center", ha=ha, fontsize=7.6, fontweight="bold", color=CHARCOAL)

    # Bracket annotations for the signature multi-decade vises (clear of legend)
    ax1.axvspan(-41.92, 13.0, ymin=0.0, ymax=0.035, color=OI_PURPLE, alpha=0.22)
    ax1.text(-14.5, -1.10, "FLRW Horizon Entropy Growth: +109.85 dex (S_inf -> S_dS)", fontsize=7.6, fontweight="bold", color=OI_PURPLE, ha="center")
    ax1.text(-6.0, len(ladder) + 0.15, "EW (+54.67 dex) & QCD (+43.80 dex) above rho_Lambda = (2.24 meV)^4", fontsize=7.6, fontweight="bold", color=OI_VERMILION, ha="center")

    ax1.set_yticks(y_idx)
    ax1.set_yticklabels(labels_a, fontsize=7.8)
    ax1.set_xlim(-50, 27)
    ax1.set_ylim(-1.6, len(ladder) + 0.7)
    ax1.set_xlabel("log10(Energy Scale / GeV)", fontsize=9.0, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", color=GRID_GRAY, linewidth=0.7, linestyle="--", alpha=0.7)
    ax1.text(-0.34, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    leg_a = [
        mpatches.Patch(color=OI_VERMILION, label="G5 CC / EW / QCD"),
        mpatches.Patch(color=OI_ORANGE, label="G4 Moduli / BBN / 38.6 um"),
        mpatches.Patch(color=OI_BLUE, label="G3 Chiral SM / Proton"),
        mpatches.Patch(color=OI_PURPLE, label="G6 FLRW Entropy / BBN"),
        mpatches.Patch(color=OI_GREEN, label="G1/G2 Planck UV"),
    ]
    ax1.legend(handles=leg_a, loc="upper left", bbox_to_anchor=(0.01, 0.94), fontsize=7.3, frameon=True, facecolor=LIGHT_BG, edgecolor=GRID_GRAY)

    # Panel (b): Waves 31-39 Pure-Init Lean 4.36.0 Theorems & Live Mutations Rejected
    track_names = [t["track"] for t in lean_tracks] + ["W39-C"]
    thm_vals = [
        int(t["reported_theorem_count"]) if t["reported_theorem_count"] is not None else 0
        for t in lean_tracks
    ] + [int(lean_w39c["theorem_count"])]
    mut_vals = [
        int(t["live_mutations_rejected"]) if t["live_mutations_rejected"] is not None else 0
        for t in lean_tracks
    ] + [int(lean_w39c["live_mutations_rejected"])]

    y2 = np.arange(len(track_names))
    h = 0.38
    ax2.barh(y2 + h / 2, thm_vals, height=h, color=OI_BLUE, label="Verified Theorems (334 explicit; W39-C green)")
    ax2.barh(y2 - h / 2, mut_vals, height=h, color=OI_ORANGE, label="Live Mutations Rejected (234 across W31-W39)")

    # Highlight W39-C bar and annotate W32-N6* clearly to the right of its orange bar
    ax2.barh([y2[-1] + h / 2], [thm_vals[-1]], height=h, color=OI_GREEN)
    w32n6_idx = track_names.index("W32-N6")
    ax2.text(7.5, w32n6_idx, "*7 mutants (no int count)", va="center", ha="left", fontsize=7.0, color=MUTED_GRAY, style="italic")

    ax2.set_yticks(y2)
    ax2.set_yticklabels(track_names, fontsize=7.5, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 23.5)
    ax2.set_xlabel("Verified Count (Pure-Init Lean 4.36.0, 0 imports, 0 warnings)", fontsize=8.4, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", color=GRID_GRAY, linewidth=0.7, linestyle="--", alpha=0.7)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=1, fontsize=7.3, frameon=True, facecolor=LIGHT_BG, edgecolor=GRID_GRAY)
    ax2.text(-0.17, 1.05, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")

    fig.subplots_adjust(left=0.225, right=0.975, top=0.87, bottom=0.10)
    fig.savefig(FIGURES_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIGURES_DIR / f"{stem}.pdf", dpi=300, metadata={"CreationDate": None})
    plt.close(fig)
    return stem


def make_fig3_escape_blueprint_and_doors(p1: dict[str, Any], p3: dict[str, Any]) -> str:
    """Figure 3: (a) Family-by-Gate Obstruction Profile, (b) Quantitative Closure Gaps for Doors D1, D2, D3."""
    stem = "fig3_escape_blueprint_and_three_open_doors"
    paradigms = p1["paradigms"]
    gates = ["G1", "G2", "G3", "G4", "G5", "G6"]
    score_map = {"PASS": 1.0, "PARTIAL": 0.5, "OPEN": 0.25, "FAIL": 0.0}

    families = [
        ("String_MTheory", "String & M-Theory (P01-P05)", OI_BLUE),
        ("Continuum_Nonlocal_LV", "Continuum / Nonlocal / LV QG (P06-P09, P16)", OI_VERMILION),
        ("Holographic_Emergent_Cardinal", "Holographic / Matrix / Cardinal (P11, P13, P14)", OI_PURPLE),
        ("Discrete_Twistor_FiniteH", "Discrete / Twistor / Finite-H (P10, P12, P15)", OI_ORANGE),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.8), gridspec_kw={"width_ratios": [1.05, 1.15], "wspace": 0.28})

    # Panel (a): Mean gate clearance score by paradigm family vs required ToE ceiling = 1.0
    x = np.arange(len(gates))
    width = 0.19
    for idx, (fkey, flabel, fcol) in enumerate(families):
        frows = [r for r in paradigms if r["family"] == fkey]
        means = [np.mean([score_map[r["gates"][g]] for r in frows]) for g in gates]
        ax1.bar(x + (idx - 1.5) * width, means, width=width, color=fcol, label=flabel, edgecolor="white", linewidth=0.7)

    ax1.axhline(1.0, color=OI_GREEN, linewidth=1.6, linestyle="--", label="Required 4D ToE Spec (S1..S6 = PASS)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(
        ["G1\nSpin-2", "G2\nUnitarity", "G3\n48-Weyl", "G4\nModuli/BBN", "G5\nEW/QCD CC", "G6\nFLRW S_H"],
        fontsize=8.2,
        fontweight="bold",
    )
    ax1.set_ylim(0, 1.34)
    ax1.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_yticklabels(["0.0\n(FAIL)", "0.25\n(OPEN)", "0.50\n(PARTIAL)", "0.75", "1.0\n(PASS)"], fontsize=7.8)
    ax1.set_ylabel("Mean Family Gate Clearance Score", fontsize=8.8, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", color=GRID_GRAY, linewidth=0.7, linestyle="--", alpha=0.7)
    ax1.legend(loc="upper right", bbox_to_anchor=(1.0, 1.01), fontsize=6.9, frameon=True, facecolor=LIGHT_BG, edgecolor=GRID_GRAY)
    ax1.text(-0.15, 1.03, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold", va="bottom")

    # Panel (b): Three remaining logically unclosed escape doors (D1, D2, D3) quantitative gap cards
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    ax2.axis("off")
    ax2.text(-0.04, 1.03, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", va="bottom")
    ax2.text(0.0, 9.85, "Three Remaining Logically Unclosed Escape Doors (0/3 Closed)", fontsize=9.4, fontweight="bold", va="top")

    doors = p3["escape_doors"]
    door_colors = [OI_BLUE, OI_PURPLE, OI_ORANGE]
    y_tops = [9.15, 6.05, 2.95]
    card_h = 2.75

    d1_gaps = doors[0]["quantitative_gaps"]
    d2_gaps = doors[1]["quantitative_gaps"]
    d3_gaps = doors[2]["quantitative_gaps"]

    card_lines = [
        (
            "D1: Non-TCS Compact Singular G2 / Chiral Hyperbolic M-Theory (W37-C, W38-C)",
            "Cleared: G1, G2  |  Partial: G6  |  Unclosed: G3 (OPEN), G4 (FAIL), G5 (FAIL)",
            f"Gaps: Lambda_sp = {d1_gaps['species_scale_at_v7_1_GeV']:.2e} GeV (-{d1_gaps['species_scale_deficit_dex']:.2f} dex vs 3.29e15 GeV); "
            f"T_RH = {d1_gaps['current_g2_axion_T_vis_MeV']:.4f} MeV ({d1_gaps['bbn_shortfall_factor']:.1f}x < 4.1 MeV)",
            f"Target: Non-TCS chiral 48-Weyl SM + cut +{d1_gaps['bare_racetrack_V0_over_rho_Lambda_dex']:.1f} dex CC without Lambda_sp collapse.",
        ),
        (
            "D2: Planck-Scale Non-Perturbative 4D QG in 2410.21499 Loophole (W36-C, W37-B)",
            "Cleared: none  |  Partial: G1, G4, G6  |  Unclosed: G2 (FAIL), G3 (FAIL), G5 (FAIL)",
            f"Anchor: 100% eikonal saturation at G_N s_50 = {d2_gaps['eikonal_median_scale_GN_s50_beta0p2']:.3f} (beta=0.2); c_Weyl = 73/30",
            "Target: Full 2->2 Lorentzian unitarity (L1-OPEN-03) + non-minimal f_y > 0 + CC control.",
        ),
        (
            "D3: Non-Autonomous Cosmological Vacuum Dynamics (W34-A, W37-A)",
            "Cleared: none  |  Partial: G1, G2  |  Unclosed: G3 (FAIL), G4 (FAIL), G5 (FAIL), G6 (FAIL)",
            f"Walls: Compression-Screening collapse & Blinov-Draper gap {d3_gaps['blinov_draper_disjoint_gap']:.3f}; >90% bare Lambda_0",
            f"Target: Escape SdS_4 l=0 shock & sustain +{d3_gaps['flrw_horizon_entropy_growth_dex']:.2f} dex S_H without Type II_infty collapse.",
        ),
    ]

    for (title, status_ln, gap_ln, close_ln), col, y_top in zip(card_lines, door_colors, y_tops):
        y_bot = y_top - card_h
        box = mpatches.FancyBboxPatch(
            (0.05, y_bot),
            9.9,
            card_h,
            boxstyle="round,pad=0.06,rounding_size=0.18",
            facecolor=LIGHT_BG,
            edgecolor=col,
            linewidth=1.8,
        )
        ax2.add_patch(box)
        bar = mpatches.Rectangle((0.05, y_bot), 0.22, card_h, facecolor=col, edgecolor="none")
        ax2.add_patch(bar)
        ax2.text(0.42, y_top - 0.34, title, fontsize=7.6, fontweight="bold", color=CHARCOAL, va="top")
        ax2.text(0.42, y_top - 0.92, status_ln, fontsize=7.1, fontweight="bold", color=col, va="top")
        ax2.text(0.42, y_top - 1.48, gap_ln, fontsize=6.9, color=CHARCOAL, va="top")
        ax2.text(0.42, y_top - 2.04, close_ln, fontsize=6.9, color=MUTED_GRAY, va="top")

    fig.subplots_adjust(left=0.085, right=0.985, top=0.90, bottom=0.12)
    fig.savefig(FIGURES_DIR / f"{stem}.png", dpi=300)
    fig.savefig(FIGURES_DIR / f"{stem}.pdf", dpi=300, metadata={"CreationDate": None})
    plt.close(fig)
    return stem


def audit_figures(stems: list[str]) -> dict[str, Any]:
    """Verify 300-dpi PNG resolution and Arial-only embedded fonts via pdffonts."""
    records: list[dict[str, Any]] = []
    all_arial_only = True
    all_ge_300dpi = True

    for stem in stems:
        png_path = FIGURES_DIR / f"{stem}.png"
        pdf_path = FIGURES_DIR / f"{stem}.pdf"
        with Image.open(png_path) as img:
            dpi = img.info.get("dpi", (0, 0))
            width_px, height_px = img.size
        dpi_x, dpi_y = float(dpi[0]), float(dpi[1])
        ge_300 = dpi_x >= 299.5 and dpi_y >= 299.5

        proc = subprocess.run(
            ["pdffonts", str(pdf_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        fonts: list[str] = []
        for line in proc.stdout.splitlines()[2:]:
            parts = line.split()
            if parts:
                fonts.append(parts[0])
        arial_only = len(fonts) > 0 and all("arial" in f.lower() for f in fonts)

        if not arial_only:
            all_arial_only = False
        if not ge_300:
            all_ge_300dpi = False

        records.append(
            {
                "stem": stem,
                "png_relpath": f"figures/{stem}.png",
                "pdf_relpath": f"figures/{stem}.pdf",
                "png_width_px": width_px,
                "png_height_px": height_px,
                "png_dpi_x": round(dpi_x, 2),
                "png_dpi_y": round(dpi_y, 2),
                "png_ge_300dpi": ge_300,
                "pdf_fonts": fonts,
                "pdf_arial_only": arial_only,
                "png_sha256": hashlib.sha256(png_path.read_bytes()).hexdigest(),
                "pdf_sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
            }
        )

    return {
        "schema_version": "w39c-figure-audit-v1",
        "track": "W39-C",
        "figure_count": len(records),
        "all_png_ge_300dpi": all_ge_300dpi,
        "all_pdf_arial_only": all_arial_only,
        "palette": "Okabe-Ito",
        "figures": records,
    }


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    _configure_arial_style()

    p1 = json.loads((RESULTS_DIR / "p1_master_16x6_matrix.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_scale_ladder_and_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_escape_blueprint.json").read_text(encoding="utf-8"))
    lean_w39c = json.loads((RESULTS_DIR / "lean_verification.json").read_text(encoding="utf-8"))

    stems = [
        make_fig1_master_16x6_matrix(p1),
        make_fig2_scale_ladder_and_lean_audit(p2, lean_w39c),
        make_fig3_escape_blueprint_and_doors(p1, p3),
    ]
    audit = audit_figures(stems)
    (RESULTS_DIR / "figure_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Figures complete: count={audit['figure_count']}, "
        f"all_300dpi={audit['all_png_ge_300dpi']}, "
        f"all_arial_only={audit['all_pdf_arial_only']}"
    )
    for rec in audit["figures"]:
        print(f"  {rec['stem']}: dpi=({rec['png_dpi_x']},{rec['png_dpi_y']}), fonts={rec['pdf_fonts']}")
    if not (audit["all_png_ge_300dpi"] and audit["all_pdf_arial_only"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
