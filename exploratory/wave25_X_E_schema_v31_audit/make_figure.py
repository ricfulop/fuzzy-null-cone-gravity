"""Publication-grade 300-dpi Arial-only 2-panel figure for Wave 25 X-E-Schema-v31 audit."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D

from verdict import load_strict_json

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)


def build_figure(
    results: dict[str, Any] | None = None,
    lean_status: dict[str, Any] | None = None,
    handoff: dict[str, Any] | None = None,
) -> tuple[Path, Path]:
    if results is None:
        results = load_strict_json(ROOT / "results.json")
    if lean_status is None:
        lean_status = load_strict_json(ROOT / "lean_status.json")
    if handoff is None:
        handoff = load_strict_json(ROOT / "wave25_handoff.json")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xe_schema_v31_audit.png"
    pdf_path = FIG_DIR / "xe_schema_v31_audit.pdf"

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.4, 5.6), gridspec_kw={"width_ratios": [1.18, 1.0]}
    )
    fig.patch.set_facecolor("white")

    # ===================== Panel (a): Lee 2020 2D Exclusion Box =====================
    ax1.set_yscale("log")
    ax1.set_xlim(12, 132)
    ax1.set_ylim(0.005, 13.0)

    # Shaded Lee 2020 exclusion box: alpha >= 1, 38.6 < lambda <= 100 um
    box_rect = Rectangle(
        (38.6, 1.0),
        100.0 - 38.6,
        12.0,
        facecolor="#FDE8E8",
        edgecolor="none",
        zorder=1,
    )
    ax1.add_patch(box_rect)
    # Boundary lines: open left (dashed), closed right (solid), closed bottom (solid)
    ax1.plot([38.6, 38.6], [1.0, 13.0], color="#B91C1C", linestyle="--", linewidth=1.6, zorder=2)
    ax1.plot([100.0, 100.0], [1.0, 13.0], color="#B91C1C", linestyle="-", linewidth=1.6, zorder=2)
    ax1.plot([38.6, 100.0], [1.0, 1.0], color="#B91C1C", linestyle="-", linewidth=1.6, zorder=2)
    ax1.text(
        69.3,
        8.6,
        "Lee 2020 Single-Yukawa Box\n\u03b1 \u2265 1,  38.6 < \u03bb \u2264 100 \u03bcm",
        ha="center",
        va="center",
        fontsize=8.8,
        fontweight="bold",
        color="#991B1B",
        zorder=3,
    )

    color_map = {
        "contained": "#DC2626",
        "partial_overlap": "#D97706",
        "disjoint": "#0F766E",
    }
    marker_map = {
        "contained": "s",
        "partial_overlap": "D",
        "disjoint": "o",
    }

    owner_cases = results["S3_short_range_2d_box_and_yukawa_scope"]["owner_box_details"]
    for case in owner_cases:
        rel = case["exact_relation"]
        c = color_map[rel]
        m = marker_map[rel]
        a0, a1 = float(case["alpha"][0]), float(case["alpha"][1])
        l0, l1 = float(case["range_um"][0]), float(case["range_um"][1])
        if l0 == l1 and a0 == a1:
            ax1.scatter([l0], [a0], color=c, marker=m, s=56, edgecolor="white", linewidth=0.7, zorder=5)
        elif a0 == a1:
            ax1.plot([l0, l1], [a0, a1], color=c, linewidth=2.6, zorder=4)
            ax1.scatter([l0, l1], [a0, a1], color=c, marker=m, s=34, edgecolor="white", linewidth=0.6, zorder=5)
        elif l0 == l1:
            ax1.plot([l0, l1], [a0, a1], color=c, linewidth=2.6, zorder=4)
            ax1.scatter([l0, l1], [a0, a1], color=c, marker=m, s=34, edgecolor="white", linewidth=0.6, zorder=5)
        else:
            rect = Rectangle(
                (l0, a0),
                l1 - l0,
                a1 - a0,
                facecolor="none",
                edgecolor=c,
                linewidth=1.8,
                linestyle=":",
                zorder=4,
            )
            ax1.add_patch(rect)

    # Highlight S3-F1 & S4-F1 live bypass witness at (lambda=50 um, alpha=5)
    ax1.scatter([50.0], [5.0], color="#7C3AED", marker="*", s=220, edgecolor="#1F2937", linewidth=0.8, zorder=7)
    ax1.annotate(
        "S3-F1 & S4-F1 live witness (50 \u03bcm, \u03b1=5):\n"
        "\u2022 out_of_scope (evidence=[]) \u2192 survives_day0\n"
        "\u2022 repulsive yukawa_terms \u2192 excluded",
        xy=(50.0, 5.0),
        xytext=(58.0, 0.095),
        fontsize=8.0,
        color="#4C1D95",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F5F3FF", edgecolor="#7C3AED", linewidth=0.9),
        arrowprops=dict(arrowstyle="->", color="#6D28D9", lw=1.2, connectionstyle="arc3,rad=0.18"),
        zorder=8,
    )

    ax1.annotate(
        "Open wall \u03bb = 38.6 \u03bcm\n(1, 38.6) \u2192 disjoint (Lean thm08)",
        xy=(38.6, 1.0),
        xytext=(14.0, 0.24),
        fontsize=7.8,
        color="#0F766E",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F0FDFA", edgecolor="#0F766E", linewidth=0.8),
        arrowprops=dict(arrowstyle="->", color="#0F766E", lw=1.0),
        zorder=6,
    )

    ax1.set_xlabel("Yukawa range \u03bb (\u03bcm)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Coupling strength \u03b1 (positive = attractive)", fontsize=10.5, fontweight="bold")
    ax1.set_title(
        "(a) Lee 2020 2D Box Trichotomy: 12/12 Owner + 7/7 Raw-JSON Exact Parity",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    ax1.grid(True, which="major", linestyle=":", alpha=0.45, color="#9CA3AF")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    legend_handles = [
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#DC2626", markersize=7, label="Contained \u2192 incompatible (exact)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#D97706", markersize=7, label="Partial overlap \u2192 unresolved (exact)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0F766E", markersize=7, label="Disjoint \u2192 open_not_excluded (exact)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#7C3AED", markeredgecolor="#1F2937", markersize=11, label="Live S3-F1 / S4-F1 bypass witness"),
    ]
    ax1.legend(handles=legend_handles, loc="lower right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.95)

    # ===================== Panel (b): Audit Probe Scorecard =====================
    probes = [
        ("S1: Provenance\n& Replay", "VERIFIED_PASS", 0, 0, "10/10 SHA, 60/60 pytest\nmirror diff -rq exit 0"),
        ("S2: Schema &\nParser Fuzz", "AMENDED_MAJOR", 2, 0, "S2-F1: '=' float collapse\nS2-F2: placeholder/0-hash"),
        ("S3: 2D Box &\nYukawa Scope", "AMENDED_MAJOR", 1, 1, "42/42 exact; S3-F1 repulsive\nterm; S3-F2 inverted \u03bb"),
        ("S4: Lattice &\nAxiverse", "AMENDED_MAJOR", 1, 2, "S4-F1: OOS escape hatch\nS4-F2/F3: axiverse & p-decay"),
        ("S5: 1940d96\nClosure & X-Lane", "PASS_WITH_MINOR_NOTES", 0, 1, "5/5 prior MAJORs CLOSED;\nS5-F1: ref v3 vs v4.1 lag"),
        ("S6: Pure-Init\nLean 4.36.0", "VERIFIED_PASS", 0, 0, f"{lean_status['theorem_count']} thms, {lean_status['mutations_killed']}/{lean_status['mutations_total']} muts\n0 warn, 0 sorry"),
    ]

    y_pos = list(range(len(probes) - 1, -1, -1))
    majors = [p[2] for p in probes]
    minors = [p[3] for p in probes]

    ax2.barh(y_pos, majors, height=0.52, color="#EA580C", edgecolor="#9A3412", linewidth=0.8, label="MAJOR findings")
    ax2.barh(y_pos, minors, left=majors, height=0.52, color="#EAB308", edgecolor="#854D0E", linewidth=0.8, label="MINOR findings")

    # Green pass badges for 0-finding probes
    for y, (lbl, grade, n_maj, n_min, note) in zip(y_pos, probes):
        total = n_maj + n_min
        if total == 0:
            ax2.barh([y], [0.22], height=0.52, color="#16A34A", edgecolor="#166534", linewidth=0.8)
            x_text = 0.34
            t_col = "#166534"
        else:
            x_text = total + 0.14
            t_col = "#1F2937"
        ax2.text(x_text, y, note, va="center", ha="left", fontsize=8.0, color=t_col)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([p[0] for p in probes], fontsize=8.8, fontweight="bold")
    ax2.set_xlim(0, 7.6)
    ax2.set_xticks([0, 1, 2, 3])
    ax2.set_xlabel("Live Defect Count in c5d2a44 (0 CRITICAL across S1\u2013S6)", fontsize=10.0, fontweight="bold")
    ax2.set_title(
        f"(b) X-E-Schema-v31 Scorecard: {handoff['verdict']} (0C / 4M / 4m)",
        fontsize=10.3,
        fontweight="bold",
        pad=10,
    )
    ax2.grid(True, axis="x", linestyle=":", alpha=0.45, color="#9CA3AF")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    p_handles = [
        Patch(facecolor="#16A34A", edgecolor="#166534", label="VERIFIED_PASS (0 defects)"),
        Patch(facecolor="#EA580C", edgecolor="#9A3412", label="MAJOR (4 live in c5d2a44)"),
        Patch(facecolor="#EAB308", edgecolor="#854D0E", label="MINOR (4 live in c5d2a44)"),
    ]
    ax2.legend(handles=p_handles, loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.95)

    fig.suptitle(
        "Wave 25 Cross-Family Audit X-E-Schema-v31: @swift-lumen E-Schema v3.1.0 (c5d2a44)  |  5/5 Prior 1940d96 MAJORs Closed",
        fontsize=11.4,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p_png, p_pdf = build_figure()
    print(f"Generated {p_png} and {p_pdf}")
