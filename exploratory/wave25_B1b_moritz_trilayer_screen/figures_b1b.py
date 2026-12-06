"""Publication-grade Arial-only 300-dpi figures for Wave 25 Lane B1b."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 300,
        }
    )


def make_b1b_summary_figure(results: dict[str, object], out_dir: Path) -> dict[str, str]:
    """2-panel figure: (A) Torsion-free Moritz trilayer screening funnel; (B) L_true vs h11 across P2/dP1/F0 & B1 index-2 controls."""
    _configure_arial()
    out_dir.mkdir(parents=True, exist_ok=True)
    cs = results["catalog_summary"]
    survivors = results.get("g3_survivors", [])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel A: Screening funnel
    labels = [
        "CGI\nScanned",
        "l(Delta)>=\nh21+6",
        "Favorable\nTrilayers",
        "Torsion-Free\n(det=1)",
        "G2 Cert.\nP2/dP1/F0",
        "G3 h21+=0\nEq.4.65",
    ]
    vals = [
        int(cs["stage1_cgi_scanned"]),
        int(cs["stage1_lM_ge_h21_plus_6"]),
        int(cs["stage1_favorable_trilayers"]),
        int(cs["stage1_torsion_free_trilayers"]),
        int(cs["stage2_g2_certified"]),
        int(cs["stage3_g3_certified_h21_zero"]),
    ]
    colors = ["#6c757d", "#495057", "#1f77b4", "#008080", "#2ca02c", "#d95f02"]
    x = np.arange(len(labels))
    bars = ax1.bar(x, vals, width=0.62, color=colors, edgecolor="#222222", linewidth=0.8)
    ax1.set_yscale("log")
    for bar, v in zip(bars, vals):
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() * 1.18,
            str(v),
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
        )
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.5)
    ax1.set_ylabel("Distinct KS polytopes (log scale)", fontsize=10, fontweight="bold")
    ax1.set_title("A. Torsion-Free Moritz Trilayer Funnel", fontsize=11, fontweight="bold", pad=10)
    ax1.set_ylim(1, max(vals) * 2.4 if max(vals) > 0 else 100)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.set_axisbelow(True)

    # Panel B: L_true vs h11 comparing torsion-free (det=1) B1b survivors vs B1 index-2 (det=2) controls
    h_grid = np.linspace(55, 82, 50)
    ax2.plot(h_grid, (2 + h_grid + 4) / 2.0, linestyle="--", color="#888888", linewidth=1.0, label="L = (2+h11+4)/2 (h21=4, h21+=0)")
    ax2.plot(h_grid, (2 + h_grid + 3) / 2.0, linestyle=":", color="#aaaaaa", linewidth=1.0, label="L = (2+h11+3)/2 (h21=3, h21+=0)")

    # Plot B1 index-2 controls
    ax2.scatter([59, 75], [32, 40], s=85, marker="s", color="#6c757d", edgecolors="#222222", linewidths=0.9, zorder=4, label="B1 index-2 (det=2) controls (2)")

    # Plot B1b torsion-free survivors (distinguish O7-disjoint F0 capable vs P2-only)
    tf_o7disj = [r for r in survivors if r.get("has_o7_disjoint_f0")]
    tf_other = [r for r in survivors if not r.get("has_o7_disjoint_f0")]
    if tf_o7disj:
        ax2.scatter(
            [r["h11"] for r in tf_o7disj],
            [r["L_budget_float"] for r in tf_o7disj],
            s=140,
            marker="*",
            color="#d95f02",
            edgecolors="#222222",
            linewidths=0.8,
            zorder=6,
            label=f"B1b det=1 P2 + O7-disj F0 ({len(tf_o7disj)})",
        )
    if tf_other:
        ax2.scatter(
            [r["h11"] for r in tf_other],
            [r["L_budget_float"] for r in tf_other],
            s=85,
            marker="o",
            color="#1b9e77",
            edgecolors="#222222",
            linewidths=0.8,
            zorder=5,
            label=f"B1b det=1 CERTIFIED_H3_MINUS ({len(tf_other)})",
        )

    # Annotate exact (h11, L) clusters cleanly without overlap
    n74 = sum(1 for r in survivors if r["h11"] == 74 and r["L_budget"] == "40")
    n58 = sum(1 for r in survivors if r["h11"] == 58 and r["L_budget"] == "32")
    if n58:
        ax2.annotate(
            f"ks_h58_4_d1056.. (L=32)\nP2 + dP1 + O7-disj F0",
            xy=(58, 32),
            xytext=(56.2, 34.8),
            fontsize=8.0,
            fontweight="bold",
            color="#222222",
            arrowprops={"arrowstyle": "->", "color": "#444444", "lw": 0.9},
        )
    if n74:
        ax2.annotate(
            f"{n74}x (74,4) det=1 (L=40)\n4/4 O7-disj F0, 3/4 P2",
            xy=(74, 40),
            xytext=(61.0, 41.2),
            fontsize=8.0,
            fontweight="bold",
            color="#222222",
            arrowprops={"arrowstyle": "->", "color": "#444444", "lw": 0.9},
        )
    ax2.annotate(
        "KS_75_3_08\n(det=2, L=40)",
        xy=(75, 40),
        xytext=(75.6, 36.8),
        fontsize=7.6,
        color="#555555",
        arrowprops={"arrowstyle": "->", "color": "#777777", "lw": 0.8},
    )

    ax2.set_xlabel("Kahler moduli count h11", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Exact D3 tadpole budget L_true", fontsize=10, fontweight="bold")
    ax2.set_title("B. CERTIFIED_H3_MINUS Torsion-Free Trilayers", fontsize=11, fontweight="bold", pad=10)
    ax2.set_xlim(54, 83)
    ax2.set_ylim(29, 44.5)
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.set_axisbelow(True)
    ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.suptitle(
        "Wave 25 Lane B1b: Torsion-Free (det=1) Moritz Trilayers & Hirzebruch F0 Certification",
        fontsize=12,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=(0, 0, 1, 0.94))

    png_path = out_dir / "b1b_torsion_free_trilayers.png"
    pdf_path = out_dir / "b1b_torsion_free_trilayers.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return {"png": str(png_path.name), "pdf": str(pdf_path.name)}
