"""Publication-quality Arial-only 300-dpi PNG + PDF figures for Wave 25 Lane B1.

Rules enforced:
  - Font: Arial only (verified via pdffonts -> ArialMT / Arial-BoldMT only).
  - Zero '$' mathtext strings; plain-text axis labels and tick formatters.
  - 300-dpi PNG + vector PDF pairs saved under figures/.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial"]
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["axes.unicode_minus"] = False

PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
ALLOWED_PDF_FONTS = {"ArialMT", "Arial-BoldMT"}


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    """Return embedded font base names (subset tag stripped) and enforce Arial-only."""
    res = subprocess.run(
        [str(PDFFONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts: list[str] = []
    for line in res.stdout.splitlines()[2:]:
        toks = line.split()
        if not toks:
            continue
        raw_name = toks[0]
        base = raw_name.split("+", 1)[1] if "+" in raw_name else raw_name
        fonts.append(base)
    bad = [f for f in fonts if f not in ALLOWED_PDF_FONTS]
    if bad:
        raise RuntimeError(f"Non-Arial fonts in {pdf_path.name}: {bad} (all: {fonts})")
    return sorted(set(fonts))


def make_mukai_fi_figure(out_dir: Path) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    ns = np.arange(0, 9)
    r_vals = ns + 1
    max_pairs = (ns + 3) // 2
    traces = 1 - ns

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.3), dpi=300)

    # Panel A: Picard rank r vs max unitary pairs
    ax1.axvspan(-0.45, 1.45, color="#e6f4ea", alpha=0.85, label="Admissible window (dP0=P2, dP1)")
    ax1.axvspan(1.45, 8.45, color="#fce8e6", alpha=0.55, label="Obstructed (h11_- = 0 invariant heart)")
    ax1.plot(ns, r_vals, "o-", color="#1a73e8", lw=2.0, ms=6.5, label="Required FI count r = n + 1")
    ax1.plot(ns, max_pairs, "s--", color="#d93025", lw=2.0, ms=6.5, label="Max unitary pairs floor((n+3)/2)")
    ax1.annotate("P2: 1 >= 1", xy=(0, 1), xytext=(0.25, 2.7), fontsize=8.5, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": "#137333", "lw": 1.1}, color="#137333")
    ax1.annotate("dP1: 2 >= 2", xy=(1, 2), xytext=(1.55, 1.1), fontsize=8.5, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": "#137333", "lw": 1.1}, color="#137333")
    ax1.annotate("orome dP2/dP3\n(2<3, 3<4)", xy=(2.5, 2.5), xytext=(4.1, 1.4), fontsize=8.5,
                 arrowprops={"arrowstyle": "->", "color": "#a50e0e", "lw": 1.1}, color="#a50e0e")
    ax1.set_xticks(ns)
    ax1.set_xticklabels([f"dP{n}" for n in ns], fontsize=9)
    ax1.set_ylabel("Number of independent FI D-terms", fontsize=10, fontweight="bold")
    ax1.set_xlabel("Smooth del Pezzo surface dP_n", fontsize=10, fontweight="bold")
    ax1.set_title("A. Unitary-pair FI ceiling vs Picard rank", fontsize=10.5, fontweight="bold")
    ax1.set_ylim(0, 10.2)
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=8, frameon=True, facecolor="white")

    # Panel B: Mukai parity trace 1 - n
    colors = ["#137333" if t >= 0 else "#c5221f" for t in traces]
    bars = ax2.bar(ns, traces, color=colors, width=0.62, edgecolor="#202124", lw=0.7)
    ax2.axhline(0, color="#202124", lw=1.2)
    for b, val in zip(bars, traces):
        yoff = 0.25 if val >= 0 else -0.52
        ax2.text(b.get_x() + b.get_width() / 2.0, val + yoff, f"{val:+d}" if val != 0 else "0",
                 ha="center", va="center", fontsize=8.5, fontweight="bold", color="#202124")
    ax2.set_xticks(ns)
    ax2.set_xticklabels([f"dP{n}" for n in ns], fontsize=9)
    ax2.set_ylabel("Mukai parity trace Tr(sigma) = 1 - n", fontsize=10, fontweight="bold")
    ax2.set_xlabel("Smooth del Pezzo surface dP_n", fontsize=10, fontweight="bold")
    ax2.set_title("B. Fixed-node trace under (+1, -1, +1) parity", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(-8.2, 2.2)
    ax2.grid(True, axis="y", ls=":", alpha=0.45)

    fig.suptitle("Lean-Certified h11_- = 0 Orientifold Mukai-Parity FI Classification",
                 fontsize=11.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    png_path = out_dir / "b1_mukai_fi_classification.png"
    pdf_path = out_dir / "b1_mukai_fi_classification.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    fonts = verify_pdf_fonts(pdf_path)
    return {"png": str(png_path), "pdf": str(pdf_path), "fonts": fonts}


def make_catalog_funnel_figure(results: dict[str, object], out_dir: Path) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = results["catalog_summary"]
    survivors = results.get("g3_survivors", [])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=300)

    # Panel A: Screening funnel
    stages = [
        "Stage 1\nParsed",
        "Favorable\nCY3",
        "P2/dP1\nZero-Deficit",
        "G2: Cert.\nContraction",
        "G3: Smooth\nO3/O7 + FI",
        "G4: Mirror\nB2 Handoff",
    ]
    counts = [
        int(summary["stage1_parsed"]),
        int(summary["stage1_favorable"]),
        int(summary["stage1_zero_deficit_polytopes"]),
        int(summary["stage2_g2_certified"]),
        int(summary["stage3_g3_certified"]),
        int(summary["stage4_b2_handoff_count"]),
    ]
    bar_colors = ["#5f6368", "#1a73e8", "#1967d2", "#188038", "#137333", "#e37400"]
    xs = np.arange(len(stages))
    bars = ax1.bar(xs, counts, color=bar_colors, width=0.62, edgecolor="#202124", lw=0.7)
    ymax = max(max(counts), 1)
    for b, c in zip(bars, counts):
        ax1.text(b.get_x() + b.get_width() / 2.0, c + 0.03 * ymax, str(c),
                 ha="center", va="bottom", fontsize=9, fontweight="bold", color="#202124")
    ax1.set_xticks(xs)
    ax1.set_xticklabels(stages, fontsize=8.2)
    ax1.set_ylabel("Number of distinct KS polytopes", fontsize=10, fontweight="bold")
    ax1.set_title("A. Small-h21 (h21 in {2,3,4}) B1 screening funnel", fontsize=10.5, fontweight="bold")
    ax1.set_ylim(0, ymax * 1.18 + 1)
    ax1.grid(True, axis="y", ls=":", alpha=0.45)

    # Panel B: Tadpole budget L vs h11 for G3 survivors (or G2/Stage1 fallback if empty)
    if survivors:
        h21_colors = {2: "#1a73e8", 3: "#188038", 4: "#e37400"}
        markers = {"P2": "o", "dP1": "s"}
        plotted_labels: set[str] = set()
        for row in survivors:
            h11 = row["h11"]
            h21 = row["h21"]
            L_val = row["L_budget_float"]
            stype = row["surface_type"]
            lbl = f"h21={h21}, {stype}"
            ax2.scatter(
                [h11], [L_val],
                color=h21_colors.get(h21, "#5f6368"),
                marker=markers.get(stype, "o"),
                s=65, edgecolor="#202124", linewidth=0.7, alpha=0.9,
                label=lbl if lbl not in plotted_labels else None,
            )
            plotted_labels.add(lbl)
        h11_line = np.linspace(15, 85, 100)
        ax2.plot(h11_line, (2 + h11_line + 3) / 2.0, ":", color="#5f6368", lw=1.2, label="L = (2+h11+h21)/2")
        ax2.legend(loc="upper left", fontsize=8, frameon=True, facecolor="white")
    else:
        ax2.text(0.5, 0.5, "Zero G3-certified survivors in frozen slice",
                 ha="center", va="center", transform=ax2.transAxes, fontsize=10, fontweight="bold")
    ax2.set_xlabel("Kähler moduli count h11", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Exact D3 tadpole budget L", fontsize=10, fontweight="bold")
    ax2.set_title("B. G3-certified survivors ready for Lane B2 PFV", fontsize=10.5, fontweight="bold")
    ax2.grid(True, ls=":", alpha=0.45)

    fig.suptitle("Wave 25 Lane B1: Kreuzer-Skarke Geometric & Orientifold FI Catalog",
                 fontsize=11.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    png_path = out_dir / "b1_catalog_funnel.png"
    pdf_path = out_dir / "b1_catalog_funnel.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    fonts = verify_pdf_fonts(pdf_path)
    return {"png": str(png_path), "pdf": str(pdf_path), "fonts": fonts}
