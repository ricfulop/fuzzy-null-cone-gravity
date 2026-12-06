"""Generate Arial-only 300-dpi PNG + PDF summary figure for Wave 25 X-C1 P3 audit."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw_figures(p3_data: dict[str, object] | None = None) -> tuple[Path, Path]:
    if p3_data is None:
        p3_data = json.loads((HERE / "p3_audit.json").read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
    })

    # Collect per-surface Option A and Option B breakdowns (summing both root orbits for dP3)
    ns_a = []
    raw_a = []
    best_yuk_a = []
    clean_a = []

    ns_b = []
    raw_b = []
    koszul_b = []
    best_yuk_b = []
    clean_b = []
    ext_b = []

    for entry in p3_data["per_n"]:
        n = entry["n"]
        ns_a.append(f"dP{n}")
        ra = sum(r["A_pass_count"] for r in entry["roots"])
        bya = sum(r["A_pass_count"] - r["A_best_split_zero_yukawa"] for r in entry["roots"])
        ca = sum(r["A_joint_clean"] for r in entry["roots"])
        raw_a.append(ra)
        best_yuk_a.append(bya)
        clean_a.append(ca)

        rb = sum(r["B_pass_count"] for r in entry["roots"])
        if rb > 0:
            ns_b.append(f"dP{n}")
            kb = sum(r["B_pass_count"] - r["B_koszul_h1_nonzero"] for r in entry["roots"])
            byb = sum(r["B_pass_count"] - r["B_best_split_zero_yukawa"] for r in entry["roots"])
            cb = sum(r["B_joint_clean"] for r in entry["roots"])
            eb = sum(r["B_extended_extra_hits"] for r in entry["roots"])
            raw_b.append(rb)
            koszul_b.append(kb)
            best_yuk_b.append(byb)
            clean_b.append(cb)
            ext_b.append(eb)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), dpi=300)

    # Panel A: Option A (b2|_S = 0, Koszul h1 = 0 for 66/66)
    x1 = np.arange(len(ns_a))
    w1 = 0.26
    b1 = ax1.bar(x1 - w1, raw_a, width=w1, color="#5C7FA3", edgecolor="#222222", linewidth=0.6,
                 label="Upstream P3 pass (66 total, h1=0)")
    b2 = ax1.bar(x1, clean_a, width=w1, color="#2A9D8F", edgecolor="#222222", linewidth=0.6,
                 label="Jointly clean (C1.T10>=1, C2 nef: 62)")
    b3 = ax1.bar(x1 + w1, best_yuk_a, width=w1, color="#E76F51", edgecolor="#222222", linewidth=0.6,
                 label="max(h0(C2)) pick Yukawa-viable (11)")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = int(bar.get_height())
            ax1.text(bar.get_x() + bar.get_width() / 2.0, h + 0.35, str(h),
                     ha="center", va="bottom", fontsize=7.5, color="#111111")

    ax1.annotate("P4 dP2 witness\n(N=[-1,0,0], clean)", xy=(0, 3.3), xytext=(-0.42, 19.6),
                 arrowprops={"arrowstyle": "->", "color": "#111111", "lw": 0.9},
                 fontsize=8, fontweight="bold", color="#111111",
                 bbox={"boxstyle": "round,pad=0.25", "facecolor": "#F4F8FB", "edgecolor": "#2A9D8F"})

    ax1.set_xticks(x1)
    ax1.set_xticklabels(ns_a)
    ax1.set_ylabel("Witness count")
    ax1.set_ylim(0, 24.0)
    ax1.set_title("A. Option A (b2|_S = 0): max(h0) Bias vs Jointly Clean", fontweight="bold")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95)
    ax1.set_axisbelow(True)

    # Panel B: Option B (T_10 = aF, b2 = bF, a,b <= 6)
    x2 = np.arange(len(ns_b))
    w2 = 0.20
    c1 = ax2.bar(x2 - 1.5 * w2, raw_b, width=w2, color="#5C7FA3", edgecolor="#222222", linewidth=0.6,
                 label="Upstream P3 pass (345, a,b<=6)")
    c2 = ax2.bar(x2 - 0.5 * w2, koszul_b, width=w2, color="#E9C46A", edgecolor="#222222", linewidth=0.6,
                 label="Koszul h1 = 0 subset (192)")
    c3 = ax2.bar(x2 + 0.5 * w2, clean_b, width=w2, color="#2A9D8F", edgecolor="#222222", linewidth=0.6,
                 label="Jointly clean (h1=0, C1.T10>=1, nef: 177)")
    c4 = ax2.bar(x2 + 1.5 * w2, best_yuk_b, width=w2, color="#E76F51", edgecolor="#222222", linewidth=0.6,
                 label="max(h0(C2)) pick Yukawa-viable (144)")

    for bars in (c1, c2, c3, c4):
        for bar in bars:
            h = int(bar.get_height())
            ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 1.8, str(h),
                     ha="center", va="bottom", fontsize=7.0, color="#111111")

    ax2.annotate("+24 dP3 hits at a>=7\n(all h1 >= 6)", xy=(0 - 1.5 * w2, 85), xytext=(0.10, 122),
                 arrowprops={"arrowstyle": "->", "color": "#444444", "lw": 0.9},
                 fontsize=7.8, color="#222222",
                 bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFF9EB", "edgecolor": "#C79C34"})

    ax2.set_xticks(x2)
    ax2.set_xticklabels(ns_b)
    ax2.set_ylabel("Witness count")
    ax2.set_ylim(0, 174)
    ax2.set_title("B. Option B (T10=aF, b2=bF): Koszul h1 and Yukawa Cuts", fontweight="bold")
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95)
    ax2.set_axisbelow(True)

    fig.suptitle("Wave 25 X-C1 Audit: Local tau(4,1) Split-Higgs Filters Across dP2-dP8",
                 fontsize=12, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    fig_dir = HERE / "figures"
    fig_dir.mkdir(exist_ok=True)
    png_path = fig_dir / "xc1_dp_audit_summary.png"
    pdf_path = fig_dir / "xc1_dp_audit_summary.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


if __name__ == "__main__":
    p_png, p_pdf = draw_figures()
    print(f"Wrote {p_png} and {p_pdf}")
