"""Generate publication-quality 300-dpi PNG and Arial-only PDF figures for Lane B2."""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

# Strict Arial-only, no mathtext ($), TrueType Type-42 embedding
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "text.color": "#111111",
    }
)


def make_pfv_and_mukai_figure() -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    s1 = json.loads((ROOT / "stage1_pfv_results.json").read_text(encoding="utf-8"))
    s2 = json.loads((ROOT / "stage2_chiral_results.json").read_text(encoding="utf-8"))

    # Panel A: 6 novel KS polytopes with PFVs — tadpole budget L vs min Q_PFV vs Q_PFV + SU(7)xSO(3)
    hits = [p for p in s1["polytopes"] if p["certified_pfv_count"] > 0]
    hits.sort(key=lambda p: (Fraction(p["pfv_summary"]["min_Q_PFV"]), -p["certified_pfv_count"]))

    labels = [
        f"{p['id'].split('_')[-1][:6]}\n({p['h11']}, {p['h21']})\n{p['certified_pfv_count']} PFVs"
        for p in hits
    ]
    l_vals = [float(Fraction(p["L_budget"])) for p in hits]
    q_vals = [float(Fraction(p["pfv_summary"]["min_Q_PFV"])) for p in hits]
    q_quiv = [q + 2.75 for q in q_vals]  # +11/4 quotient D3 charge for SU(7)xSO(3)

    # Panel B: Mukai-FI sign-flip admissibility across smooth dP_0 .. dP_8
    fi_rows = s2["mukai_fi_sign_flip_table_dP0_to_dP8"]
    ns = [r["n_blowups"] for r in fi_rows]
    r_req = [r["r_S"] for r in fi_rows]
    fi_cap = [r["max_unitary_pairs"] for r in fi_rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=300)

    # --- Panel A ---
    x = np.arange(len(hits))
    w = 0.27
    b1 = ax1.bar(x - w, q_vals, width=w, color="#1f77b4", label="Min Q_PFV (Stage 1 exact)")
    b2 = ax1.bar(x, q_quiv, width=w, color="#ff7f0e", label="Min Q_PFV + SU(7)xSO(3) (11/4)")
    b3 = ax1.bar(x + w, l_vals, width=w, color="#2ca02c", alpha=0.85, label="Lefschetz L = (2+h11+h21)/2")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            if abs(h - round(h)) < 1e-6:
                lbl = f"{int(round(h))}"
            elif abs(h * 2 - round(h * 2)) < 1e-6:
                lbl = f"{h:.1f}"
            else:
                lbl = f"{h:.2f}"
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 0.5,
                lbl,
                ha="center",
                va="bottom",
                fontsize=7.0,
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.0)
    ax1.set_xlabel("Novel KS Polytope Hash, (h11, h21), and Certified PFV Count", fontsize=9.0, fontweight="bold")
    ax1.set_ylabel("D3 Tadpole Charge (quotient mobile-D3 units)", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. Novel KS Small-h21 P2 Polytopes: PFV + Local Quiver Margin", fontsize=10, fontweight="bold")
    ax1.set_ylim(0, max(l_vals) + 10.0)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="upper left", fontsize=8, frameon=True)

    # --- Panel B ---
    ax2.plot(ns, r_req, marker="o", linewidth=2.0, color="#d62728", label="Required FI rank r = n + 1")
    ax2.plot(ns, fi_cap, marker="s", linewidth=2.0, color="#1f77b4", label="Sign-flip max pairs floor((n+3)/2)")
    ax2.fill_between(
        ns,
        fi_cap,
        r_req,
        where=[c < r for c, r in zip(fi_cap, r_req)],
        color="#d62728",
        alpha=0.14,
        label="Certified Mukai-FI deficit (n >= 2)",
    )
    ax2.axvspan(-0.35, 1.35, color="#2ca02c", alpha=0.12, label="Admissible (dP0=P2, dP1 only)")

    ax2.annotate(
        "dP0: PASS (r=1)",
        xy=(0, 1),
        xytext=(0.15, 0.35),
        fontsize=8.0,
        fontweight="bold",
        color="#1b6e1b",
        arrowprops={"arrowstyle": "->", "color": "#1b6e1b", "lw": 0.9},
    )
    ax2.annotate(
        "dP1: PASS (r=2)",
        xy=(1, 2),
        xytext=(-0.15, 4.25),
        fontsize=8.0,
        fontweight="bold",
        color="#1b6e1b",
        arrowprops={"arrowstyle": "->", "color": "#1b6e1b", "lw": 0.9},
    )
    ax2.annotate(
        "dP2 (orome): FAIL",
        xy=(2, 2),
        xytext=(2.6, 0.85),
        fontsize=8.0,
        color="#a01515",
        arrowprops={"arrowstyle": "->", "color": "#a01515", "lw": 0.9},
    )
    ax2.annotate(
        "dP3 (orome): FAIL",
        xy=(3, 3),
        xytext=(4.1, 1.95),
        fontsize=8.0,
        color="#a01515",
        arrowprops={"arrowstyle": "->", "color": "#a01515", "lw": 0.9},
    )

    ax2.set_xticks(ns)
    ax2.set_xticklabels([f"dP{n}" for n in ns], fontsize=8.5)
    ax2.set_xlabel("Smooth del Pezzo Collapse Surface dP_n", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Independent FI D-Term Rank", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. Exact Mukai-FI Ceiling under h11_minus = 0 Sign-Flip", fontsize=10, fontweight="bold")
    ax2.set_xlim(-0.4, 8.4)
    ax2.set_ylim(0, 10.2)
    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True)

    fig.suptitle(
        "Wave 25 Lane B2: Exact Mirror-Dual KS PFV Margins & Orientifold Mukai-FI Admissibility",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])

    png_path = FIG_DIR / "b2_pfv_and_mukai_fi.png"
    pdf_path = FIG_DIR / "b2_pfv_and_mukai_fi.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path


if __name__ == "__main__":
    out = make_pfv_and_mukai_figure()
    print("WROTE FIGURE:", out, flush=True)
