#!/usr/bin/env python3
"""Generate publication-quality Arial-only Wave 7C figure for Bridge B & C audit."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any, Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "Liberation Sans"]
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["axes.unicode_minus"] = False

OUT_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave7c-bridge-bc-audit-2026-12-01")
RESULTS_JSON = OUT_DIR / "results_wave7c_bridge_bc_audit.json"
FIG_DIR = OUT_DIR / "figures"

MODEL_LABELS: Dict[str, str] = {
    "Ctrl_VS_typeII": "Type II VS (ctrl)",
    "Ctrl_VS_heterotic": "Heterotic (ctrl)",
    "Win1_ReggeSafe_VS_5H3_4H3": "Win1 VS+5H3 ReggeSafe",
    "Win1_ReggeSafe_20H3": "Win1 VS+20H3 ReggeSafe",
    "Win1_Literal_VS_5H3_0.6_4H3": "Win1 Literal ParitySplit",
    "Win2_Het_0.5gS24_h0": "Win2 Het+0.5gS24 (h=0)",
    "Win2_Het_Literal_h0.5_0.2gS24": "Win2 Het Literal (h=0.5)",
    "Win3_Bosonic_ReggeSafe_a3_0.65": "Win3 Bosonic ReggeSafe",
    "Win3_Bosonic_Literal_a3_0.65": "Win3 Bosonic Literal",
    "NegCtrl_GR_R3_a3_0.65": "NegCtrl GR+R^3 (a3=0.65)",
}


def make_figures() -> List[Path]:
    data: Dict[str, Any] = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    scorecard = data["unified_nonstring_scorecard"]

    fig = plt.figure(figsize=(15.5, 6.8), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.0, 1.15], wspace=0.34, hspace=0.40)

    # Panel A (spans full left column): Unified 10-model x 7-probe scorecard
    ax_a = fig.add_subplot(gs[:, 0])
    cols = [
        ("wave7a_4pt_n28", "Wave7A\n4-pt n<=28"),
        ("bridgeC_2A_cemz_eps1", "2A CEMZ\neps=1.0"),
        ("bridgeC_2A_fwb", "2A CEMZ\nFW-B"),
        ("bridgeC_2B_no_j0", "2B EFT\nno_j0"),
        ("bridgeB_M3_sm_pert", "B M3 SM\nN_V=12"),
        ("bridgeB_M3_het_sat_survives", "B M3 Het\neta->1"),
        ("bridgeC_2C_5pt_mhv_pole_free", "2C 5-pt\nMHV [12]=0"),
    ]
    mat = np.zeros((len(scorecard), len(cols)), dtype=int)
    for r_i, row in enumerate(scorecard):
        for c_i, (k, _) in enumerate(cols):
            mat[r_i, c_i] = 1 if row[k] else 0

    for r_i in range(len(scorecard)):
        for c_i in range(len(cols)):
            ok = bool(mat[r_i, c_i])
            face = "#009E73" if ok else "#D55E00"
            rect = plt.Rectangle((c_i - 0.46, r_i - 0.42), 0.92, 0.84, facecolor=face, edgecolor="white", linewidth=1.2)
            ax_a.add_patch(rect)
            ax_a.text(
                c_i,
                r_i,
                "PASS" if ok else "FAIL",
                ha="center",
                va="center",
                color="white",
                fontsize=8.0,
                fontweight="bold",
            )

    ax_a.set_xlim(-0.55, len(cols) - 0.45)
    ax_a.set_ylim(len(scorecard) - 0.5, -0.5)
    ax_a.set_xticks(range(len(cols)))
    ax_a.set_xticklabels([c[1] for c in cols], fontsize=8.5, fontweight="bold")
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(range(len(scorecard)))
    ax_a.set_yticklabels([MODEL_LABELS.get(r["model"], r["model"]) for r in scorecard], fontsize=8.8)
    ax_a.tick_params(length=0)
    for sp in ax_a.spines.values():
        sp.set_visible(False)
    ax_a.set_title("A. Multi-Probe Non-String Survival Matrix (4-pt, CEMZ, BH, SM, 5-pt)", fontsize=10.8, fontweight="bold", pad=28, loc="left")

    # Panel B1 (top right): Catch C2 polynomial degree verification (n = 2..5)
    ax_b1 = fig.add_subplot(gs[0, 1])
    lv_dict = data["catch_c2_polynomial_degree_audit"]["levels"]
    ns = np.array([2, 3, 4, 5], dtype=float)
    deg_vs = [lv_dict[f"n={int(n)}"]["deg_f_VS"] for n in ns]
    deg_het = [lv_dict[f"n={int(n)}"]["deg_f_Het"] for n in ns]
    deg_gs24 = [lv_dict[f"n={int(n)}"]["deg_gS24"] for n in ns]

    w = 0.25
    ax_b1.bar(ns - w, deg_vs, width=w, color="#0072B2", label="Type II f_VS (cap 2n-2)")
    ax_b1.bar(ns, deg_het, width=w, color="#009E73", label="Heterotic f_Het (cap 2n)")
    ax_b1.bar(ns + w, deg_gs24, width=w, color="#E69F00", label="(stu)^2 S_{2,4} (deg 2n)")

    for x0, yv, yh, yg in zip(ns, deg_vs, deg_het, deg_gs24):
        ax_b1.text(x0 - w, yv + 0.2, str(yv), ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        ax_b1.text(x0, yh + 0.2, str(yh), ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        ax_b1.text(x0 + w, yg + 0.2, str(yg), ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    ax_b1.set_xticks(ns)
    ax_b1.set_xticklabels([f"n={int(n)}" for n in ns], fontsize=8.8)
    ax_b1.set_ylim(0, 12.2)
    ax_b1.set_ylabel("cos(theta) deg", fontsize=9.0, fontweight="bold")
    ax_b1.set_title("B. Catch C2: (stu)^2 S_{2,4} Matches Heterotic 0+ Cap (2n)", fontsize=10.5, fontweight="bold", loc="left")
    ax_b1.grid(axis="y", alpha=0.25, linestyle=":")
    ax_b1.legend(loc="upper left", fontsize=7.8, frameon=True)
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)

    # Panel B2 (bottom right): CEMZ eps=1.0 min(lambda_min/s) margins across models
    ax_b2 = fig.add_subplot(gs[1, 1])
    sub_models = [r for r in scorecard if r["model"] != "NegCtrl_GR_R3_a3_0.65"]
    y_pos = np.arange(len(sub_models))
    vals = [r["cemz_min_lmin_eps1"] * 100.0 for r in sub_models]
    colors = ["#009E73" if v >= 0.0 else "#D55E00" for v in vals]
    ax_b2.barh(y_pos, vals, height=0.65, color=colors)
    ax_b2.axvline(0.0, color="#000000", linewidth=1.0)
    for y_i, v in enumerate(vals):
        ha = "left" if v >= 0.0 else "right"
        dx = 0.25 if v >= 0.0 else -0.25
        ax_b2.text(v + dx, y_i, f"{v:+.2f}", va="center", ha=ha, fontsize=7.8, fontweight="bold")

    ax_b2.set_yticks(y_pos)
    ax_b2.set_yticklabels([MODEL_LABELS.get(r["model"], r["model"]) for r in sub_models], fontsize=8.0)
    ax_b2.invert_yaxis()
    ax_b2.set_xlim(-12.5, 4.2)
    ax_b2.set_xlabel("Prong 2A 4x4 CEMZ 100 x min(lambda_min / s)  [eps_s=1.0]", fontsize=8.8, fontweight="bold")
    ax_b2.set_title("C. Catch C4: Smeared CEMZ Separates Controls & ReggeSafe Win1/2 from Literal & Win3", fontsize=9.8, fontweight="bold", loc="left")
    ax_b2.text(
        0.30,
        len(sub_models) - 1.45,
        "NegCtrl GR+R^3\noff-scale: -1148.3",
        fontsize=7.8,
        color="#D55E00",
        fontweight="bold",
        ha="left",
        va="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF6EE", edgecolor="#D55E00", linewidth=0.8),
    )
    ax_b2.grid(axis="x", alpha=0.25, linestyle=":")
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)

    out_paths: List[Path] = []
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"fig1_wave7c_unified_nonstring_verdict.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        out_paths.append(p)
    plt.close(fig)

    pdf_p = FIG_DIR / "fig1_wave7c_unified_nonstring_verdict.pdf"
    res = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf_p)], check=True, capture_output=True, text=True)
    print(res.stdout.strip())
    return out_paths


if __name__ == "__main__":
    make_figures()
