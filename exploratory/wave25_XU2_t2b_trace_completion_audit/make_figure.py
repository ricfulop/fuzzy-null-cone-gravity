"""Publication-quality 300-dpi Arial-only 2-panel audit figure for X-U2-T2b."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

from verdict import load_json_strict

HERE = Path(__file__).resolve().parent
RESULTS_PATH = HERE / "results.json"
PDF_PATH = HERE / "figure_u2t2b_audit.pdf"
PNG_PATH = HERE / "figure_u2t2b_audit.png"


def build_figure(results: dict[str, Any] | None = None) -> tuple[Path, Path]:
    if results is None:
        results = load_json_strict(RESULTS_PATH)

    p2 = results["probes"]["P2"]
    p3 = results["probes"]["P3"]
    p4 = results["probes"]["P4"]["mutations"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.default": "regular",
        }
    )

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.6, 5.4),
        gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.30},
    )

    # ------------------------------------------------------------------
    # Panel A: 65-dps From-Scratch Verification & Live Mutations
    # ------------------------------------------------------------------
    floor_eps = 1e-67

    def _cl(v: float) -> float:
        return max(floor_eps, float(v))

    items = [
        ("P2: TT decoupling (65 dps)", _cl(p2["max_fresh_tt_diff"]), "pass"),
        ("P2: Zero-import vs target", _cl(p2["max_scratch_diff"]), "pass"),
        ("P2: Fresh non-TT grav Ward", _cl(p2["max_fresh_grav_ward"]), "pass"),
        ("P2: Exact analytic rg op", _cl(p2["max_analytic_rg_err"]), "pass"),
        ("P2: Exact analytic rf/rc op", _cl(p2["max_analytic_rf_rc_err"]), "pass"),
        ("P2: Fresh photon U(1) Ward", _cl(p2["max_fresh_phot_ward"]), "pass"),
        ("P3: Cond(AtA) exact rel diff", _cl(p3["cond_rel_diff"]), "pass"),
        ("P3: 126-cfg fit resid (50 dps)", _cl(p3["fit_residual_norm"]), "pass"),
        ("P4: Common shift (5,5,1) grav", _cl(p4["common_shift_5_5_1"]["grav_ward"]), "null"),
        ("P4: Nullspace (3/2,1,0) grav", _cl(p4["grav_nullspace_3over2_1_0"]["grav_ward"]), "null"),
        ("P4: Nullspace (3/2,1,0) phot", _cl(p4["grav_nullspace_3over2_1_0"]["phot_ward"]), "mut"),
        ("P4: Drop cG (1,1,0) grav", _cl(p4["drop_cG_110"]["grav_ward"]), "mut"),
        ("P4: Drop cF (0,1,1) grav", _cl(p4["drop_cF_011"]["grav_ward"]), "mut"),
    ]

    labels = [x[0] for x in items]
    vals = [x[1] for x in items]
    kinds = [x[2] for x in items]
    y = np.arange(len(items))

    colors = {"pass": "#1f6aa5", "null": "#1b8a5a", "mut": "#c0392b"}
    ax1.barh(y, vals, height=0.64, color=[colors[k] for k in kinds], edgecolor="#222222", linewidth=0.55, zorder=3)
    ax1.set_xscale("log")
    ax1.set_xlim(1e-68, 1e14)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.invert_yaxis()
    ax1.axvline(1e-40, color="#222222", linestyle="--", linewidth=1.1, zorder=4)
    ax1.text(8e-40, 0.35, "Gate tol\n1e-40", fontsize=7.8, color="#222222", va="top", ha="left", zorder=5)
    ax1.grid(axis="x", which="major", linestyle=":", alpha=0.45, zorder=0)
    ax1.set_xlabel("Residual or mutation magnitude (log scale)", fontsize=9.0, fontweight="bold")
    ax1.set_title("A. 65-dps From-Scratch Checks & Coefficient Mutations", fontsize=10.0, fontweight="bold", pad=10)

    for yi, v, k in zip(y, vals, kinds):
        ax1.text(
            v * 3.0,
            yi,
            f"{v:.2e}",
            va="center",
            ha="left",
            fontsize=7.3,
            color="#111111",
            fontweight="bold" if k == "mut" else "normal",
            zorder=6,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5, "alpha": 0.88},
        )

    ax1.legend(
        handles=[
            mpatches.Patch(facecolor="#1f6aa5", edgecolor="#222222", label="PASS (< 1e-40)"),
            mpatches.Patch(facecolor="#1b8a5a", edgecolor="#222222", label="Exact nullspace (< 1e-55)"),
            mpatches.Patch(facecolor="#c0392b", edgecolor="#222222", label="Mutation caught (> 1e2)"),
        ],
        loc="upper right",
        fontsize=7.5,
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc",
    )

    # ------------------------------------------------------------------
    # Panel B: (d = cF - cC, cG) Parameter Space & Conditioning Geometry
    # ------------------------------------------------------------------
    d_grid = np.linspace(-0.35, 0.85, 200)
    cg_grav = 1.0 - 2.0 * d_grid  # 2d + cG = 1 (graviton-only nullspace)

    ax2.plot(d_grid, cg_grav, color="#1f6aa5", linewidth=2.2, label="Graviton Ward: 2d + cG = 1", zorder=3)
    ax2.axvline(0.0, color="#1b8a5a", linewidth=2.2, linestyle="-", label="Photon U(1) Ward: d = cF - cC = 0", zorder=3)

    # Plot unique intersection (0, 1) and key test points
    ax2.scatter([0.0], [1.0], s=110, color="#d97706", edgecolor="#111111", linewidth=1.2, zorder=6, label="Unique completed (d=0, cG=1)")
    ax2.scatter([0.0], [0.0], s=75, marker="X", color="#c0392b", edgecolor="#111111", linewidth=0.8, zorder=6, label="Truncated port (0, 0): grav FAIL")
    ax2.scatter([0.5], [0.0], s=75, marker="s", color="#7c3aed", edgecolor="#111111", linewidth=0.8, zorder=6, label="(3/2, 1, 0): grav OK, phot FAIL")

    ax2.annotate("Unique solution\n(d=0, cG=1)\ncond(AtA) = 54.503", xy=(0.0, 1.0), xytext=(0.24, 1.24),
                 fontsize=7.9, fontweight="bold", color="#92400e",
                 arrowprops={"arrowstyle": "->", "color": "#92400e", "lw": 1.1},
                 bbox={"facecolor": "#fef3c7", "edgecolor": "#d97706", "pad": 2.5}, zorder=7)
    ax2.annotate("Truncated (0, 0)\ngrav Ward = 850.1", xy=(0.0, 0.0), xytext=(-0.33, 0.36),
                 fontsize=7.6, color="#7f1d1d",
                 arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.1},
                 bbox={"facecolor": "#fee2e2", "edgecolor": "#c0392b", "pad": 2.0}, zorder=7)
    ax2.annotate("Graviton-only\nnullspace (0.5, 0)\nphot Ward > 1e6", xy=(0.5, 0.0), xytext=(0.41, 0.56),
                 fontsize=7.6, color="#4c1d95",
                 arrowprops={"arrowstyle": "->", "color": "#7c3aed", "lw": 1.0},
                 bbox={"facecolor": "#ede9fe", "edgecolor": "#7c3aed", "pad": 2.0}, zorder=7)

    ax2.set_xlim(-0.35, 0.85)
    ax2.set_ylim(-0.75, 1.75)
    ax2.grid(True, linestyle=":", alpha=0.5, zorder=0)
    ax2.set_xlabel("Fermion minus contact trace weight  d = cF - cC", fontsize=9.0, fontweight="bold")
    ax2.set_ylabel("Photon hgg trace weight  cG", fontsize=9.0, fontweight="bold")
    ax2.set_title("B. Exact (d, cG) Identification & Nullspace Intersection", fontsize=10.0, fontweight="bold", pad=10)
    ax2.legend(loc="lower left", fontsize=7.3, frameon=True, facecolor="white", edgecolor="#cccccc")

    fig.suptitle(
        "X-U2-T2b Cross-Family Audit (swift-quasar c73b2188) -- AUDIT_CONFIRMED_WITH_MINOR_NOTES (0C/0M/4m/6P/2O)",
        fontsize=10.5,
        fontweight="bold",
        y=0.98,
    )
    fig.subplots_adjust(left=0.20, right=0.98, top=0.87, bottom=0.14, wspace=0.30)

    fig.savefig(PDF_PATH, format="pdf", dpi=300)
    fig.savefig(PNG_PATH, format="png", dpi=300)
    plt.close(fig)
    return PDF_PATH, PNG_PATH


if __name__ == "__main__":
    pdf, png = build_figure()
    print(f"FIGURE_DONE: {pdf.name} ({pdf.stat().st_size} B), {png.name} ({png.stat().st_size} B)")
