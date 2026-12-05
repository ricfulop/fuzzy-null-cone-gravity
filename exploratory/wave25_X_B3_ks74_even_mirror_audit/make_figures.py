"""Publication-grade 300-dpi Arial-only 4-panel figure for X25-B3-KS74-MIRROR."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_b3_ks74_mirror_audit.png"
PDF_PATH = FIG_DIR / "x25_b3_ks74_mirror_audit.pdf"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run([PDFFONTS_BIN, str(pdf_path)], capture_output=True, text=True, check=True)
    fonts = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    if not fonts:
        raise AssertionError("No fonts detected in PDF")
    for f in fonts:
        if not f.split("+")[-1].startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {f}")
    return fonts


def make_figure() -> dict:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    geom = summary["mirror_geometry_exact"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.labelsize": 9.2,
            "axes.titlesize": 10.0,
            "legend.fontsize": 7.6,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.0), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Exhaustive 1/15 Support-Minimality Table (max normal order on 3 smooth bad orbits)
    ax = axes[0, 0]
    table = geom["minimality_1_of_15_proof"]["all_15_candidates_table"]
    labels = [str(tuple(row["monomial"])) for row in table]
    max_ord = [max(row["orders_on_3_bad_orbits"]) for row in table]
    colors = ["#009E73" if row["passes"] else "#D55E00" for row in table]
    y_pos = np.arange(len(table))
    ax.barh(y_pos, max_ord, color=colors, edgecolor="black", lw=0.6, height=0.72)
    ax.axvline(1.5, color="#0072B2", ls="--", lw=1.3, label="Smoothness threshold (max order <= 1)")
    for i, (mval, row) in enumerate(zip(max_ord, table)):
        tag = f" {row['orders_on_3_bad_orbits']} [UNIQUE PASS]" if row["passes"] else f" {row['orders_on_3_bad_orbits']}"
        x_txt = 1.60 if row["passes"] else mval + 0.18
        ax.text(x_txt, i, tag, va="center", ha="left", fontsize=6.8,
                fontweight="bold" if row["passes"] else "normal",
                color="#006644" if row["passes"] else "#333333")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 17.5)
    ax.set_xlabel("Max normal vanishing order across 3 smooth bad orbits (ranks 3, 4, 4)")
    ax.set_title("A. Exhaustive 1/15 Support-Minimality Proof (fixed \\ M5)", fontweight="bold", loc="left")
    ax.grid(True, axis="x", ls=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel B: 84 Toric Orbits Smoothness Partition & 100-Point T-Action Breakdown
    ax = axes[0, 1]
    cats = [
        "Indep. affine\ncolumns",
        "Unique normal\nlinear term",
        "Zero-monomial\nrelation",
        "Circuit prod.\n!= 1 (2-cone)",
    ]
    cnts = [75, 5, 3, 1]
    bar_cols = ["#0072B2", "#009E73", "#E69F00", "#CC79A7"]
    x_pos = np.arange(len(cats))
    bars = ax.bar(x_pos, cnts, color=bar_cols, edgecolor="black", lw=0.7, width=0.58)
    for b, v in zip(bars, cnts):
        ax.text(b.get_x() + b.get_width() / 2.0, v + 1.5, str(v), ha="center", va="bottom",
                fontsize=9.0, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylim(0, 88)
    ax.set_ylabel("Number of toric orbits (total = 84)")
    ax.set_title("B. 84/84 Toric Orbit Unit-Witness Partition (0 Mismatches)", fontweight="bold", loc="left")
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    summary_box = (
        "KS_74_4_04 Dual Polytope & Fans:\n"
        "  100 lattice pts = 18 fixed + 41 T-pairs\n"
        "  Fans: 15 src / 16 tgt (13 shared, vol 34)\n"
        "  Orbits: 77 src / 81 tgt / 74 shared (84 union)\n"
        "  Singular strata: 16 src / 18 tgt (19 union)\n"
        "  Compulsory M5: 3 fixed + 1 pair (all 19 strata)"
    )
    ax.text(
        0.97, 0.94, summary_box, transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F7F9FC", edgecolor="#666666", lw=0.8),
    )

    # Panel C: Critical 2-Cone A3 Sign-Branch Splitting on Unit Circle |s| = 1
    ax = axes[1, 0]
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), color="#999999", lw=1.0, ls="--", zorder=1)
    ax.axhline(0, color="#CCCCCC", lw=0.7, zorder=0)
    ax.axvline(0, color="#CCCCCC", lw=0.7, zorder=0)

    # Negative branch (b=-7): s in {1, -1, i, -i}
    ax.scatter([1.0, -1.0], [0.0, 0.0], s=110, color="#009E73", edgecolor="black", zorder=5,
               label="Neg. branch (b=-7): Fixed A3 pts (1,1) & (-1,-1)")
    ax.scatter([0.0, 0.0], [1.0, -1.0], s=95, marker="s", color="#0072B2", edgecolor="black", zorder=5,
               label="Neg. branch (b=-7): Exchanged A3 pair {(i,-i),(-i,i)}")
    # Positive branch (b=+7): s = exp(i*(2k+1)*pi/4)
    ang_pos = np.array([np.pi / 4, 3 * np.pi / 4, -3 * np.pi / 4, -np.pi / 4])
    ax.scatter(np.cos(ang_pos), np.sin(ang_pos), s=95, marker="D", color="#D55E00", edgecolor="black", zorder=5,
               label="Pos. branch (b=+7): 0 fixed, 2 exchanged A3 pairs")

    # Exchanged pair arrows
    ax.annotate("", xy=(0.0, -0.88), xytext=(0.0, 0.88),
                arrowprops=dict(arrowstyle="<->", color="#0072B2", lw=1.2, ls=":"))
    ax.annotate("", xy=(0.66, -0.66), xytext=(0.66, 0.66),
                arrowprops=dict(arrowstyle="<->", color="#D55E00", lw=1.1, ls=":"))
    ax.annotate("", xy=(-0.66, -0.66), xytext=(-0.66, 0.66),
                arrowprops=dict(arrowstyle="<->", color="#D55E00", lw=1.1, ls=":"))

    ax.text(1.06, 0.12, "(1, 1)\nJ: (+1)x3,\n(-1)x1", fontsize=7.2, fontweight="bold", color="#006644", ha="left", va="bottom")
    ax.text(-1.06, 0.12, "(-1, -1)\nJ: (-1)x3,\n(+1)x1", fontsize=7.2, fontweight="bold", color="#006644", ha="right", va="bottom")
    ax.text(0.08, 1.07, "(i, -i)", fontsize=7.3, color="#0072B2", ha="left")
    ax.text(0.08, -1.09, "(-i, i)", fontsize=7.3, color="#0072B2", ha="left")

    ax.set_xlim(-1.82, 1.82)
    ax.set_ylim(-1.85, 1.35)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Re(s) on critical 2-cone (t = s^-1, u1^4 + u2^2 + Morse)")
    ax.set_ylabel("Im(s)")
    ax.set_title("C. Exact Sign-Branch Splitting of 4 Isolated A3 Singularities", fontweight="bold", loc="left")
    ax.legend(loc="lower center", fontsize=6.9, frameon=True, framealpha=0.94)

    # Panel D: Discriminant Locus Ratio & Log-Hessian Saddle Geometry
    ax = axes[1, 1]
    u_grid = np.linspace(-1.0, 1.0, 200)
    v_grid = np.linspace(-1.0, 1.0, 200)
    U_g, V_g = np.meshgrid(u_grid, v_grid)
    # Normalized quadratic form Q(u, v) = (1/2) [u, v] [[168, 168], [168, -56]] [u, v]^T
    Q = 84.0 * U_g**2 + 168.0 * U_g * V_g - 28.0 * V_g**2
    cs = ax.contourf(U_g, V_g, Q, levels=18, cmap="RdBu_r", alpha=0.82)
    ax.contour(U_g, V_g, Q, levels=[0.0], colors=["black"], linewidths=1.6)
    cbar = fig.colorbar(cs, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Quadratic form (1/2) x^T H x", fontsize=8.0)
    ax.scatter([0.0], [0.0], s=70, color="yellow", edgecolor="black", zorder=6)
    ax.text(
        0.04, 0.95,
        "Exact Tangent Log-Hessian (derived from M6[:4]):\n"
        "  H = [[168, 168], [168, -56]]\n"
        "  det(H) = -37632 = -2^8 * 3 * 7^2 < 0 (saddle)\n"
        "  Circuit: (8, -7, -7, 6), idx = 4\n"
        "  Disc: a^8 c^6 / b^14 = (884736/823543)^2\n"
        "  Unit witness: 1 != 1.15413... (smooth)",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#444444", alpha=0.92),
    )
    ax.set_xlabel("Tangent log-coordinate delta ln(s)")
    ax.set_ylabel("Tangent log-coordinate delta ln(t)")
    ax.set_title("D. Critical 2-Cone Saddle Hessian (det = -37632) & Discriminant", fontweight="bold", loc="left")

    fig.suptitle(
        "X25-B3-KS74-MIRROR Exact Algebraic Geometry Audit (CONFIRMED-WITH-MINOR-NOTES: 0C/0M/2m, 20 Lean Thms)",
        fontsize=11.4,
        fontweight="bold",
        y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "dpi": 300,
        "pdf_fonts": fonts,
        "pdf_path": str(PDF_PATH),
        "png_path": str(PNG_PATH),
    }


if __name__ == "__main__":
    print(json.dumps(make_figure(), indent=2, sort_keys=True))
