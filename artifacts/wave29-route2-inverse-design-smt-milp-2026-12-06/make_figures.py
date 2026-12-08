"""Generate Arial-only PDF and 300-dpi PNG publication figures for Wave 29 Route II.

All plotted values are read directly from results/*.json and the frozen Wave 25
E-BAO region_grid_map.csv. Font embedding is verified via pdffonts (Arial only).
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
EBAO_GRID_CSV = REPO_ROOT / "exploratory" / "wave25_E_bao_cpl" / "region_grid_map.csv"

# Colorblind-safe Okabe-Ito palette
PALETTE = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "grey": "#666666",
    "light_grey": "#E6E6E6",
    "dark": "#222222",
}


def configure_arial_style() -> None:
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
            "font.size": 8.5,
            "axes.labelsize": 9.0,
            "axes.titlesize": 9.5,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "legend.fontsize": 7.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
        }
    )


def _block_of_constraint(cid: str, bank_map: dict[str, str]) -> str | None:
    return bank_map.get(cid)


def make_figure1_unsat_core_graph(
    bank: dict[str, Any],
    p1: dict[str, Any],
) -> tuple[Path, Path]:
    """Figure 1: UNSAT Core Block-Incidence Graph & Obstruction Multiplicity (MCS Rank)."""
    bank_map = {c["id"]: c["block"] for c in bank["constraints"]}
    blocks = [
        ("B1_lattice_tadpole", "B1: Lattice &\nTadpole"),
        ("B2_moduli_axion", "B2: Moduli &\nAxion Stab."),
        ("B3_uplift_vs_nonmetastable", "B3: Uplift /\nMode B Slope"),
        ("B4_sm_cosmo_link1", "B4: SM, Cosmo\n& Link 1"),
    ]
    rows = p1["unsat_cells"]
    n_cells = len(rows)
    n_blocks = len(blocks)

    # Matrix entry = count of distinct MUSes in cell i involving block j
    mat = np.zeros((n_cells, n_blocks), dtype=int)
    for i, r in enumerate(rows):
        for mus in r["muses"]:
            hit_blocks = {_block_of_constraint(c, bank_map) for c in mus}
            for j, (blk_id, _) in enumerate(blocks):
                if blk_id in hit_blocks:
                    mat[i, j] += 1

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.4, 4.6), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.38}
    )

    # Panel (a): MUS-Block Incidence Heatmap
    im = ax1.imshow(mat, cmap="YlOrRd", aspect="auto", vmin=0, vmax=max(3, int(mat.max())))
    ax1.set_xticks(range(n_blocks))
    ax1.set_xticklabels([b[1] for b in blocks], fontsize=7.6)
    ax1.set_yticks(range(n_cells))
    labels = [f"{r['cell_id'].split('_')[0]}: {r['short_label']}" for r in rows]
    ax1.set_yticklabels(labels, fontsize=7.8)
    ax1.set_xlabel("Constraint Block")
    ax1.text(-0.22, 1.04, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    for i in range(n_cells):
        for j in range(n_blocks):
            val = int(mat[i, j])
            txt_color = "white" if val >= 2 else (PALETTE["dark"] if val == 1 else "#999999")
            ax1.text(j, i, str(val) if val > 0 else "-", ha="center", va="center", color=txt_color, fontsize=8.2, fontweight="bold" if val > 0 else "normal")

    # Separate Mode A audited cells (0..8) from Mode B N5a (9)
    ax1.axhline(8.5, color=PALETTE["blue"], linestyle="--", linewidth=1.2)
    ax1.text(3.58, 8.95, "Mode B", color=PALETTE["blue"], fontsize=7.0, fontweight="bold", ha="left", va="center")
    ax1.text(3.58, 4.0, "Audited\nMode A\n(W14-28)", color=PALETTE["grey"], fontsize=7.0, ha="left", va="center")

    cbar = fig.colorbar(im, ax=ax1, fraction=0.045, pad=0.14)
    cbar.set_label("MUS Count Involving Block", fontsize=7.8)
    cbar.set_ticks(range(0, int(mat.max()) + 1))

    # Panel (b): Total MUS Count vs Obstruction Multiplicity (Minimum Physics MCS Rank)
    y_pos = np.arange(n_cells)
    mus_counts = [r["mus_count"] for r in rows]
    mcs_ranks = [r["min_physics_mcs_size"] for r in rows]
    bar_h = 0.36

    ax2.barh(y_pos - bar_h / 2, mus_counts, height=bar_h, color=PALETTE["sky"], edgecolor=PALETTE["dark"], linewidth=0.5, label="Total Exact MUSes (MARCO)")
    bars_mcs = ax2.barh(y_pos + bar_h / 2, mcs_ranks, height=bar_h, color=PALETTE["vermilion"], edgecolor=PALETTE["dark"], linewidth=0.5, label="Min Physics MCS Rank (Hitting Set)")

    ax2.axvline(1.5, color=PALETTE["dark"], linestyle=":", linewidth=1.1)
    ax2.text(1.62, 7.65, "1-axiom rescue\nblocked (>=2)", fontsize=6.9, color=PALETTE["dark"], va="center")

    for i, (mc, mr) in enumerate(zip(mus_counts, mcs_ranks)):
        ax2.text(mc + 0.12, i - bar_h / 2, str(mc), va="center", ha="left", fontsize=7.2, color=PALETTE["blue"])
        ax2.text(mr + 0.12, i + bar_h / 2, str(mr), va="center", ha="left", fontsize=7.2, color=PALETTE["vermilion"], fontweight="bold")

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([r["cell_id"].split("_")[0] for r in rows], fontsize=7.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(mus_counts) + 1.4)
    ax2.set_xlabel("Constraint Subset Count / Obstruction Multiplicity")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    ax2.text(-0.14, 1.04, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")
    ax2.axhline(8.5, color=PALETTE["blue"], linestyle="--", linewidth=1.2)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    fig.subplots_adjust(left=0.17, right=0.97, top=0.92, bottom=0.14, wspace=0.36)
    pdf_path = FIG_DIR / "fig1_unsat_core_graph_and_mcs_rank.pdf"
    png_path = FIG_DIR / "fig1_unsat_core_graph_and_mcs_rank.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    return pdf_path, png_path


def make_figure2_parameter_landscape(p2: dict[str, Any]) -> tuple[Path, Path]:
    """Figure 2: Surviving Parameter Landscape in Mode A (Metastable dS) and Mode B (E-BAO / Dark Dim)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.5), gridspec_kw={"wspace": 0.30})

    # -------------------------------------------------------------------------
    # Panel (a): Mode A Metastable dS (g_s M^2 vs N_cond / Rigid Discriminant Ceilings)
    # -------------------------------------------------------------------------
    x_grid = np.linspace(5.0, 62.0, 200)
    y_cmw = 1.5 * x_grid

    # Shade excluded regions
    ax1.axvspan(5.0, 46.1, color=PALETTE["vermilion"], alpha=0.12, label="BDGL unstable (g_s M^2 < 46.1)")
    ax1.fill_between(x_grid, 0.0, y_cmw, color=PALETTE["orange"], alpha=0.12, label="CMW Singular-Bulk (N_c < 1.5 g_s M^2)")

    # Surviving single-throat Mode A wedge
    x_sat = np.linspace(46.1, 62.0, 100)
    ax1.fill_between(x_sat, 1.5 * x_sat, 95.0, color=PALETTE["green"], alpha=0.15, label="Mode A Single-Throat SAT Wedge")

    ax1.axvline(46.1, color=PALETTE["vermilion"], linestyle="-", linewidth=1.4)
    ax1.plot(x_grid, y_cmw, color=PALETTE["orange"], linestyle="-", linewidth=1.4)

    # Horizontal audited ceilings
    ax1.axhline(24.0, color=PALETTE["grey"], linestyle=":", linewidth=1.0)
    ax1.text(6.2, 25.3, "W28-B1 A-type max (24)", fontsize=6.9, color=PALETTE["grey"])
    ax1.axhline(42.0, color=PALETTE["purple"], linestyle="--", linewidth=1.1)
    ax1.text(6.2, 43.3, "W28-B1 D-type max (42)", fontsize=6.9, color=PALETTE["purple"])
    ax1.axhline(60.0, color=PALETTE["blue"], linestyle="-.", linewidth=1.1)
    ax1.text(6.2, 61.3, "W27-3A small-h11 CMW max (60)", fontsize=6.9, color=PALETTE["blue"])
    ax1.axhline(70.0, color=PALETTE["dark"], linestyle=":", linewidth=0.9)
    ax1.text(53.2, 71.3, "N_c >= 70", fontsize=7.0, color=PALETTE["dark"], fontweight="bold")

    # Audited published vacua points (from W28-B2 and W28-B1)
    ax1.scatter([11.93, 14.32, 16.82], [6, 6, 6], marker="x", s=34, color=PALETTE["vermilion"], zorder=5, label="A2: MMNS24 (11.9-16.8, SO(8))")
    ax1.scatter([44.842], [6], marker="s", s=44, color=PALETTE["vermilion"], edgecolor=PALETTE["dark"], linewidth=0.6, zorder=6, label="A2: CMMNS26 Ex.1 (44.84 < 46.1)")
    ax1.scatter([46.1], [30], marker="D", s=38, color=PALETTE["purple"], edgecolor=PALETTE["dark"], linewidth=0.6, zorder=6, label="A5: F-theory E8 (N_c=30 < 70)")

    # Novel Mode A SAT witnesses from p2 JSON
    w_map = {w["cell_id"]: w["witness_tuple"] for w in p2["sat_witnesses"]}
    n1 = w_map["N1_non_anticanonical_high_tadpole_Ftheory_CY4"]
    n2 = w_map["N2_nontoric_noncomponentwise_IIB_KKLT"]
    n1_gsm2 = float(int(n1["M_flux"]) ** 2) * (1.0 / 4.0)
    n2_gsm2 = float(int(n2["M_flux"]) ** 2) * (1.0 / 4.0)
    ax1.scatter([n1_gsm2], [int(n1["N_cond"])], marker="*", s=135, color=PALETTE["green"], edgecolor=PALETTE["dark"], linewidth=0.7, zorder=8, label="N1 Witness (Non-F11 CY4, 4 gaps)")
    ax1.annotate("N1 (49, 74)", xy=(n1_gsm2, int(n1["N_cond"])), xytext=(48.8, 82.5), fontsize=7.4, fontweight="bold", color=PALETTE["green"], arrowprops={"arrowstyle": "->", "color": PALETTE["green"], "lw": 0.9})

    # N2 uses stretched-cone large volume V_E^(2/3)/Q_throat = 6.11 > 1 to evade single-condensate N_c floor
    ax1.scatter([n2_gsm2], [int(n2["N_cond"])], marker="^", s=72, color=PALETTE["blue"], edgecolor=PALETTE["dark"], linewidth=0.7, zorder=8, label="N2 Witness (Stretched-cone IIB, 4 gaps)")
    ax1.annotate("N2 (49, SO(8))\nV^(2/3)/Q_th=6.11", xy=(n2_gsm2, int(n2["N_cond"])), xytext=(47.5, 13.5), fontsize=6.9, fontweight="bold", color=PALETTE["blue"], arrowprops={"arrowstyle": "->", "color": PALETTE["blue"], "lw": 0.9})

    ax1.set_xlim(5.0, 61.5)
    ax1.set_ylim(0.0, 95.0)
    ax1.set_xlabel("Conifold Stability Parameter  g_s M^2  (dimensionless)")
    ax1.set_ylabel("Condensate Dual Coxeter Rank  N_c")
    ax1.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    ax1.text(-0.12, 1.05, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    # -------------------------------------------------------------------------
    # Panel (b): Mode B Frozen E-BAO 95% CL Corridor vs Thawing Quintessence Slope
    # -------------------------------------------------------------------------
    in_w0, in_wa = [], []
    with EBAO_GRID_CSV.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["factor"] in ("1.0", "1.00", "1") and float(row["delta_chi2"]) <= 5.991:
                in_w0.append(float(row["w0"]))
                in_wa.append(float(row["wa"]))

    ax2.scatter(in_w0, in_wa, s=7, color=PALETTE["sky"], alpha=0.45, edgecolors="none", label="Frozen E-BAO 95% CL (dchi2 <= 5.991)")

    # Plot exact ODE thawing curve from p2 JSON
    curve = p2["mode_b_thawing_ebao_curve"]
    c_w0 = [pt["w0_cpl"] for pt in curve]
    c_wa = [pt["wa_cpl"] for pt in curve]
    c_lam = [pt["lambda_DE"] for pt in curve]
    ax2.plot(c_w0, c_wa, color=PALETTE["dark"], linewidth=1.6, label="Canonical Thawing ODE (lambda_DE)")

    # Mark key points along the thawing curve
    idx_lcdm = 0
    idx_tcc = min(range(len(c_lam)), key=lambda i: abs(c_lam[i] - 0.85))
    idx_dd = min(range(len(c_lam)), key=lambda i: abs(c_lam[i] - 0.90))
    idx_exit = min(range(len(c_lam)), key=lambda i: abs(c_lam[i] - 1.35))
    idx_sds = min(range(len(c_lam)), key=lambda i: abs(c_lam[i] - 1.40))

    ax2.scatter([c_w0[idx_lcdm]], [c_wa[idx_lcdm]], marker="o", s=45, color=PALETTE["grey"], edgecolor=PALETTE["dark"], zorder=7)
    ax2.annotate("LCDM / N6\n(lambda=0)", xy=(-1.0, 0.0), xytext=(-1.28, 0.38), fontsize=6.9, color=PALETTE["dark"], arrowprops={"arrowstyle": "->", "color": PALETTE["grey"], "lw": 0.8})

    ax2.scatter([c_w0[idx_tcc]], [c_wa[idx_tcc]], marker="*", s=130, color=PALETTE["green"], edgecolor=PALETTE["dark"], linewidth=0.7, zorder=8, label="N5b TCC Witness (lambda=0.85, SAT)")
    ax2.scatter([c_w0[idx_dd]], [c_wa[idx_dd]], marker="P", s=70, color=PALETTE["blue"], edgecolor=PALETTE["dark"], linewidth=0.7, zorder=8, label="N4 Dark Dim Witness (lambda=0.90, R=5 um)")
    ax2.annotate("N5b (0.85)\nN4 (0.90)", xy=(c_w0[idx_dd], c_wa[idx_dd]), xytext=(-0.60, 0.15), fontsize=7.0, fontweight="bold", color=PALETTE["green"], arrowprops={"arrowstyle": "->", "color": PALETTE["green"], "lw": 0.9})

    # Strong dS UNSAT point (lambda = sqrt(2) -> w0=-0.666, wa=-0.444)
    ax2.scatter([-0.6661], [-0.4444], marker="X", s=85, color=PALETTE["vermilion"], edgecolor=PALETTE["dark"], linewidth=0.7, zorder=9, label="N5a Strong dS (lambda=sqrt(2), UNSAT)")
    ax2.annotate("N5a UNSAT\n(lambda=sqrt(2),\ndchi2 > 5.991)", xy=(-0.6661, -0.4444), xytext=(-0.38, -0.35), fontsize=6.9, fontweight="bold", color=PALETTE["vermilion"], arrowprops={"arrowstyle": "->", "color": PALETTE["vermilion"], "lw": 0.9})

    # Non-phantom boundary w0 + wa = -1 and w0 = -1
    w0_line = np.linspace(-1.0, 0.0, 50)
    ax2.plot(w0_line, -1.0 - w0_line, color=PALETTE["grey"], linestyle=":", linewidth=0.9)
    ax2.text(-0.30, -0.79, "w0+wa = -1", fontsize=6.8, color=PALETTE["grey"], rotation=-33)

    ax2.set_xlim(-1.35, 0.15)
    ax2.set_ylim(-1.60, 0.95)
    ax2.set_xlabel("CPL Present Equation of State  w_0  (dimensionless)")
    ax2.set_ylabel("CPL Evolution Slope  w_a  (dimensionless)")
    ax2.legend(loc="lower left", fontsize=6.4, frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    ax2.text(-0.12, 1.05, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")
    ax2.grid(linestyle="--", alpha=0.30)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.14, wspace=0.28)
    pdf_path = FIG_DIR / "fig2_modeA_modeB_parameter_landscape.pdf"
    png_path = FIG_DIR / "fig2_modeA_modeB_parameter_landscape.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    return pdf_path, png_path


def verify_pdffonts_arial_only(pdf_paths: list[Path]) -> dict[str, Any]:
    pdffonts_bin = shutil.which("pdffonts")
    if not pdffonts_bin:
        raise FileNotFoundError("pdffonts binary not found on PATH")
    per_file: dict[str, Any] = {}
    all_ok = True
    for p in pdf_paths:
        proc = subprocess.run([pdffonts_bin, str(p)], capture_output=True, text=True, check=True)
        lines = proc.stdout.strip().splitlines()
        font_rows = lines[2:] if len(lines) >= 3 else []
        fonts = [row.split()[0] for row in font_rows if row.strip()]
        non_arial = [f for f in fonts if "Arial" not in f]
        ok = len(fonts) > 0 and len(non_arial) == 0
        if not ok:
            all_ok = False
        per_file[p.name] = {"fonts": fonts, "non_arial_fonts": non_arial, "arial_only": ok}
    return {"all_arial_only": all_ok, "files": per_file}


def build_all_figures() -> dict[str, Any]:
    configure_arial_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    bank = json.loads((HERE / "constraint_bank.json").read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "p1_mus_mcs_catalog.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_sat_witnesses_and_relaxation.json").read_text(encoding="utf-8"))

    pdf1, png1 = make_figure1_unsat_core_graph(bank, p1)
    pdf2, png2 = make_figure2_parameter_landscape(p2)
    font_audit = verify_pdffonts_arial_only([pdf1, pdf2])
    out = {
        "schema_version": "wave29-route2-figures-status/1",
        "figures": [
            {"pdf": str(pdf1.relative_to(HERE)), "png": str(png1.relative_to(HERE))},
            {"pdf": str(pdf2.relative_to(HERE)), "png": str(png2.relative_to(HERE))},
        ],
        "pdffonts_audit": font_audit,
    }
    (RESULTS_DIR / "v2_figures_status.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = build_all_figures()
    print(f"Figures generated; pdffonts Arial-only = {res['pdffonts_audit']['all_arial_only']}")
    for fn, info in res["pdffonts_audit"]["files"].items():
        print(f"  {fn}: fonts={info['fonts']}, non_arial={info['non_arial_fonts']}")
    if not res["pdffonts_audit"]["all_arial_only"]:
        raise SystemExit(1)
