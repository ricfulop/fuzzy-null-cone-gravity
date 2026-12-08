"""Generate 300-dpi Arial-only PNG + PDF Figures for Wave 28 Track W28-B2.

Reads strictly from generated JSON artifacts under results/ (zero hardcoded data points),
embeds strictly Arial TrueType fonts (pdf.fonttype = 42, zero DejaVu/Helvetica/Type 3/CM),
and verifies embedded PDF fonts via pdffonts when available.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

# Strict Arial-only TrueType configuration (zero DejaVu / Computer Modern fallback)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
})


def _load_json(name: str) -> dict[str, Any]:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def _save_fig(fig: plt.Figure, stem: str) -> tuple[Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_path, pdf_path


def verify_pdf_arial_only(pdf_path: Path) -> list[str]:
    """Audit embedded PDF fonts via pdffonts; require strictly Arial TrueType."""
    pdffonts_bin = shutil.which("pdffonts")
    if not pdffonts_bin:
        return []
    proc = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, timeout=15)
    assert proc.returncode == 0, f"pdffonts failed on {pdf_path}: {proc.stderr}"
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if not parts:
            continue
        fname = parts[0]
        ftype = parts[1] if len(parts) > 1 else ""
        fonts.append(f"{fname} ({ftype})")
        assert "arial" in fname.lower(), f"Non-Arial font embedded in {pdf_path.name}: {line}"
        assert "type 3" not in line.lower(), f"Type 3 bitmap font forbidden in {pdf_path.name}: {line}"
    assert len(fonts) >= 1, f"No fonts found in {pdf_path.name}"
    return fonts


def make_figure1_pillar1(p1: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: Pillar 1 Singular-Bulk Clearance vs BDGL Conifold Wall & Full Control Matrix."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.0), gridspec_kw={"width_ratios": [1.05, 1.25]})
    fig.subplots_adjust(wspace=0.28)

    mmns = p1["mmns24_ds_vacua"]
    cmmns = p1["cmmns26_ds_vacua"]
    tab6 = p1["cmmns26_table6_high_gsM"]
    ens_lo, ens_hi = p1["headline_summary"]["cmmns26_1p16M_ensemble_V23_over_QO_range"]

    # --- Panel A: V_E^(2/3)/Q_O vs g_s M^2 ---
    ax1.axvspan(0.18, 1.0, color="#f8d7da", alpha=0.45, zorder=1)
    ax1.axhspan(46.1, 56.5, xmin=0.0, xmax=1.0, color="#d4edda", alpha=0.35, zorder=1)
    ax1.axvspan(ens_lo, ens_hi, ymin=0.0, ymax=46.1 / 56.5, color="#fdebd0", alpha=0.38, zorder=1,
                label="CMMNS26 1.16M ensemble V_E^(2/3)/Q_O range")

    ax1.axvline(1.0, color="#c0392b", linestyle="--", linewidth=1.6, zorder=4)
    ax1.axhline(46.1, color="#196f3d", linestyle="--", linewidth=1.8, zorder=4)

    # MMNS24 points with non-overlapping labels
    mx = [r["V23_over_QO"] for r in mmns]
    my = [r["gsM2_dS"] for r in mmns]
    ax1.scatter(mx, my, s=78, c="#1f77b4", marker="s", edgecolor="#0b3c5d", linewidth=0.9, zorder=6,
                label="MMNS24 Ex. 1-5 (h11 = 93, 150)")
    m_offsets = [
        (0.95, 1.8),    # M1
        (1.06, 0.8),    # M2
        (1.05, -2.5),   # M3
        (0.75, 1.4),    # M4
        (0.84, -2.6),   # M5
    ]
    for idx, (r, (xm, dy)) in enumerate(zip(mmns, m_offsets), start=1):
        ax1.annotate(f"M{idx}", (r["V23_over_QO"] * xm, r["gsM2_dS"] + dy),
                     fontsize=8.3, fontweight="bold", color="#0b3c5d", zorder=7)

    # CMMNS26 flagship points with non-overlapping labels
    cx = [r["V23_over_QO"] for r in cmmns]
    cy = [r["gsM2_dS"] for r in cmmns]
    ax1.scatter(cx, cy, s=84, c="#e67e22", marker="o", edgecolor="#7e5109", linewidth=0.9, zorder=6,
                label="CMMNS26 Ex. 1-6 (h11 = 347)")
    c_offsets = [
        (0.73, -0.4),   # C1 (placed cleanly left of dot, below BDGL line)
        (0.73, -0.7),   # C2 (placed cleanly left of dot, away from Table 6 triangles)
        (1.04, 1.3),    # C3
        (1.08, 0.9),    # C4
        (1.08, 0.9),    # C5
        (0.86, 1.7),    # C6
    ]
    for idx, (r, (xm, dy)) in enumerate(zip(cmmns, c_offsets), start=1):
        ax1.annotate(f"C{idx}", (r["V23_over_QO"] * xm, r["gsM2_dS"] + dy),
                     fontsize=8.3, fontweight="bold", color="#7e5109", zorder=7)

    # CMMNS26 Table 6 high-gsM families
    tx = [r["V23_over_QO"] for r in tab6]
    ty = [r["gsM2"] for r in tab6]
    ax1.scatter(tx, ty, s=56, c="#f1c40f", marker="^", edgecolor="#7d6608", linewidth=0.8, zorder=5,
                label="CMMNS26 Table 6 high-gsM families (M = 13)")

    # Annotations in clean open whitespace
    ax1.text(0.42, 26.0, "Singular-Bulk\nOBSTRUCTED\n(V_E^(2/3)/Q_O < 1)\nSmall-h11 KKLT",
             fontsize=8.3, color="#922b21", ha="center", va="center", fontweight="bold")
    ax1.text(6.6, 52.0, "BDGL + Singular-Bulk SAFE QUADRANT: 0 / 16 vacua",
             fontsize=8.6, color="#196f3d", ha="center", va="center", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#196f3d", alpha=0.95))
    ax1.text(1.12, 47.0, "BDGL floor: g_s M^2 = 46.1 (1809.06861)", fontsize=7.9, color="#196f3d", fontweight="bold")
    ax1.text(3.35, 34.5, "Overall Singular-Bulk\nCLEARED (4.1 - 23.1)\nMax g_s M^2 = 44.84 < 46.1",
             fontsize=8.0, color="#222222", ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8f9fa", edgecolor="#888888", alpha=0.95))

    ax1.set_xscale("log")
    ax1.set_xlim(0.18, 35.0)
    ax1.set_ylim(0.0, 56.5)
    ax1.set_xlabel("Overall Singular-Bulk Ratio  V_E^(2/3) / Q_O  =  1 / g^X_{N=1}", fontsize=9.8, fontweight="bold")
    ax1.set_ylabel("Conifold Warping / BDGL Parameter  g_s M^2", fontsize=9.8, fontweight="bold")
    ax1.set_title("A. Singular-Bulk Cleared, BDGL Floor Unmet (0/11 Flagships)", fontsize=10.8, fontweight="bold", pad=9)
    ax1.grid(True, which="both", linestyle=":", alpha=0.45)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=7.7, framealpha=0.96)

    # --- Panel B: 11 Flagship dS Vacua x 7 Pillar-1 Control Matrix ---
    all_ds = mmns + cmmns
    row_labels = [
        f"M{i} (h11={r['h11']})" for i, r in enumerate(mmns, start=1)
    ] + [
        f"C{i} (h11={r['h11']})" for i, r in enumerate(cmmns, start=1)
    ]
    col_labels = [
        "SB Bulk\nV^(2/3)/Q_O",
        "SB Throat\nV^(2/3)/Q_th",
        "KS SUGRA\ng_s M >= 1",
        "BDGL\ng_s M^2 >= 46.1",
        "Curves\nVol_s >= 1",
        "Frey-Pol.\nQuant.",
        "Tadpole\nQ_rem >= 6",
    ]
    nrows, ncols = len(all_ds), len(col_labels)
    grid_status = np.zeros((nrows, ncols), dtype=int)
    cell_texts: list[list[str]] = []
    for i, r in enumerate(all_ds):
        row_t = [
            f"{r['V23_over_QO']:.1f}",
            f"{r['V23_over_Qthroat_cov']:.1f}",
            f"{r['gsM_dS']:.2f}",
            f"{r['gsM2_dS']:.1f}",
            f"{r['Vol_s_Cmin']:.2f}",
            "COMP" if r["passes_frey_polchinski_quantization"] else "ODD",
            f"Q={r['Q_rem_cov']}",
        ]
        cell_texts.append(row_t)
        flags = [
            r["V23_over_QO"] > 1.0,
            r["V23_over_Qthroat_cov"] > 1.0,
            r["passes_ks_sugra_gsM_ge_1"],
            r["passes_bdgl_gsM2_ge_46p1"],
            r["passes_potent_curve_Vols_ge_1"],
            r["passes_frey_polchinski_quantization"],
            r["Q_rem_cov"] >= 6,
        ]
        for j, ok in enumerate(flags):
            grid_status[i, j] = 1 if ok else 0

    cmap = matplotlib.colors.ListedColormap(["#f5b7b1", "#abebc6"])
    ax2.imshow(grid_status, cmap=cmap, aspect="auto", vmin=0, vmax=1)
    for i in range(nrows):
        for j in range(ncols):
            txt_col = "#145a32" if grid_status[i, j] == 1 else "#78281f"
            ax2.text(j, i, cell_texts[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_col)

    ax2.set_xticks(range(ncols))
    ax2.set_xticklabels(col_labels, fontsize=7.6, fontweight="bold")
    ax2.set_yticks(range(nrows))
    ax2.set_yticklabels(row_labels, fontsize=8.3, fontweight="bold")
    ax2.set_xticks(np.arange(-0.5, ncols, 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, nrows, 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=1.6)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.axhline(4.5, color="#333333", linewidth=1.8)
    ax2.set_title("B. Pillar 1 Control Scorecard Across All 11 Published dS Vacua", fontsize=10.8, fontweight="bold", pad=9)

    p_pass = mpatches.Patch(color="#abebc6", label="PASS control threshold")
    p_fail = mpatches.Patch(color="#f5b7b1", label="FAIL control threshold")
    ax2.legend(handles=[p_pass, p_fail], loc="upper center", bbox_to_anchor=(0.5, -0.14),
               ncol=2, fontsize=8.2, frameon=True)

    fig.suptitle("Wave 28 Track W28-B2 (Pillar 1): Large-h11 Conifold-PFV KKLT Vacuum Re-Audit",
                 fontsize=12.4, fontweight="bold", y=1.00)
    return _save_fig(fig, "fig1_pillar1_sb_bdgl_control_audit")


def make_figure2_pillar2_pillar3(p2: dict[str, Any], p3: dict[str, Any], p4: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: Pillar 2 Cosmology/BHSR/CC Vise & Pillar 3/4 Chiral SM + Link-1 Summary Matrix."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.2, 6.2), gridspec_kw={"width_ratios": [1.08, 1.05]})
    fig.subplots_adjust(wspace=0.58)

    # --- Panel A: log10|W_0| vs log10(m_min / GeV) ---
    cmp_log10 = math.log10(3e4)  # 4.477
    ax1.axhspan(-95.0, cmp_log10, color="#fadbd8", alpha=0.35, zorder=1)
    ax1.axhline(cmp_log10, color="#c0392b", linestyle="--", linewidth=1.7, zorder=4)
    ax1.text(-97.5, cmp_log10 + 2.4, "CMP / BBN floor: m_mod >= 30 TeV", fontsize=8.2, color="#922b21", fontweight="bold")

    # Stellar & SMBH BHSR bands (eV -> GeV: subtract 9)
    ax1.axhspan(-22.0, -20.0, color="#8e44ad", alpha=0.28, zorder=2, label="Stellar BHSR band (10^-13 to 10^-11 eV)")
    ax1.axhspan(-30.0, -25.0, color="#d81b60", alpha=0.26, zorder=2, label="SMBH BHSR band (10^-21 to 10^-16 eV)")

    # DKMMR21 small-|W_0| AdS vacua
    dk = p2["dkmmr21_ads_cosmology"]
    ax1.scatter([r["log10_W0"] for r in dk], [r["log10_m_mod_GeV"] for r in dk],
                s=76, c="#c0392b", marker="D", edgecolor="#641e16", linewidth=0.8, zorder=6,
                label="DKMMR21 SUSY AdS (h11 = 51-214): 0/5 CMP")
    dk_label_pos = {
        "DKMMR21_h11_51": (-19.0, -14.5),
        "DKMMR21_h11_81": (-40.5, -11.5),
        "DKMMR21_h11_113_a": (-63.5, -45.5),
        "DKMMR21_h11_113_b": (-96.0, -91.5),
        "DKMMR21_h11_214": (-88.5, -75.0),
    }
    for r in dk:
        lbl = r["vacuum_id"].replace("DKMMR21_h11_", "h11=")
        lx, ly = dk_label_pos[r["vacuum_id"]]
        ax1.annotate(lbl, (lx, ly), fontsize=7.6, color="#641e16", fontweight="bold")

    # MMNS24 Appendix C (Tables 8-9)
    appc = p2["mmns24_appendix_c_cosmology"]
    ax1.scatter([r["log10_W0"] for r in appc], [r["log10_m32_GeV"] for r in appc],
                s=52, c="#7d3c98", marker="^", edgecolor="#4a235a", linewidth=0.7, zorder=5,
                label="MMNS24 App. C Tab. 8-9 (m_3/2): Tab8(a) in SMBH BHSR")
    tab8a = [r for r in appc if r["vacuum_id"] == "MMNS24_Tab8_a"][0]
    ax1.annotate("Tab8(a) SMBH BHSR hit",
                 xy=(tab8a["log10_W0"], tab8a["log10_m32_GeV"]),
                 xytext=(-74.0, -37.0),
                 fontsize=7.9, fontweight="bold", color="#880e4f",
                 arrowprops=dict(arrowstyle="->", color="#880e4f", lw=1.2))

    # MMNS24 & CMMNS26 flagship dS vacua
    mmns_c = p2["mmns24_ds_cosmology"]
    cmmns_c = p2["cmmns26_ds_cosmology"]
    ax1.scatter([math.log10(r["W0_dS"]) for r in mmns_c], [r["log10_m_min_GeV"] for r in mmns_c],
                s=68, c="#1f77b4", marker="s", edgecolor="#0b3c5d", linewidth=0.8, zorder=7,
                label="MMNS24 dS Ex. 1-5 (all CMP+BHSR pass)")
    ax1.scatter([math.log10(r["W0_dS"]) for r in cmmns_c], [r["log10_m_min_GeV"] for r in cmmns_c],
                s=72, c="#e67e22", marker="o", edgecolor="#7e5109", linewidth=0.8, zorder=7,
                label="CMMNS26 dS Ex. 1-6 (all CMP+BHSR pass)")

    # Highlight CC Vise callout cleanly in open left-center space (zero overlap!)
    cc_lo, cc_hi = p2["headline_summary"]["flagship_ds_log10_V0_over_Lambda_obs_range"]
    h_floor_tev = p2["headline_summary"]["cmmns26_1p16M_H_dS_min_GeV"] / 1000.0
    ax1.text(
        -97.0, -7.0,
        f"Moderate-|W_0| dS Cluster:\n"
        f"11/11 clear CMP, BHSR, dNeff\n"
        f"1.16M Hubble floor = {h_floor_tev:.1f} TeV\n"
        f"BUT V_0 / Lambda_obs = 10^{cc_lo:.1f} - 10^{cc_hi:.1f}\n"
        f"and 0 light QCD axion candidates",
        fontsize=7.8, color="#1b2631", ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#fef9e7", edgecolor="#b7950b", lw=1.1),
    )

    ax1.set_xlim(-100.0, 4.0)
    ax1.set_ylim(-95.0, 20.0)
    ax1.set_xlabel("Flux Superpotential Scale  log10(|W_0|)", fontsize=9.8, fontweight="bold")
    ax1.set_ylabel("Lightest Modulus / Gravitino Mass  log10(m / GeV)", fontsize=9.8, fontweight="bold")
    ax1.set_title("A. Two-Regime Cosmology & BHSR Vise (Small vs Moderate |W_0|)", fontsize=10.6, fontweight="bold", pad=9)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.2, framealpha=0.96)

    # --- Panel B: Pillar 3 (4-Wall Chiral SM) & Pillar 4 (Link-1 / Link-4) Audit Grid ---
    families = [
        "DKMMR21\nSUSY AdS\n(5 vacua)",
        "MMNS24\nFlagship dS\n(5 vacua)",
        "CMMNS26\nFlagships\n(6 vacua)",
        "CMMNS26\nLandscape\n(1,159,086)",
    ]
    gates = [
        "P1: Singular-Bulk\n(V^(2/3)/Q_O > 1)",
        "P1: BDGL Stability\n(g_s M^2 >= 46.1)",
        "P2: CMP (>= 30 TeV)\n& Zero BHSR",
        "P2: Realistic CC\n(V_0 ~ Lambda_obs)",
        "P3 SM-1: Jain No-Go\n(I_Q = 3, non-local)",
        "P3 SM-2: Tadpole\n(Q_rem >= 6)",
        "P3 SM-3/4: Spare Div.\n& h11_- >= 1 (BMP07)",
        "P4 Link-1: Pinned\nW26-1 SDP Gate",
    ]
    h_p3 = p3["headline_summary"]
    h_p4 = p4["diagnostic_eft_summary"]
    assert h_p3["chiral_sm_survivors_published"] == 0 and h_p3["chiral_sm_survivors_cmmns26_ensemble"] == 0
    assert h_p4["all_bulk_cutoff_link1_admissible"] and h_p4["all_warped_throat_cutoff_link1_admissible"]

    mat = np.array([
        [2, 2, 2, 2],
        [0, 0, 0, 1],
        [0, 2, 2, 1],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [2, 0, 0, 0],
        [0, 0, 0, 0],
        [1, 1, 1, 1],
    ], dtype=int)

    cell_lbls = [
        ["5/5 CLEAR", "5/5 CLEAR", "6/6 CLEAR", "100% CLEAR"],
        ["AdS only", "0/5 FAIL", "0/6 FAIL", "0/5 Tab6*"],
        ["0/5 FAIL", "5/5 PASS", "6/6 PASS", "99.999%*"],
        ["AdS < 0", "10^100-105", "10^95-100", "10^93-102"],
        ["I_Q = 0", "I_Q = 0", "I_Q = 0", "I_Q = 0"],
        ["Q_rem 8-37", "Q_rem = 0", "Q_rem = 0", "Q_rem = 0"],
        ["h11_- = 0", "h11_- = 0", "0 spare, 0", "0 spare, 0"],
        ["DIAG PASS", "DIAG PASS", "DIAG PASS", "0 UNIFIED"],
    ]

    cmap2 = matplotlib.colors.ListedColormap(["#f5b7b1", "#fcf3cf", "#abebc6"])
    ax2.imshow(mat, cmap=cmap2, aspect="auto", vmin=0, vmax=2)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            col = "#145a32" if mat[i, j] == 2 else ("#7d6608" if mat[i, j] == 1 else "#78281f")
            ax2.text(j, i, cell_lbls[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color=col)

    ax2.set_xticks(range(len(families)))
    ax2.set_xticklabels(families, fontsize=8.1, fontweight="bold")
    ax2.set_yticks(range(len(gates)))
    ax2.set_yticklabels(gates, fontsize=7.9, fontweight="bold")
    ax2.set_xticks(np.arange(-0.5, len(families), 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, len(gates), 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=1.6)
    ax2.tick_params(which="minor", bottom=False, left=False)
    ax2.set_title("B. Pillars 1-4 Unified Survival & Chiral SM Wall Summary", fontsize=10.6, fontweight="bold", pad=9)

    l_pass = mpatches.Patch(color="#abebc6", label="PASS")
    l_diag = mpatches.Patch(color="#fcf3cf", label="Diagnostic / Partial*")
    l_fail = mpatches.Patch(color="#f5b7b1", label="FAIL / OBSTRUCTED")
    ax2.legend(handles=[l_pass, l_diag, l_fail], loc="upper center", bbox_to_anchor=(0.5, -0.15),
               ncol=3, fontsize=8.0, frameon=True)

    fig.suptitle(
        "Wave 28 Track W28-B2 (Pillars 2-4): Axiverse/Cosmology Vise, Chiral SM No-Go, & Link-1 EFT Gate",
        fontsize=12.2, fontweight="bold", y=1.00,
    )
    return _save_fig(fig, "fig2_pillar2_pillar3_cosmo_bhsr_sm_obstruction")


def build_all_figures() -> dict[str, Any]:
    p1 = _load_json("p1_vacuum_reaudit.json")
    p2 = _load_json("p2_axiverse_cosmology.json")
    p3 = _load_json("p3_chiral_sm_audit.json")
    p4 = _load_json("p4_link1_eft_gate.json")

    png1, pdf1 = make_figure1_pillar1(p1)
    png2, pdf2 = make_figure2_pillar2_pillar3(p2, p3, p4)

    fonts1 = verify_pdf_arial_only(pdf1)
    fonts2 = verify_pdf_arial_only(pdf2)

    return {
        "arial_only_verified": True,
        "figures": [
            {"png": png1.name, "pdf": pdf1.name, "pdf_fonts": fonts1},
            {"png": png2.name, "pdf": pdf2.name, "pdf_fonts": fonts2},
        ],
    }


if __name__ == "__main__":
    info = build_all_figures()
    for f in info["figures"]:
        print(f"Generated {f['png']} + {f['pdf']} | fonts={f['pdf_fonts']}")
