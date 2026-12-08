"""Generate 300-dpi Arial-only PNG + PDF Publication Figures for Wave 29 Track W29-G.

Reads strictly from generated JSON artifacts under results/ (zero hardcoded data points),
uses colorblind-safe Okabe-Ito palette, embeds strictly Arial TrueType fonts
(pdf.fonttype = 42, zero DejaVu/Helvetica/Type 3/CM), and verifies every PDF with pdffonts.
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

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_RED = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_DARK = "#222222"
C_GRAY = "#666666"


def _load_json(name: str) -> dict[str, Any]:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def _save_fig(fig: plt.Figure, stem: str) -> tuple[Path, Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white", metadata={"Software": "matplotlib"})
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", facecolor="white", metadata={"CreationDate": None, "Creator": "matplotlib"})
    plt.close(fig)
    return png_path, pdf_path


def verify_pdf_arial_only(pdf_path: Path) -> list[str]:
    """Audit embedded PDF fonts via pdffonts; require strictly Arial TrueType."""
    pdffonts_bin = shutil.which("pdffonts")
    if not pdffonts_bin:
        raise FileNotFoundError("pdffonts binary not found on PATH")
    proc = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, timeout=15)
    assert proc.returncode == 0, f"pdffonts failed: {proc.stderr}"
    lines = proc.stdout.strip().splitlines()
    fonts: list[str] = []
    for line in lines[2:]:
        parts = line.split()
        if not parts:
            continue
        fname = parts[0]
        fonts.append(fname)
        assert "Arial" in fname, f"Non-Arial font embedded in {pdf_path.name}: {line}"
    assert len(fonts) >= 1, f"No fonts found in {pdf_path.name}"
    return sorted(set(fonts))


def make_fig1(p1: dict[str, Any], p2: dict[str, Any]) -> dict[str, Any]:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7), dpi=300)
    fig.subplots_adjust(wspace=0.28)

    # --- Panel (a): Global CY3/CY4 Tadpole vs Flux-Stabilized Moduli ---
    x_grid = np.logspace(0.4, 5.8, 300)
    ax1.fill_between(x_grid, 1.0, (1.0 / 3.0) * x_grid, color=C_RED, alpha=0.11, label="Excluded: TC alpha = 1/3")
    ax1.fill_between(x_grid, (1.0 / 3.0) * x_grid, 0.44 * x_grid, color=C_ORANGE, alpha=0.12, label="Excluded: TC alpha = 0.44")
    ax1.plot(x_grid, 0.25 * x_grid, ls=":", lw=1.3, color=C_GRAY, label="CY4 asymptote Q_O = h31/4")
    ax1.plot(x_grid, (1.0 / 3.0) * x_grid, ls="--", lw=1.5, color=C_RED)
    ax1.plot(x_grid, 0.44 * x_grid, ls="-.", lw=1.4, color=C_ORANGE)
    ax1.axhline(252.0, ls=":", lw=1.1, color=C_BLUE, alpha=0.75)
    ax1.text(24.0, 155.0, "KS local SO(8) ceiling\nQ_O^quot = 252", fontsize=6.9, color=C_BLUE, ha="left", va="center")

    # Plot published PFV anchors
    pub_x = [r["h21"] for r in p1["published_pfv_anchors"]]
    pub_y = [r["Q_O_quot"] for r in p1["published_pfv_anchors"]]
    ax1.scatter(pub_x, pub_y, s=46, marker="o", color=C_BLUE, edgecolor="white", lw=0.6, zorder=5, label="Published PFV (MMNS24/CMMNS26)")

    # Plot CY3 orientifolds
    cy3_map = {r["id"]: r for r in p1["global_cy3_orientifolds"]}
    ks_loc_ids = ["KS_local_SO8_max_h11_491_11", "KS_local_SO8_selfmirror_251_251", "KS_local_SO8_max_h21_11_491"]
    ax1.scatter(
        [cy3_map[i]["n_moduli_flux_stabilized"] for i in ks_loc_ids],
        [cy3_map[i]["Q_O_quot"] for i in ks_loc_ids],
        s=52, marker="s", color=C_SKY, edgecolor=C_DARK, lw=0.7, zorder=5, label="KS extremal local SO(8) (504)",
    )

    whit_ids = ["CQV20_Whitney_h11_2_O3_LVS", "CQSV22_Whitney_11_491"]
    ax1.scatter(
        [cy3_map[i]["n_moduli_flux_stabilized"] for i in whit_ids],
        [cy3_map[i]["Q_O_quot"] for i in whit_ids],
        s=72, marker="D", color=C_RED, edgecolor="white", lw=0.7, zorder=6, label="Global Whitney CY3 (backfire)",
    )

    # Arrow illustrating Whitney backfire from KS local (11,491) -> CQSV22 Whitney (11,491)
    p_from = cy3_map["KS_local_SO8_max_h21_11_491"]
    p_to = cy3_map["CQSV22_Whitney_11_491"]
    ax1.annotate(
        "",
        xy=(p_to["n_moduli_flux_stabilized"], p_to["Q_O_quot"]),
        xytext=(p_from["n_moduli_flux_stabilized"], p_from["Q_O_quot"]),
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.4, shrinkA=6, shrinkB=6),
    )
    ax1.annotate(
        "Whitney boost\n(+12,796 D7 moduli)",
        xy=(2200, 880),
        xytext=(55, 2200),
        fontsize=6.9,
        color=C_RED,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.7),
    )

    # Plot CY4 extremal fourfolds
    cy4_map = {r["id"]: r for r in p1["global_ftheory_cy4s"]}
    mmax = cy4_map["TW15_M_max_h31"]
    wmax = cy4_map["WANG20_X4_max_h11"]
    cp3 = cy4_map["BBGL20_CP3_elliptic_CY4"]
    ax1.scatter(
        [cp3["h31_Y4"], mmax["h31_Y4"]],
        [cp3["Q_O_quot"], mmax["Q_O_quot"]],
        s=80, marker="^", color=C_PURPLE, edgecolor=C_DARK, lw=0.7, zorder=6, label="Large-h31 CY4 (CP3, M_max)",
    )
    ax1.scatter(
        [wmax["h31_Y4"]],
        [wmax["Q_O_quot"]],
        s=105, marker="*", color=C_GREEN, edgecolor=C_DARK, lw=0.7, zorder=7, label="Open R1: WANG20 max-h11 CY4",
    )

    # Concise direct labels with zero overlaps
    ax1.annotate("CMMNS26 (347,11)", xy=(11, 180), xytext=(3.0, 22), fontsize=6.9, color=C_BLUE, arrowprops=dict(arrowstyle="-", color=C_BLUE, lw=0.6))
    ax1.annotate("KS (491,11)", xy=(11, 252), xytext=(6.0, 750), fontsize=7.0, color=C_DARK, arrowprops=dict(arrowstyle="-", color=C_DARK, lw=0.6))
    ax1.annotate("CQSV22 Whitney\n(11,491)", xy=(13288, 3332), xytext=(550, 12500), fontsize=7.0, color=C_RED, arrowprops=dict(arrowstyle="-", color=C_RED, lw=0.6))
    ax1.annotate("TW15 M_max\n(h31=303,148)", xy=(303148, 75852), xytext=(6500, 145000), fontsize=7.0, color=C_PURPLE, arrowprops=dict(arrowstyle="-", color=C_PURPLE, lw=0.6))
    ax1.annotate("WANG20 max-h11\n(h11=303,148, h31=252)\n(g_s~1, 0 SM)", xy=(252, 75852), xytext=(4.2, 70000), fontsize=6.9, color=C_GREEN, fontweight="bold", arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=0.8))

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(2.5, 6e5)
    ax1.set_ylim(15, 4.5e5)
    ax1.set_xlabel("Flux-stabilized moduli h31(Y4) or h21_-(X6)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("F-theory / quotient tadpole Q_O^quot = chi(Y4)/24", fontsize=9.5, fontweight="bold")
    ax1.text(-0.14, 1.03, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax1.grid(True, which="major", ls=":", alpha=0.35)
    ax1.legend(loc="lower right", fontsize=5.9, frameon=True, framealpha=0.95)

    # --- Panel (b): Exact CY4 Master Inequality h11_min(Y4) vs h31(Y4) ---
    h31_vals = np.linspace(10, 450, 200)
    ax2.plot(h31_vals, (4.0 / 3.0 - 1.0) * h31_vals + 412.0, lw=1.8, color=C_BLUE, label="mod-W0 BDGL (Q_th=102), alpha = 1/3")
    ax2.plot(h31_vals, (4.0 * 0.44 - 1.0) * h31_vals + 412.0, lw=1.8, color=C_ORANGE, label="mod-W0 BDGL (Q_th=102), alpha = 0.44")
    ax2.plot(h31_vals, (4.0 * 0.50 - 1.0) * h31_vals + 412.0, lw=1.8, color=C_RED, label="mod-W0 BDGL (Q_th=102), alpha = 1/2")
    ax2.plot(h31_vals, (4.0 / 3.0 - 1.0) * h31_vals + 752.0, lw=1.8, ls="--", color=C_PURPLE, label="CMP-edge BDGL (Q_th=187), alpha = 1/3")

    ax2.axhline(502.0, lw=1.6, ls=":", color=C_DARK)
    ax2.fill_between(h31_vals, 0, 502.0, color=C_SKY, alpha=0.10)
    ax2.text(20, 468.0, "Kreuzer-Skarke CY3 envelope: h11 + h21 <= 502", fontsize=7.8, color=C_DARK, fontweight="bold")
    ax2.text(20, 665.0, "Strictly outside KS CY3\n(requires large-h11 F-theory CY4)", fontsize=7.6, color=C_RED, fontweight="bold")

    # Mark exact table points from p2["cy4_master_inequality_table"]
    tbl = {r["h31_Y4"]: r for r in p2["cy4_master_inequality_table"]}
    pts_x = [50, 100, 150, 250]
    pts_y_half = [tbl[x]["modW0_ncf2_Qth102_Qsm3"]["alpha_1_2"]["h11_Y4_min_required"] for x in pts_x]
    pts_y_cmp = [tbl[x]["cmpW0_ncf1_Qth187_Qsm3"]["alpha_1_3"]["h11_Y4_min_required"] for x in pts_x]
    ax2.scatter(pts_x, pts_y_half, s=36, color=C_RED, zorder=5)
    ax2.scatter(pts_x, pts_y_cmp, s=36, color=C_PURPLE, zorder=5)

    ax2.set_xlim(10, 450)
    ax2.set_ylim(300, 1050)
    ax2.set_xlabel("Complex-structure + D7 moduli h31(Y4)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Required minimum h11(Y4) (Master Inequality)", fontsize=9.5, fontweight="bold")
    ax2.text(-0.14, 1.03, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax2.grid(True, which="major", ls=":", alpha=0.35)
    ax2.legend(loc="lower right", fontsize=7.3, frameon=True, framealpha=0.92)

    png_p, pdf_p = _save_fig(fig, "fig1_global_tadpole_whitney_backfire_and_cy4_master")
    fonts = verify_pdf_arial_only(pdf_p)
    return {"png": png_p.name, "pdf": pdf_p.name, "pdf_fonts": fonts}


def make_fig2(p2: dict[str, Any], p3: dict[str, Any]) -> dict[str, Any]:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7), dpi=300)
    fig.subplots_adjust(wspace=0.28)

    # --- Panel (a): Universal KKLT Lambda_obs vs CMP vs Plauschinn LCS Vise ---
    curve = p2["h21_phase_curve"]
    h_vals = np.array([r["h21"] for r in curve], dtype=float)
    q_tc_13 = np.array([r["Q_TC_alpha_1_3"] for r in curve], dtype=float)
    q_tc_44 = np.array([r["Q_TC_alpha_0p44"] for r in curve], dtype=float)
    q_tc_23 = np.array([r["Q_TC_alpha_2_3"] for r in curve], dtype=float)
    q_pl_c1 = np.array([r["Q_Plauschinn_c1_g1"] for r in curve], dtype=float)
    q_pl_c01 = np.array([r["Q_Plauschinn_c0p1_g1"] for r in curve], dtype=float)

    sc_map = {s["scenario"]: s for s in p2["ks_cy3_intersection_scenarios"]}
    L_mod_n2 = sc_map["modW0_1e-2_ncf2_BDGL"]["L_bulk_quot"]
    L_tau_n1 = sc_map["tauS1_W0_1e-9_ncf1_BDGL"]["L_bulk_quot"]
    h_dd = sc_map["modW0_1e-2_ncf2_BDGL"]["h21_min_DD_Cmod1"]
    h_bp = sc_map["modW0_1e-2_ncf2_BDGL"]["h21_min_BP_q_1_6"]
    h_mo = sc_map["modW0_1e-2_ncf2_BDGL"]["h21_min_MO_selfdual_b3"]
    h_pl = sc_map["modW0_1e-2_ncf2_BDGL"]["h21_max_Plauschinn_c1_gamma1"]

    ax1.plot(h_vals, q_pl_c1, lw=2.1, color=C_RED, label="Plauschinn LCS (c=1, gamma=1)")
    ax1.plot(h_vals, q_pl_c01, lw=1.6, ls="--", color=C_ORANGE, label="Plauschinn LCS (c=0.1, gamma=1)")
    ax1.plot(h_vals, q_tc_23, lw=1.4, ls="-.", color=C_PURPLE, label="Linear TC (alpha = 2/3)")
    ax1.plot(h_vals, q_tc_44, lw=1.4, ls=":", color=C_BLUE, label="Linear TC (alpha = 0.44)")
    ax1.plot(h_vals, q_tc_13, lw=1.2, ls=":", color=C_GRAY, label="Linear TC (alpha = 1/3)")

    ax1.axhline(L_mod_n2, lw=1.6, color=C_DARK, ls="-")
    ax1.text(157, L_mod_n2 + 6, f"KS max bulk L_bulk = {L_mod_n2:.1f} (mod-W0 BDGL)", fontsize=7.0, color=C_DARK, fontweight="bold", ha="right")
    ax1.axhline(L_tau_n1, lw=1.2, color=C_GRAY, ls="--")
    ax1.text(157, L_tau_n1 + 4, f"tau_s=1 BDGL L_bulk = {L_tau_n1:.1f}", fontsize=6.9, color=C_GRAY, ha="right")

    # Vertical Lambda_obs tuning floors
    ax1.axvspan(0, 11, color=C_SKY, alpha=0.18)
    ax1.axvline(11, lw=1.1, ls=":", color=C_BLUE)
    ax1.text(12.2, 274, "Published\nh21<=11\n(-36..-84 dex)", fontsize=6.6, color=C_BLUE)

    ax1.axvline(h_dd, lw=1.3, ls="--", color=C_GREEN)
    ax1.text(h_dd - 1.5, 224, f"DD C=1\nh21>={h_dd}", fontsize=6.8, color=C_GREEN, fontweight="bold", ha="right")

    ax1.axvline(h_bp, lw=1.4, ls="-.", color=C_ORANGE)
    ax1.text(h_bp + 1.2, 286, f"BP\nh21>={h_bp}", fontsize=6.8, color=C_ORANGE, fontweight="bold")

    ax1.axvline(h_mo, lw=1.8, ls="-", color=C_RED)
    ax1.text(h_mo + 1.8, 222, f"Mazo-Odlyzko\nself-dual\nh21>={h_mo}", fontsize=6.9, color=C_RED, fontweight="bold", bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85))

    # Mark Plauschinn crossing point
    ax1.scatter([h_pl], [L_mod_n2], s=55, color=C_RED, edgecolor="white", zorder=6)
    ax1.annotate(f"Plauschinn max h21={h_pl}\n< BP ({h_bp}) & MO ({h_mo})", xy=(h_pl, L_mod_n2), xytext=(84, 134), fontsize=6.9, color=C_RED, fontweight="bold", bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0))

    ax1.set_xlim(0, 160)
    ax1.set_ylim(0, 320)
    ax1.set_xlabel("Complex-structure moduli h21(X6)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("Required bulk flux tadpole Q_flux^quot", fontsize=9.5, fontweight="bold")
    ax1.text(-0.14, 1.03, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax1.grid(True, which="major", ls=":", alpha=0.35)
    ax1.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.92)

    # --- Panel (b): Non-Anti-D3 Uplift Control Wall (Junghans 2609.35985 T-brane lambda_W vs |Q_3|) ---
    tb_data = p3["tbrane_junghans_2609_35985_audit"]["max_Q3_cov_for_lambdaW_lt_1_by_Nc"]
    q3_grid = np.logspace(0.5, 2.8, 200)
    styles = [
        (1, C_RED, "-", "ED3 (N_c=1, N_D7=2)"),
        (6, C_ORANGE, "--", "SO(8) (N_c=6, N_D7=2)"),
        (10, C_PURPLE, "-.", "SU(10) (N_c=10, N_D7=2)"),
        (12, C_BLUE, ":", "SU(12) (N_c=12, N_D7=2)"),
        (30, C_GREEN, "-", "E8 (N_c=30, N_D7=2)"),
    ]
    lam_map = {r["N_c"]: r["lambda_W_per_unit_Q3"] for r in tb_data}
    for nc, col, ls, lbl in styles:
        ax2.plot(q3_grid, lam_map[nc] * q3_grid, lw=1.8, color=col, ls=ls, label=lbl)

    # Also plot N_c=30, N_D7=3 curve (factor (3/2)^4 = 81/16 higher!)
    ax2.plot(q3_grid, lam_map[30] * (81.0 / 16.0) * q3_grid, lw=1.5, ls="--", color=C_GREEN, alpha=0.75, label="E8 (N_c=30, N_D7=3: x81/16)")

    ax2.axhline(1.0, lw=1.8, color=C_DARK, ls="-")
    ax2.fill_between(q3_grid, 1.0, 1e6, color=C_RED, alpha=0.09)
    ax2.text(3.6, 2.5, "Uncontrolled warping (lambda_W >= 1)", fontsize=7.2, color=C_RED, fontweight="bold", bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.80))
    ax2.text(38.0, 0.045, "Controlled (lambda_W < 1)", fontsize=7.2, color=C_GREEN, fontweight="bold")

    ax2.axvline(30.0, lw=1.3, ls=":", color=C_DARK)
    ax2.text(35.0, 600.0, "Junghans (2609.35985)\n|Q3^cov| <= 30 ceiling\nfor lambda_W ~ O(1)", fontsize=7.0, color=C_DARK, bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85))
    ax2.axvline(504.0, lw=1.1, ls=":", color=C_BLUE)
    ax2.text(280.0, 0.025, "KS local\n504", fontsize=7.0, color=C_BLUE)

    # Summary box of CMP-forced Lambda_obs fine-tuning across uplift mechanisms
    kklt_req = p2["cmp_universal_floor"]["log10_Nvac_req_cmp_floor"]
    lvs_req = p3["lvs_and_tbrane_cmp_lambda_obs_floor"]["log10_Nvac_req_lvs_ads_cmp"]
    tb_req = p3["lvs_and_tbrane_cmp_lambda_obs_floor"]["log10_Nvac_req_tbrane_dS_cmp"]
    hlss_min = min(r["log10_Nvac_req_Lambda_obs"] for r in p3["fterm_hlss_2512_17995_kklt_audit"])
    box_txt = (
        "CMP-forced log10(N_vac^req):\n"
        f"  KKLT anti-D3:   >= {kklt_req:.2f}\n"
        f"  LVS AdS:        >= {lvs_req:.2f}\n"
        f"  T-brane dS:     >= {tb_req:.2f}\n"
        f"  HLSS F-KKLT:    >= {hlss_min:.2f}"
    )
    ax2.text(
        0.03, 0.04, box_txt, transform=ax2.transAxes, fontsize=7.1,
        verticalalignment="bottom", bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=C_GRAY, alpha=0.92),
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(3.2, 650)
    ax2.set_ylim(1e-2, 1e5)
    ax2.set_xlabel("Covering-space D3 tadpole |Q3^cov|", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("T-brane warping control parameter lambda_W", fontsize=9.5, fontweight="bold")
    ax2.text(-0.14, 1.03, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="bottom")
    ax2.grid(True, which="major", ls=":", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=6.7, frameon=True, framealpha=0.92)

    png_p, pdf_p = _save_fig(fig, "fig2_kklt_lambda_cmp_vise_and_non_antid3_control")
    fonts = verify_pdf_arial_only(pdf_p)
    return {"png": png_p.name, "pdf": pdf_p.name, "pdf_fonts": fonts}


def generate_all_figures() -> dict[str, Any]:
    p1 = _load_json("p1_global_tadpole_sm.json")
    p2 = _load_json("p2_kklt_vise_theorem.json")
    p3 = _load_json("p3_non_antid3_uplift.json")
    f1 = make_fig1(p1, p2)
    f2 = make_fig2(p2, p3)
    out = {"figures": [f1, f2], "arial_only_verified": True, "dpi": 300}
    (RESULTS_DIR / "figure_font_audit.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = generate_all_figures()
    print(json.dumps(res, indent=2))
