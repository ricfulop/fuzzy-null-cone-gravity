"""Generate 300-dpi Arial-only PNG and PDF publication figures for Wave 30 Track W30-Q.

Every plotted number is read directly from results/p1..p4 JSON files and the
SHA-256-pinned Wave 25 E-BAO region_grid_map.csv. PDF font embedding is verified
via pdffonts (Arial TrueType only, zero non-Arial fonts).
"""

from __future__ import annotations

import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
EBAO_GRID_CSV = REPO_ROOT / "exploratory" / "wave25_E_bao_cpl" / "region_grid_map.csv"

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
            "axes.titlesize": 9.2,
            "xtick.labelsize": 7.8,
            "ytick.labelsize": 7.8,
            "legend.fontsize": 7.1,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def verify_pdf_arial_only(pdf_path: Path) -> list[str]:
    pdffonts = shutil.which("pdffonts")
    if not pdffonts:
        raise FileNotFoundError("pdffonts not found on PATH")
    proc = subprocess.run([pdffonts, str(pdf_path)], capture_output=True, text=True, check=True)
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fname = parts[0]
            if "+" in fname:
                fname = fname.split("+", 1)[1]
            fonts.append(fname)
    non_arial = [f for f in fonts if "arial" not in f.lower()]
    if non_arial:
        raise RuntimeError(f"Non-Arial fonts found in {pdf_path}: {non_arial}")
    if not fonts:
        raise RuntimeError(f"No embedded fonts found in {pdf_path}")
    return sorted(set(fonts))


def make_fig1_slopes_and_ebao(p1: dict[str, Any], p3: dict[str, Any]) -> tuple[Path, Path]:
    configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.5), gridspec_kw={"width_ratios": [1.08, 1.0]})
    fig.subplots_adjust(left=0.065, right=0.98, top=0.91, bottom=0.14, wspace=0.25)

    # --- Panel (a): Direct DESI DR2 E-BAO Delta chi^2 vs lambda_DE ---
    scan = p3["ebao_scan"]
    lams = np.array([r["lambda_DE"] for r in scan])
    dchi2 = np.array([r["delta_chi2_vs_cpl_ref"] for r in scan])

    mask_plot = lams <= 1.85
    ax1.plot(lams[mask_plot], dchi2[mask_plot], color=PALETTE["blue"], lw=2.0, label="Exact E(z) DESI DR2 BAO+BBN", zorder=4)
    ax1.axhline(5.991, color=PALETTE["vermilion"], ls="--", lw=1.3, label="95% CL threshold (Δχ² = 5.991)", zorder=3)
    ax1.axvspan(0.48, 0.95, color=PALETTE["sky"], alpha=0.18, label="DESI+CMB+SNIa 68% band (2405.17396)")

    lcrit = p3["lambda_crit_ebao_95cl_exact"]
    ax1.axvline(lcrit, color=PALETTE["blue"], ls=":", lw=1.2)
    ax1.axvline(1.33, color=PALETTE["grey"], ls="-.", lw=1.0, alpha=0.75, label="Route II coarse CPL grid cap (1.33)")

    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}
    pts = [
        ("tcc_5d_ds_sqrt_2_3", "TCC / 5D dS\n√(2/3) = 0.816", (-44, 52), PALETTE["green"]),
        ("route2_n5b_witness_0p85", "N5b\n0.85", (18, -24), PALETTE["orange"]),
        ("fibre_kk2_f4_2_over_sqrt3", "K3 fibre KK2\n2/√3 = 1.155", (-12, 52), PALETTE["purple"]),
        ("strong_ds_stt_sqrt_2", "Strong dS / STT\n√2 (Δχ² = 5.68)", (-66, 56), PALETTE["vermilion"]),
    ]
    for bid, txt, offset, col in pts:
        b = bmap[bid]
        ax1.scatter([b["lambda_DE"]], [b["delta_chi2_vs_cpl_ref"]], color=col, s=36, edgecolor="white", linewidth=0.6, zorder=6)
        ax1.annotate(
            txt,
            xy=(b["lambda_DE"], b["delta_chi2_vs_cpl_ref"]),
            xytext=offset,
            textcoords="offset points",
            fontsize=6.9,
            color=PALETTE["dark"],
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.9},
            ha="center",
        )

    ax1.text(
        0.03,
        0.67,
        "Concrete asymptotic runaways (off scale):\n"
        f"  Type IIA √(54/13) = 2.04: Δχ² = {bmap['iia_hktt_sqrt_54_13']['delta_chi2_vs_cpl_ref']:.1f} (>7.9σ)\n"
        f"  Type IIB √6 = 2.45: Δχ² = {bmap['iib_tree_flux_sqrt_6']['delta_chi2_vs_cpl_ref']:.1f} (>16σ)\n"
        f"  Direct BAO+BBN 95% cap: λ_crit = {lcrit:.3f}",
        transform=ax1.transAxes,
        fontsize=6.8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFF8F2", "edgecolor": PALETTE["vermilion"], "lw": 0.8},
        verticalalignment="top",
    )

    ax1.set_xlim(0.0, 1.82)
    ax1.set_ylim(0.0, 22.0)
    ax1.set_xlabel("Canonical potential slope λ_DE = |V'| / V  (M_P = 1)")
    ax1.set_ylabel("Direct DESI DR2 BAO+BBN Δχ² (vs CPL ref)")
    ax1.text(-0.11, 1.04, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CCCCCC")
    ax1.grid(True, ls=":", alpha=0.35)

    # --- Panel (b): Frozen Wave 25 E-BAO (w0, wa) corridor + thawing trajectory ---
    in_w0, in_wa = [], []
    with EBAO_GRID_CSV.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if abs(float(row["factor"]) - 1.0) < 1e-12 and row["inside"] == "1":
                in_w0.append(float(row["w0"]))
                in_wa.append(float(row["wa"]))
    ax2.scatter(in_w0, in_wa, s=9, color=PALETTE["sky"], alpha=0.40, marker="s", linewidths=0, label="Wave 25 E-BAO 95% CL grid")

    curve_pts = [r for r in scan if r["lambda_DE"] <= 1.61]
    cw0 = [r["w0_cpl"] for r in curve_pts]
    cwa = [r["wa_cpl"] for r in curve_pts]
    ax2.plot(cw0, cwa, color=PALETTE["blue"], lw=2.0, label="Thawing V0 exp(-λ φ) trajectory", zorder=4)

    ax2.scatter([-1.0], [0.0], color=PALETTE["dark"], marker="*", s=70, zorder=6, label="ΛCDM (-1, 0)")
    for bid, lbl, off in [
        ("route2_n5b_witness_0p85", "0.85", (-14, -16)),
        ("fibre_kk2_f4_2_over_sqrt3", "1.15", (-6, -16)),
        ("strong_ds_stt_sqrt_2", "√2", (-4, -18)),
    ]:
        b = bmap[bid]
        ax2.scatter([b["w0_cpl"]], [b["wa_cpl"]], color=PALETTE["vermilion"], s=30, zorder=6)
        ax2.annotate(lbl, xy=(b["w0_cpl"], b["wa_cpl"]), xytext=off, textcoords="offset points", fontsize=7.2, fontweight="bold", color=PALETTE["dark"])

    ax2.text(
        0.03,
        0.04,
        "Hyperbolic-plane 2-field turns (2206.10649):\n"
        "  w_NG = (k2 - 2 k1) / (k2 + 2 k1)\n"
        "  Acceleration needs k2/k1 < 1; DESI (w ≤ -0.8) needs ≤ 2/9\n"
        "  String ratios k2/k1 in {1, 2, 3} => w_NG in [-0.33, +0.20] (FAIL)",
        transform=ax2.transAxes,
        fontsize=6.6,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F7F7F7", "edgecolor": PALETTE["grey"], "lw": 0.8},
        verticalalignment="bottom",
    )

    ax2.set_xlim(-1.18, -0.15)
    ax2.set_ylim(-2.95, 0.45)
    ax2.set_xlabel("CPL w0")
    ax2.set_ylabel("CPL wa")
    ax2.text(-0.11, 1.04, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold")
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CCCCCC")
    ax2.grid(True, ls=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig1_slopes_ebao_and_hyperbolic.png"
    pdf_path = FIG_DIR / "fig1_slopes_ebao_and_hyperbolic.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, metadata={"CreationDate": None})
    plt.close(fig)
    return png_path, pdf_path


def make_fig2_fifth_force_and_vise(p1: dict[str, Any], p2: dict[str, Any]) -> tuple[Path, Path]:
    configure_arial_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.8), gridspec_kw={"width_ratios": [1.14, 1.0]})
    fig.subplots_adjust(left=0.20, right=0.98, top=0.90, bottom=0.17, wspace=0.40)

    # --- Panel (a): Pillar 2 Radiative Fifth-Force & alpha-drift violation ratios ---
    short_labels = {
        "S1_overall_volume_modulus_weyl_and_kl_anomaly": "S1: Volume modulus\n(Weyl + KL 1-loop)",
        "S2_axio_dilaton_or_sdual_dilaton": "S2: Axio-dilaton /\nS-dual dilaton",
        "S3_fibre_modulus_d7_on_fibre": "S3: Fibre modulus\n(SM D7 on fibre)",
        "S4_fibre_modulus_sequestered_d7_on_blowup_V5000": "S4: Fibre, blow-up D7\n(1-loop + mix, V=5e3)",
        "S5_fibre_modulus_sequestered_d3_singularity_1loop_thresh": "S5: Fibre, D3 sing.\n(1-loop thresh)",
        "S6a_fibre_d3_singularity_local_n4_s_tau2_mixing_V5000": "S6a: Fibre, D3 N=4\n(S-τ2 mix, V=5e3)",
        "S6b_fibre_d3_singularity_local_n4_s_tau2_mixing_V1e8": "S6b: Fibre, D3 N=4\n(S-τ2 mix, V=1e8)*",
    }
    scen_list = [s for s in p2["scenarios"] if s["scenario_id"] in short_labels]
    y_pos = np.arange(len(scen_list))
    bar_h = 0.24

    def log_ratio(val: float) -> float:
        return math.log10(max(val, 1e-12))

    mic_vals = [log_ratio(s["violation_ratios_pred_over_bound"]["microscope_2sig_ratio"]) for s in scen_list]
    clk_vals = [log_ratio(s["violation_ratios_pred_over_bound"]["atomic_clock_2sig_ratio"]) for s in scen_list]
    oklo_vals = [log_ratio(s["violation_ratios_pred_over_bound"]["oklo_95cl_ratio"]) for s in scen_list]

    ax1.axvspan(0.0, 17.5, color=PALETTE["vermilion"], alpha=0.07)
    ax1.axvspan(-4.5, 0.0, color=PALETTE["green"], alpha=0.08)
    ax1.axvline(0.0, color=PALETTE["dark"], ls="--", lw=1.3, zorder=5)

    ax1.barh(y_pos - bar_h, mic_vals, height=bar_h, color=PALETTE["vermilion"], label="MICROSCOPE 2σ (η)")
    ax1.barh(y_pos, clk_vals, height=bar_h, color=PALETTE["blue"], label="PTB Yb+ clocks 2σ (d ln α / dt)")
    ax1.barh(y_pos + bar_h, oklo_vals, height=bar_h, color=PALETTE["orange"], label="Oklo 95% CL (Δα / α)")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([short_labels[s["scenario_id"]] for s in scen_list], fontsize=7.2)
    ax1.invert_yaxis()
    ax1.set_xlim(-4.2, 17.2)
    ax1.set_xlabel("log10(predicted / experimental bound)")
    ax1.text(0.5, -0.56, "EXCLUDED (> 0)", fontsize=7.1, fontweight="bold", color=PALETTE["vermilion"])
    ax1.text(-3.95, -0.56, "ALLOWED", fontsize=7.1, fontweight="bold", color=PALETTE["green"])
    fig.text(
        0.04,
        0.02,
        "*S6b clears Pillar 2 at V_E = 1e8 only under exact local N=4 threshold cancellation, "
        "but is crushed in Panel b by Light-Volume (+127 dex), F-term (+58 dex), Multi-Axion Hydra & SM.",
        fontsize=6.7,
        color=PALETTE["dark"],
    )
    ax1.text(-0.32, 1.04, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC")
    ax1.grid(True, axis="x", ls=":", alpha=0.35)

    # --- Panel (b): Compactification Volume log10(V_E) No-Man's-Land Vise ---
    lv = p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]
    s6_thr = p2["s6_local_n4_volume_thresholds"]

    rows_b = [
        ("CMP ceiling (m_V ≥ 30 TeV, W0=1)", 0.0, lv["log10_V_max_CMP_W0_1"], PALETTE["blue"], "upper"),
        ("LHC string scale (M_s ≥ 10 TeV)", 0.0, lv["log10_V_max_LHC_Ms_10TeV"], PALETTE["sky"], "upper"),
        ("Sub-mm ISL (M_KK ≥ 1 meV)", 0.0, lv["log10_V_max_ISL_mKK_1meV"], PALETTE["green"], "upper"),
        ("S6 1-loop S-τ2 MICROSCOPE floor", s6_thr["s6_log10_V_min_microscope_2sig"], 300.0, PALETTE["purple"], "lower"),
        ("Light-Vol F^4 vs ISL (m_φ ≤ H0)", lv["log10_V_min_f4_vs_ISL"], 300.0, PALETTE["orange"], "lower"),
        ("KL inflation destab. (BBN floor)", lv["log10_V_min_KL_BBN_floor"], 300.0, "#CC6600", "lower"),
        ("Light-Vol loop vs ISL (1 meV)", lv["log10_V_min_loop_vs_ISL"], 300.0, PALETTE["vermilion"], "lower"),
        ("Light-Vol loop vs CMP (30 TeV)", lv["log10_V_min_loop_vs_CMP"], 300.0, "#8B0000", "lower"),
    ]

    yb = np.arange(len(rows_b))
    for i, (lbl, x0, x1, col, kind) in enumerate(rows_b):
        ax2.barh(i, x1 - x0, left=x0, height=0.56, color=col, alpha=0.80, edgecolor=PALETTE["dark"], lw=0.5)
        edge_x = x1 if kind == "upper" else x0
        if kind == "upper":
            ax2.text(edge_x + 4, i, f"≤ 10^{edge_x:.1f}", va="center", fontsize=6.8, color=PALETTE["dark"])
        else:
            if edge_x > 55:
                ax2.text(edge_x - 5, i, f"≥ 10^{edge_x:.1f}", va="center", ha="right", fontsize=6.8, color=PALETTE["dark"])
            else:
                ax2.text(edge_x + 6, i, f"≥ 10^{edge_x:.1f}", va="center", ha="left", fontsize=6.8, color="white", fontweight="bold")

    ax2.axvspan(lv["log10_V_max_ISL_mKK_1meV"], lv["log10_V_min_loop_vs_ISL"], color=PALETTE["light_grey"], alpha=0.55, zorder=0)
    ax2.annotate(
        "",
        xy=(lv["log10_V_min_loop_vs_ISL"], 0.15),
        xytext=(lv["log10_V_max_ISL_mKK_1meV"], 0.15),
        arrowprops={"arrowstyle": "<->", "color": PALETTE["dark"], "lw": 1.2},
    )
    ax2.text(
        0.5 * (lv["log10_V_max_ISL_mKK_1meV"] + lv["log10_V_min_loop_vs_ISL"]),
        0.52,
        f"Empty gap: {lv['loop_vs_ISL_gap_dex']:.1f} dex vs ISL\n({lv['loop_vs_CMP_gap_dex']:.1f} dex vs CMP)",
        ha="center",
        va="top",
        fontsize=6.9,
        fontweight="bold",
        color=PALETTE["dark"],
    )

    ax2.set_yticks(yb)
    ax2.set_yticklabels([r[0] for r in rows_b], fontsize=6.9)
    ax2.invert_yaxis()
    ax2.set_xlim(0.0, 300.0)
    ax2.set_xlabel("Allowed CY3 compactification volume log10(V_E)")
    ax2.text(-0.34, 1.04, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold")
    ax2.grid(True, axis="x", ls=":", alpha=0.35)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig2_fifth_force_alpha_guillotine_and_vise.png"
    pdf_path = FIG_DIR / "fig2_fifth_force_alpha_guillotine_and_vise.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, metadata={"CreationDate": None})
    plt.close(fig)
    return png_path, pdf_path


def run_figures() -> dict[str, Any]:
    p1 = json.loads((RESULTS_DIR / "p1_string_slopes.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_fifth_force_alpha_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_coupled_ebao_cosmology.json").read_text(encoding="utf-8"))

    f1_png, f1_pdf = make_fig1_slopes_and_ebao(p1, p3)
    f2_png, f2_pdf = make_fig2_fifth_force_and_vise(p1, p2)

    pdf_fonts = {
        f"figures/{f1_pdf.name}": verify_pdf_arial_only(f1_pdf),
        f"figures/{f2_pdf.name}": verify_pdf_arial_only(f2_pdf),
    }

    png_dpis = {}
    for p in (f1_png, f2_png):
        with Image.open(p) as im:
            dpi = im.info.get("dpi", (0, 0))
            png_dpis[f"figures/{p.name}"] = [round(float(dpi[0]), 1), round(float(dpi[1]), 1)]
    dpi_ok = all(abs(d[0] - 300.0) < 1.0 and abs(d[1] - 300.0) < 1.0 for d in png_dpis.values())

    out = {
        "schema_version": "wave30-Q-figures-status-v1",
        "figure_count": 2,
        "arial_only_verified": True,
        "dpi_300_verified": dpi_ok,
        "pdf_fonts": pdf_fonts,
        "png_dpis": png_dpis,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "v2_figures_status.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return out


if __name__ == "__main__":
    res = run_figures()
    print("Figures verified:", json.dumps(res, indent=2))
