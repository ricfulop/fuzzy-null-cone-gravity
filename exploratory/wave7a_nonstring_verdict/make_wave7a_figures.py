"""Generate publication-quality 300-dpi Arial-only figures for Wave 7A."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

WAVE7A_DIR = Path(__file__).resolve().parent
DEFAULT_OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave7a-nonstring-verdict-2026-12-01"
)
MOONSHOT2_ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01"
)
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
    }
)

BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILION = "#D55E00"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
BLACK = "#000000"


def _out_dir() -> Path:
    return Path(os.environ.get("WAVE7A_OUT_DIR", str(DEFAULT_OUT_DIR)))


def _save_triplet(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(fig_dir / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    proc = subprocess.run([str(PDF_FONTS_BIN), str(fig_dir / f"{stem}.pdf")], capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines()[2:]:
        if line.strip() and "Arial" not in line:
            raise AssertionError(f"Non-Arial font detected in {stem}.pdf: {line}")


def make_fig1(data: Dict[str, Any], fig_dir: Path) -> None:
    g12 = data["coupled_2x2_gram_n12"]
    hel = data["helicity_split_n28"]
    levels = g12["levels"]
    ns = np.array([r["n"] for r in levels], dtype=float)
    sub_lmin = np.array([r["subleading_min_lmin_rel"] for r in levels], dtype=float)
    s24_cj2_lo = np.array([r["windows"]["S_2_4"]["coupled_2x2_Jge2"][0] or np.nan for r in levels], dtype=float)
    s24_cj2_hi = np.array([r["windows"]["S_2_4"]["coupled_2x2_Jge2"][1] or np.nan for r in levels], dtype=float)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.1))
    fig.subplots_adjust(wspace=0.76, top=0.84, bottom=0.16)

    # Panel A: Subleading eigenvalue margin & coupled S_{2,4} window vs n = 2..12
    ax1_r = ax1.twinx()
    l1 = ax1.plot(ns, sub_lmin, "o-", color=BLUE, lw=2.2, ms=5.5, label="Subleading min(lam_min / G11) (J <= 2n-4)")
    ax1.set_ylim(0.74, 1.04)
    ax1.set_xlabel("Mass-squared level n", labelpad=6)
    ax1.set_ylabel("Normalized Cauchy-Schwarz margin lam_min / G11", color=BLUE)
    ax1.tick_params(axis="y", labelcolor=BLUE)
    ax1.grid(alpha=0.25, linestyle="--")

    mask_fin = np.isfinite(s24_cj2_lo) & np.isfinite(s24_cj2_hi)
    l2 = ax1_r.plot(ns[mask_fin], s24_cj2_hi[mask_fin], "s--", color=VERMILION, lw=1.8, ms=4.5, label="S(2,4) coupled J >= 2 upper c_max")
    l3 = ax1_r.plot(ns[mask_fin], s24_cj2_lo[mask_fin], "^--", color=GREEN, lw=1.8, ms=4.5, label="S(2,4) coupled J >= 2 lower c_min")
    ax1_r.axhline(2.5454545, color=ORANGE, ls=":", lw=1.6)
    ax1_r.axhline(-3.262195, color=ORANGE, ls=":", lw=1.6)
    ax1_r.text(6.8, 4.2, "Joint J=0 lock: [-3.26, +2.55]", color="#8B5000", fontsize=8.4, fontweight="bold")
    ax1_r.set_ylabel("S(2,4) coupled 2x2 bounds", color=BLACK, labelpad=8)
    ax1_r.set_ylim(-31.0, 15.0)
    ax1.set_title("A. 110-Digit Coupled 2x2 Margin & S(2,4) Bounds (n=2..12)", pad=10)
    ax1.text(2.1, 0.752, "Leading Regge J=2n-2: |lam_min/G11| < 5e-106", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#F4F6F9", edgecolor="#CCCCCC"))
    lines_a = l1 + l2 + l3
    ax1.legend(lines_a, [x.get_label() for x in lines_a], loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, framealpha=0.94, fontsize=8.0)

    # Panel B: 80-digit non-10D helicity-split survival extended n_max = 20 -> 28
    m_order = [
        ("Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65", "Bosonic h=0.5+S24+gS24"),
        ("Bosonic_plus_0.5_S24_and_0.5_gS24_a3_0.7", "Bosonic + 0.5 S24 + 0.5 gS24"),
        ("Bosonic_parity_even_a3_0.7", "Bosonic parity-even (a3=0.7)"),
        ("Heterotic_plus_1.5_S24_parity_split", "Heterotic + 1.5 S24 (split)"),
        ("VS_plus_5.0_H3_parity_split_allplus", "VS + 5.0 H3^(2) (split)"),
        ("Heterotic_plus_0.2_gS24_a3_0", "Heterotic + 0.2 gS24 (a3=0)"),
        ("VS_plus_nonzero_a3_0.01_OBSTRUCTED", "VS + 0.01 a3 (OBSTRUCTED n=1)"),
        ("VS_plus_gS24_a3_0_OBSTRUCTED", "VS + gS24 (OBSTRUCTED n=2)"),
    ]
    labels_b = [lbl for _, lbl in m_order]
    vals_b = [hel["models_comparison"][k]["min_2x2_det_rel_28"] for k, _ in m_order]
    y_pos = np.arange(len(labels_b))
    colors_b = [VERMILION if v < -1e-10 else (GREEN if v > 1e-6 else SKY) for v in vals_b]
    bars = ax2.barh(y_pos, vals_b, color=colors_b, edgecolor=BLACK, linewidth=0.6, height=0.64)
    ax2.axvline(0.0, color=BLACK, lw=1.1)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels_b, fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlim(-1.18, 0.62)
    ax2.set_xlabel("Min normalized 2x2 determinant det_rel (n=1..28)", labelpad=6)
    ax2.set_title("B. 80-Digit Helicity-Split Survivors Through n=28 (J <= 60)", pad=10)
    ax2.grid(axis="x", alpha=0.25, linestyle="--")

    for bar, v in zip(bars, vals_b):
        if v < -0.1:
            ax2.text(v + 0.03, bar.get_y() + bar.get_height() / 2, f"{v:.2f} (FAIL)", va="center", ha="left", fontsize=8.0, color="#FFFFFF", fontweight="bold")
        elif abs(v) < 1e-6:
            ax2.text(0.03, bar.get_y() + bar.get_height() / 2, f"{v:.1e} (Rank-1 PASS)", va="center", ha="left", fontsize=8.0, color=BLACK)
        else:
            ax2.text(v + 0.02, bar.get_y() + bar.get_height() / 2, f"+{v:.3f} (PASS)", va="center", ha="left", fontsize=8.0, color=BLACK)

    fig.suptitle("Wave 7A: High-Order Coupled 2x2 Unitarity Extension (110-Digit n=12 and 80-Digit n=28)", fontsize=12.5, fontweight="bold")
    _save_triplet(fig, fig_dir, "fig1_wave7a_coupled_gram_and_helicity_n28")


def make_fig2(data: Dict[str, Any], fig_dir: Path) -> None:
    l3_runs = data["level3_cauchy_bootstrap"]["runs"]
    b1 = json.loads((MOONSHOT2_ART_DIR / "prongB1_finite_width_results.json").read_text(encoding="utf-8"))
    fwc = b1["mechanism_FW_C_gravitational_herglotz_width"]["fw_c_gravitational_width_audit"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0))
    fig.subplots_adjust(wspace=0.30, top=0.84, bottom=0.20)

    # Panel A: Level-3 vs Level-2 multi-line global Cauchy residuals / dual LBs
    fams = ["VS_minus_EH", "S_2_4", "H_3_m2", "NEG_DoublePole_n2", "NEG_Spin2_n2_viol"]
    fam_labels = ["VS - EH", "S(2,4)", "H3^(2)", "NEG DP (n=2)", "NEG J>2 (n=2)"]
    reg_keys = [
        ("SpinCap_NoN1_nExact2", "SpinCap NoN1 (n_ex=2)", SKY),
        ("SpinCap_NoN1_nExact3", "SpinCap NoN1 (n_ex=3)", BLUE),
        ("SpinCap_AllowN1_nExact3", "SpinCap AllowN1 (n_ex=3)", GREEN),
        ("FullDegen_NoN1_nExact3", "FullDegen NoN1 (n_ex=3)", ORANGE),
    ]
    x = np.arange(len(fams))
    width = 0.19
    for idx, (rk, rlabel, col) in enumerate(reg_keys):
        vals = [max(1e-7, l3_runs[rk]["families"][f]["in_max_rel"]) for f in fams]
        ax1.bar(x + (idx - 1.5) * width, vals, width=width, color=col, edgecolor=BLACK, linewidth=0.5, label=rlabel)
    ax1.axhline(1e-3, color=VERMILION, ls="--", lw=1.4, label="Bootstrap gate (1e-3)")
    ax1.set_yscale("log")
    ax1.set_ylim(2e-6, 45.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(fam_labels, rotation=14, ha="right")
    ax1.set_ylabel("Max normalized Cauchy residual (log scale)")
    ax1.set_title("A. Level-3 (n_exact=3) Global Cauchy + (3,1)/(3,2) DP", pad=10)
    ax1.grid(axis="y", alpha=0.25, linestyle="--")
    ax1.legend(loc="upper center", fontsize=7.6, frameon=True, framealpha=0.94, ncol=2)

    # Panel B: Herglotz width wall (FW_C) max passing kappa2 vs c_Gamma & ghost failure
    plot_specs = [
        ("TypeII_VS", "Type II VS (k2_max -> 18)", BLUE, "-", "o", 7.5),
        ("VS_plus_5.0_H3", "VS + 5.0 H3^(2) (k2_max -> 18)", GREEN, "--", "^", 6.0),
        ("Coon_q085", "Coon (q=0.85) & Curved (n^0.85): 0/20", VERMILION, "--", "s", 5.5),
    ]
    for fn, lbl, col, ls, mk, ms in plot_specs:
        c_gams = sorted({float(r["c_Gamma"]) for r in fwc[fn]["sweep"]})
        max_k2_pass = []
        for cg in c_gams:
            sub = [r for r in fwc[fn]["sweep"] if abs(float(r["c_Gamma"]) - cg) < 1e-6 and r["pass_full_unitarity"]]
            max_k2_pass.append(max((float(r["kappa2_8piG"]) for r in sub), default=0.0))
        ax2.plot(c_gams, max_k2_pass, marker=mk, lw=2.2, ms=ms, color=col, linestyle=ls, label=lbl)

    ax2.axvline(0.25, color=PURPLE, ls=":", lw=2.0)
    ax2.text(0.27, 11.2, "Lean Theorem 3:\nc_Gamma >= 1/4 peak wall\n(allows k2 <= 18.0)", color="#6B2158", fontsize=8.5, fontweight="bold")
    ax2.annotate(
        "Coon & Curved fail all 20\n(Lean Theorem 4: ghost stays < 0)",
        xy=(0.60, 0.1),
        xytext=(0.45, 5.2),
        arrowprops=dict(arrowstyle="->", color=VERMILION, lw=1.3),
        fontsize=8.3,
        color=VERMILION,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF6F4", edgecolor=VERMILION),
    )
    ax2.set_xlabel("Gravitational width coupling c_Gamma", labelpad=6)
    ax2.set_ylabel("Max passing 8 pi G_N M_gap^2 (5/5 gates)")
    ax2.set_ylim(-1.2, 23.0)
    ax2.set_title("B. Gravitational Width Wall & Second-Sheet Ghost Persistence", pad=10)
    ax2.grid(alpha=0.25, linestyle="--")
    ax2.legend(loc="upper right", fontsize=8.1, frameon=True, framealpha=0.94)

    fig.suptitle("Wave 7A: Level-3 Global Cauchy Verification and Finite-Width Elastic Obstruction", fontsize=12.5, fontweight="bold")
    _save_triplet(fig, fig_dir, "fig2_wave7a_level3_cauchy_and_width_wall")


def main() -> None:
    out_dir = _out_dir()
    data_path = out_dir / "results_wave7a_nonstring_verdict.json"
    data = json.loads(data_path.read_text(encoding="utf-8"))
    fig_dir = out_dir / "figures"
    make_fig1(data, fig_dir)
    make_fig2(data, fig_dir)
    print(f"Generated Wave 7A Arial-only figures -> {fig_dir}", flush=True)


if __name__ == "__main__":
    main()
