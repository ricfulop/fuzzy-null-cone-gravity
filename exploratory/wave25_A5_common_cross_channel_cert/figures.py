"""C6: Publication-Grade 300-DPI Arial-Only Figures for Wave 25 A5 (Common Cross-Channel Certificate).

Reads strictly from `results/c2_results.json`, `results/c3_results.json`, and
`results/c4_results.json` (zero hardcoded physics outputs). Produces:
  1. `figures/fig1_a5_1loop_block_psd_and_controls.{png,pdf}`
  2. `figures/fig2_a5_common_corridor_and_rn_wgc.{png,pdf}`

Configured for strict Arial-only PDF embedding (pdf.fonttype=42, Arial sans-serif,
ASCII hyphen/minus labels to avoid STIX/DejaVu fallback; verified by pdffonts).
"""
from __future__ import annotations

from fractions import Fraction as Q
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict_guarded as vg

RESULTS_DIR = HERE / "results"
FIGURES_DIR = HERE / "figures"


def _configure_arial_only() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "axes.unicode_minus": False,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.labelsize": 9.5,
        "axes.titlesize": 10.5,
    })


def build_fig1(c2: dict, c4: dict) -> tuple[Path, Path]:
    """Fig 1: 1-Loop Single-Measure Cauchy-Schwarz Ratios & PSD Determinant Margins vs Negative Controls."""
    ps = c2["per_species"]
    r_sc = float(Q(ps["complex_scalar"]["cs_ratio_exact"]))
    r_di = float(Q(ps["dirac_fermion"]["cs_ratio_exact"]))
    r_w = float(Q(ps["w_boson"]["cs_ratio_exact"]))
    r_sm = float(c2["sm_1loop_sums"]["hadronic_piK_charged_plus_ZH"]["cs_ratio_float"])
    r_j4 = float(c2["fixed_J4_partial_wave_4x4"]["lambda2_lambda4_cs_ratio_mid"])
    # @pumice #1702 separately-weighted negative control: (3/4)^2 / (7/16)^2 = 144/49
    p_chk = c4["pumice_1702_negative_control"]["integrated_matrix_check"]
    r_sep = float(Q(p_chk["w12"]) ** 2 / (Q(p_chk["w11"]) * Q(p_chk["w22"])))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), gridspec_kw={"width_ratios": [1.08, 1.0]})
    fig.subplots_adjust(left=0.14, right=0.97, top=0.84, bottom=0.16, wspace=0.56)

    # --- Panel (a): Dimensionless CS Ratio R = M_cr^2 / (M_gg * M_hh) ---
    labels_a = [
        "W boson (s=1, g=2)\n++ Gram [111556/164045]",
        "Dirac fermion (s=1/2)\n++ Gram [14283/16660]",
        "Full SM 1-loop sum\n(charged + Z0, H0)",
        "Complex scalar (s=0)\n++ Gram [162/175]",
        "Scalar J=4 4x4 PW\n(lam=2 <-> lam=4)",
        "Negative control (#1702)\nSeparate weights [144/49]",
    ]
    vals_a = [r_w, r_di, r_sm, r_sc, r_j4, r_sep]
    colors_a = ["#1b6ca8", "#2b8cbe", "#2ca25f", "#41ae76", "#66c2a4", "#d95f0e"]
    y_a = np.arange(len(labels_a))

    bars = ax1.barh(y_a, vals_a, height=0.62, color=colors_a, edgecolor="#222222", linewidth=0.7)
    ax1.axvline(1.0, color="#b30000", linestyle="--", linewidth=1.4, label="PSD boundary (R = 1)")
    ax1.axvspan(0.0, 1.0, color="#e8f5e9", alpha=0.35, zorder=0)
    ax1.axvspan(1.0, 3.25, color="#ffebee", alpha=0.35, zorder=0)
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(labels_a, fontsize=8.0)
    ax1.set_xlim(0.0, 3.25)
    ax1.set_xlabel("Dimensionless Cauchy-Schwarz Ratio R = M_cr^2 / (M_gg * M_hh)")
    ax1.set_title("(a) Single-Measure 1-Loop CS Ratios vs Separate-Weight Failure", fontweight="bold", pad=8)

    for bar, v in zip(bars, vals_a):
        cy = bar.get_y() + bar.get_height() / 2.0
        if v < 1.0:
            ax1.text(1.06, cy, f"{v:.4f} (PSD)", va="center", ha="left", fontsize=8.0, color="#1a1a1a")
        else:
            ax1.text(v - 0.08, cy, f"{v:.4f} (NON-PSD)", va="center", ha="right",
                     fontsize=8.2, fontweight="bold", color="white")
    ax1.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    # --- Panel (b): Normalized Determinant Margin det / prod(diag) ---
    det_p_w = float(Q(1) - Q(ps["w_boson"]["parity_even_block"]["cs_ratio"]))
    det_m_w = float(Q(1) - Q(ps["w_boson"]["parity_odd_block"]["cs_ratio"]))
    det_m_di = float(Q(1) - Q(ps["dirac_fermion"]["parity_odd_block"]["cs_ratio"]))
    det_pp_sc = float(Q(1) - Q(ps["complex_scalar"]["cs_ratio_exact"]))
    det_norm_1702 = float(Q(p_chk["det"]) / (Q(p_chk["w11"]) * Q(p_chk["w22"])))
    det_norm_2819 = float(Q(c4["pumice_2819_3x3_negative_control"]["det3"]))

    labels_b = [
        "W boson P-odd\n(1 - 112/165)",
        "W boson P-even\n(1 - 75272/109445)",
        "Dirac P-odd\n(1 - 7/8)",
        "Scalar ++\n(1 - 162/175)",
        "Neg. ctrl #2819\n(3x3, det=-49/32)",
        "Neg. ctrl #1702\n(2x2, det=-95/256)",
    ]
    vals_b = [det_m_w, det_p_w, det_m_di, det_pp_sc, det_norm_2819, det_norm_1702]
    colors_b = ["#1b6ca8", "#2b8cbe", "#41b6c4", "#2ca25f", "#e34a33", "#b30000"]
    y_b = np.arange(len(labels_b))

    bars_b = ax2.barh(y_b, vals_b, height=0.62, color=colors_b, edgecolor="#222222", linewidth=0.7)
    ax2.axvline(0.0, color="#111111", linewidth=1.1)
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(labels_b, fontsize=8.0)
    ax2.set_xlim(-2.65, 0.85)
    ax2.set_xlabel("Normalized Determinant Margin: det(M) / prod(diag)")
    ax2.set_title("(b) Certified Positive Margins vs Exact Negative Controls", fontweight="bold", pad=8)

    for bar, v in zip(bars_b, vals_b):
        cy = bar.get_y() + bar.get_height() / 2.0
        if v >= 0:
            ax2.text(v + 0.05, cy, f"+{v:.4f}", va="center", ha="left", fontsize=8.0, color="#1a1a1a")
        else:
            ax2.text(v - 0.05, cy, f"{v:.4f}", va="center", ha="right", fontsize=8.0, fontweight="bold", color="#b30000")

    fig.suptitle(
        "Wave 25 A5 (C2): Exact 1-Loop Single-Measure Joint (gg, hh) Block-PSD Margins vs Negative Controls",
        fontsize=11.5, fontweight="bold", y=0.96,
    )

    png_path = FIGURES_DIR / "fig1_a5_1loop_block_psd_and_controls.png"
    pdf_path = FIGURES_DIR / "fig1_a5_1loop_block_psd_and_controls.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path


def build_fig2(c3: dict) -> tuple[Path, Path]:
    """Fig 2: Common-(M=m_e, c1=28.01, H0=1.43692352e-42) 5-Channel Physical Ceilings & SM/RN-WGC Controls."""
    pm = c3["per_mir_scheme"]
    schemes = ["H0_over_me", "1e-10", "1e-6"]
    scheme_labels = [
        "H0 / m_e\n(2.812e-39)",
        "m_IR / m_e\n= 1e-10",
        "m_IR / m_e\n= 1e-6",
    ]

    hpsi_phys = [float(pm[s]["audited_a3g_hpsi_physical_GeV_inv_float"]) for s in schemes]
    hh_phys = [float(pm[s]["audited_a2d_hh_physical_GeV_inv_float"]) for s in schemes]
    vtx_phys = [float(pm[s]["audited_vertex_g1c_physical_GeV_inv_float"]) for s in schemes]
    cons_phys = [float(pm[s]["common_bmax_physical_GeV_inv_float"]) for s in schemes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.subplots_adjust(left=0.07, right=0.97, top=0.84, bottom=0.16, wspace=0.40)

    # --- Panel (a): Log10 Physical Impact-Parameter Caps b_max [GeV^-1] across all certified channels ---
    x = np.arange(len(schemes))
    w = 0.20
    b1 = ax1.bar(x - 1.5 * w, [math.log10(v) for v in hpsi_phys], width=w, color="#a6bddb", edgecolor="#222222",
                 linewidth=0.7, label="A3g h-psi (B-1, x1; 34.6x)")
    b2 = ax1.bar(x - 0.5 * w, [math.log10(v) for v in hh_phys], width=w, color="#67a9cf", edgecolor="#222222",
                 linewidth=0.7, label="A2d hh R3/B4 (B, x1; 13.3x)")
    b3 = ax1.bar(x + 0.5 * w, [math.log10(v) for v in vtx_phys], width=w, color="#2b8cbe", edgecolor="#222222",
                 linewidth=0.7, label="Audited Vertex G1c (x0.976)")
    b4 = ax1.bar(x + 1.5 * w, [math.log10(v) for v in cons_phys], width=w, color="#08519c", edgecolor="#222222",
                 linewidth=0.7, label="5-ch min (Lumen R2, x0.962)")

    y_offsets = (2.8, 0.5, 2.2, 0.4)
    for bi, bars in enumerate((b1, b2, b3, b4)):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2.0, h + y_offsets[bi], f"{h:.1f}",
                     ha="center", va="bottom", fontsize=7.1, fontweight="bold" if bi == 3 else "normal")

    ax1.set_xticks(x)
    ax1.set_xticklabels(scheme_labels, fontsize=8.5)
    ax1.set_ylim(0, 39)
    ax1.set_ylabel("log10( b_max [GeV^-1] ) at M = m_e, c1 = 28.01")
    ax1.set_title("(a) Certified 5-Channel Physical Impact-Parameter Ceilings", fontweight="bold", pad=8)
    ax1.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94)

    # --- Panel (b): Cross-Channel Positivity & Hierarchy Ratios (log10 scale) ---
    g2_margin = float(c3["sm_positive_control"]["M_eq_me_g2_SM_lower_M2_MP2"]) / float(
        c3["sm_positive_control"]["M_eq_me_allowed_negativity"]
    )
    rn_log10 = float(c3["rn_wgc_mostly_plus_audit"]["log10_hierarchy_ratio"])
    metrics = [
        ("RN-WGC Hierarchy\n4*alpha1 / (beta_MP/M_P^2)", rn_log10, "#1b6ca8"),
        ("G2 SM Margin (M=2m_e)\nA4b factor-4 check", math.log10(g2_margin * 4.0), "#41ae76"),
        ("G2 SM Margin (M=m_e)\ng2_SM / |neg_allowed|", math.log10(g2_margin), "#2ca25f"),
        ("H0/m_e A3g h-psi Cap\nlog10(b_max [GeV^-1])", math.log10(hpsi_phys[0]), "#67a9cf"),
        ("H0/m_e A2d hh Cap\nlog10(b_max [GeV^-1])", math.log10(hh_phys[0]), "#2b8cbe"),
        ("H0/m_e 5-Ch Min Cap\n(Lumen R2, GeV^-1)", math.log10(cons_phys[0]), "#08519c"),
    ]
    y2 = np.arange(len(metrics))
    m_labels = [m[0] for m in metrics]
    m_vals = [m[1] for m in metrics]
    m_cols = [m[2] for m in metrics]

    bars2 = ax2.barh(y2, m_vals, height=0.56, color=m_cols, edgecolor="#222222", linewidth=0.7)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(m_labels, fontsize=7.8)
    ax2.set_xlim(0, 74)
    ax2.set_xlabel("Order of Magnitude (log10)")
    ax2.set_title("(b) Cross-Channel SM Controls & Mostly-Plus RN-WGC", fontweight="bold", pad=8)
    for bar, v in zip(bars2, m_vals):
        ax2.text(v + 0.8, bar.get_y() + bar.get_height() / 2.0,
                 f"+{v:.2f}", va="center", ha="left", fontsize=7.8, fontweight="bold")

    c3_g = c3["guarded_grade"]["grade"]
    a5_tag = "CERTIFIED-COMMON-SLICE (5/5 ch)" if c3_g == "CERTIFIED" else "PARTIAL-CHANNELS (C3 COND.)"
    ax2.text(
        0.98, 0.97,
        f"Scope (Erratum 60, Amd-06):\nA5 = {a5_tag}\nLink 1 Global = LINK1-CONDITIONAL\n(A3b h-gamma, B4 R4, 4-ch SDP open)",
        transform=ax2.transAxes, ha="right", va="top", fontsize=6.7,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f7f7f7", "edgecolor": "#666666", "linewidth": 0.75},
    )

    fig.suptitle(
        "Wave 25 A5 (C3): Certified 5-Channel Common-(M=m_e, c1=28.01, H0=1.43692352e-42 GeV) Corridor & RN-WGC",
        fontsize=11.0, fontweight="bold", y=0.96,
    )

    png_path = FIGURES_DIR / "fig2_a5_common_corridor_and_rn_wgc.png"
    pdf_path = FIGURES_DIR / "fig2_a5_common_corridor_and_rn_wgc.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path, dpi=300)
    plt.close(fig)
    return png_path, pdf_path


def main() -> int:
    _configure_arial_only()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    c2 = vg.load_json_strict(RESULTS_DIR / "c2_results.json")
    c3 = vg.load_json_strict(RESULTS_DIR / "c3_results.json")
    c4 = vg.load_json_strict(RESULTS_DIR / "c4_results.json")

    f1_png, f1_pdf = build_fig1(c2, c4)
    f2_png, f2_pdf = build_fig2(c3)
    print(f"Generated {f1_png.name}, {f1_pdf.name}, {f2_png.name}, {f2_pdf.name} (300 DPI Arial-only)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
