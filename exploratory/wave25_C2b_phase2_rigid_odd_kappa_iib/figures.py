"""Task T6c: Publication-Grade 300-DPI Arial-Only Figures (PNG + PDF) with pdffonts Audit.

Generates:
  1. figures/fig1_c2b_phase2_moduli_and_tadpole.{png,pdf}
     Panel A: CKM94-KKLT full 8x8 real Hessian eigenvalues (4 saxions + 4 axions, all strictly positive,
              80-digit FD vs analytical 0.0 rel err) + CMV-1/2A/2B vs CKM94-LVS volume/Hessian comparison.
     Panel B: Bulk-only vs Full Whitney D7-moduli Tadpole Conjecture audit across CMV-1, CMV-2, CKM94-SO(8),
              and CKM94-Whitney showing BBGL (1/3 quot) == X23G (2/3 cover) budgets.
  2. figures/fig2_c2b_phase2_link4_corridors.{png,pdf}
     Panel A: Anisotropic Einstein-frame KK wavelength bands across all 4 Phase 2 vacua vs Lee et al.
              (38.6, 100] um box (highlighting CMV-2B UNRESOLVED_BOX_STRADDLE).
     Panel B: E-Axiverse-fa (7887dd4) stellar-mass BHSR exclusion union & CMV-2A fiber-diff tau_s=31.21
              Lambda_UV sensitivity (M_Pl inside BHSR vs M_s in ULA) + CKM94-KKLT heavy-axion escape.

ZERO TeX/mathtext '$' strings anywhere so PDF embeds strictly ArialMT / Arial-BoldMT fonts.
"""
from __future__ import annotations

import math
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_YELLOW = "#E69F00"
C_GRAY = "#555555"
C_LIGHTRED = "#F4CCCC"
C_LIGHTBLUE = "#CFE2F3"


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#111111",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def verify_pdf_fonts_arial_only(pdf_path: Path) -> list[str]:
    """Run pdffonts and assert every embedded font (stripping 6-char subset prefix) is Arial."""
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = proc.stdout.strip().splitlines()
    assert len(lines) >= 3, f"Unexpected pdffonts output for {pdf_path}:\n{proc.stdout}"
    fonts: list[str] = []
    for line in lines[2:]:
        parts = line.split()
        if not parts:
            continue
        raw = parts[0]
        base = raw.split("+", 1)[-1]
        fonts.append(base)
    allowed = {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}
    bad = [f for f in fonts if f not in allowed]
    assert not bad, f"Non-Arial fonts found in {pdf_path.name}: {bad} (all={fonts})"
    return sorted(set(fonts))


def _save_dual(fig: plt.Figure, stem: str) -> dict[str, Any]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)
    fonts = verify_pdf_fonts_arial_only(pdf_path)
    return {
        "png": f"figures/{stem}.png",
        "pdf": f"figures/{stem}.pdf",
        "dpi": 300,
        "fonts": fonts,
        "arial_only_verified": True,
    }


def generate_figures(t2_out: dict[str, Any], t3_out: dict[str, Any], t4_out: dict[str, Any], t5_out: dict[str, Any]) -> dict[str, Any]:
    """Generate both C2b Phase 2 publication figures and verify Arial-only font embedding."""
    _configure_arial()

    # =========================================================================
    # FIGURE 1: CKM94 8x8 Hessian Spectrum & Whitney Tadpole Conjecture Audit
    # =========================================================================
    fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), gridspec_kw={"width_ratios": [1.0, 1.15]})

    # Panel A: CKM94-KKLT 8x8 Real Hessian Eigenvalues (4 saxions + 4 axions, all strictly positive)
    kk = t3_out["kklt_4mod_benchmark"]
    sax_eigs = kk["hessian_saxion_4x4_eigs"]
    ax_eigs = kk["hessian_axion_4x4_eigs"]
    modes = np.arange(4)
    w = 0.34
    bars_s = ax1.bar(modes - w / 2, sax_eigs, width=w, color=C_BLUE, edgecolor="#111111", linewidth=0.7, label="Saxion 4×4 Hessian (d²V/dτ²)")
    bars_a = ax1.bar(modes + w / 2, ax_eigs, width=w, color=C_TEAL, edgecolor="#111111", linewidth=0.7, label="Axion 4×4 Hessian (d²V/dc²)")
    ax1.set_yscale("log")
    ax1.set_ylim(8e-28, 3.0e-24)
    ax1.set_xticks(modes)
    ax1.set_xticklabels(["Mode 1", "Mode 2", "Mode 3", "Mode 4"], fontsize=9.5)
    ax1.set_ylabel("Hessian eigenvalue (M_P^4 units, all > 0)", fontsize=10, fontweight="bold")
    ax1.set_title("A. CKM94-KKLT 8×8 Hessian Spectrum (Erratum 67)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="y", linestyle=":", alpha=0.5, color="#888888")
    ax1.legend(loc="upper left", fontsize=8.8, frameon=True, framealpha=0.95)
    for b in list(bars_s) + list(bars_a):
        h_val = b.get_height()
        ax1.text(
            b.get_x() + b.get_width() / 2.0,
            h_val * 1.20,
            f"{h_val:.1e}",
            ha="center",
            va="bottom",
            fontsize=7.3,
            rotation=45,
        )
    ax1.text(
        0.03,
        0.79,
        "V = 2720/3 = 906.7, W_0 = -1e-10\nAll 8/8 real eigenvalues > 0\nFD vs analytical rel err = 0.0\nMori curves (4, 8, 4, 2, 4) >= 2",
        transform=ax1.transAxes,
        ha="left",
        va="top",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F7F9FC", "edgecolor": "#AAB7C4"},
    )

    # Panel B: Bulk-Only vs Full Whitney D7-Moduli Tadpole Conjecture Audit (Quotient Units)
    cmv_cfg = t2_out["d3_tadpole_and_whitney_conjecture_audit"]["configs"]
    ckm_so8 = t4_out["orientifold_z6_audit"]["so8_split_tadpole"]
    ckm_w = t4_out["orientifold_z6_audit"]["whitney_on_D6_plus_SO8_on_D4_tadpole"]

    labels = ["CMV-1\n(SU(5), Whitney)", "CMV-2\n(SU(3)×SU(2), W)", "CKM94\n(SO(8) split)", "CKM94\n(Whitney D6+D4)"]
    q_quot = [
        cmv_cfg["CMV-1"]["Q_D3_quotient_budget"],
        cmv_cfg["CMV-2"]["Q_D3_quotient_budget"],
        ckm_so8["Q_D3_quot"],
        ckm_w["Q_D3_quot"],
    ]
    bbgl_bulk = [
        cmv_cfg["CMV-1"]["bbgl_third_bulk_only_quot"],
        cmv_cfg["CMV-2"]["bbgl_third_bulk_only_quot"],
        ckm_so8["n_bulk"] / 3.0,
        ckm_w["n_bulk"] / 3.0,
    ]
    bbgl_full = [
        cmv_cfg["CMV-1"]["bbgl_third_full_fth_quot"],
        cmv_cfg["CMV-2"]["bbgl_third_full_fth_quot"],
        ckm_so8["n_total"] / 3.0,
        ckm_w["n_total"] / 3.0,
    ]
    x = np.arange(len(labels))
    bw = 0.25
    b1 = ax2.bar(x - bw, q_quot, width=bw, color=C_BLUE, edgecolor="#111111", linewidth=0.7, label="Available Q_D3 (quotient = |Q_cover|/2)")
    b2 = ax2.bar(x, bbgl_bulk, width=bw, color=C_TEAL, edgecolor="#111111", linewidth=0.7, label="BBGL (1/3 quot) = X23G (2/3 cover): bulk-only")
    b3 = ax2.bar(x + bw, bbgl_full, width=bw, color=C_ORANGE, edgecolor="#111111", linewidth=0.7, label="BBGL (1/3 quot) = X23G (2/3 cover): bulk + D7")
    ax2.set_yscale("log")
    ax2.set_ylim(18, 4200)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.8)
    ax2.set_ylabel("D3-charge budget / bound (quotient units)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Whitney D7-Moduli vs Tadpole Conjecture (Inference)", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(axis="y", linestyle=":", alpha=0.5, color="#888888")
    ax2.legend(loc="upper left", fontsize=8.1, frameon=True, framealpha=0.95)
    for bars in (b1, b2, b3):
        for b in bars:
            val = b.get_height()
            ax2.text(b.get_x() + b.get_width() / 2.0, val * 1.13, f"{val:.0f}", ha="center", va="bottom", fontsize=7.6)
    ax2.text(
        0.98,
        0.96,
        "All 4 pass bulk-only BBGL (1/3) = X23G (2/3 cover)\nAll 4 FAIL once D7 moduli included\n(Inference, not theorem)",
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFF5F0", "edgecolor": "#D55E00"},
    )

    fig1.tight_layout(w_pad=2.2)
    f1_meta = _save_dual(fig1, "fig1_c2b_phase2_moduli_and_tadpole")

    # =========================================================================
    # FIGURE 2: Live Link 4 Stress-Tests (SRG v4 Lee Micron Box & BHSR 7887dd4)
    # =========================================================================
    fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(12.2, 4.9), gridspec_kw={"width_ratios": [1.05, 1.05]})

    # Panel A: Short-Range Gravity KK wavelength bands vs Lee (38.6, 100] um window
    srg = t5_out["srg_v4_stress_test"]
    vac_names = ["CKM94-KKLT", "CMV-1\n(GUT-LVS)", "CMV-2A\n(TeV-SUSY)", "CMV-2B\n(50-dig exact)", "CMV-2B\n(paper V=8.3e28)"]
    srg_keys = ["CKM94-KKLT", "CMV-1", "CMV-2A", "CMV-2B", "CMV-2B_paper_eq546_benchmark"]
    y_pos = np.arange(len(vac_names))

    ax3.axvspan(38.6, 100.0, color=C_LIGHTRED, alpha=0.85, label="Lee et al. (2020) box (38.6, 100] μm")
    ax3.axvline(38.6, color=C_ORANGE, linestyle="--", linewidth=1.2)
    ax3.axvline(100.0, color=C_ORANGE, linestyle="--", linewidth=1.2)
    for idx, k in enumerate(srg_keys):
        lo = srg[k]["lambda_lo_um"]
        hi = srg[k]["lambda_hi_um"]
        nom = math.sqrt(lo * hi)
        is_straddle = srg[k]["srg_v4_disposition"] == "UNRESOLVED_BOX_STRADDLE"
        col = C_ORANGE if is_straddle else C_BLUE
        ax3.plot([lo, hi], [idx, idx], color=col, linewidth=4.5, solid_capstyle="round")
        ax3.plot(nom, idx, marker="o", color="#111111", markersize=5.5, zorder=5)
        tag = "STRADDLES LEE BOX" if is_straddle else f"{srg[k]['decades_below_38_6_um_from_upper_edge']:.1f} dec below"
        text_x = hi * 3.5 if not is_straddle else lo * 0.04
        ha_align = "left" if not is_straddle else "right"
        ax3.text(text_x, idx, tag, va="center", ha=ha_align, fontsize=8.0, fontweight="bold" if is_straddle else "normal", color=col)

    ax3.set_xscale("log")
    ax3.set_xlim(1e-28, 3e3)
    ax3.set_ylim(-0.6, 4.6)
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(vac_names, fontsize=9.0)
    ax3.set_xlabel("Anisotropic Einstein-frame KK wavelength estimate λ_KK (μm)", fontsize=9.8, fontweight="bold")
    ax3.set_title("A. SRG v4 (86c0d34) Short-Range Gravity Corridor", fontsize=10.5, fontweight="bold", pad=10)
    ax3.grid(axis="x", linestyle=":", alpha=0.5, color="#888888")
    ax3.legend(loc="lower right", fontsize=8.2, frameon=True, framealpha=0.95)
    ax3.text(
        0.03,
        0.96,
        "All 4 candidates: TEMPLATE_CHECK_REQUIRED\n(multiple_yukawa_terms; Gate 5 OPEN)",
        transform=ax3.transAxes,
        ha="left",
        va="top",
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.32", "facecolor": "#F7F9FC", "edgecolor": "#AAB7C4"},
    )

    # Panel B: E-Axiverse-fa (7887dd4) Stellar BHSR & ULA Lambda_UV Sensitivity
    bhsr = t5_out["bhsr_7887dd4_stress_test"]
    m_min_bhsr, m_max_bhsr = bhsr["union_m_range_eV"]
    c2a_ax = bhsr["CMV-2A_fiber_diff_axion"]
    ckm_ax = bhsr["CKM94_KKLT_lightest_axion"]

    # Shade 7887dd4 stellar-BHSR exclusion union (unquenched f_a > 2 f_cd ~ 4.74e12 GeV) and ULA window
    ax4.fill_between([m_min_bhsr, m_max_bhsr], [4.74e12, 4.74e12], [1e19, 1e19], color=C_LIGHTRED, alpha=0.85, label="7887dd4 5-BH BHSR union (f_a > 2 f_cd)")
    ax4.axvspan(1e-32, 1e-24, color=C_LIGHTBLUE, alpha=0.65, label="ULA Planck+BOSS window (1e-32 to 1e-24 eV)")

    # Plot CMV-2A Lambda_UV sensitivity bracket from M_s to M_Pl at f_pert = 8.78e15 GeV
    f_c2a = c2a_ax["f_pert_GeV"]
    m_ms = c2a_ax["m_a_at_Ms_eV"]
    m_mpl = c2a_ax["m_a_at_MPl_eV"]
    ax4.plot([m_ms, m_mpl], [f_c2a, f_c2a], color=C_ORANGE, linewidth=2.5, linestyle="-", zorder=4)
    ax4.scatter([m_mpl], [f_c2a], s=75, color=C_ORANGE, edgecolor="#111111", zorder=6, label="CMV-2A τ_s=31.21 (Λ_UV = M_Pl, IN BHSR)")
    ax4.scatter([m_ms], [f_c2a], s=75, marker="s", color=C_BLUE, edgecolor="#111111", zorder=6, label="CMV-2A τ_s=31.21 (Λ_UV = M_s, ULA)")

    # Plot CKM94-KKLT heavy stabilized axion (4/4 heavy)
    ax4.scatter([ckm_ax["m_a_eV"]], [1.7e16], s=85, marker="^", color=C_TEAL, edgecolor="#111111", zorder=6, label="CKM94-KKLT (all 4 axions heavy)")

    ax4.annotate(
        "13.2-decade Λ_UV shift\n(M_s -> M_Pl)",
        xy=(1e-19, f_c2a * 0.85),
        xytext=(1e-19, 1.2e14),
        ha="center",
        va="top",
        fontsize=8.1,
        fontweight="bold",
        color=C_ORANGE,
        arrowprops={"arrowstyle": "->", "color": C_ORANGE, "lw": 1.2},
    )
    ax4.annotate(
        f"CKM94-KKLT\n(m_a = {ckm_ax['m_a_eV']:.1e} eV)",
        xy=(ckm_ax["m_a_eV"], 1.5e16),
        xytext=(1e4, 2.0e14),
        ha="center",
        va="top",
        fontsize=8.0,
        fontweight="bold",
        color=C_TEAL,
        arrowprops={"arrowstyle": "->", "color": C_TEAL, "lw": 1.2},
    )

    ax4.set_xscale("log")
    ax4.set_yscale("log")
    ax4.set_xlim(1e-33, 1e18)
    ax4.set_ylim(1e11, 3e18)
    ax4.set_xlabel("Axion mass m_a (eV)", fontsize=9.8, fontweight="bold")
    ax4.set_ylabel("Perturbative decay constant f_a (GeV)", fontsize=9.8, fontweight="bold")
    ax4.set_title("B. E-Axiverse-fa (7887dd4) BHSR & ULA Sensitivity", fontsize=10.5, fontweight="bold", pad=10)
    ax4.grid(True, which="major", linestyle=":", alpha=0.5, color="#888888")
    ax4.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.95)

    fig2.tight_layout(w_pad=2.2)
    f2_meta = _save_dual(fig2, "fig2_c2b_phase2_link4_corridors")

    return {
        "status": "COMPLETED",
        "arial_only_all_verified": True,
        "fig1": f1_meta,
        "fig2": f2_meta,
    }
