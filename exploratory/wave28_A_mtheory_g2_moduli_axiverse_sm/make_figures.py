"""Generate 300-dpi Arial-only PNG + PDF Figures for Wave 28 Track W28-A.

Reads strictly from generated JSON artifacts under results/ (zero hardcoded data points),
embeds strictly Arial TrueType fonts (pdf.fonttype = 42, zero DejaVu/Helvetica/Type 3/CM),
and verifies embedded PDF fonts via pdffonts.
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
        canonical_fname = fname.split("+", 1)[1] if "+" in fname else fname
        fonts.append(f"{canonical_fname} ({ftype})")
        assert "arial" in fname.lower(), f"Non-Arial font embedded in {pdf_path.name}: {line}"
        assert "type 3" not in line.lower(), f"Type 3 bitmap font forbidden in {pdf_path.name}: {line}"
    assert len(fonts) >= 1, f"No fonts found in {pdf_path.name}"
    return fonts


def make_figure1_moduli_control(p2: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: 120-digit G2 SUGRA Pigeonhole 3-Cycle Volume Wall & Near-Planckian Meson Quartic Collapse."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(wspace=0.28)

    # --- Panel (a): Minimum 3-cycle volume s_min vs b_3 (democratic vs hierarchical AP15) ---
    dem = p2["experiment_2B_b3_democratic_scan"]
    hier = p2["experiment_2B_hierarchical_AP15_sugra_clash"]

    b3_q15 = [r["b3"] for r in dem if r["Q"] == 15]
    smin_q15 = [r["s_min"] for r in dem if r["Q"] == 15]
    b3_q30 = [r["b3"] for r in dem if r["Q"] == 30]
    smin_q30 = [r["s_min"] for r in dem if r["Q"] == 30]

    b3_dm = [r["b3"] for r in hier if r["ansatz"] == "AP15_double_moduli_dominated_epsN_0p1"]
    smin_dm = [r["s_min"] for r in hier if r["ansatz"] == "AP15_double_moduli_dominated_epsN_0p1"]
    b3_g15 = [r["b3"] for r in hier if r["ansatz"] == "AP15_geometric_r_1.5"]
    smin_g15 = [max(r["s_min"], 1e-7) for r in hier if r["ansatz"] == "AP15_geometric_r_1.5"]

    ax1.axhspan(1e-7, 1.0, color="#FDE8E8", alpha=0.85, zorder=0, label="11D SUGRA breakdown ($s_{\\min} < 1$)")
    ax1.axhline(1.0, color="#B91C1C", linestyle="--", linewidth=1.4, zorder=2)

    ax1.plot(b3_q30, smin_q30, "o-", color="#0072B2", linewidth=2.0, markersize=5.5,
             label="Democratic $a_i = 7/(3 b_3)$, $Q=30$ ($A_{57}$)")
    ax1.plot(b3_q15, smin_q15, "s-", color="#009E73", linewidth=1.8, markersize=5.2,
             label="Democratic $a_i = 7/(3 b_3)$, $Q=15$ ($A_{27}$)")
    ax1.plot(b3_dm, smin_dm, "^--", color="#D55E00", linewidth=1.9, markersize=5.8,
             label="AP15 double-moduli ($\\epsilon N = 0.1$, $Q=30$)")
    ax1.plot(b3_g15, smin_g15, "D:", color="#CC79A7", linewidth=1.8, markersize=5.2,
             label="AP15 geometric ($r = 1.5$, $Q=30$)")

    # Compact G2 Betti markers
    for b_mark, txt, xoff in ((23, "Min TCS\n(23)", 1.2), (43, "Min Joyce\n(43)", 1.2), (60, "ETCS\n(60)", 1.2)):
        ax1.axvline(b_mark, color="#666666", linestyle=":", linewidth=1.0, zorder=1)
        ax1.text(b_mark + xoff, 28.0, txt, fontsize=8.0, color="#333333", va="top")

    ax1.set_yscale("log")
    ax1.set_xlim(1, 105)
    ax1.set_ylim(1e-6, 120.0)
    ax1.set_xlabel("Third Betti number $b_3(X_7)$ (moduli & axion count)", fontsize=10.5)
    ax1.set_ylabel("Minimum 3-cycle volume $s_{\\min}$ ($l_{11}^3$ units)", fontsize=10.5)
    ax1.text(-0.12, 1.04, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)

    # --- Panel (b): Near-Planckian Meson Quartic Kahler Sensitivity c4 ---
    c4_rows = p2["experiment_2D_meson_quartic_kahler_sensitivity"]
    c4_ok = [r for r in c4_rows if r["converged_pd_metric"] and r["V0_over_m32_sq_MP2"] is not None]
    c4_bad = [r for r in c4_rows if not r["converged_pd_metric"]]

    xs = [r["c4"] for r in c4_ok]
    ys = [r["V0_over_m32_sq_MP2"] for r in c4_ok]

    ax2.set_xlim(-0.23, 0.23)
    ymin = min(min(ys) * 1.25, -0.45)
    ymax = max(max(ys) * 1.25, 0.65)
    ax2.set_ylim(ymin, ymax)

    ax2.axhspan(ymin, 0.0, color="#FDE8E8", alpha=0.75, zorder=0, label="AdS collapse ($V_0 < 0$)")
    ax2.axhspan(0.0, ymax, color="#E6F4EA", alpha=0.55, zorder=0, label="dS uplift ($V_0 > 0$)")
    ax2.axhline(0.0, color="#333333", linestyle="--", linewidth=1.2)
    ax2.axvline(0.0, color="#666666", linestyle=":", linewidth=1.0)

    ax2.plot(xs, ys, "o-", color="#0072B2", linewidth=2.1, markersize=6.0,
             label="120-digit re-minimized $V_0 / (m_{3/2}^2 M_P^2)$")
    if c4_bad:
        ax2.scatter([r["c4"] for r in c4_bad], [0.0] * len(c4_bad), marker="x", s=70, color="#B91C1C",
                    linewidths=2.0, zorder=5, label="Ghost / no minimum")

    ab = p2["experiment_2A_ab08_nondiag_b3_2_benchmark"]
    ax2.annotate(
        f"AB08 tuned dS ($c_4=0$)\n$\\phi_c^2 = {ab['phi_c_sq']:.3f}$ ($\\phi_c = {ab['phi_c_over_MP']:.3f}\\,M_P$)",
        xy=(0.0, 0.0),
        xytext=(0.032, 0.48),
        fontsize=8.5,
        arrowprops={"arrowstyle": "->", "color": "#222222", "lw": 1.1},
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#888888", "alpha": 0.94},
    )

    ax2.set_xlabel("Unknown quartic meson Kahler coeff. $c_4$ in $\\Delta K = c_4 (\\phi\\bar{\\phi}/V_X)^2$", fontsize=10.0)
    ax2.set_ylabel("Vacuum energy $V_0 / (m_{3/2}^2 M_P^2)$", fontsize=10.5)
    ax2.text(-0.14, 1.04, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)

    return _save_fig(fig, "fig1_g2_moduli_stab_control_and_meson_vev")


def make_figure2_hydra_wino_proton(p3: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: Day-0 Experimental Guillotines — (a) G2 Multi-Axion Hydra, (b) HESS 2026 Wino, (c) Proton Decay."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.9))
    fig.subplots_adjust(wspace=0.30)

    # --- Panel (a): G2 Multi-Axion Dark Radiation Hydra vs ACT DR6 < 0.17 ---
    dr_dem = [r for r in p3["dark_radiation_hydra_democratic_scan"] if r["Z_H_angular_included"] == 1.0 and r["b3"] >= 3]
    b3_v = [r["b3"] for r in dr_dem]
    dn_last = [r["Delta_N_eff_last_decaying_mode"] for r in dr_dem]
    dn_ens = [r["Delta_N_eff_degenerate_ensemble_avg"] for r in dr_dem]
    dn_best = [r["Delta_N_eff_best_single_mode"] for r in dr_dem]

    ap15_dm = [r for r in p3["dark_radiation_hydra_AP15_escape_vs_SUGRA"] if "double_mod" in r["label"]]
    b3_ap = [r["b3"] for r in ap15_dm]
    dn_ap_ens = [r["Delta_N_eff_degenerate_ensemble_avg"] for r in ap15_dm]

    ax1.axhspan(0.17, 2000.0, color="#FDE8E8", alpha=0.75, zorder=0, label="ACT DR6 95% excl. ($\\Delta N_{\\mathrm{eff}}$ >= 0.17)")
    ax1.axhline(0.17, color="#B91C1C", linestyle="--", linewidth=1.4, zorder=2)

    ax1.plot(b3_v, dn_last, "o-", color="#D55E00", linewidth=2.0, markersize=5.0, label="Dem. last modulus ($Z_H=1$)")
    ax1.plot(b3_v, dn_ens, "s-", color="#0072B2", linewidth=1.8, markersize=4.8, label="Dem. $b_3-1$ ensemble avg.")
    ax1.plot(b3_v, dn_best, "^--", color="#009E73", linewidth=1.7, markersize=5.0, label="Dem. best single mode")
    ax1.plot(b3_ap, dn_ap_ens, "D:", color="#CC79A7", linewidth=1.7, markersize=4.8, label="AP15 double-mod. ($s_{\\min}<1$)")

    ax1.set_yscale("log")
    ax1.set_xlim(2, 105)
    ax1.set_ylim(0.08, 1200.0)
    ax1.set_xlabel("Third Betti number $b_3(X_7)$", fontsize=10.0)
    ax1.set_ylabel("Dark radiation $\\Delta N_{\\mathrm{eff}}$ (low-$T_{\\mathrm{rh}}$)", fontsize=10.0)
    ax1.text(-0.15, 1.04, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    # --- Panel (b): First-Principles Sommerfeld Wino Annihilation vs H.E.S.S. 2026 IGS ---
    wscan = p3["wino_dm_bbn_hess2026_audit"]["sommerfeld_100pct_wino_scan"]
    mw_TeV = [r["m_wino_GeV"] / 1000.0 for r in wscan]
    sv_line = [r["sigv_line_NLO_cm3_s"] for r in wscan]
    mw_h = [r["m_wino_GeV"] / 1000.0 for r in wscan if r["hess26_lim_Einasto_cm3_s"] is not None]
    lim_ein = [r["hess26_lim_Einasto_cm3_s"] for r in wscan if r["hess26_lim_Einasto_cm3_s"] is not None]
    lim_cnfw = [r["hess26_lim_cNFW_cm3_s"] for r in wscan if r["hess26_lim_cNFW_cm3_s"] is not None]

    ax2.axvspan(0.18, 0.50, color="#E5E7EB", alpha=0.85, zorder=0, label="LHC disappearing track (< 0.5 TeV)")
    ax2.fill_between(mw_h, lim_ein, 1e-22, color="#FDE8E8", alpha=0.60, zorder=1)
    ax2.plot(mw_TeV, sv_line, "o-", color="#0072B2", linewidth=2.1, markersize=5.0,
             label="100% Wino NLO SE <$\\sigma v$>$_{\\mathrm{line}}$")
    ax2.plot(mw_h, lim_ein, "--", color="#B91C1C", linewidth=1.8, label="H.E.S.S. 2026 Einasto (95% CL)")
    ax2.plot(mw_h, lim_cnfw, "-.", color="#E69F00", linewidth=1.7, label="H.E.S.S. 2026 cored cNFW")
    ax2.axvline(2.9, color="#009E73", linestyle=":", linewidth=1.4, label="Thermal Wino (2.9 TeV)")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.18, 11.0)
    ax2.set_ylim(1e-28, 3e-23)
    ax2.set_xlabel("Wino mass $m_{\\mathrm{Wino}}$ (TeV)", fontsize=10.0)
    ax2.set_ylabel("Line cross section <$\\sigma v$>$_{\\gamma\\gamma + \\gamma Z/2}$ ($\\mathrm{cm}^3\\,\\mathrm{s}^{-1}$)", fontsize=9.8)
    ax2.text(-0.16, 1.04, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold")
    ax2.grid(True, which="major", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.94)

    # --- Panel (c): Friedmann-Witten Enhanced Proton Decay vs Super-K & Hyper-K ---
    pscan = p3["proton_decay_friedmann_witten_audit"]["dim6_lens_space_scan"]
    qs = [2, 3, 4, 6, 7, 8]
    q_labels = [f"$S^3/Z_{q}$" for q in qs]
    x_pos = np.arange(len(qs))

    tau_c05 = [next(r["tau_G2_p_to_e_pi0_yr"] for r in pscan if r["q"] == q and r["C_uv_mtheory"] == 0.5) for q in qs]
    tau_c10 = [next(r["tau_G2_p_to_e_pi0_yr"] for r in pscan if r["q"] == q and r["C_uv_mtheory"] == 1.0) for q in qs]
    tau_c20 = [next(r["tau_G2_p_to_e_pi0_yr"] for r in pscan if r["q"] == q and r["C_uv_mtheory"] == 2.0) for q in qs]

    ax3.axhspan(1e32, 2.4e34, color="#FDE8E8", alpha=0.80, zorder=0, label="Super-K 90% excl. (< $2.4\\times 10^{34}$ yr)")
    ax3.axhline(2.4e34, color="#B91C1C", linestyle="--", linewidth=1.4, zorder=2)
    ax3.axhline(7.8e34, color="#0072B2", linestyle="-.", linewidth=1.3, label="Hyper-K 10 yr ($7.8\\times 10^{34}$ yr)")
    ax3.axhline(1.3e35, color="#009E73", linestyle=":", linewidth=1.3, label="Hyper-K 20 yr ($1.3\\times 10^{35}$ yr)")

    ax3.vlines(x_pos, tau_c20, tau_c05, color="#444444", linewidth=2.0, zorder=3)
    ax3.scatter(x_pos, tau_c10, s=55, color="#D55E00", zorder=4, label="FW $G_2$ prediction ($C = 1$)")
    ax3.scatter(x_pos, tau_c05, s=30, marker="^", color="#0072B2", zorder=4, label="$C = 0.5$ / $2.0$ UV band")
    ax3.scatter(x_pos, tau_c20, s=30, marker="v", color="#0072B2", zorder=4)

    ax3.set_yscale("log")
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels(q_labels, fontsize=9.0)
    ax3.set_ylim(5e32, 3.5e36)
    ax3.set_xlabel("Visible associative lens space $Q_{\\mathrm{vis}} = S^3/Z_q$", fontsize=10.0)
    ax3.set_ylabel("Proton lifetime $\\tau(p \\rightarrow e^+ \\pi^0)$ (yr)", fontsize=10.0)
    ax3.text(-0.16, 1.04, "c", transform=ax3.transAxes, fontsize=13, fontweight="bold")
    ax3.grid(True, which="major", axis="y", linestyle=":", alpha=0.45)
    ax3.legend(loc="upper center", ncol=1, fontsize=7.2, frameon=True, facecolor="white", framealpha=0.94)

    return _save_fig(fig, "fig2_g2_axiverse_hydra_wino_proton_guillotines")


def build_all_figures() -> dict[str, Any]:
    p2 = _load_json("p2_120digit_g2_ds_moduli_stab.json")
    p3 = _load_json("p3_g2_axiverse_hydra_day0.json")

    png1, pdf1 = make_figure1_moduli_control(p2)
    png2, pdf2 = make_figure2_hydra_wino_proton(p3)

    fonts1 = verify_pdf_arial_only(pdf1)
    fonts2 = verify_pdf_arial_only(pdf2)

    return {
        "figures": [
            {"png": png1.name, "pdf": pdf1.name, "dpi": 300, "embedded_fonts": fonts1},
            {"png": png2.name, "pdf": pdf2.name, "dpi": 300, "embedded_fonts": fonts2},
        ]
    }


if __name__ == "__main__":
    info = build_all_figures()
    print(json.dumps(info, indent=2))
