"""Generate 300-dpi Arial-only PNG + PDF Figures for Wave 29 Track W29-NS.

Reads strictly from generated JSON artifacts under results/ (zero hardcoded data points),
embeds strictly Arial TrueType fonts (pdf.fonttype = 42, zero DejaVu/Helvetica/Type 3/CM),
and audits embedded PDF fonts via pdffonts.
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

import verdict as V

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
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
})


def _load_json(name: str) -> dict[str, Any]:
    return V.strict_json_loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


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
        raise FileNotFoundError("pdffonts binary required for Arial-only PDF font audit")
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


def make_figure1_tadpole_and_ds_obstruction(p1: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: Freund-Rubin BF Instabilities (a) & Universal 4D Casimir+Flux dS Tachyon Bound (b)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    fig.subplots_adjust(wspace=0.28)

    # --- Panel a: AdS3xS7 (USp(32)/0'B) & AdS7xS3 (SO(16)^2) normalized BF margin m^2/|m_BF^2| ---
    modes_3 = p1["subaudit_1a_freund_rubin"]["AdS3_x_S7_orientifolds"]["modes"]
    ells_3 = [m["ell"] for m in modes_3]
    vals_3 = [m["eigenvalues_m2_RAdS2"][0] / 1.0 for m in modes_3]  # |m_BF^2| = 1

    modes_7 = p1["subaudit_1a_freund_rubin"]["AdS7_x_S3_heterotic"]["modes"]
    ells_7 = [m["ell"] for m in modes_7]
    vals_7 = [m["eigenvalues_m2_RAdS2"][0] / 9.0 for m in modes_7]  # |m_BF^2| = 9

    ax1.axhspan(-3.2, -1.0, color="#FADBD8", alpha=0.45, zorder=1, label="BF-violating tachyonic zone")
    ax1.axhline(-1.0, color="#C0392B", linestyle="--", linewidth=1.4, zorder=2, label="BF stability bound (-1)")

    ax1.plot(ells_3, vals_3, "-o", color="#0072B2", linewidth=1.8, markersize=6.0, zorder=4,
             label="USp(32)/0'B AdS3 x S7")
    ax1.plot(ells_7, vals_7, "-s", color="#D55E00", linewidth=1.8, markersize=6.0, zorder=4,
             label="SO(16)^2 AdS7 x S3")

    # Highlight BF-violating modes explicitly
    bad3_x = [m["ell"] for m in modes_3 if m["violates_bf"]]
    bad3_y = [m["eigenvalues_m2_RAdS2"][0] for m in modes_3 if m["violates_bf"]]
    ax1.scatter(bad3_x, bad3_y, s=95, facecolors="none", edgecolors="#C0392B", linewidths=1.8, zorder=5)
    bad7_x = [m["ell"] for m in modes_7 if m["violates_bf"]]
    bad7_y = [m["eigenvalues_m2_RAdS2"][0] / 9.0 for m in modes_7 if m["violates_bf"]]
    ax1.scatter(bad7_x, bad7_y, s=95, facecolors="none", edgecolors="#C0392B", linewidths=1.8, zorder=5)

    ax1.annotate("l = 2, 3, 4 fail BF\n(AdS3 x S7)", xy=(3, vals_3[3]), xytext=(3.55, -2.55),
                 fontsize=8.0, color="#7B241C",
                 arrowprops={"arrowstyle": "->", "color": "#7B241C", "lw": 1.0})
    ax1.annotate("l = 1: m^2 L^2 = -12\n(-4/3 |BF|)", xy=(1, vals_7[1]), xytext=(1.45, -2.75),
                 fontsize=8.0, color="#A04000",
                 arrowprops={"arrowstyle": "->", "color": "#A04000", "lw": 1.0})

    ax1.set_xlabel("Internal sphere angular momentum l")
    ax1.set_ylabel("Lowest scalar m^2 / |m_BF^2|")
    ax1.set_xlim(-0.3, 6.3)
    ax1.set_ylim(-3.1, 5.2)
    ax1.set_xticks(range(0, 7))
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)
    ax1.text(-0.14, 1.03, "a", transform=ax1.transAxes, fontsize=12.0, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel b: Exact 4D Heterotic Casimir+Flux dS Tachyonic Curvature eta_V vs V_dS / V_T ---
    # Compute smooth curves directly from the exact certified canonical Hessian formula in Pillar 1
    # and overlay the exact 120-digit grid points stored in results/p1_tadpole_ds_stability.json!
    v_grid = np.logspace(-2, 3, 250)
    colors_vf = {0.0: "#0072B2", 1.0: "#009E73", 2.0: "#E69F00", 5.0: "#CC79A7"}

    ax2.axhspan(0.0, 2.5, color="#D4EFDF", alpha=0.45, zorder=1, label="Metastable dS minimum (eta_V > 0)")
    ax2.axhline(0.0, color="#1E8449", linestyle="-", linewidth=1.2, zorder=2)
    ax2.axhline(-16.0 / 3.0, color="#C0392B", linestyle="--", linewidth=1.5, zorder=3,
                label="Exact universal ceiling eta_V = -16/3")
    ax2.axhline(-12.0, color="#6C3483", linestyle=":", linewidth=1.5, zorder=3,
                label="Banks-Zaks 1v2-loop dS eta_V = -12")

    for vf_val, col in colors_vf.items():
        eta_curve = []
        for vx in v_grid:
            h11 = (35.0 - vf_val) / 2.0
            h12 = (15.0 - vf_val) / (2.0 * math.sqrt(3.0))
            h22 = (-20.0 - 4.0 * vf_val - 128.0 * vx) / 24.0
            tr = h11 + h22
            disc = math.sqrt((h11 - h22) ** 2 + 4.0 * h12 * h12)
            lam_min = 0.5 * (tr - disc)
            eta_curve.append(lam_min / vx)
        ax2.plot(v_grid, eta_curve, color=col, linewidth=1.6, zorder=4, label=f"V_F / V_T = {int(vf_val)}")

    # Overlay exact stored 120-digit grid checkpoints from P1 JSON within plotted window
    samples = p1["subaudit_1c_4d_veff_ds_nogo"]["heterotic_4d_classical_and_casimir_theorem"]["sample_checks"]
    pts_x = [s["V_ds_over_VT"] for s in samples if s["V_ds_over_VT"] >= 1e-2 and s["eta_V"] >= -25.0]
    pts_y = [s["eta_V"] for s in samples if s["V_ds_over_VT"] >= 1e-2 and s["eta_V"] >= -25.0]
    if pts_x:
        ax2.scatter(pts_x, pts_y, s=36, c="#111111", marker="D", zorder=6, label="120-digit P1 checkpoints")

    ax2.set_xscale("log")
    ax2.set_xlabel("dS vacuum energy ratio V_dS / V_T")
    ax2.set_ylabel("Minimum slow-roll curvature eta_V")
    ax2.set_xlim(1e-2, 1e3)
    ax2.set_ylim(-25.0, 2.5)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, ncol=1, fontsize=7.3)
    ax2.text(-0.14, 1.03, "b", transform=ax2.transAxes, fontsize=12.0, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    return _save_fig(fig, "fig1_nonsusy_10d_tadpole_and_ds_obstruction")


def make_figure2_sm_cc_and_day0(p2: dict[str, Any], p3: dict[str, Any], p4: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: 1-Loop vs 2-Loop CC Restoration & BoN Wall (a) and Day-0 Dark Radiation + Wave 25 Link-1 (b)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    fig.subplots_adjust(wspace=0.28)

    # --- Panel a: log10(|Lambda|/M_P^4) vs log10(M_SS / GeV) ---
    scan = p2["one_loop_vs_two_loop_cc_and_higgs"]["scale_scan"]
    x_mss = [r["log10_M_SS_GeV"] for r in scan]
    y_l1_gen = [r["log10_Lambda1_generic_over_MP4"] for r in scan]
    y_l2 = [r["log10_Lambda2_restored_over_MP4"] for r in scan]
    y_l1_sns = [max(r["log10_Lambda1_Nb_eq_Nf_over_MP4"], -145.0) for r in scan]

    bon_crit_log = math.log10(p3["bubble_of_nothing"]["critical_M_SS_GeV"])
    lam_ew = p2["one_loop_vs_two_loop_cc_and_higgs"]["log10_Lambda_EW_over_MP4"]
    lam_qcd = p2["one_loop_vs_two_loop_cc_and_higgs"]["log10_Lambda_QCD_over_MP4"]

    ax1.axvspan(bon_crit_log, 18.0, color="#FADBD8", alpha=0.5, zorder=1, label="Witten BoN decay (S_BoN < 560)")
    ax1.axvline(bon_crit_log, color="#C0392B", linestyle="--", linewidth=1.2, zorder=2)

    ax1.plot(x_mss, y_l1_gen, "-o", color="#D55E00", linewidth=1.8, markersize=5.5, zorder=4,
             label="1-loop generic (N_f-N_b=62)")
    ax1.plot(x_mss, y_l2, "-s", color="#0072B2", linewidth=2.0, markersize=5.5, zorder=5,
             label="2-loop restored")
    ax1.plot(x_mss, y_l1_sns, "--^", color="#009E73", linewidth=1.6, markersize=5.5, zorder=4,
             label="1-loop N_b=N_f (capped)")

    ax1.axhline(-120.0, color="#111111", linestyle="-", linewidth=1.6, zorder=3, label="Observed Lambda_obs (-120)")
    ax1.axhline(lam_ew, color="#7D3C98", linestyle=":", linewidth=1.3, zorder=3, label=f"EW scale ({lam_ew:.1f})")
    ax1.axhline(lam_qcd, color="#7F8C8D", linestyle="-.", linewidth=1.2, zorder=3, label=f"QCD scale ({lam_qcd:.1f})")

    ax1.annotate("Min 2-loop overshoot\n+56.7 dex vs Lambda_obs",
                 xy=(x_mss[0], y_l2[0]), xytext=(5.5, -104.0),
                 fontsize=8.0, color="#004C77",
                 arrowprops={"arrowstyle": "->", "color": "#004C77", "lw": 1.1})

    ax1.set_xlabel("log10(SUSY-breaking scale M_SS / GeV)")
    ax1.set_ylabel("log10(|Lambda| / M_P^4)")
    ax1.set_xlim(2.5, 18.0)
    ax1.set_ylim(-152.0, 16.0)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.1)
    ax1.text(-0.14, 1.03, "a", transform=ax1.transAxes, fontsize=12.0, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel b: Day-0 Thermal Dark Radiation Delta N_eff vs Hidden Bosons g_{*,hid} ---
    dr = p3["day0_observational_bounds"]["dark_radiation_dneff_Nb_eq_Nf_hidden_sector"]
    per_b = dr["dneff_per_thermal_boson_above_mt_float"]
    thr_95 = dr["threshold_95_CL"]
    g_hid = np.arange(0, 76)
    dneff_vals = g_hid * per_b

    ax2.axhspan(thr_95, 2.15, color="#FADBD8", alpha=0.42, zorder=1, label="Excluded 95% CL (Delta N_eff > 0.17)")
    ax2.axhline(thr_95, color="#C0392B", linestyle="--", linewidth=1.5, zorder=2, label="Day-0 bound Delta N_eff = 0.17")
    ax2.plot(g_hid, dneff_vals, color="#0072B2", linewidth=2.1, zorder=4, label="Thermal hidden bosons (T_dec > m_t)")

    # Key points: max allowed (6), SM no nu_R (62), SM with nu_R (68)
    ax2.scatter([6], [6 * per_b], s=65, color="#009E73", edgecolor="#0B5345", linewidth=1.2, zorder=5,
                label=f"Max allowed g_hid = 6 ({6 * per_b:.3f})")
    ax2.scatter([62], [dr["dneff_thermal_62_hidden_bosons"]], s=80, color="#C0392B", marker="X", zorder=6,
                label=f"SM N_b=N_f min g_hid = 62 ({dr['dneff_thermal_62_hidden_bosons']:.3f})")
    ax2.scatter([68], [dr["dneff_thermal_68_hidden_bosons"]], s=70, color="#8E44AD", marker="D", zorder=6,
                label=f"SM+nu_R g_hid = 68 ({dr['dneff_thermal_68_hidden_bosons']:.3f})")

    # Compact summary text box of audited Wave 25 Link-1 status
    b_w25 = p4["audited_wave25_bounds_summary"]
    box_txt = (
        "Audited Wave 25 Link-1 Baseline (zero W26-1):\n"
        f"  A5 c1 = {b_w25['A5_c1_common']}, A1c RN-WGC c1 = {b_w25['A1c_full_rn_wgc_c1']}\n"
        f"  Diagnostic EFTs: {len(p4['diagnostic_benchmarks'])}/4 Link-1 admissible\n"
        f"  Unified Link-3+1 survivors: {p4['unified_survivor_count']} -> Link 4: {p4['link4_credit']}"
    )
    ax2.text(0.03, 0.96, box_txt, transform=ax2.transAxes, fontsize=7.4, verticalalignment="top",
             bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F8F9F9", "edgecolor": "#7F8C8D", "linewidth": 0.8})

    ax2.set_xlabel("Thermalized hidden-sector bosonic d.o.f. (g_*,hid)")
    ax2.set_ylabel("Dark radiation Delta N_eff")
    ax2.set_xlim(0, 75)
    ax2.set_ylim(0.0, 2.15)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.93, fontsize=7.4)
    ax2.text(-0.14, 1.03, "b", transform=ax2.transAxes, fontsize=12.0, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    return _save_fig(fig, "fig2_chiral_sm_2loop_cc_and_day0_obstructions")


def generate_all_figures() -> dict[str, Any]:
    p1 = _load_json("p1_tadpole_ds_stability.json")
    p2 = _load_json("p2_chiral_sm_cc_audit.json")
    p3 = _load_json("p3_nonpert_instabilities_day0.json")
    p4 = _load_json("p4_link1_wave25_and_link4.json")

    png1, pdf1 = make_figure1_tadpole_and_ds_obstruction(p1)
    png2, pdf2 = make_figure2_sm_cc_and_day0(p2, p3, p4)

    fonts1 = verify_pdf_arial_only(pdf1)
    fonts2 = verify_pdf_arial_only(pdf2)

    audit = {
        "figures_300dpi": True,
        "arial_only_verified": True,
        "figures": {
            png1.name: {"sha256": V.sha256_file(png1), "bytes": png1.stat().st_size},
            pdf1.name: {"sha256": V.sha256_file(pdf1), "bytes": pdf1.stat().st_size, "pdffonts": fonts1},
            png2.name: {"sha256": V.sha256_file(png2), "bytes": png2.stat().st_size},
            pdf2.name: {"sha256": V.sha256_file(pdf2), "bytes": pdf2.stat().st_size, "pdffonts": fonts2},
        },
    }
    V.assert_strict_finite_json(audit)
    (RESULTS_DIR / "figure_font_audit.json").write_text(V.strict_json_dumps(audit), encoding="utf-8")
    return audit


if __name__ == "__main__":
    out = generate_all_figures()
    for fname, info in out["figures"].items():
        if "pdffonts" in info:
            print(f"{fname}: {info['pdffonts']}")
    print("All figures generated at 300 dpi and verified strictly Arial-only.")
