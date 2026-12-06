"""Generate 300-dpi Arial-only 4-panel diagnostic figure for X25-E-QCD."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = ROOT / "results" / "audit_summary.json"
FIG_DIR = ROOT / "figures"
PNG_PATH = FIG_DIR / "x25_e_qcd_misalignment_audit.png"
PDF_PATH = FIG_DIR / "x25_e_qcd_misalignment_audit.pdf"
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "axes.linewidth": 0.9,
        }
    )


def verify_pdf_fonts(pdf_path: Path) -> list[str]:
    proc = subprocess.run(
        [str(PDFFONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
        timeout=15,
    )
    fonts: list[str] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    for font_name in fonts:
        base = font_name.split("+")[-1]
        if not base.startswith("Arial"):
            raise AssertionError(f"Non-Arial font embedded in PDF: {font_name}")
    if not fonts:
        raise AssertionError("No fonts detected in generated PDF")
    return fonts


def make_figure(summary: dict[str, Any] | None = None) -> dict[str, Any]:
    _configure_arial()
    if summary is None:
        summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    diag = summary["fa_diagnostics"]
    fa = np.array([d["f_a_GeV"] for d in diag], dtype=float)
    D_arr = np.array([d["D"] for d in diag], dtype=float)
    H_xi1 = np.array([d["H_iso_xi1_GeV"] for d in diag], dtype=float)
    r_xi1 = np.array([d["r_iso_xi1"] for d in diag], dtype=float)
    r_MPl = np.array([d["r_iso_MPl"] for d in diag], dtype=float)
    d_rel = np.array([max(d["target_D_rel_err"], 1e-16) for d in diag], dtype=float)
    t_rel = np.array([max(d["target_theta_rel_err"], 1e-16) for d in diag], dtype=float)
    sig_u = np.array([d["sigma_theta_over_pi_minus_theta"] for d in diag], dtype=float)
    sig_t = np.array([d["sigma_theta_over_theta"] for d in diag], dtype=float)
    r_om = np.array([d["R_omega_quad"] for d in diag], dtype=float)

    st = summary["structural_theorems"]
    fa_star = st["f_a_at_D_min_GeV"]
    D_min = st["D_min"]
    M_Pl = 2.435e18

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.90, bottom=0.08, wspace=0.25, hspace=0.31)
    fig.suptitle(
        "X25-E-QCD Cross-Family Audit: Pre-Inflationary QCD Axion Misalignment (@swift-prism b5df557 vs 60-Digit & arXiv:2606.11312v2)",
        fontsize=11.5,
        fontweight="bold",
        y=0.965,
    )

    # Panel A: Response D(theta_i) vs f_a, D_min, rational floor, Probe A
    ax = axes[0, 0]
    ax.loglog(fa, D_arr, color="#1f4e79", lw=2.0, label="Exact 60-digit D(theta_i)")
    ax.scatter([fa_star], [D_min], color="#c0392b", s=45, zorder=5, label=f"Global min D_min = {D_min:.4f}")
    ax.axhline(2.0 / np.pi, color="#2e7d32", ls="--", lw=1.2, label="Lean rational floor 2/pi = 0.6366")
    ax.axhspan(1e-7, D_min, color="#fdecea", alpha=0.55, label="Algebraically forbidden D < D_min")
    ax.scatter([1e12], [1e-6], color="#8e24aa", marker="x", s=55, linewidths=2.0, zorder=6, label="Probe A: D=1e-6 (verdict.py PASS!)")
    ax.annotate(
        f"f_a* = {fa_star:.2e} GeV\ntheta* = {st['theta_at_D_min']:.3f}",
        xy=(fa_star, D_min),
        xytext=(5e11, 25.0),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": "#c0392b", "lw": 1.0},
    )
    ax.annotate(
        "Hilltop cliff\npi-theta = 4.6e-6",
        xy=(1e10, D_arr[0]),
        xytext=(2.5e10, 4e3),
        fontsize=8.0,
        arrowprops={"arrowstyle": "->", "color": "#1f4e79", "lw": 1.0},
    )
    ax.set_title("A. Anharmonic Response D(f_a) & Unphysical D Gap (EQCD02)", fontweight="bold")
    ax.set_xlabel("Axion decay constant f_a (GeV)")
    ax.set_ylabel("Logarithmic response D = d ln Omega_a / d theta_i")
    ax.set_xlim(8e9, 1.5e17)
    ax.set_ylim(2e-7, 8e4)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel B: H_iso across xi = f_I/f_a vs H_PQ and M_Pl
    ax = axes[0, 1]
    colors_xi = {0.01: "#7f8c8d", 0.1: "#2980b9", 1.0: "#1f4e79", 10.0: "#d35400"}
    for xi, col in colors_xi.items():
        ax.loglog(fa, H_xi1 * xi, color=col, lw=1.8 if xi == 1.0 else 1.3, label=f"H_iso (f_I/f_a = {xi:g})")
    ax.loglog(fa, 2.0 * np.pi * fa * 10.0, color="#c0392b", ls="--", lw=1.4, label="H_PQ = 2*pi*f_I (xi = 10)")
    ax.loglog(fa, 2.0 * np.pi * fa * 0.01, color="#95a5a6", ls=":", lw=1.2, label="H_PQ = 2*pi*f_I (xi = 0.01)")
    ax.axhline(M_Pl, color="#6a1b9a", ls="-.", lw=1.2, label="Reduced M_Pl = 2.435e18 GeV")
    # Plot Sec 5.1 benchmarks
    bench = summary["primary_pdf_2606_11312v2"]["sec51_benchmarks"]
    b_fa = [b["f_a_GeV"] for b in bench if b["f_a_GeV"] <= 1e17]
    b_Hpact = [b["H_iso_pact_fig6_GeV"] for b in bench if b["f_a_GeV"] <= 1e17]
    ax.scatter(b_fa, b_Hpact, color="#00897b", marker="s", s=32, zorder=6, label="arXiv:2606.11312v2 P-ACT (+17.8%)")
    ax.annotate(
        "Universal theorem:\nH_iso / H_PQ <= 4.79e-6",
        xy=(1e13, 2.0 * np.pi * 1e11),
        xytext=(1.5e11, 1e14),
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#eef5fb", "ec": "#1f4e79", "lw": 0.8},
    )
    ax.annotate(
        "9 rows:\nH_PQ > M_Pl\n(EQCD04)",
        xy=(6e16, 2.0 * np.pi * 6e17),
        xytext=(5e13, 1.0e19),
        fontsize=7.5,
        color="#6a1b9a",
        arrowprops={"arrowstyle": "->", "color": "#6a1b9a", "lw": 0.9},
    )
    ax.set_title("B. Conditional H_iso Ceilings vs Universal PQ Non-Dominance", fontweight="bold")
    ax.set_xlabel("Axion decay constant f_a (GeV)")
    ax.set_ylabel("Inflationary Hubble scale H_I (GeV)")
    ax.set_xlim(8e9, 1.5e17)
    ax.set_ylim(1e-1, 5e21)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0, ncol=1)

    # Panel C: Exact A_s-independent r_iso vs BK18, CMB-S4/LiteBIRD, and f_I = M_Pl envelope
    ax = axes[1, 0]
    for xi, col in colors_xi.items():
        ax.loglog(fa, r_xi1 * (xi ** 2), color=col, lw=1.8 if xi == 1.0 else 1.3, label=f"r_iso (f_I/f_a = {xi:g})")
    ax.loglog(fa, r_MPl, color="#8e24aa", ls="--", lw=1.7, label="Max sub-Planckian f_I = M_Pl")
    ax.axhline(0.036, color="#c0392b", ls="-.", lw=1.3, label="BK18 95% CL (r = 0.036)")
    ax.axhline(1e-3, color="#2e7d32", ls=":", lw=1.4, label="LiteBIRD / CMB-S4 target (r = 1e-3)")
    ax.scatter([fa_star], [st["r_iso_max_sub_planck_fI_at_Dmin"]], color="#8e24aa", s=40, zorder=6)
    ax.annotate(
        f"f_I = M_Pl peak: r = {st['r_iso_max_sub_planck_fI_at_Dmin']:.4f}",
        xy=(fa_star, st["r_iso_max_sub_planck_fI_at_Dmin"]),
        xytext=(4e11, 0.8),
        fontsize=7.8,
        color="#8e24aa",
        arrowprops={"arrowstyle": "->", "color": "#8e24aa", "lw": 0.9},
    )
    ax.annotate(
        f"Grid max r_iso = {st['max_r_iso_grid']:.2e}\n(6.5 decades below BK18)",
        xy=(1e17, st["max_r_iso_grid"]),
        xytext=(6e11, 3e-9),
        fontsize=7.7,
        arrowprops={"arrowstyle": "->", "color": "#d35400", "lw": 0.9},
    )
    ax.set_title("C. Exact A_s-Independent Tensor Ceiling r_iso & Link 4 Filter", fontweight="bold")
    ax.set_xlabel("Axion decay constant f_a (GeV)")
    ax.set_ylabel("Tensor-to-scalar ratio ceiling r_iso")
    ax.set_xlim(8e9, 1.5e17)
    ax.set_ylim(1e-28, 12.0)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)

    # Panel D: 60-digit precision verification & linear Gaussian perturbation validity
    ax = axes[1, 1]
    ax.loglog(fa, sig_u, color="#c0392b", lw=1.7, label="Gaussianity hilltop: sigma_theta / (pi - theta_i)")
    ax.loglog(fa, r_om, color="#d35400", lw=1.5, ls="--", label="Quadratic abundance error R_Omega")
    ax.loglog(fa, sig_t, color="#2e7d32", lw=1.4, ls=":", label="Small-angle ratio: sigma_theta / theta_i")
    ax.loglog(fa, d_rel, color="#1f4e79", lw=1.6, label="b5df557 vs 60-digit |delta D| / D")
    ax.loglog(fa, t_rel, color="#2980b9", lw=1.3, ls="-.", label="b5df557 vs 60-digit |delta theta| / theta")
    ax.axhline(1e-1, color="#555555", ls="--", lw=1.0, label="Linear-regime breakdown (0.1)")
    ax.annotate(
        f"Max R_Omega = {st['max_R_omega_quad']:.2e}\nMax |dD|/D = {summary['precision_60d']['max_D_rel_err']:.2e}",
        xy=(1e10, r_om[0]),
        xytext=(4e11, 2e-3),
        fontsize=7.9,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#fef9e7", "ec": "#b7950b", "lw": 0.8},
    )
    ax.set_title("D. 60-Digit Numerical Drift & Gaussian Regime Validity (564 Rows)", fontweight="bold")
    ax.set_xlabel("Axion decay constant f_a (GeV)")
    ax.set_ylabel("Dimensionless ratio / relative error")
    ax.set_xlim(8e9, 1.5e17)
    ax.set_ylim(3e-17, 1.0)
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.43), frameon=True, framealpha=0.95, fontsize=6.9)

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "png_path": str(PNG_PATH),
        "pdf_path": str(PDF_PATH),
        "pdf_fonts": fonts,
        "dpi": 300,
    }


if __name__ == "__main__":
    info = make_figure()
    print(json.dumps(info, indent=2, sort_keys=True))
