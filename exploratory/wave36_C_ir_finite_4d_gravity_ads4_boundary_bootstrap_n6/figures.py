"""Generate publication-quality 300-dpi Arial-only Okabe-Ito figures for W36-C.

Outputs inside `figures/`:
- `fig1_dirichlet_slab_and_spinning_crossing.{png,pdf}`
- `fig2_ads4_cft3_n6_ds4_gap_and_wave25.{png,pdf}`
And audits embedded PDF fonts via `pdffonts` into `results/figure_font_audit.json`.
"""

from __future__ import annotations

import json
import math
import pathlib
import shutil
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TRACK_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"
FIG_DIR = TRACK_DIR / "figures"

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILLION = "#D55E00"
OI_GREEN = "#009E73"
OI_PURPLE = "#CC79A7"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_BLACK = "#000000"
OI_GREY = "#666666"


def configure_matplotlib_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "axes.unicode_minus": False,
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.9,
            "axes.labelsize": 10.5,
            "axes.titlesize": 11.0,
            "axes.titleweight": "bold",
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
            "legend.fontsize": 8.4,
            "legend.frameon": True,
            "legend.framealpha": 0.94,
            "legend.edgecolor": "#CCCCCC",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 300,
        }
    )


def style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, which="major", linestyle=":", linewidth=0.6, alpha=0.45, color="#888888")


def build_figure_1(p1: dict[str, Any], p2: dict[str, Any]) -> tuple[pathlib.Path, pathlib.Path]:
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9), constrained_layout=True)

    # --- Panel (a): Pillar 1 DD-strip IR-log replacement C_eff vs Y0 * Lambda ---
    ax = axes[0]
    style_axes(ax)

    n1_sweep = p1["n1_Y0_scaling_sweep"]
    y0_n1 = [row["Y0_Lambda"] for row in n1_sweep]
    ceff_n1 = [row["ir_log_replacement_constant"] for row in n1_sweep]

    asymp = p1["large_Y0_asymptotic_scaling_audit"]
    y0_as = [row["Y0_Lambda"] for row in asymp]
    ceff_eq537 = [row["eq537_pole_safe_width"]["C_eff_log_replacement"] for row in asymp]
    ceff_sig5 = [row["fixed_width_sig5"]["C_eff_log_replacement"] for row in asymp]

    two_win = p1["two_mode_Y0_window_sweep"]
    y0_2m = [row["Y0_Lambda"] for row in two_win]
    ceff_2m = [row["ir_log_replacement_constant"] for row in two_win]

    ax.loglog(y0_n1, ceff_n1, "-o", color=OI_VERMILLION, lw=2.0, ms=4.5, label="Stable n=1 mode: O(Y0 Λ)")
    ax.loglog(y0_as, ceff_eq537, "-s", color=OI_BLUE, lw=2.0, ms=4.5, label="Eq. (5.37) pole-safe: O(√(Y0 Λ) ln)")
    ax.loglog(y0_as, ceff_sig5, "--^", color=OI_GREEN, lw=1.9, ms=4.5, label="Fixed σ = 5/Λ (breaks Eq. 5.37): ln(Y0/σ)")
    ax.loglog(y0_2m, ceff_2m, "-", color=OI_PURPLE, lw=2.4, label="Two-mode n = 1, 3 window")

    # Highlight Dong benchmark (65, 4.530) and stable n=1 (375, 46.942)
    ax.scatter([65.0], [p1["nominal_Y0_65_n13"]["ir_log_replacement_constant"]],
               s=85, marker="D", color=OI_PURPLE, edgecolor=OI_BLACK, linewidth=0.9, zorder=6)
    ax.annotate(
        "Dong benchmark\n(65, 4.53)",
        xy=(65.0, 4.5304),
        xytext=(16.5, 16.0),
        fontsize=8.2,
        fontweight="bold",
        color=OI_PURPLE,
        arrowprops={"arrowstyle": "->", "color": OI_PURPLE, "lw": 1.0},
    )

    ax.scatter([375.0], [p1["stable_n1_Y0_375"]["ir_log_replacement_constant"]],
               s=105, marker="*", color=OI_VERMILLION, edgecolor=OI_BLACK, linewidth=0.7, zorder=6)
    ax.annotate(
        "Stable n=1\n(375, 46.94; 10.4x)",
        xy=(375.0, 46.942),
        xytext=(24.0, 145.0),
        fontsize=8.2,
        fontweight="bold",
        color=OI_VERMILLION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILLION, "lw": 1.0},
    )

    # Wave 25 flat-space IR log reference lines (ln(M/m_IR) - 11/6)
    schemes = p1["premise_stress_tests"]["flat_space_vs_dd_vs_wave25_schemes"]
    ref_labels = [
        ("1e-6", "Flat m_IR/M = 1e-6 (11.98)", OI_GREY, 0.90, "top"),
        ("1e-10", "Flat m_IR/M = 1e-10 (21.19)", OI_GREY, 1.15, "bottom"),
        ("H0_over_me", "Flat H0/me (88.62)", OI_BLACK, 1.08, "bottom"),
    ]
    for key, txt, col, mult, va in ref_labels:
        row = next(r for r in schemes if r["scheme"] == key)
        val = row["flat_cubic_bracket_ln_minus_11_6"]
        ax.axhline(val, color=col, linestyle=":", linewidth=1.1, alpha=0.8)
        ax.text(1.15e5, val * mult, txt, fontsize=7.4, color=col, ha="right", va=va)

    ax.set_xlim(14, 1.4e5)
    ax.set_ylim(0.85, 1.2e3)
    ax.set_xlabel("Dirichlet wall separation  Y0 Λ")
    ax.set_ylabel("Effective IR-log replacement  C_eff")
    ax.set_title("(a) Pillar 1: DD-Strip Constant vs Y0 Λ Divergence", loc="left", pad=8)
    ax.legend(loc="lower right", borderpad=0.45, handlelength=2.0)

    # --- Panel (b): Pillar 1 Sec. 6 Regge Diffusion Suppression ---
    ax = axes[1]
    style_axes(ax)
    regge = p1["premise_stress_tests"]["regge_diffusion_suppression_scan"]
    x_reg = [r["l_diff_over_y0"] for r in regge]
    ax.loglog(x_reg, [r["Im_G_str_flat"] for r in regge], "-o", color=OI_BLACK, lw=2.0, ms=4.2,
              label="Flat 4D: ~ 1 / l_diff^2  (non-integrable)")
    ax.loglog(x_reg, [r["Im_G_str_half"] for r in regge], "-s", color=OI_BLUE, lw=2.0, ms=4.2,
              label="Single Dirichlet wall: ~ y0^2 / l_diff^4")
    ax.loglog(x_reg, [r["Im_G_str_DD_strip"] for r in regge], "-^", color=OI_VERMILLION, lw=2.0, ms=4.6,
              label="DD-strip (two walls): exp(-π^2 l_diff^2 / 4Y0^2)")
    ax.loglog(x_reg, [r["Im_G_str_AdS4_exact"] for r in regge], "--D", color=OI_GREEN, lw=1.9, ms=4.0,
              label="AdS4 shockwave exact: exp-suppressed")

    ax.axvline(1.0, color=OI_GREY, linestyle="--", lw=1.0, alpha=0.75)
    ax.text(1.08, 1.8e-25, "l_diff = y0\nwall onset", fontsize=8.0, color=OI_GREY, va="bottom")
    ax.set_xlim(0.18, 11.5)
    ax.set_ylim(1e-31, 1.2)
    ax.set_xlabel("String diffusion ratio  l_diff / y0")
    ax.set_ylabel("Imaginary string kernel  Im G_str")
    ax.set_title("(b) Pillar 1 (§6): Wall-Suppressed Regge Absorption", loc="left", pad=8)
    ax.legend(loc="lower left", borderpad=0.45, handlelength=2.0)

    # --- Panel (c): Pillar 2 Spinning Crossed u-Cut Obstruction ---
    ax = axes[2]
    style_axes(ax)
    scan0 = p2["wigner_crossing_obstruction"]["partial_wave_kernel_scans"][0]
    ells = np.arange(21)
    k_j0 = np.array(scan0["spins"]["scalar_J0"]["K_same_ell_0_to_20"])
    k_j1 = np.array(scan0["spins"]["photon_J1"]["K_same_ell_0_to_20"])
    k_j2 = np.array(scan0["spins"]["graviton_J2"]["K_same_ell_0_to_20"])
    k_j2_avg = 0.5 * (k_j0 + k_j2)
    # Verify exact match to stored Pillar 2 graviton unpolarized average minimum at ell=14
    assert abs(float(k_j2_avg[14]) - scan0["spins"]["graviton_J2"]["min_K_unpolarized_avg"]) < 1e-12

    ax.axhspan(-0.115, 0.0, color=OI_VERMILLION, alpha=0.09, zorder=0)
    ax.axhline(0.0, color=OI_BLACK, lw=1.0, linestyle="-", zorder=1)

    ax.plot(ells, k_j0, "-o", color=OI_BLUE, lw=2.0, ms=4.2, label="Scalar J=0  (PSD all l ≥ 0)")
    ax.plot(ells, k_j1, "-s", color=OI_VERMILLION, lw=2.0, ms=4.2, label="Photon J=1 crossed u-cut  (min -0.077)")
    ax.plot(ells, k_j2, "-^", color=OI_PURPLE, lw=2.0, ms=4.4, label="Graviton J=2 crossed u-cut  (min -0.081)")
    ax.plot(ells, k_j2_avg, "--D", color=OI_BLACK, lw=1.6, ms=3.5, label="Graviton J=2 unpol. avg  (min -0.035)")

    ax.annotate(
        "J=1 min\n(l=3, -0.077)",
        xy=(3, k_j1[3]),
        xytext=(5.2, -0.105),
        fontsize=8.0,
        color=OI_VERMILLION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_VERMILLION, "lw": 1.0},
    )
    ax.annotate(
        "J=2 min (l=14)\nsame -0.081, avg -0.035",
        xy=(14, k_j2[14]),
        xytext=(10.2, 0.165),
        fontsize=8.0,
        color=OI_PURPLE,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": OI_PURPLE, "lw": 1.0},
    )
    ax.text(19.6, -0.106, "Positivity violation (K_l < 0)", fontsize=7.9, color=OI_VERMILLION, ha="right", style="italic")

    ax.set_xlim(-0.5, 20.5)
    ax.set_xticks([0, 4, 8, 12, 16, 20])
    ax.set_ylim(-0.115, 0.41)
    ax.set_xlabel("2+1D wall angular momentum  l")
    ax.set_ylabel("Partial-wave kernel  K_l(u_|| = Λ^2, Y0 Λ = 65)")
    ax.set_title("(c) Pillar 2: Spinning Wigner Crossing Obstruction", loc="left", pad=8)
    ax.legend(loc="upper right", borderpad=0.45, handlelength=2.0)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig1_dirichlet_slab_and_spinning_crossing.png"
    pdf_path = FIG_DIR / "fig1_dirichlet_slab_and_spinning_crossing.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def build_figure_2(p3: dict[str, Any], p4: dict[str, Any]) -> tuple[pathlib.Path, pathlib.Path]:
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9), constrained_layout=True)

    # --- Panel (a): Pillar 3 AdS4/CFT3 Dispersive Bounds vs Delta_gap ---
    ax = axes[0]
    style_axes(ax)
    scan = p3["ads4_graviton_and_cft3_bounds"]["delta_gap_bounds_scan"]
    dgap = np.array([r["Delta_gap"] for r in scan], dtype=float)
    g2_mag = np.array([abs(r["g2_R_AdS_m2_over_8piG_lb_2106_10274"]) for r in scan], dtype=float)
    wff_ub = np.array([r["gamma_JJT_parametric_ub"] for r in scan], dtype=float)
    r3_ub = np.array([r["alpha3_R_AdS_m4_ub"] for r in scan], dtype=float)
    r4_ub = np.array([r["alpha4_R_AdS_m6_over_8piG_ub"] for r in scan], dtype=float)

    ax.loglog(dgap, g2_mag, "-o", color=OI_BLUE, lw=2.0, ms=4.5,
              label="|g2_min| R_AdS^-2 / 8πG  (~ Δ_gap^-2 ln)")
    ax.loglog(dgap, wff_ub, "--s", color=OI_ORANGE, lw=1.9, ms=4.3,
              label="WFF |γ_JJT|  (~ Δ_gap^-2)")
    ax.loglog(dgap, r3_ub, "-^", color=OI_GREEN, lw=2.0, ms=4.8,
              label="R^3 |g3_hat| R_AdS^-4  (~ Δ_gap^-4 √ln)")
    ax.loglog(dgap, r4_ub, "-D", color=OI_PURPLE, lw=2.0, ms=4.2,
              label="R^4 g4 R_AdS^-6 / 8πG  (~ Δ_gap^-6 ln)")

    ax.annotate("Slope ~ -2", xy=(3.0e4, 1.0e-7), xytext=(1.5e4, 6.0e-10),
                fontsize=8.1, color=OI_BLUE, fontweight="bold")
    ax.annotate("Slope ~ -4", xy=(3.0e3, 1.5e-13), xytext=(1.2e4, 2.0e-15),
                fontsize=8.1, color=OI_GREEN, fontweight="bold")
    ax.annotate("Slope ~ -6", xy=(3.0e3, 1.0e-19), xytext=(5.0e2, 4.0e-28),
                fontsize=8.1, color=OI_PURPLE, fontweight="bold")

    ax.text(
        0.04, 0.06,
        "2106.10274 Eq. (5.64) reproduced:\n"
        "slope 9825/557 = 17.639, c_T pref 4515.6\n"
        "ω_AdS(β) > 0 verified all β in [0.05, 10]",
        transform=ax.transAxes,
        fontsize=7.6,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F7F9FB", "edgecolor": "#CCCCCC"},
    )

    ax.set_xlim(7, 1.6e6)
    ax.set_ylim(1e-36, 1.0)
    ax.set_xlabel("Higher-spin single-trace gap  Δ_gap = M R_AdS")
    ax.set_ylabel("Dimensionless coupling bound  (R_AdS = 1)")
    ax.set_title("(a) Pillar 3: AdS4/CFT3 Dispersive EFT Bounds", loc="left", pad=8)
    ax.legend(loc="upper right", borderpad=0.4, handlelength=2.0)

    # --- Panel (b): Pillar 3 dS4 S^2 Zero-Mode Shapiro Sign-Flip Obstruction ---
    ax = axes[1]
    style_axes(ax)
    gap2 = p3["ads4_vs_flat_ds_chiral_sm_gap_audit"]["gap_2_lambda_sign_and_ds4_shapiro_flip"]
    theta_star = gap2["S2_sign_flip_angle_deg"]

    th_dense = np.linspace(5.0, 180.0, 350)
    g_dense = -(1.0 / (4.0 * math.pi)) * (1.0 + 2.0 * np.log(np.sin(0.5 * np.radians(th_dense))))

    th_pts = [r["theta_deg"] for r in gap2["S2_profile"]]
    g_pts = [r["G_S2_not0"] for r in gap2["S2_profile"]]

    ax.axvspan(5.0, theta_star, color=OI_GREEN, alpha=0.08, zorder=0)
    ax.axvspan(theta_star, 180.0, color=OI_VERMILLION, alpha=0.10, zorder=0)
    ax.axhline(0.0, color=OI_BLACK, lw=1.0, zorder=1)
    ax.axvline(theta_star, color=OI_VERMILLION, linestyle="--", lw=1.3, zorder=2)

    ax.plot(th_dense, g_dense, "-", color=OI_BLUE, lw=2.2, label="Exact S^2 zero-mode Green fn  G_≠0(θ)")
    ax.scatter(th_pts, g_pts, s=36, color=OI_BLUE, edgecolor=OI_BLACK, linewidth=0.6, zorder=4)
    ax.scatter([180.0], [gap2["S2_antipodal_G_not0"]], s=70, marker="X", color=OI_VERMILLION,
               edgecolor=OI_BLACK, linewidth=0.7, zorder=5, label="Antipodal θ=180°: -1/(4π) = -0.0796")

    ax.annotate(
        f"Exact sign flip\nθ* = {theta_star:.2f}°\n= 2 arcsin(e^-1/2)",
        xy=(theta_star, 0.0),
        xytext=(92.0, 0.145),
        fontsize=8.2,
        fontweight="bold",
        color=OI_VERMILLION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILLION, "lw": 1.1},
    )
    ax.text(14.0, 0.36, "Positive\nShapiro delay\n(G > 0)", fontsize=8.1, color=OI_GREEN, fontweight="bold")
    ax.text(128.0, -0.145, "Negative advance (G < 0)\nexp(+G_N y) UHP growth\nobstructs C_∞ = 0",
            fontsize=8.0, color=OI_VERMILLION, fontweight="bold", ha="center")

    ax.set_xlim(4.0, 184.0)
    ax.set_xticks([0, 30, 60, 90, 120, 150, 180])
    ax.set_ylim(-0.17, 0.46)
    ax.set_xlabel("Horizon polar angle on dS4 S^2  θ (deg)")
    ax.set_ylabel("Zero-mode-subtracted Green function  G_≠0(θ)")
    ax.set_title("(b) Pillar 3: dS4 (Λ > 0) Shapiro Sign-Flip Gap", loc="left", pad=8)
    ax.legend(loc="upper right", borderpad=0.45)

    # --- Panel (c): Pillar 4 Audited Wave 25 Link-1 Hierarchy Across 3 IR Schemes ---
    ax = axes[2]
    style_axes(ax)
    rows = p4["wave25_live_replay"]["scheme_hierarchy_table"]
    scheme_labels = ["m_IR / M\n= 10^-6", "m_IR / M\n= 10^-10", "H0 / me\n(cosmological)"]
    x = np.arange(len(rows))
    width = 0.19

    # Compute physical b_phys in GeV^-1 for A5, A1c, A2d, A3g consistently using A5 b_phys and exact ratios
    # Note: A2d_b_phys = A5_b_phys * (A2d_raw_Mb / A5_b_tilde), A3g_b_phys = A5_b_phys * (A3g_raw_Mb / A5_b_tilde)
    a5_log = [math.log10(r["a5_binding_b_phys_GeV_inv"]) for r in rows]
    a1c_log = [math.log10(r["a1c_floor_b_phys_GeV_inv_lb"]) for r in rows]
    a2d_log = [math.log10(r["a5_binding_b_phys_GeV_inv"] * r["ratio_a2d_over_a5"]) for r in rows]
    a3g_log = [math.log10(r["a5_binding_b_phys_GeV_inv"] * r["ratio_a3g_over_a5"]) for r in rows]

    b1 = ax.bar(x - 1.5 * width, a5_log, width, color=OI_BLUE, edgecolor=OI_BLACK, lw=0.6, label="A5 binding (1.0x)")
    b2 = ax.bar(x - 0.5 * width, a1c_log, width, color=OI_ORANGE, edgecolor=OI_BLACK, lw=0.6, label="A1c WGC floor (~8.2x)")
    b3 = ax.bar(x + 0.5 * width, a2d_log, width, color=OI_GREEN, edgecolor=OI_BLACK, lw=0.6, label="A2d hh F_g4 (~12.7x)")
    b4 = ax.bar(x + 1.5 * width, a3g_log, width, color=OI_PURPLE, edgecolor=OI_BLACK, lw=0.6, label="A3g hψ all-spin (~33.2x)")

    for bars in (b1, b4):
        for rect in bars:
            h = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2.0, h + 0.45, f"{h:.1f}",
                    ha="center", va="bottom", fontsize=7.5, color=OI_BLACK)

    ax.text(
        0.03, 0.96,
        "Audited 1dcaa9a6 floor: LINK1-CONDITIONAL\n"
        "Exact order: A5 < A1c < A2d < A3g (all 3 schemes)\n"
        "W36-C verdict: SCOPED OBSTRUCTION (L1-OPEN-03 open)",
        transform=ax.transAxes,
        fontsize=7.6,
        va="top",
        ha="left",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFF7F2", "edgecolor": OI_VERMILLION, "linewidth": 0.9},
    )

    ax.set_xticks(x)
    ax.set_xticklabels(scheme_labels)
    ax.set_ylim(0.0, 36.5)
    ax.set_ylabel("Physical impact-parameter floor  log10(b_phys / GeV^-1)")
    ax.set_title("(c) Pillar 4: Audited Wave 25 Link-1 IR Hierarchy", loc="left", pad=8)
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.74), borderpad=0.38)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "fig2_ads4_cft3_n6_ds4_gap_and_wave25.png"
    pdf_path = FIG_DIR / "fig2_ads4_cft3_n6_ds4_gap_and_wave25.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def audit_pdf_fonts(pdf_paths: list[pathlib.Path]) -> dict[str, Any]:
    pdffonts_bin = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    audit_entries: list[dict[str, Any]] = []
    all_arial_only = True

    for pdf_path in pdf_paths:
        proc = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, check=True)
        lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
        # Skip header + dashed divider (first 2 lines)
        font_rows = lines[2:] if len(lines) >= 2 else []
        fonts: list[dict[str, str]] = []
        non_arial: list[str] = []
        unembedded: list[str] = []
        for row in font_rows:
            parts = row.split()
            if len(parts) >= 5:
                fname = parts[0]
                ftype = parts[1]
                # embedded flag is after encoding; find first yes/no token
                yn_tokens = [tok for tok in parts[2:] if tok in ("yes", "no")]
                emb = yn_tokens[0] if yn_tokens else "unknown"
                fonts.append({"name": fname, "type": ftype, "embedded": emb})
                if "Arial" not in fname:
                    non_arial.append(fname)
                if emb != "yes":
                    unembedded.append(fname)

        ok = len(fonts) > 0 and len(non_arial) == 0 and len(unembedded) == 0
        if not ok:
            all_arial_only = False
        audit_entries.append(
            {
                "pdf": f"figures/{pdf_path.name}",
                "fonts": fonts,
                "non_arial_fonts": non_arial,
                "unembedded_fonts": unembedded,
                "arial_only_embedded": ok,
            }
        )

    out = {
        "figure_count": len(pdf_paths),
        "dpi": 300,
        "palette": "Okabe-Ito",
        "required_font_family": "Arial",
        "all_pdfs_arial_only_embedded": all_arial_only,
        "files": audit_entries,
    }
    out_path = RESULTS_DIR / "figure_font_audit.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return out


def main() -> None:
    configure_matplotlib_arial()
    p1 = json.loads((RESULTS_DIR / "pillar1_dirichlet_slab.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_spinning_dd_extension.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_ads4_cft3_bootstrap.json").read_text(encoding="utf-8"))
    p4 = json.loads((RESULTS_DIR / "pillar4_wave25_and_verdict.json").read_text(encoding="utf-8"))

    _, pdf1 = build_figure_1(p1, p2)
    _, pdf2 = build_figure_2(p3, p4)
    audit = audit_pdf_fonts([pdf1, pdf2])
    print("Generated figures:", pdf1.name, pdf2.name)
    print("Arial-only embedded:", audit["all_pdfs_arial_only_embedded"])
    for entry in audit["files"]:
        print(" ", entry["pdf"], "->", [f["name"] + "(" + f["embedded"] + ")" for f in entry["fonts"]])
    if not audit["all_pdfs_arial_only_embedded"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
