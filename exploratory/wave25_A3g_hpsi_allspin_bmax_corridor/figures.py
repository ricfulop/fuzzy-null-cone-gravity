"""Publication-grade 300-dpi Arial-only figures for Wave 25 Lane A3g (Unit G4).

Generates:
  - figures/fig1_allspin_positivity_corridor.{pdf,png}
  - figures/fig2_flatspace_bmax_vs_a5.{pdf,png}

Font discipline: strictly Arial (TrueType Type 42, zero Type 3, zero Computer Modern / DejaVu).
Verified via pdffonts in reproduce.py and test_a3g_end_to_end.py.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LANE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = LANE_DIR / "results"
FIG_DIR = LANE_DIR / "figures"

if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))


def configure_arial_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.default": "regular",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#111111",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def _load_results() -> tuple[dict, dict, dict, dict]:
    g0 = json.loads((RESULTS_DIR / "g0_identities.json").read_text(encoding="utf-8"))
    g1 = json.loads((RESULTS_DIR / "g1_allspin_cert.json").read_text(encoding="utf-8"))
    g2 = json.loads((RESULTS_DIR / "g2_bmax_corridor.json").read_text(encoding="utf-8"))
    g3 = json.loads((RESULTS_DIR / "g3_lean.json").read_text(encoding="utf-8"))
    return g0, g1, g2, g3


def make_fig1(g1: dict, g2: dict) -> None:
    """Figure 1: All-spin continuum positivity corridor (Regimes I-III + overtight negative control)
    and seam k=55->56 + low-b_tilde <= 4005 floor clearance above delta_IR(1e-6)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(left=0.075, right=0.975, top=0.86, bottom=0.145, wspace=0.27)

    # --- Panel (a): Certified Arb lower-bound envelope Omega^3 * J_beta(Omega, x) across Regimes I-III ---
    ch_specs = [
        ("pure_positive_alpha_7_10__beta_3", "Pure (alpha=7/10), beta=3", "#1b5e91", "-", 28),
        ("pure_positive_alpha_7_10__beta_5", "Pure (alpha=7/10), beta=5", "#2b90d9", "--", 33),
        ("ortho_c1_free_alpha_3_10__beta_3", "Ortho (alpha=3/10), beta=3", "#1e7a4c", "-", 89),
        ("ortho_c1_free_alpha_3_10__beta_5", "Ortho (alpha=3/10), beta=5", "#52b788", "--", 123),
    ]

    om_grid = np.geomspace(1.0, 2000.0, 500)
    for key, label, color, ls, om_cut in ch_specs:
        ch = g1["channels"][key]
        min_j1 = ch["min_J_reg1_lb"]["display_float"]
        min_om3_r2 = ch["min_Om3J_reg2_lb"]["display_float"]
        c_tail = ch["tail_coeff_lb"]["display_float"]

        # Exact certified lower-bound profile of Omega^3 * J_beta(Omega, x) across Regimes I, II, III:
        #   Regime I [1, 4]:   Omega^3 * min_J_reg1_lb
        #   Regime II [4, om_cut]: min_Om3J_reg2_lb
        #   Regime III [om_cut, inf): c_tail_lb (uniform 4x-IBP tail floor)
        y_env = np.where(
            om_grid < 4.0,
            (om_grid ** 3) * min_j1,
            np.where(om_grid < float(om_cut), min_om3_r2, c_tail),
        )
        ax1.plot(om_grid, y_env, color=color, linestyle=ls, linewidth=2.1, label=f"{label} (Om_cut={om_cut})")
        ax1.scatter([float(om_cut)], [c_tail], color=color, s=36, zorder=5, edgecolor="white", linewidth=0.7)

    # Shaded regime bands
    ax1.axvspan(1.0, 4.0, color="#f0f4f8", alpha=0.65, zorder=0)
    ax1.axvspan(4.0, 123.0, color="#faf8f0", alpha=0.55, zorder=0)
    ax1.axvspan(123.0, 2000.0, color="#eef8f2", alpha=0.55, zorder=0)

    # Negative control point (plotted on symlog y-axis or annotated cleanly below zero)
    ov = g1["overtight_negative_control"]
    ov_om3_j = (9.0 ** 3) * ov["J_5_om9_x1_ub"]["display_float"]  # 729 * (-9.034e-4) = -0.6586
    ax1.axhline(0.0, color="#222222", linewidth=1.0, linestyle="-")
    ax1.scatter([9.0], [ov_om3_j], color="#c1121f", marker="X", s=110, zorder=6,
                label="Overtight control: ortho alpha=4/10, beta=5 (NEG)")

    ax1.set_xscale("log")
    ax1.set_yscale("symlog", linthresh=0.015, linscale=0.55)
    ax1.set_xlim(1.0, 2000.0)
    ax1.set_ylim(-2.2, 8.5)
    ax1.set_xlabel("Rescaled continuum frequency  Omega = (l + 1/2) theta_0(x)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Certified lower bound on  Omega^3 J_beta(Omega, x)", fontsize=10.5, fontweight="bold")
    ax1.set_title("(a) Uniform Arb Positivity Envelopes (All Omega >= 0, x in [0, 1])", fontsize=11.0, fontweight="bold", pad=10)
    ax1.grid(True, which="major", linestyle=":", linewidth=0.6, color="#bbbbbb")

    # Regime labels placed cleanly in top margin above y = 1.0 curves
    ax1.text(1.95, 6.2, "Regime I\n[0, 4]\n(0x-IBP)", fontsize=8.3, ha="center", va="top", color="#334e68", fontweight="bold")
    ax1.text(22.0, 6.2, "Regime II\n[4, Om_cut]\n(max 2x/3x-IBP)", fontsize=8.3, ha="center", va="top", color="#7c5e10", fontweight="bold")
    ax1.text(540.0, 6.2, "Regime III\n[Om_cut, inf)\n(4x-IBP tail)", fontsize=8.3, ha="center", va="top", color="#1b5e3c", fontweight="bold")

    ax1.annotate(
        "Overtight alpha=4/10 killed:\n9^3 J_5(9,1) <= -0.659 < 0\nG_{5,6}(1) <= -1.66e-4 < 0",
        xy=(9.0, ov_om3_j),
        xytext=(1.18, -0.14),
        fontsize=8.0,
        color="#9b0d19",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#fff0f0", "edgecolor": "#c1121f", "linewidth": 0.9},
        arrowprops={"arrowstyle": "->", "color": "#c1121f", "linewidth": 1.2, "connectionstyle": "arc3,rad=0.18"},
    )
    ax1.legend(loc="lower right", fontsize=7.9, frameon=True, framealpha=0.96, edgecolor="#cccccc")

    # --- Panel (b): Seam k=55->56 closure & Low-b_tilde <= 4005 uniform floors vs delta_IR(1e-6) ---
    seam = g1["seam_k55_to_k56"]
    floors = g2["tail_crossover"]["low_btilde_floors"]
    d_ir_6 = 1.000000000005e-12

    bar_labels = [
        "A3f D08 k=55\npure min UB",
        "A3f D08 k=55\northo min UB",
        "A3g seam\nk=55->56 pure",
        "A3g seam\nk=55->56 ortho",
        "Low b_tilde<=4005\northo beta=3",
        "Low b_tilde<=4005\northo beta=5",
        "Low b_tilde<=4005\npure beta=3",
        "Low b_tilde<=4005\npure beta=5",
    ]
    bar_vals = [
        3.077096332965e-6,
        4.238277828324e-6,
        seam["seam_k55_pure_lb"]["display_float"],
        seam["seam_k55_ortho_lb"]["display_float"],
        floors["ortho_c1_free_alpha_3_10__beta_3"]["g_over_x3_floor_lb"]["display_float"],
        floors["ortho_c1_free_alpha_3_10__beta_5"]["g_over_x3_floor_lb"]["display_float"],
        floors["pure_positive_alpha_7_10__beta_3"]["g_over_x3_floor_lb"]["display_float"],
        floors["pure_positive_alpha_7_10__beta_5"]["g_over_x3_floor_lb"]["display_float"],
    ]
    bar_colors = [
        "#6c757d", "#8d99ae",
        "#1b5e91", "#1e7a4c",
        "#2d6a4f", "#52b788", "#2b90d9", "#4ea8de",
    ]

    y_pos = np.arange(len(bar_labels))
    bars = ax2.barh(y_pos, bar_vals, color=bar_colors, height=0.64, edgecolor="#222222", linewidth=0.7)
    ax2.axvline(d_ir_6, color="#c1121f", linestyle="--", linewidth=1.8, zorder=5)
    ax2.axvspan(1e-13, d_ir_6, color="#fde2e4", alpha=0.55, zorder=0)

    ax2.set_xscale("log")
    ax2.set_xlim(2e-13, 2.5e-4)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(bar_labels, fontsize=8.4)
    ax2.invert_yaxis()
    ax2.set_xlabel("Positive functional bound  G_{beta,k}(x) / x^3", fontsize=10.5, fontweight="bold")
    ax2.set_title("(b) k=55->56 Seam & Zero-Gap Low-b_tilde Closure", fontsize=11.0, fontweight="bold", pad=10)
    ax2.grid(True, axis="x", which="major", linestyle=":", linewidth=0.6, color="#bbbbbb")

    for idx, (bar, val) in enumerate(zip(bars, bar_vals)):
        ratio_txt = ""
        if idx >= 4:
            ratio_txt = f" ({val / d_ir_6:.1f}x d_IR)"
        ax2.text(
            val * 1.28,
            bar.get_y() + bar.get_height() / 2.0,
            f"{val:.2e}{ratio_txt}",
            va="center",
            ha="left",
            fontsize=8.0,
            fontweight="bold" if idx >= 2 else "normal",
            color="#111111",
        )

    ax2.annotate(
        "IR excision threshold\ndelta_IR(1e-6) = 1.00e-12\n(all 4 floors > 25.8x above)",
        xy=(d_ir_6, 7.25),
        xytext=(6.0e-8, 6.2),
        color="#9b0d19",
        fontsize=8.0,
        fontweight="bold",
        ha="left",
        va="center",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#fff0f0", "edgecolor": "#c1121f", "linewidth": 0.9},
        arrowprops={"arrowstyle": "->", "color": "#c1121f", "linewidth": 1.2, "connectionstyle": "arc3,rad=-0.15"},
    )

    fig.suptitle(
        "Wave 25 Lane A3g: 4D Flat-Space h-psi Uniform All-Spin Continuum Positivity Certificate",
        fontsize=12.6,
        fontweight="bold",
        y=0.96,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    meta = {"CreationDate": None, "Creator": "Wave25-A3g"}
    fig.savefig(FIG_DIR / "fig1_allspin_positivity_corridor.pdf", metadata=meta)
    fig.savefig(FIG_DIR / "fig1_allspin_positivity_corridor.png", dpi=300)
    plt.close(fig)


def make_fig2(g2: dict) -> None:
    """Figure 2: Source-bound 4D flat-space b_tilde_max ceilings across all 3 A5 C3 shared scales
    vs A5 (gg) and A2d (hh), plus explicit separation from @pumice #3185 J_0(4) < 0 naive ring."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.subplots_adjust(left=0.075, right=0.975, top=0.86, bottom=0.145, wspace=0.26)

    # Exact A5 C3 scales (ascending eps = m_IR / M)
    eps_vals = np.array([2245193.0 / 7.98435859375e44, 1e-10, 1e-6])
    scale_names = ["H0 / m_e\n(2.81e-39)", "1e-10\n(intermediate)", "1e-6\n(tight IR)"]

    a5_gg = np.array([
        float(g2["schemes"]["H0_over_me"]["a5_binding_r2_btilde"]),
        float(g2["schemes"]["1e-10"]["a5_binding_r2_btilde"]),
        float(g2["schemes"]["1e-6"]["a5_binding_r2_btilde"]),
    ])
    # A2d (hh, @quartz D06 0a64e2c9) certified joint ceilings for cross-channel context
    a2d_hh = np.array([32352662580064876080291995.0, 2991706.0, 6444.0])
    a3g_pure = np.array([
        float(g2["schemes"]["H0_over_me"]["b_tilde_max_pure"]),
        float(g2["schemes"]["1e-10"]["b_tilde_max_pure"]),
        float(g2["schemes"]["1e-6"]["b_tilde_max_pure"]),
    ])
    a3g_ortho = np.array([
        float(g2["schemes"]["H0_over_me"]["b_tilde_max_ortho"]),
        float(g2["schemes"]["1e-10"]["b_tilde_max_ortho"]),
        float(g2["schemes"]["1e-6"]["b_tilde_max_ortho"]),
    ])

    # --- Panel (a): Log-log scaling b_tilde_max(eps) ~ eps^(-2/3) vs naive ring 1/(2 eps) ---
    eps_line = np.geomspace(1e-40, 1e-5, 200)
    a_eff_pure = g2["a_eff_pure_lb"]["display_float"]
    a_eff_ortho = g2["a_eff_ortho_lb"]["display_float"]

    ax1.plot(eps_line, 0.5 / eps_line, color="#c1121f", linestyle=":", linewidth=1.8,
             label="Naive cutoff ring  b = 1/(2 eps)  [J_0(4) < 0 fails]")
    ax1.plot(eps_line, 0.05 / eps_line, color="#e07a5f", linestyle="-.", linewidth=1.3,
             label="A3g safety ceiling  b = 1/(20 eps)  (10x below ring)")
    ax1.plot(eps_line, (a_eff_ortho / (eps_line ** 2)) ** (1.0 / 3.0), color="#1e7a4c", linestyle="--", linewidth=1.6,
             alpha=0.85, label="A3g h-psi ortho (alpha=3/10)  ~ (6.47/eps^2)^(1/3)")
    ax1.plot(eps_line, (a_eff_pure / (eps_line ** 2)) ** (1.0 / 3.0), color="#1b5e91", linestyle="-", linewidth=2.2,
             label="A3g h-psi binding pure (alpha=7/10)  ~ (4.75/eps^2)^(1/3)")

    ax1.scatter(eps_vals, a3g_ortho, color="#1e7a4c", marker="s", s=58, zorder=6, edgecolor="white", linewidth=0.7)
    ax1.scatter(eps_vals, a3g_pure, color="#1b5e91", marker="o", s=66, zorder=7, edgecolor="white", linewidth=0.8)
    ax1.scatter(eps_vals, a2d_hh, color="#7b2cbf", marker="^", s=62, zorder=6, edgecolor="white", linewidth=0.7,
                label="A2d hh joint (@quartz D06: 12.7x A5)")
    ax1.scatter(eps_vals, a5_gg, color="#333333", marker="D", s=54, zorder=6, edgecolor="white", linewidth=0.7,
                label="A5 binding gg Lumen R2 (common slice floor)")

    # Annotate the 3 exact A3g binding ceilings in clear open whitespace
    ann_specs = [
        (eps_vals[0], a3g_pure[0], 1.2e-33, 4.0e26, "8.44e25\n(33.2x A5)"),
        (eps_vals[1], a3g_pure[1], 1.8e-15, 2.5e3, "7.80e6\n(33.2x A5)"),
        (eps_vals[2], a3g_pure[2], 3.0e-10, 2.8e2, "16,812\n(33.4x A5)"),
    ]
    for ev, bv, tx, ty, txt in ann_specs:
        ax1.annotate(
            txt,
            xy=(ev, bv),
            xytext=(tx, ty),
            ha="center",
            va="center",
            fontsize=8.0,
            fontweight="bold",
            color="#1b5e91",
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": "#1b5e91", "linewidth": 0.7, "alpha": 0.92},
            arrowprops={"arrowstyle": "->", "color": "#1b5e91", "linewidth": 1.0},
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1e-40, 2e-5)
    ax1.set_ylim(5e1, 1e40)
    ax1.set_xlabel("IR-to-cutoff ratio  eps = m_IR / M", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("Certified impact-parameter ceiling  b_tilde_max", fontsize=10.5, fontweight="bold")
    ax1.set_title("(a) Certified 4D Flat-Space b_tilde_max Corridor vs A5 & A2d", fontsize=11.0, fontweight="bold", pad=10)
    ax1.grid(True, which="major", linestyle=":", linewidth=0.6, color="#bbbbbb")
    ax1.legend(loc="lower left", fontsize=7.5, frameon=True, framealpha=0.96, edgecolor="#cccccc")

    # --- Panel (b): Headroom over A5 & Separation below @pumice #3185 Naive Cutoff Ring ---
    x_idx = np.arange(3)
    width = 0.27

    prod_a5 = a5_gg * eps_vals
    prod_a3g_pure = a3g_pure * eps_vals
    prod_a3g_ortho = a3g_ortho * eps_vals

    ax2.bar(x_idx - width, prod_a5, width, color="#495057", edgecolor="#222222", linewidth=0.7,
            label="A5 binding gg (Lumen R2)")
    b2 = ax2.bar(x_idx, prod_a3g_pure, width, color="#1b5e91", edgecolor="#222222", linewidth=0.7,
                 label="A3g h-psi binding pure (Mb <= B - 1)")
    b3 = ax2.bar(x_idx + width, prod_a3g_ortho, width, color="#1e7a4c", edgecolor="#222222", linewidth=0.7,
                 label="A3g h-psi ortho (c1-free)")

    ax2.axhline(0.5, color="#c1121f", linestyle="--", linewidth=1.8, zorder=5)
    ax2.axhline(0.05, color="#e07a5f", linestyle="-.", linewidth=1.4, zorder=5)
    ax2.axhspan(0.5, 12.0, color="#fde2e4", alpha=0.55, zorder=0)

    ax2.set_yscale("log")
    ax2.set_ylim(1e-16, 12.0)
    ax2.set_xlim(-0.52, 2.52)
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels(scale_names, fontsize=9.2, fontweight="bold")
    ax2.set_ylabel("Dimensionless IR product  b_tilde_max * (m_IR / M)", fontsize=10.5, fontweight="bold")
    ax2.set_title("(b) Separation Below @pumice #3185 J_0(4) < 0 Ring", fontsize=11.0, fontweight="bold", pad=10)
    ax2.grid(True, axis="y", which="major", linestyle=":", linewidth=0.6, color="#bbbbbb")

    for bars_grp, col in ((b2, "#1b5e91"), (b3, "#1e7a4c")):
        for idx_bar, bar in enumerate(bars_grp):
            h = bar.get_height()
            if idx_bar < 2:
                ax2.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h * 1.55,
                    f"{h:.2e}",
                    ha="center",
                    va="bottom",
                    fontsize=7.3,
                    fontweight="bold",
                    color=col,
                )
            else:
                # Place cleanly inside upper-middle of 1e-6 tall bars on log scale
                ax2.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h * 0.025,
                    f"{h:.2e}",
                    ha="center",
                    va="center",
                    fontsize=7.4,
                    fontweight="bold",
                    color="white",
                    rotation=90,
                )

    ax2.text(
        -0.46, 0.95,
        "Naive ring failure wall: b * m_IR = 1/2  [J_0(4) <= -39407/99225 < 0]",
        color="#9b0d19", fontsize=8.0, fontweight="bold", ha="left", va="bottom",
    )
    ax2.text(
        -0.46, 0.078,
        "Strict A3g gate bound: b_tilde_max * eps < 1/20 = 0.05 (all 3 scales pass)",
        color="#b5532a", fontsize=7.9, fontweight="bold", ha="left", va="bottom",
    )
    ax2.legend(loc="lower right", fontsize=7.9, frameon=True, framealpha=0.96, edgecolor="#cccccc")

    fig.suptitle(
        "Wave 25 Lane A3g: Exact Integer-Cube b_tilde_max Ceilings (33.2x-33.4x Above A5) & Naive-Ring Separation",
        fontsize=12.2,
        fontweight="bold",
        y=0.96,
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    meta = {"CreationDate": None, "Creator": "Wave25-A3g"}
    fig.savefig(FIG_DIR / "fig2_flatspace_bmax_vs_a5.pdf", metadata=meta)
    fig.savefig(FIG_DIR / "fig2_flatspace_bmax_vs_a5.png", dpi=300)
    plt.close(fig)


def main() -> int:
    configure_arial_style()
    _, g1, g2, _ = _load_results()
    make_fig1(g1, g2)
    make_fig2(g2)
    print("Generated fig1_allspin_positivity_corridor.{pdf,png} and fig2_flatspace_bmax_vs_a5.{pdf,png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
