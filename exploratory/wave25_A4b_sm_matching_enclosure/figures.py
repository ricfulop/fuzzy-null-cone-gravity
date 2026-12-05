"""Wave 25 A4b M6: Generate 300-dpi Arial-only PNG+PDF figures (zero TeX mathtext)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

# Strict Arial-only TrueType embedding, zero TeX mathtext
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "figure.titlesize": 12,
})


def _plain_log_fmt(val, _pos=None):
    if val <= 0:
        return ""
    exp = int(round(math.log10(val)))
    if abs(val - 10.0**exp) / max(val, 1e-300) < 1e-6:
        return f"1e{exp}"
    return f"{val:.1e}"


def _save_both(fig, stem: str) -> list[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return [str(png_path), str(pdf_path)]


def make_fig1(m2: dict) -> list[str]:
    """Fig 1: Full SM 1-loop threshold ladder (g2 and signed beta) highlighting W+- dominance."""
    species_order = [
        ("e", "Electron (e)"),
        ("mu", "Muon (mu)"),
        ("pi_pm", "Pion (pi+-)"),
        ("u_constituent", "Constituent u"),
        ("K_pm", "Kaon (K+-)"),
        ("c", "Charm (c, MSbar-pole)"),
        ("tau", "Tau (tau)"),
        ("b", "Bottom (b, MSbar-pole)"),
        ("W_pm", "W+- boson (M1 new)"),
        ("t", "Top (t)"),
    ]
    sp_data = m2["per_species"]
    labels = [lbl for _, lbl in species_order]
    y_pos = np.arange(len(species_order))

    g2_lo = [float(sp_data[k]["g2_GeV_m4"]["lower"]) for k, _ in species_order]
    g2_hi = [float(sp_data[k]["g2_GeV_m4"]["upper"]) for k, _ in species_order]
    g2_mid = [float(sp_data[k]["g2_GeV_m4"]["mid"]) for k, _ in species_order]

    beta_mid = [float(sp_data[k]["beta_GeV_m2"]["mid"]) for k, _ in species_order]
    beta_abs = [abs(v) for v in beta_mid]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), sharey=True)
    fig.subplots_adjust(wspace=0.14)

    # Panel A: g2 in GeV^-4
    colors_g2 = ["#D95F02" if k == "W_pm" else ("#1B9E77" if k in ("pi_pm", "K_pm") else "#386CB0") for k, _ in species_order]
    ax1.barh(y_pos, g2_mid, color=colors_g2, alpha=0.88, height=0.62, edgecolor="#222222", linewidth=0.6)
    # Plot exact MSbar-to-pole / running-alpha interval bars where visible
    for i, (lo, hi) in enumerate(zip(g2_lo, g2_hi)):
        if hi / lo > 1.05:
            ax1.plot([lo, hi], [i, i], color="#111111", linewidth=2.2, solid_capstyle="butt")
            ax1.plot([lo, hi], [i, i], "|", color="#111111", markersize=7, markeredgewidth=1.4)

    ax1.set_xscale("log")
    ax1.set_xlim(1e-16, 1e12)
    ax1.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel("1-loop Euler-Heisenberg g2 (GeV^-4)")
    ax1.set_title("A. SM Threshold Ladder: Photon g2 (40-digit Arb)")
    ax1.grid(axis="x", linestyle=":", alpha=0.55)
    ax1.annotate(
        "W+- / top = 416.7x\n(EW dominance)",
        xy=(g2_mid[8], 8),
        xytext=(5e-4, 6.9),
        arrowprops={"arrowstyle": "->", "color": "#B22222", "lw": 1.2},
        fontsize=8.5,
        color="#B22222",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF5EE", "edgecolor": "#D95F02", "lw": 0.8},
    )
    ax1.annotate(
        "All non-e <= 1.47e-7 * g2(e)\n(physical hadron hull)",
        xy=(g2_mid[0], 0),
        xytext=(5e-2, 1.5),
        arrowprops={"arrowstyle": "->", "color": "#1F4E79", "lw": 1.1},
        fontsize=8.2,
        color="#1F4E79",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#F0F6FC", "edgecolor": "#386CB0", "lw": 0.8},
    )

    # Panel B: |beta| in GeV^-2 colored by sign (blue = negative fermion, orange/green = positive boson!)
    colors_b = ["#D95F02" if v > 0 else "#386CB0" for v in beta_mid]
    ax2.barh(y_pos, beta_abs, color=colors_b, alpha=0.88, height=0.62, edgecolor="#222222", linewidth=0.6)
    ax2.set_xscale("log")
    ax2.set_xlim(1e-12, 1e5)
    ax2.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.set_xlabel("|beta| for Weyl C_abcd F^ab F^cd (GeV^-2)")
    ax2.set_title("B. Drummond-Hathrell |beta| & Sign Flip by Spin")
    ax2.grid(axis="x", linestyle=":", alpha=0.55)

    # Manual legend for sign
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor="#386CB0", edgecolor="#222222", label="Negative beta (Dirac spin-1/2: -1/360)"),
        Patch(facecolor="#D95F02", edgecolor="#222222", label="Positive beta (Bosons: scalar +1/720, W+- +1/240)"),
    ]
    ax2.legend(handles=legend_handles, loc="lower right", frameon=True, framealpha=0.95)
    ax2.annotate(
        "W+- flips EW (>10 GeV) beta > 0\n(beta_W / beta_t = -5.21)",
        xy=(beta_abs[8], 8),
        xytext=(3e-6, 5.7),
        arrowprops={"arrowstyle": "->", "color": "#B22222", "lw": 1.2},
        fontsize=8.5,
        color="#B22222",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF5EE", "edgecolor": "#D95F02", "lw": 0.8},
    )

    fig.suptitle("Wave 25 A4b (M1+M2): Complete SM 1-Loop EH & Curved-Space DH Threshold Enclosure", y=1.01)
    return _save_both(fig, "fig1_sm_thresholds_and_w_boson")


def make_fig2(m3: dict) -> list[str]:
    """Fig 2: Certified 50-digit Arb b_crit scaling (eps^-2/3 vs naive 1/eps) & sign-flip collapse at certified rung c1=28.01."""
    witnesses = m3["b_crit_certification"]["witnesses"]
    c1_target = "2801/100"
    w_rows = [w for w in witnesses if w["c1"] == c1_target]

    eps_vals = np.array([float(w["eps"]["mid"]) for w in w_rows])
    b_star_vals = np.array([float(w["b_star_certified_zero"]["mid"]) for w in w_rows])
    b_crit_vals = np.array([float(w["b_crit_asymptotic"]["mid"]) for w in w_rows])

    # Sort ascending in eps for clean plotting
    order = np.argsort(eps_vals)
    eps_vals = eps_vals[order]
    b_star_vals = b_star_vals[order]
    b_crit_vals = b_crit_vals[order]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))
    fig.subplots_adjust(wspace=0.26)

    # Panel A: log-log b_crit vs eps = m_IR / M
    eps_grid = np.logspace(-40, -1.5, 400)
    c1_num = 28.01
    pref_b3 = (75.0 * (c1_num - 28.0) / (4.0 * c1_num)) ** (1.0 / 3.0)
    b_asym_curve = pref_b3 * (eps_grid ** (-2.0 / 3.0))
    naive_curve = 1.0 / eps_grid

    ax1.loglog(eps_grid, naive_curve, "--", color="#777777", lw=1.4, label="Naive breakdown 1/eps")
    ax1.loglog(eps_grid, b_asym_curve, "-", color="#1F78B4", lw=2.0, label="Exact b_crit ~ eps^(-2/3) (c1=28.01 certified)")
    ax1.loglog(eps_vals, b_star_vals, "o", color="#D95F02", markersize=7, markeredgecolor="#222222", zorder=5,
               label="Certified 50-digit Arb zeros b* (c1=28.01)")

    # Highlight 24E window E/M in [e^-10, e^-4.2587]
    e_lo, e_hi = math.exp(-10.0), math.exp(-4.2587)
    ax1.axvspan(e_lo, e_hi, color="#FEE090", alpha=0.45, label="24E window E/M in [e^-10, e^-4.26]")
    ax1.axhline(400.0, color="#6A3D9A", linestyle=":", lw=1.2, label="R_low frontier b = 400 (l=200, m=M)")

    ax1.annotate(
        "Physical H0/m_e (c1=28.01):\nb_pos=9.46e24 (24.4 AU)\n13.6 dex below 1/eps",
        xy=(eps_vals[1], b_star_vals[1]),
        xytext=(1e-34, 3e15),
        arrowprops={"arrowstyle": "->", "color": "#B22222", "lw": 1.2},
        fontsize=8.2,
        color="#B22222",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF5EE", "edgecolor": "#D95F02", "lw": 0.8},
    )
    ax1.annotate(
        "b^-5 lift at eps=1e-4\n(b_pos=105.9 < b*=119.6)",
        xy=(eps_vals[-1], b_star_vals[-1]),
        xytext=(3e-16, 2e11),
        arrowprops={"arrowstyle": "->", "color": "#222222", "lw": 1.0},
        fontsize=7.9,
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "#888888", "lw": 0.7},
    )

    ax1.set_xlim(1e-40, 1e-1)
    ax1.set_ylim(1e0, 1e41)
    ax1.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_xlabel("IR cutoff ratio eps = m_IR / M")
    ax1.set_ylabel("Impact-parameter breakdown scale b")
    ax1.set_title("A. Large-b Breakdown Scale: Exact eps^(-2/3) vs 1/eps")
    ax1.grid(True, which="major", linestyle=":", alpha=0.5)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.6)

    # Panel B: Universal collapse of C_eps(b) / ((c1/2) eps^2) vs b / b_crit across 33 orders of magnitude in eps!
    r_grid = np.logspace(np.log10(0.45), np.log10(12.0), 300)
    exact_collapse = (r_grid ** (-3.0)) - 1.0
    ax2.plot(r_grid, exact_collapse, "-", color="#1F78B4", lw=2.0, label="Universal limit (b/b_crit)^(-3) - 1")
    ax2.axhline(0.0, color="#222222", lw=0.9, linestyle="-")
    ax2.axhline(-1.0, color="#B22222", lw=1.1, linestyle="--", label="Negative plateau -(c1/2) eps^2")
    ax2.axvline(1.0, color="#666666", lw=0.9, linestyle=":")

    # Overlay certified Arb witness points at (0.5, b*/b_crit, 2.0, 10.0) for eps = 1e-6, 1e-10, H0/m_e
    plot_specs = [
        ("1/1000000", "eps = 1e-6 (b_crit = 1.88e3)", "s", "#33A02C"),
        ("1/10000000000", "eps = 1e-10 (b_crit = 8.75e5)", "^", "#6A3D9A"),
        ("H0_over_me_primary", "eps = H0/m_e = 2.81e-39 (b_crit = 9.46e24)", "o", "#D95F02"),
    ]
    for label_key, leg_lbl, mk, col in plot_specs:
        row = next(w for w in w_rows if w["eps_label"] == label_key)
        plat = abs(float(row["plateau_theory_minus_c1_eps2_over_2"]["mid"]))
        xs = [0.5, float(row["b_star_over_b_crit"]["mid"]), 2.0, 10.0]
        # Note: at eps=1e-6, b_ref = b_crit_asym because b_crit_asym=1302 > b_crit_b5!
        ys = [
            float(row["C_eps_at_0p5_bcrit"]["mid"]) / plat,
            0.0,
            float(row["C_eps_at_2p0_bcrit"]["mid"]) / plat,
            float(row["C_eps_at_10p0_bcrit_plateau"]["mid"]) / plat,
        ]
        ax2.plot(xs, ys, mk, color=col, markersize=6.5, markeredgecolor="#222222", label=leg_lbl)

    ax2.set_xscale("log")
    ax2.set_xlim(0.45, 12.0)
    ax2.set_ylim(-1.35, 8.5)
    ax2.set_xticks([0.5, 1.0, 2.0, 5.0, 10.0])
    ax2.set_xticklabels(["0.5", "1.0", "2.0", "5.0", "10.0"])
    ax2.set_xlabel("Rescaled impact parameter b / b_crit")
    ax2.set_ylabel("Normalized functional C_eps(b) / [(c1/2) eps^2]")
    ax2.set_title("B. Certified Arb Sign Flip & Negative Plateau Collapse")
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.8)

    fig.suptitle("Wave 25 A4b (M3): Exact Finite-m_IR Large-b Breakdown in HMRV Example 1", y=1.01)
    return _save_both(fig, "fig2_mir_bcrit_sign_flip")


def make_fig3(m2: dict, m4: dict) -> list[str]:
    """Fig 3: SM positive control margins & C5-SM v1 cross-channel contract audit summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))
    fig.subplots_adjust(wspace=0.28)

    # Panel A: Dimensionless SM positive control vs HMRV bounds (log10 magnitude)
    pc1 = m2["sm_positive_controls"]["M_eq_me_primary"]
    pc2 = m2["sm_positive_controls"]["M_eq_2me_secondary"]

    cats = [
        "HMRV |lower|\n(M = m_e)",
        "HMRV |lower|\n(M = 2m_e)",
        "SM g2 M^2 MP^2\n(M = m_e)",
        "SM g2 M^2 MP^2\n(M = 2m_e)",
    ]
    vals = [
        abs(float(pc1["hmrv_ex1_lower_bound_g2_M2_MP2"]["mid"])),
        abs(float(pc2["hmrv_ex1_lower_bound_g2_M2_MP2"]["mid"])),
        float(pc1["sm_S3_physical_hadron_hull"]["g2_M2_MP2"]["mid"]),
        float(pc2["sm_S3_physical_hadron_hull"]["g2_M2_MP2"]["mid"]),
    ]
    cols = ["#E31A1C", "#FB9A99", "#1F78B4", "#33A02C"]
    x_pos = np.arange(len(cats))
    bars = ax1.bar(x_pos, vals, color=cols, width=0.55, edgecolor="#222222", linewidth=0.7)
    ax1.set_yscale("log")
    ax1.set_ylim(1e1, 1e43)
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(cats, fontsize=8.5)
    ax1.set_ylabel("Dimensionless |g2 M^2 M_P^2| (reduced M_P)")
    ax1.set_title("A. SM Positive Control vs HMRV Ex.1 Lower Bound")
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    for rect, v, sgn in zip(bars, vals, ["-", "-", "+", "+"]):
        ax1.text(
            rect.get_x() + rect.get_width() / 2.0,
            v * 3.0,
            f"{sgn}{v:.2e}",
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold",
        )
    ax1.annotate(
        "SM passes HMRV corridor\nby > 1e35x (M=m_e & 2m_e)",
        xy=(1.95, 3e38),
        xytext=(-0.38, 2e24),
        arrowprops={"arrowstyle": "->", "color": "#1B5E20", "lw": 1.2},
        fontsize=8.1,
        color="#1B5E20",
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#EEF8EE", "edgecolor": "#33A02C", "lw": 0.8},
    )

    # Panel B: M4 C5-SM v2 contract test battery outcomes (23 cases, 0 mismatch, 0 crash)
    cases = m4["cases"]
    status_order = ["PASS", "HOLD", "REJECT", "INVALID"]
    counts = [sum(1 for c in cases if c["got"][0] == st) for st in status_order]
    matched_counts = [sum(1 for c in cases if c["got"][0] == st and c["matched"]) for st in status_order]
    bar_cols = ["#33A02C", "#FF7F00", "#E31A1C", "#6A3D9A"]
    x2 = np.arange(len(status_order))
    b2 = ax2.bar(x2, counts, color=bar_cols, width=0.55, edgecolor="#222222", linewidth=0.7)
    ax2.set_ylim(0, max(counts) + 3.4)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(status_order, fontsize=9)
    ax2.set_ylabel(f"Contract test fixtures ({len(cases)} total)")
    ax2.set_title("B. C5-SM v2 Hardened Contract Battery (0 Mismatch)")
    ax2.grid(axis="y", linestyle=":", alpha=0.5)
    notes = ["Valid SM,\nMPl & tail", "Missing W+-\n/ uncert.", "4054 / 0-pole /\nbool / clashes", "Reversed /\nfloat / bad"]
    for rect, cnt, m_cnt, note in zip(b2, counts, matched_counts, notes):
        ax2.text(
            rect.get_x() + rect.get_width() / 2.0,
            cnt + 0.22,
            f"{m_cnt}/{cnt} OK\n({note})",
            ha="center",
            va="bottom",
            fontsize=7.9,
        )
    ax2.text(
        0.5,
        0.94,
        "Erratum-60 registry: 0/7 approved -> LINK1-CONDITIONAL (R01-R07 verified)",
        transform=ax2.transAxes,
        ha="center",
        va="top",
        fontsize=7.9,
        fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF8E1", "edgecolor": "#FF7F00", "lw": 0.8},
    )

    fig.suptitle("Wave 25 A4b (M2+M4): SM Positive Control & Erratum-60 Cross-Channel Contract", y=1.01)
    return _save_both(fig, "fig3_sm_positive_control_and_contract")


def generate_all_figures() -> dict:
    m2 = json.loads((RESULTS_DIR / "m2_results.json").read_text(encoding="utf-8"))
    m3 = json.loads((RESULTS_DIR / "m3_results.json").read_text(encoding="utf-8"))
    m4 = json.loads((RESULTS_DIR / "m4_results.json").read_text(encoding="utf-8"))
    files = []
    files.extend(make_fig1(m2))
    files.extend(make_fig2(m3))
    files.extend(make_fig3(m2, m4))
    return {"generated_files": files, "dpi": 300, "font_family": "Arial"}


if __name__ == "__main__":
    info = generate_all_figures()
    print("FIGURES GENERATED:", len(info["generated_files"]), "files")
    for f in info["generated_files"]:
        print(" ", f)
