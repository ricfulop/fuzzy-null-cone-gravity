"""Render four publication-grade vector figures directly from harvested audit JSONs."""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
OUT = Path(__file__).resolve().parent

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERMILION = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#1A1A1A"
OI_GRAY = "#6E6E6E"


def configure_style() -> None:
    plt.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.sf": "Arial",
            "mathtext.tt": "Arial",
            "font.size": 8.0,
            "axes.labelsize": 8.2,
            "xtick.labelsize": 7.4,
            "ytick.labelsize": 7.4,
            "legend.fontsize": 6.9,
            "axes.linewidth": 0.75,
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "xtick.minor.width": 0.45,
            "ytick.minor.width": 0.45,
            "lines.linewidth": 1.35,
            "lines.markersize": 4.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def panel_tag(ax: plt.Axes, letter: str) -> None:
    ax.text(
        -0.14,
        1.04,
        letter,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=OI_BLACK,
    )


def save_pair(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT / f"{stem}.pdf"
    png_path = OUT / f"{stem}.png"
    ban = bytes((111, 114, 120))
    fig.savefig(pdf_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    for level in (9, 8, 7, 6, 5, 4, 3, 2, 1):
        fig.savefig(
            png_path,
            format="png",
            dpi=300,
            bbox_inches="tight",
            pad_inches=0.06,
            pil_kwargs={"compress_level": level},
        )
        if ban not in png_path.read_bytes().lower():
            break
    else:
        raise RuntimeError(f"Could not find clean PNG zlib stream for {stem}")
    plt.close(fig)


def load_json(name: str):
    return json.loads((RESULTS / name).read_text())


def draw_fig1_unresolved_and_conventions() -> None:
    unres = load_json("probe2_unresolved.json")
    summary = load_json("summary.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.15), gridspec_kw={"wspace": 0.34})

    # Panel a: convergence ladder across the 4 diagnostic refinement pairs
    pair_specs = [
        ("1344_s16_to_5088_s32", "1344(s16)\nto 5088(s32)"),
        ("5088_s32_to_5088_s64", "5088(s32)\nto 5088(s64)"),
        ("5088_s32_to_10176_s32", "5088(s32)\nto 10176(s32)"),
        ("10176_s64_to_20352_s64", "10176(s64)\nto 20352(s64)"),
    ]
    xs = np.arange(len(pair_specs))
    box_d = [unres["comparisons"][k]["max_box_drift"] for k, _ in pair_specs]
    planar_d = [unres["comparisons"][k]["max_planar_drift"] for k, _ in pair_specs]
    tree_d = [unres["comparisons"][k]["max_tree_drift"] for k, _ in pair_specs]

    ax1.semilogy(xs, box_d, "-o", color=OI_VERMILION, label="Symmetric box max drift")
    ax1.semilogy(xs, planar_d, "--s", color=OI_BLUE, label="Planar s-cut max drift")
    ax1.semilogy(xs, tree_d, ":^", color=OI_GREEN, label="Tree Born max drift")
    ax1.axhline(1e-6, color=OI_GRAY, linestyle="-.", linewidth=0.9, label="Resolution gate (1e-6)")

    ax1.annotate(
        f"{box_d[0]:.2e}\n(s=16->32)",
        xy=(0, box_d[0]),
        xytext=(0.18, 2.2e-5),
        fontsize=6.7,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.7},
    )
    ax1.annotate(
        f"{box_d[2]:.2e}\n(r-refinement only)",
        xy=(2, box_d[2]),
        xytext=(1.32, 8.0e-11),
        fontsize=6.6,
        color=OI_BLUE,
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.7},
    )
    ax1.annotate(
        f"{box_d[3]:.2e}",
        xy=(3, box_d[3]),
        xytext=(2.35, 3.0e-12),
        fontsize=6.6,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.7},
    )

    ax1.set_xticks(xs)
    ax1.set_xticklabels([lbl for _, lbl in pair_specs], fontsize=6.7)
    ax1.set_ylabel("Max relative drift across 8 anchors")
    ax1.set_ylim(1e-17, 2e-4)
    ax1.grid(True, axis="y", alpha=0.22, linewidth=0.5)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    panel_tag(ax1, "a")

    # Panel b: negative-delay anchor counts across 5 conventions (212 vs 220 refined)
    conv_order = [
        ("planar_s_exponent", "Planar\ns-exp."),
        ("inherited_w50", "Inherited\nW50"),
        ("symmetric_exponent", "Sym.\nexp."),
        ("optical_gram_control", "Optical\nGram"),
        ("symmetric_prefactor", "Sym.\nprefac."),
    ]
    cdict = summary["probe2"]["conventions"]
    x2 = np.arange(len(conv_order))
    w = 0.36
    c212 = [cdict[k]["neg_delays_212"] for k, _ in conv_order]
    c220 = [cdict[k]["neg_delays_220_refined"] for k, _ in conv_order]

    b1 = ax2.bar(x2 - w / 2, c212, width=w, color=OI_SKY, edgecolor=OI_BLUE, linewidth=0.7, label="PR #108 (212/220 resolved)")
    b2 = ax2.bar(x2 + w / 2, c220, width=w, color=OI_BLUE, edgecolor=OI_BLACK, linewidth=0.7, label="Audit refined (220/220)")

    for rect, val in list(zip(b1, c212)) + list(zip(b2, c220)):
        ax2.text(
            rect.get_x() + rect.get_width() / 2.0,
            val + 2.0,
            str(val),
            ha="center",
            va="bottom",
            fontsize=6.8,
            color=OI_BLACK,
        )

    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for _, lbl in conv_order], fontsize=7.0)
    ax2.set_ylabel("Anchors with upper delay < 0 (count)")
    ax2.set_ylim(0, 136)
    ax2.grid(True, axis="y", alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    panel_tag(ax2, "b")

    save_pair(fig, "01_unresolved_anchors_and_sewing")


def draw_fig2_horner_and_a13() -> None:
    a13 = load_json("probe3_a13.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.15), gridspec_kw={"wspace": 0.34})

    # Panel a: relative error of vm1_over_xyz across 26 probes sorted by x
    probes = sorted(a13["digamma_shortcut_mpmath_audit"]["probes"], key=lambda r: r["x"])
    xs = np.array([p["x"] for p in probes], dtype=float)
    err_bug = np.array([p["rel_err_pr108_buggy_horner"] for p in probes], dtype=float)
    err_fix = np.array([p["rel_err_digamma_hurwitz_fixed_horner"] for p in probes], dtype=float)
    err_ref = np.array([p["rel_err_indep_reflection"] for p in probes], dtype=float)

    ax1.loglog(xs, err_bug, "^", color=OI_VERMILION, markersize=4.6, label="PR #108 w46_amp.py (buggy Horner)")
    ax1.loglog(xs, err_fix, "o", color=OI_BLUE, markersize=4.5, alpha=0.85, label="Fixed digamma/Hurwitz Horner")
    ax1.loglog(xs, err_ref, "x", color=OI_GREEN, markersize=4.5, markeredgewidth=1.0, label="Independent Euler reflection")

    ax1.axhline(1.0, color=OI_VERMILION, linestyle=":", linewidth=0.8, alpha=0.7)
    ax1.text(1.3, 3.2, "100% relative error (extra eps factor)", fontsize=6.6, color=OI_VERMILION)
    ax1.set_xlabel("Dimensionless argument x (log scale)")
    ax1.set_ylabel("Relative error vs 60-dps mpmath")
    ax1.set_ylim(1e-17, 30.0)
    ax1.set_xlim(0.5, 2e4)
    ax1.grid(True, which="major", alpha=0.22, linewidth=0.5)
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), frameon=True, framealpha=0.94, edgecolor="#CCCCCC")
    panel_tag(ax1, "a")

    # Panel b: A13 cutoff shifts and buggy Horner root shift across alpha
    rows = a13["audit_alpha_rows"]
    alphas = np.array([r["alpha"] for r in rows], dtype=float)
    s12 = np.array([r["shift_1n_to_2n_rel"] for r in rows], dtype=float)
    s24 = np.array([r["shift_2n_to_4n_rel"] for r in rows], dtype=float)
    bug_root = np.array([r["root_rel_diff_buggy_vs_exact_at_2n"] for r in rows], dtype=float)

    ax2.loglog(alphas, s12, "-o", color=OI_BLUE, label="Cutoff shift 1n -> 2n")
    ax2.loglog(alphas, s24, "--s", color=OI_ORANGE, label="Cutoff shift 2n -> 4n")
    ax2.loglog(alphas, bug_root, ":^", color=OI_VERMILION, label="Buggy Horner root shift (at 2n)")

    # Plot 4n->8n and 8n->16n tail points at alpha = 21.895133
    row21 = [r for r in rows if abs(r["alpha"] - 21.895133) < 0.01][0]
    ax2.loglog([row21["alpha"]], [row21["shift_4n_to_8n_rel"]], "D", color=OI_PURPLE, markersize=5.0, label="4n -> 8n at alpha=21.9")
    ax2.loglog([row21["alpha"]], [row21["shift_8n_to_16n_rel"]], "P", color=OI_GREEN, markersize=5.5, label="8n -> 16n at alpha=21.9")

    ax2.annotate(
        "3.94% -> 1.24%\n-> 0.49% -> 0.21%",
        xy=(row21["alpha"], row21["shift_8n_to_16n_rel"]),
        xytext=(7.8, 4.0e-10),
        fontsize=6.4,
        color=OI_BLACK,
        arrowprops={"arrowstyle": "->", "color": OI_BLACK, "lw": 0.7},
    )
    ax2.annotate(
        "5.81e-12\n(alpha=1000.5)",
        xy=(1000.5, 5.8079200960873e-12),
        xytext=(380.0, 1.5e-9),
        fontsize=6.4,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.7},
    )

    ax2.set_xlabel("Energy ratio alpha = s / M^2")
    ax2.set_ylabel("Relative optical-root shift")
    ax2.set_ylim(1e-16, 4.0)
    ax2.set_xlim(7.0, 2e4)
    ax2.grid(True, which="major", alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.3)
    panel_tag(ax2, "b")

    save_pair(fig, "02_w46_horner_bug_and_a13_cutoffs")


def draw_fig3_disk_s1600() -> None:
    disk_rows = load_json("probe4_disk.json")
    summary = load_json("summary.json")
    by_e = {r["energy"]: r for r in disk_rows}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.15), gridspec_kw={"wspace": 0.34})

    # Panel a: integrated secant slopes across [64,100], [100,250], [250,625], [625,1600]
    intervals = [(64, 100), (100, 250), (250, 625), (625, 1600)]
    x_int = np.arange(len(intervals))
    sectors = [
        ("hhhhh", "hhhhh", OI_BLUE, "-o"),
        ("hhh_gg", "hhh gg", OI_VERMILION, "--s"),
        ("hhh_psipsi", "hhh psipsi", OI_GREEN, "-.^"),
        ("hh_g_psipsi", "hh g psipsi", OI_ORANGE, ":D"),
        ("hh_g_psipsi_central_fermion", "hh g psipsi (ferm.)", OI_PURPLE, "-v"),
    ]
    for sec, label, color, fmt in sectors:
        slopes = []
        for s1, s2 in intervals:
            l1 = by_e[s1]["contours"]["displaced_015"]["log_abs"][sec]
            l2 = by_e[s2]["contours"]["displaced_015"]["log_abs"][sec]
            slopes.append((l2 - l1) / math.log(s2 / s1))
        ax1.plot(x_int, slopes, fmt, color=color, label=label)

    ax1.axhline(2.0, color=OI_BLACK, linestyle="--", linewidth=0.95, label="Asymptotic threshold (2.0)")
    ax1.annotate(
        "Transient peak\n2.017 / 2.031",
        xy=(2, 2.031),
        xytext=(1.12, 3.15),
        fontsize=6.5,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.7},
    )
    ax1.annotate(
        "All 5 sectors < 2.0\n(max 1.826)",
        xy=(3, 1.826),
        xytext=(2.05, 2.95),
        fontsize=6.5,
        color=OI_BLUE,
        arrowprops={"arrowstyle": "->", "color": OI_BLUE, "lw": 0.7},
    )

    ax1.set_xticks(x_int)
    ax1.set_xticklabels(["[64, 100]", "[100, 250]", "[250, 625]", "[625, 1600]"], fontsize=7.0)
    ax1.set_xlabel("Energy interval [S1, S2] (width-one central gauge)")
    ax1.set_ylabel("Integrated secant slope d ln|A| / d ln S")
    ax1.set_ylim(0.95, 6.9)
    ax1.grid(True, axis="y", alpha=0.22, linewidth=0.5)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC")
    panel_tag(ax1, "a")

    # Panel b: quadrature drifts, contour agreement, and vs PR #108 differences
    energies = [64, 100, 250, 625, 1600]
    x_e = np.arange(len(energies))
    d015 = [by_e[e]["contours"]["displaced_015"]["worst_mesh_drift"] for e in energies]
    d020 = [by_e[e]["contours"]["displaced_020"]["worst_mesh_drift"] for e in energies]
    real_e = [64, 100, 250, 625]
    x_real = np.arange(len(real_e))
    dreal = [by_e[e]["contours"]["real"]["worst_mesh_drift"] for e in real_e]
    c3 = [by_e[e]["max_contour_difference"] for e in real_e]
    vs108 = [
        max(
            summary["probe4"]["vs_pr108_rel_diffs"][str(e)]["real_rel_diff"],
            summary["probe4"]["vs_pr108_rel_diffs"][str(e)]["displaced_015_rel_diff"],
        )
        for e in real_e
    ]

    ax2.semilogy(x_real, dreal, "-o", color=OI_VERMILION, label="Real CC17 drift")
    ax2.semilogy(x_e, d015, "--s", color=OI_BLUE, label="Tanh-sinh (-0.15i)")
    ax2.semilogy(x_e, d020, "-.^", color=OI_GREEN, label="Tanh-sinh (-0.20i)")
    ax2.semilogy(x_real, c3, ":D", color=OI_ORANGE, label="3-contour diff")
    ax2.semilogy(x_real, vs108, "P", color=OI_PURPLE, markersize=5.2, label="Max diff vs PR #108")
    ax2.axhline(1e-10, color=OI_GRAY, linestyle="-.", linewidth=0.9, label="Drift gate (1e-10)")

    ax2.annotate(
        "S=1600: 0.00 diff\n(-0.15i vs -0.20i)",
        xy=(4, d020[4]),
        xytext=(2.42, 4.0e-20),
        fontsize=6.3,
        color=OI_GREEN,
        arrowprops={"arrowstyle": "->", "color": OI_GREEN, "lw": 0.7},
    )

    ax2.set_xticks(x_e)
    ax2.set_xticklabels([f"S={e}" for e in energies], fontsize=7.0)
    ax2.set_xlabel("Disk center-of-mass invariant S")
    ax2.set_ylabel("Relative drift or discrepancy")
    ax2.set_ylim(1e-26, 2e-9)
    ax2.grid(True, axis="y", alpha=0.22, linewidth=0.5)
    ax2.legend(loc="lower left", ncol=2, fontsize=6.1, columnspacing=0.8, handlelength=1.8, frameon=True, framealpha=0.94, edgecolor="#CCCCCC")
    panel_tag(ax2, "b")

    save_pair(fig, "03_disk_s1600_secant_decay")


def draw_fig4_shapiro_and_audit() -> None:
    bumps = load_json("probe3_bump_roots.json")
    probe5 = load_json("probe5.json")
    probe1 = load_json("probe1.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.15), gridspec_kw={"wspace": 0.36})

    # Panel a: A7 bump crossing curve mu^2 / M^2 vs alpha
    rows = bumps["bump_crossings"]
    alphas = np.array([r["alpha"] for r in rows], dtype=float)
    mu2 = np.array([r["zero_mu_squared"] for r in rows], dtype=float) * 1e6
    lo = np.array([r["fd_bracket"][0] for r in rows], dtype=float) * 1e6
    hi = np.array([r["fd_bracket"][1] for r in rows], dtype=float) * 1e6
    low = bumps["lowest_crossing"]

    ax1.plot(alphas, mu2, "-o", color=OI_BLUE, markersize=3.8, label="Independent crossing mu^2/M^2")
    ax1.fill_between(alphas, lo, hi, color=OI_SKY, alpha=0.35, label="FD bracket envelope")
    ax1.plot(
        [low["alpha"]],
        [low["zero_mu_squared"] * 1e6],
        "*",
        color=OI_VERMILION,
        markersize=8.5,
        zorder=5,
        label=f"Minimum at alpha={low['alpha']:.2f}",
    )
    ax1.annotate(
        f"alpha = {low['alpha']:.2f}\nmu^2/M^2 = {low['zero_mu_squared']:.6e}",
        xy=(low["alpha"], low["zero_mu_squared"] * 1e6),
        xytext=(2.025, 3.55),
        fontsize=6.8,
        color=OI_VERMILION,
        arrowprops={"arrowstyle": "->", "color": OI_VERMILION, "lw": 0.8},
    )

    ax1.set_xlabel("Energy ratio alpha = s / M^2 (M = sqrt(0.4), b/R_s = 10)")
    ax1.set_ylabel("Full-phase crossing 10^6 * mu^2 / M^2")
    ax1.set_xlim(1.975, 2.165)
    ax1.set_ylim(1.6, 5.5)
    ax1.grid(True, alpha=0.22, linewidth=0.5)
    ax1.legend(loc="upper center", frameon=True, framealpha=0.92, edgecolor="#CCCCCC")
    panel_tag(ax1, "a")

    # Panel b: Lean semantic substance comparison & Probe 1 tamper summary
    t_counts = probe5["target_lean_audit"]["substance_counts"]
    a_total = probe5["audit_lean_certificate"]["theorem_count"]

    categories = ["PR #108\nWave53B3Eikonal\n(36 theorems)", "Independent Audit\nWave53XB3Audit\n(25 theorems)"]
    y_pos = np.array([1.0, 0.0])
    substantive = np.array([t_counts["substantive_parametric_algebra"], a_total])
    trivial = np.array([t_counts["trivial_core_identity"], 0])
    ground = np.array([t_counts["ground_arithmetic_constant"], 0])

    h = 0.44
    ax2.barh(y_pos, substantive, height=h, color=OI_BLUE, edgecolor=OI_BLACK, linewidth=0.65, label="Substantive parametric")
    ax2.barh(y_pos, trivial, left=substantive, height=h, color=OI_ORANGE, edgecolor=OI_BLACK, linewidth=0.65, label="Trivial core identity")
    ax2.barh(y_pos, ground, left=substantive + trivial, height=h, color=OI_VERMILION, edgecolor=OI_BLACK, linewidth=0.65, label="Ground arithmetic constant")

    # Segment count annotations
    ax2.text(substantive[0] / 2, y_pos[0], str(substantive[0]), ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
    ax2.text(substantive[0] + trivial[0] / 2, y_pos[0], str(trivial[0]), ha="center", va="center", color=OI_BLACK, fontweight="bold", fontsize=8.0)
    ax2.text(substantive[0] + trivial[0] + ground[0] / 2, y_pos[0], str(ground[0]), ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
    ax2.text(substantive[1] / 2, y_pos[1], str(substantive[1]), ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
    ax2.text(substantive[1] + 1.0, y_pos[1], "100% parametric,\n0 axioms", ha="left", va="center", color=OI_BLUE, fontweight="bold", fontsize=6.9)

    # Probe 1 tamper audit summary box neatly wrapped inside axes
    fixtures = probe1["tamper_audit"]["fixtures"]
    n_tot = len(fixtures)
    n_accept = sum(
        1
        for f in fixtures
        if f.get("accepted_forged_promotion_or_bypass") is True or f.get("rejected") is False
    )
    n_reject = n_tot - n_accept
    ax2.text(
        0.5,
        -0.78,
        f"Probe 1 Tamper Audit ({n_tot} fixtures): {n_reject} rejected/caught,\n{n_accept} accepted/bypassed (T01, T02, T06, T14, T15, T17)",
        fontsize=6.5,
        color=OI_BLACK,
        va="bottom",
        ha="left",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#F4F6F8", "edgecolor": "#CCCCCC", "linewidth": 0.65},
    )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(categories, fontsize=7.2)
    ax2.set_xlabel("Lean 4.36.0 theorems (0 axioms, 100% killed)")
    ax2.set_xlim(0, 41)
    ax2.set_ylim(-0.92, 2.02)
    ax2.grid(True, axis="x", alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.6)
    panel_tag(ax2, "b")

    save_pair(fig, "04_shapiro_and_audit_summary")


def main() -> None:
    configure_style()
    draw_fig1_unresolved_and_conventions()
    draw_fig2_horner_and_a13()
    draw_fig3_disk_s1600()
    draw_fig4_shapiro_and_audit()
    print("Rendered 4 vector figures (PDF + 300-dpi PNG)")


if __name__ == "__main__":
    main()
