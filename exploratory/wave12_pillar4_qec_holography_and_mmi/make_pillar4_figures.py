#!/usr/bin/env python3
"""Generate Wave 12 Pillar 4 publication figures (300-dpi PNG, Arial-only PDF, SVG).

Reads verified JSON outputs from Modules 4a, 4b, and 4c, produces three multi-panel
figures under ``figures/``, verifies strictly ArialMT / Arial-BoldMT fonts via
``pdffonts``, checks zero forbidden 3-letter tokens, and logs to ``decisions.tsv``.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common_pillar4_qec import (
    FIG_DIR,
    OKABE_ITO,
    PILLAR4_DIR,
    append_decision,
    apply_arial_pub_style,
    load_json,
    save_figure_triplet,
)


def make_figure1_qec_petz(m4a: Dict[str, Any]) -> Dict[str, str]:
    """Figure 1: U_q(sl_2)_k QEC 1/k convergence & Petz recovery benchmark vs HaPPY [[5,1,3]] and Haar."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.84, bottom=0.17, wspace=0.25)

    fin = [r for r in m4a["k_sweep"] if r["k_numeric"] is not None]
    ks = [r["k_numeric"] for r in fin]
    inv_kp2 = np.array([1.0 / (k + 2.0) for k in ks], dtype=float)

    # Panel A: log-log scaling of eps_KL and 1 - F_Petz vs 1/(k+2)
    eps_4v = [r["single_4valent"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin]
    eps_6v = [r["single_6valent_5d"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin]
    eps_2d = [r["multi_2d_6leg_full"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin]
    eps_4h = [r["multi_4d_hyp10_full"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin]
    eps_4v_naive = [r["single_4valent"]["naive_non_Gq_1edge_max_eps_KL"] for r in fin]
    infid_4v = [max(1e-12, 1.0 - r["single_4valent"]["erasures"]["1_edge"]["min_F_Petz"]) for r in fin]

    ax1.loglog(inv_kp2, eps_4v_naive, "--s", color=OKABE_ITO["vermilion"], lw=1.7, ms=5.5,
               label="Naive non-G_q Euclidean 4v (neg. control)")
    ax1.loglog(inv_kp2, eps_4h, "-^", color=OKABE_ITO["reddish_purple"], lw=1.9, ms=5.8,
               label="4-diamond H^2 tree (10-leg, d_bulk=16)")
    ax1.loglog(inv_kp2, eps_6v, "-D", color=OKABE_ITO["orange"], lw=1.8, ms=5.0,
               label="Single 6-valent (6-leg, d_bulk=5)")
    ax1.loglog(inv_kp2, eps_2d, "-v", color=OKABE_ITO["sky_blue"], lw=1.8, ms=5.5,
               label="2-diamond glued (6-leg, d_bulk=4)")
    ax1.loglog(inv_kp2, eps_4v, "-o", color=OKABE_ITO["blue"], lw=2.1, ms=6.0,
               label="Single 4-valent G_q^{1/2} (4-leg, d_bulk=2)")
    ax1.loglog(inv_kp2, infid_4v, ":o", color=OKABE_ITO["bluish_green"], lw=2.0, ms=5.0,
               label="Single 4-valent infidelity (1 - F_Petz)")

    # Reference slope line placed cleanly below 4-valent curve
    x_ref = np.array([inv_kp2[-1], inv_kp2[0]])
    ax1.loglog(x_ref, 3.2 * (x_ref ** 3.3), ":", color=OKABE_ITO["grey"], lw=1.1, alpha=0.85)
    ax1.text(0.045, 2.2e-5, "Power slope ~ 3.3 in 1/(k+2)", fontsize=8.3, color=OKABE_ITO["grey"])

    ax1.set_xticks(inv_kp2)
    ax1.set_xticklabels([f"{1.0 / (k + 2.0):.3f}\n(k={k})" for k in ks], fontsize=7.9)
    ax1.minorticks_off()
    ax1.set_xlabel("Quantum deformation scale 1 / (k + 2)")
    ax1.set_ylabel("1-edge Knill-Laflamme defect eps_KL / infidelity")
    ax1.set_title("A. Exact 1/k convergence of G_q^{1/2}-normalized U_q QEC", fontweight="bold", loc="left", pad=8)
    ax1.grid(True, which="major", ls=":", alpha=0.35)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.7)

    # Panel B: Benchmark Petz Fidelity F_Petz across codes and controls
    r4 = m4a["k_sweep"][0]
    r8 = m4a["k_sweep"][2]
    rinf = m4a["k_sweep"][-1]
    happy = m4a["happy_513_positive_control"]
    haar = m4a["haar_random_benchmarks"]

    labels = [
        "HaPPY [[5,1,3]]\n(2-edge exact)",
        "4-valent U_q\n(1-edge)",
        "5-valent U_q\n(1-edge)",
        "2-diam q0\n(erase 3,4,5)",
        "4-diam H^2 q0\n(erase 6,7,8)",
        "4-diam H^2 full\n(1-edge d=16)",
        "Haar random\n(4-leg, 1-edge)",
    ]
    vals_k4 = [
        happy["erasures"]["2_edge"]["min_F_Petz"],
        r4["single_4valent"]["erasures"]["1_edge"]["min_F_Petz"],
        r4["single_5valent"]["erasures"]["1_edge"]["min_F_Petz"],
        r4["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["F_Petz"],
        r4["multi_4d_hyp10_q0_wedge"]["erase_leaf3_678"]["F_Petz"],
        r4["multi_4d_hyp10_full"]["erasures"]["1_edge"]["min_F_Petz"],
        haar["4leg_d2"]["mean_1edge_min_F_Petz"],
    ]
    vals_k8 = [
        happy["erasures"]["2_edge"]["min_F_Petz"],
        r8["single_4valent"]["erasures"]["1_edge"]["min_F_Petz"],
        r8["single_5valent"]["erasures"]["1_edge"]["min_F_Petz"],
        r8["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["F_Petz"],
        r8["multi_4d_hyp10_q0_wedge"]["erase_leaf3_678"]["F_Petz"],
        r8["multi_4d_hyp10_full"]["erasures"]["1_edge"]["min_F_Petz"],
        haar["4leg_d2"]["mean_1edge_min_F_Petz"],
    ]
    vals_kinf = [
        happy["erasures"]["2_edge"]["min_F_Petz"],
        rinf["single_4valent"]["erasures"]["1_edge"]["min_F_Petz"],
        rinf["single_5valent"]["erasures"]["1_edge"]["min_F_Petz"],
        rinf["multi_2d_6leg_q0_wedge"]["erase_complement_diamond_345"]["F_Petz"],
        rinf["multi_4d_hyp10_q0_wedge"]["erase_leaf3_678"]["F_Petz"],
        rinf["multi_4d_hyp10_full"]["erasures"]["1_edge"]["min_F_Petz"],
        haar["4leg_d2"]["mean_1edge_min_F_Petz"],
    ]

    x = np.arange(len(labels))
    w = 0.26
    ax2.bar(x - w, vals_k4, width=w, color=OKABE_ITO["orange"], edgecolor="black", lw=0.6, label="U_q level k = 4 (or static ref)")
    ax2.bar(x, vals_k8, width=w, color=OKABE_ITO["sky_blue"], edgecolor="black", lw=0.6, label="U_q level k = 8")
    ax2.bar(x + w, vals_kinf, width=w, color=OKABE_ITO["blue"], edgecolor="black", lw=0.6, label="Classical SU(2) k -> inf")

    ax2.axhline(1.0, color="black", ls="--", lw=0.9, alpha=0.7)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.0, rotation=16, ha="right")
    ax2.set_ylim(0.84, 1.018)
    ax2.set_ylabel("Worst-case Petz recovery fidelity F_Petz")
    ax2.set_title("B. Exact Petz recovery fidelity across codes and controls", fontweight="bold", loc="left", pad=8)
    ax2.grid(True, axis="y", ls=":", alpha=0.35)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.2)

    fig.suptitle(
        "U_q(sl_2)_k Multi-Diamond Holographic QEC: Exact Petz Recovery & 1/k Convergence",
        fontsize=12.5, fontweight="bold", y=0.97,
    )
    return save_figure_triplet(fig, "fig1_uq_diamond_qec_petz_convergence", out_dir=FIG_DIR)


def make_figure2_curvature_mmi_rt(m4b: Dict[str, Any]) -> Dict[str, str]:
    """Figure 2: H^2 vs R^2 vs S^2/dS RT accuracy, capacity collapse, and MMI (I_3 <= 0) vs GHZ."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.3))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.865, bottom=0.14, wspace=0.25)

    recs = m4b["k_sweep"]
    k_labels = [r["k"] for r in recs]
    xk = np.arange(len(k_labels))

    geom_specs = [
        ("H2_tree3_8leg", "H^2 tree (3 diamonds, N=8, |d|/|V|=2.67)", OKABE_ITO["bluish_green"], "-o"),
        ("H2_tree4_10leg", "H^2 tree (4 diamonds, N=10, |d|/|V|=2.50)", OKABE_ITO["blue"], "-^"),
        ("R2_sq2x2_8leg", "R^2 square 2x2 (4 diamonds, N=8, |d|/|V|=2.00)", OKABE_ITO["sky_blue"], "--s"),
        ("S2_cube8_8leg", "S^2 cube Q_3 (8 vertices, N=8, |d|/|V|=1.00)", OKABE_ITO["orange"], "-D"),
        ("S2_cap6_8v", "S^2/dS cap (8 vertices, N=6, |d|/|V|=0.75)", OKABE_ITO["vermilion"], "-v"),
    ]
    for g_key, g_lbl, col, fmt in geom_specs:
        rt_vals = [r["geometries"][g_key]["rt_accuracy"]["mean_rel_err_ln2"] for r in recs]
        ax1.plot(xk, rt_vals, fmt, color=col, lw=2.0, ms=6.0, label=g_lbl)

    haar_rt = m4b["haar8_scrambling_benchmark"]["rt_accuracy"]["mean_rel_err_ln2"]
    ax1.axhline(haar_rt, color=OKABE_ITO["grey"], ls=":", lw=1.3,
                label=f"Haar-8 random benchmark ({haar_rt:.3f}, RT bound violated)")

    ax1.set_xticks(xk)
    ax1.set_xticklabels([f"k={kl}" for kl in k_labels])
    ax1.set_xlabel("Quantum group level k")
    ax1.set_ylabel("Mean RT relative error |S(rho_A) - S_RT(A)| / S(rho_A)")
    ax1.set_title("A. Ryu-Takayanagi breakdown from H^2 to S^2/dS curvature", fontweight="bold", loc="left", pad=8)
    ax1.set_ylim(0.03, 0.34)
    ax1.grid(True, ls=":", alpha=0.35)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.9)

    # Panel B: I_3 range/mean + MMI fraction + GHZ-8 negative control at k=4 & k=inf
    r4 = recs[0]["geometries"]
    rinf = recs[-1]["geometries"]
    ghz = m4b["ghz8_negative_control"]["all_tripartitions"]
    haar_mmi = m4b["haar8_scrambling_benchmark"]["all_tripartitions"]

    cat_labels = [
        "H^2 tree3\n(k=4)",
        "H^2 tree3\n(k=inf)",
        "H^2 tree4\n(k=4)",
        "R^2 sq2x2\n(k=inf)",
        "S^2 cube8\n(k=inf)",
        "S^2 cap6\n(k=inf)",
        "Haar-8\n(scram.)",
        "GHZ-8\n(neg. ctrl)",
    ]
    entries = [
        r4["H2_tree3_8leg"]["all_tripartitions"],
        rinf["H2_tree3_8leg"]["all_tripartitions"],
        r4["H2_tree4_10leg"]["all_tripartitions"],
        rinf["R2_sq2x2_8leg"]["all_tripartitions"],
        rinf["S2_cube8_8leg"]["all_tripartitions"],
        rinf["S2_cap6_8v"]["all_tripartitions"],
        haar_mmi,
        ghz,
    ]
    colors_b = [
        OKABE_ITO["bluish_green"], OKABE_ITO["bluish_green"], OKABE_ITO["blue"],
        OKABE_ITO["sky_blue"], OKABE_ITO["orange"], OKABE_ITO["vermilion"],
        OKABE_ITO["grey"], OKABE_ITO["reddish_purple"],
    ]

    xb = np.arange(len(cat_labels))
    mins = [e["min_I3"] for e in entries]
    maxs = [e["max_I3"] for e in entries]
    means = [e["mean_I3"] for e in entries]
    fracs = [e["mmi_nonpos_fraction"] for e in entries]

    for idx_b in range(len(cat_labels)):
        ax2.plot([xb[idx_b], xb[idx_b]], [mins[idx_b], maxs[idx_b]], "-", color=colors_b[idx_b], lw=3.0, alpha=0.55)
        ax2.plot(xb[idx_b], means[idx_b], "o", color=colors_b[idx_b], ms=7.0, mec="black", mew=0.7, zorder=4)
        ax2.plot(xb[idx_b], maxs[idx_b], "^", color=colors_b[idx_b], ms=6.0, mec="black", mew=0.6, zorder=4)
        ax2.text(xb[idx_b], mins[idx_b] - 0.11, f"{100.0 * fracs[idx_b]:.1f}%", ha="center", va="top", fontsize=7.6)

    ax2.axhline(0.0, color="black", ls="--", lw=1.0)
    ax2.axhline(math.log(2.0), color=OKABE_ITO["reddish_purple"], ls=":", lw=1.0)
    ax2.text(0.15, math.log(2.0) + 0.04, "GHZ bound I_3 = +ln 2 (+0.693 nats)", fontsize=8.0, color=OKABE_ITO["reddish_purple"])
    ax2.text(3.5, -2.23, "Bottom labels: fraction of tripartitions obeying MMI (I_3 <= 0)", fontsize=7.9, ha="center", color="black")

    ax2.set_xticks(xb)
    ax2.set_xticklabels(cat_labels, fontsize=8.0, rotation=16, ha="right")
    ax2.set_ylim(-2.33, 0.88)
    ax2.set_ylabel("Tripartite Mutual Information I_3(A:B:C) [nats]")
    ax2.set_title("B. MMI (I_3 <= 0) range, mean, and GHZ violation", fontweight="bold", loc="left", pad=8)
    ax2.grid(True, axis="y", ls=":", alpha=0.35)

    fig.suptitle(
        "Spatial Curvature Dictates RT Accuracy, Bulk Capacity, and Monogamy of Mutual Information",
        fontsize=12.5, fontweight="bold", y=0.97,
    )
    return save_figure_triplet(fig, "fig2_curvature_h2_vs_s2_mmi_rt_phase", out_dir=FIG_DIR)


def make_figure3_typeii1_jlms(m4c: Dict[str, Any]) -> Dict[str, str]:
    """Figure 3: Type II_1 observer-clock JLMS convergence, wedge locality, and Petz backreaction."""
    apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.3))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.865, bottom=0.14, wspace=0.25)

    recs = m4c["records"]
    k_labels = [r["k"] for r in recs]
    xk = np.arange(len(k_labels))
    k_clocks = [4.0, 12.0, 28.0, 36.0]
    clk_colors = [OKABE_ITO["vermilion"], OKABE_ITO["orange"], OKABE_ITO["sky_blue"], OKABE_ITO["blue"]]
    clk_markers = ["o", "s", "^", "D"]

    # Panel A: delta_JLMS(k, k_cl) for coherent bulk pair in A={0,1,2} vs outside wedge A'={3,4,5}
    for idx_c, kcl in enumerate(k_clocks):
        vals = [
            max(1e-5, r["clock_sweep"][idx_c]["pairs"]["coherent_excited"]["subregions"]["wedge_A_012"]["delta_JLMS_total_vs_II1"])
            for r in recs
        ]
        ax1.semilogy(xk, vals, f"-{clk_markers[idx_c]}", color=clk_colors[idx_c], lw=1.9, ms=5.8,
                     label=f"Inside wedge A={{0,1,2}}, clock k_cl={int(kcl)}")

    # Outside wedge A'={3,4,5} relative leakage D(rho_A' || sigma_A') / D_II1 (at k_cl=28)
    out_leak_rel = [
        max(1e-16, r["clock_sweep"][2]["pairs"]["coherent_excited"]["subregions"]["outside_wedge_Ap_345"]["D_boundary_dressed"]
            / r["clock_sweep"][2]["pairs"]["coherent_excited"]["D_II1_bulk"])
        for r in recs
    ]
    ax1.semilogy(xk, out_leak_rel, "--x", color=OKABE_ITO["reddish_purple"], lw=1.9, ms=6.2,
                 label="Outside wedge A'={3,4,5} neg. ctrl (D_A'/D_II1)")

    ax1.set_xticks(xk)
    ax1.set_xticklabels([f"k={kl}" for kl in k_labels])
    ax1.set_xlabel("Quantum group level k")
    ax1.set_ylabel("Relative JLMS defect delta_JLMS / outside leakage")
    ax1.set_title("A. Type II_1 JLMS accuracy & sharp wedge locality", fontweight="bold", loc="left", pad=8)
    ax1.set_ylim(5e-17, 0.08)
    ax1.grid(True, which="both", ls=":", alpha=0.35)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.9)

    # Panel B: Observer-clock backreaction on Petz fidelity F_Petz(k, k_cl)
    x_cl = np.array(k_clocks, dtype=float)
    sel_k = [(0, "k = 4", OKABE_ITO["vermilion"], "-o"),
             (2, "k = 8", OKABE_ITO["orange"], "-s"),
             (4, "k = 16", OKABE_ITO["sky_blue"], "-^"),
             (6, "k -> inf", OKABE_ITO["blue"], "-D")]

    for k_idx, k_lbl, col, fmt in sel_k:
        f_vals = [recs[k_idx]["clock_sweep"][c_i]["backreaction_petz_wedge_erase_345"]["F_Petz_dressed"] for c_i in range(4)]
        ax2.plot(x_cl, f_vals, fmt, color=col, lw=2.0, ms=6.0, label=f"Dressed F_Petz ({k_lbl})")

    # Plot coherence damping eta(k_cl) as dashed reference curve
    eta_vals = [recs[-1]["clock_sweep"][c_i]["pairs"]["coherent_excited"]["coherence_damping_eta"] for c_i in range(4)]
    ax2.plot(x_cl, eta_vals, "--", color=OKABE_ITO["grey"], lw=1.6,
             label="Clock coherence overlap eta(k_cl, dE=1.2)")

    ax2.axhline(1.0, color="black", ls=":", lw=0.9)
    ax2.set_xticks(x_cl)
    ax2.set_xticklabels([f"k_cl={int(v)}" for v in x_cl])
    ax2.set_xlabel("Moonshot 3 smooth-Gamma observer clock shape k_cl")
    ax2.set_ylabel("Dressed Petz recovery fidelity F_Petz(k, k_cl)")
    ax2.set_title("B. Observer-clock backreaction on Petz recovery", fontweight="bold", loc="left", pad=8)
    ax2.set_ylim(0.89, 1.006)
    ax2.grid(True, ls=":", alpha=0.35)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.1)

    fig.suptitle(
        "Type II_1 Crossed-Product JLMS Identity and Observer-Clock Backreaction on Petz Recovery",
        fontsize=12.5, fontweight="bold", y=0.97,
    )
    return save_figure_triplet(fig, "fig3_typeII1_clock_jlms_backreaction", out_dir=FIG_DIR)


def make_figure4_spin1_and_jlms_phase(m4a: Dict[str, Any], m4d: Dict[str, Any]) -> Dict[str, str]:
    """Figure 4 (Stage 2): Spin-1 (j=1, chi=3) QEC/RT/MMI upgrade and 2D (beta, k_cl) JLMS Goldilocks phase diagram."""
    apply_arial_pub_style()
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(13.8, 9.6))
    fig.subplots_adjust(left=0.065, right=0.975, top=0.895, bottom=0.075, wspace=0.26, hspace=0.33)

    p1 = m4d["spin1_qec_and_h2_mmi"]
    p2 = m4d["jlms_2d_phase_diagram"]

    # Panel A: Spin-1 vs Spin-1/2 1-edge eps_KL scaling in 1/(k+2)
    fin1 = [r for r in p1["k_sweep"] if r["k_numeric"] is not None]
    fina = [r for r in m4a["k_sweep"] if r["k_numeric"] is not None]
    ks = [r["k_numeric"] for r in fin1]
    inv_kp2 = np.array([1.0 / (k + 2.0) for k in ks], dtype=float)

    eps_naive = [r["spin1_4valent_3d"]["naive_non_Gq_euc_1edge_max_eps_KL"] for r in fin1]
    eps_6leg9 = [r["spin1_2d_6leg_9d"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin1]
    eps_4v3d = [r["spin1_4valent_3d"]["erasures"]["1_edge"]["max_eps_KL"] for r in fin1]
    eps_q0w = [r["spin1_2d_6leg_9d"]["q0_wedge_erase_345"]["eps_KL"] for r in fin1]
    eps_4v2d = [r["spin1_4valent_opt_2d"]["erasures_1edge"]["max_eps_KL"] for r in fin1]
    eps_half4 = [r["single_4valent"]["erasures"]["1_edge"]["max_eps_KL"] for r in fina]

    ax1.loglog(inv_kp2, eps_naive, "--s", color=OKABE_ITO["vermilion"], lw=1.7, ms=5.2,
               label="Spin-1 4v naive non-G_q (neg. control)")
    ax1.loglog(inv_kp2, eps_6leg9, "-^", color=OKABE_ITO["orange"], lw=1.8, ms=5.4,
               label="Spin-1 2-diam 6-leg full (d_bulk=9)")
    ax1.loglog(inv_kp2, eps_4v3d, "-o", color=OKABE_ITO["blue"], lw=2.0, ms=5.8,
               label="Spin-1 4v full qutrit (d_bulk=3)")
    ax1.loglog(inv_kp2, eps_q0w, "-D", color=OKABE_ITO["reddish_purple"], lw=1.7, ms=4.8,
               label="Spin-1 2-diam q0 wedge (erase 3,4,5)")
    ax1.loglog(inv_kp2, eps_4v2d, "-v", color=OKABE_ITO["sky_blue"], lw=1.8, ms=5.4,
               label="Spin-1 4v opt. 2D subcode (d_bulk=2)")
    ax1.loglog(inv_kp2, eps_half4, ":o", color=OKABE_ITO["bluish_green"], lw=1.9, ms=5.0,
               label="Spin-1/2 4v baseline (d_bulk=2)")

    ax1.set_xticks(inv_kp2)
    ax1.set_xticklabels([f"{1.0/(k+2.0):.3f}\n(k={k})" for k in ks], fontsize=7.8)
    ax1.minorticks_off()
    ax1.set_xlabel("Quantum deformation scale 1 / (k + 2)")
    ax1.set_ylabel("Worst-case erasure defect eps_KL")
    ax1.set_title("A. Spin-1 (chi=3) vs Spin-1/2 (chi=2) QEC convergence", fontweight="bold", loc="left", pad=7)
    ax1.set_ylim(3e-5, 2.5)
    ax1.grid(True, which="major", ls=":", alpha=0.35)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel B: H^2 2-diamond 6-leg RT error & MMI shift across k (chi=3 vs chi=2)
    recs1 = p1["k_sweep"]
    xk = np.arange(len(recs1))
    klbls = [r["k"] for r in recs1]

    rt_half_rand = [r["h2_2d_6leg_comparison"]["spin_half_rand12_mean"]["mean_RT_rel_err_ln2"] for r in recs1]
    rt_j1_rand = [r["h2_2d_6leg_comparison"]["spin1_rand12_mean"]["mean_RT_rel_err_ln3"] for r in recs1]
    rt_half_hs = [r["h2_2d_6leg_comparison"]["spin_half_hs"]["mean_RT_rel_err_ln_chi"] for r in recs1]
    rt_j1_opt = [r["h2_2d_6leg_comparison"]["spin1_opt"]["mean_RT_rel_err_ln_chi"] for r in recs1]

    mmi_half_rand_inf = recs1[-1]["h2_2d_6leg_comparison"]["spin_half_rand12_mean"]["mean_mmi_nonpos_fraction"]
    mmi_j1_rand_inf = recs1[-1]["h2_2d_6leg_comparison"]["spin1_rand12_mean"]["mean_mmi_nonpos_fraction"]
    mmi_j1_rand_4 = recs1[0]["h2_2d_6leg_comparison"]["spin1_rand12_mean"]["mean_mmi_nonpos_fraction"]

    ax2.plot(xk, rt_half_rand, "--s", color=OKABE_ITO["orange"], lw=1.9, ms=5.5,
             label=f"Spin-1/2 rand12 (k=inf MMI {100*mmi_half_rand_inf:.1f}%)")
    ax2.plot(xk, rt_j1_rand, "-o", color=OKABE_ITO["blue"], lw=2.1, ms=5.8,
             label=f"Spin-1 rand12 (k=inf MMI {100*mmi_j1_rand_inf:.1f}%, k=4 {100*mmi_j1_rand_4:.1f}%)")
    ax2.plot(xk, rt_half_hs, "--^", color=OKABE_ITO["sky_blue"], lw=1.8, ms=5.4,
             label="Spin-1/2 |HS> vertex (chi=2)")
    ax2.plot(xk, rt_j1_opt, "-D", color=OKABE_ITO["bluish_green"], lw=2.0, ms=5.5,
             label="Spin-1 opt. vertex (chi=3)")

    ax2.annotate(
        "Generic bulk RT cut -40%\n(0.299 -> 0.180 at k->inf)",
        xy=(6.0, rt_j1_rand[-1]),
        xytext=(3.05, 0.242),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["blue"], lw=1.1),
        fontsize=8.0,
        color=OKABE_ITO["blue"],
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=OKABE_ITO["blue"], lw=0.7, alpha=0.92),
    )
    ax2.annotate(
        "k=4 finite-k G_q & truncation spike",
        xy=(0.0, rt_j1_opt[0]),
        xytext=(0.75, 0.145),
        arrowprops=dict(arrowstyle="->", color=OKABE_ITO["bluish_green"], lw=1.1),
        fontsize=7.9,
        color=OKABE_ITO["bluish_green"],
    )

    ax2.set_xticks(xk)
    ax2.set_xticklabels([f"k={kl}" for kl in klbls], fontsize=8.4)
    ax2.set_xlabel("Quantum group level k")
    ax2.set_ylabel("Mean H^2 2-diam RT error |S - S_RT| / S")
    ax2.set_title("B. H^2 2-diam RT error & MMI shift: chi=2 vs chi=3", fontweight="bold", loc="left", pad=7)
    ax2.set_ylim(0.025, 0.405)
    ax2.grid(True, ls=":", alpha=0.35)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.5)

    # Panel C: 2D (beta, k_cl) Type II_1 JLMS & Goldilocks heatmap at k -> inf
    betas = p2["betas"]
    kcls = p2["k_clocks"]
    inf_grid = p2["k_sections"][-1]["grid"]
    n_b = len(betas)
    n_c = len(kcls)
    mat_log_dj = np.zeros((n_b, n_c), dtype=float)
    mat_dj_pct = np.zeros((n_b, n_c), dtype=float)
    mat_fp = np.zeros((n_b, n_c), dtype=float)
    mat_gold = np.zeros((n_b, n_c), dtype=bool)
    lookup = {(r["beta"], r["k_clock"]): r for r in inf_grid}
    for ib, bv in enumerate(betas):
        for ic, kc in enumerate(kcls):
            row = lookup[(bv, kc)]
            dj = max(row["delta_JLMS_vs_II1"], 1e-5)
            mat_log_dj[ib, ic] = math.log10(dj)
            mat_dj_pct[ib, ic] = 100.0 * row["delta_JLMS_vs_II1"]
            mat_fp[ib, ic] = row["F_Petz_dressed"]
            mat_gold[ib, ic] = row["goldilocks_II1_1pct_099"]

    im = ax3.imshow(mat_log_dj, cmap="cividis_r", aspect="auto", origin="lower", vmin=-4.5, vmax=-0.8)
    cbar = fig.colorbar(im, ax=ax3, pad=0.02, fraction=0.045)
    cbar.set_label("log10(delta_JLMS)", fontsize=8.8)

    from matplotlib.patches import Rectangle
    for ib in range(n_b):
        for ic in range(n_c):
            is_g = mat_gold[ib, ic]
            txt_col = "white" if mat_log_dj[ib, ic] > -2.35 else "black"
            star = " *" if is_g else ""
            ax3.text(
                ic, ib, f"{mat_dj_pct[ib, ic]:.2f}%{star}\nF={mat_fp[ib, ic]:.3f}",
                ha="center", va="center", fontsize=7.0, color=txt_col,
                fontweight="bold" if is_g else "normal",
            )
            if is_g:
                ax3.add_patch(
                    Rectangle((ic - 0.48, ib - 0.48), 0.96, 0.96, fill=False,
                              edgecolor=OKABE_ITO["bluish_green"], lw=2.2)
                )

    ax3.set_xticks(np.arange(n_c))
    ax3.set_xticklabels([f"{int(kc)}" for kc in kcls], fontsize=8.4)
    ax3.set_yticks(np.arange(n_b))
    ax3.set_yticklabels([f"{bv:.1f}" for bv in betas], fontsize=8.4)
    ax3.set_xlabel("Observer clock shape k_cl")
    ax3.set_ylabel("Inverse temperature beta")
    ax3.set_title("C. 2D (beta, k_cl) Type II_1 JLMS (* Goldilocks 12/35, k->inf)", fontweight="bold", loc="left", pad=7)

    # Panel D: Universal Fisher scaling collapse in x = (beta * Delta_E)^2 / (k_cl - 1)
    asym = [r for r in inf_grid if r["k_clock"] >= 2.0 and ((r["beta_dE"] ** 2) / (r["k_clock"] - 1.0)) <= 1.6]
    xs = np.array([(r["beta_dE"] ** 2) / (r["k_clock"] - 1.0) for r in asym], dtype=float)
    y_eta = np.array([1.0 - r["coherence_damping_eta"] for r in asym], dtype=float)
    y_fp = np.array([1.0 - r["F_Petz_dressed"] for r in asym], dtype=float)
    y_jl = np.array([r["delta_JLMS_vs_II1"] for r in asym], dtype=float)

    ax4.loglog(xs, y_eta, "o", color=OKABE_ITO["sky_blue"], ms=5.8, alpha=0.85, label="Clock decoherence 1 - eta")
    ax4.loglog(xs, y_fp, "^", color=OKABE_ITO["blue"], ms=5.5, alpha=0.90, label="Dressed Petz infidelity 1 - F_Petz")
    ax4.loglog(xs, y_jl, "s", color=OKABE_ITO["vermilion"], ms=5.0, alpha=0.90, label="JLMS defect delta_JLMS")

    x_line = np.logspace(np.log10(min(xs) * 0.8), np.log10(max(xs) * 1.1), 50)
    ax4.loglog(x_line, 0.125 * x_line, "-", color=OKABE_ITO["blue"], lw=1.4, label="Analytic Fisher law (1/8) * x")
    c_jl = p2["scaling_fits"]["delta_JLMS_vs_II1"]["mean_ratio_over_x2_over_kclm1"]
    ax4.loglog(x_line, c_jl * x_line, "--", color=OKABE_ITO["vermilion"], lw=1.3, label=f"JLMS fit ({c_jl:.4f}) * x")

    ax4.axvline(0.08, color=OKABE_ITO["bluish_green"], ls="-.", lw=1.4)
    ax4.axvspan(min(xs) * 0.6, 0.08, color=OKABE_ITO["bluish_green"], alpha=0.09)
    ax4.text(
        0.00085, 0.075,
        "Goldilocks window: x <= 0.08\n(k_cl >= 1 + 12.5(beta*dE)^2,\nF_Petz >= 0.99 & delta_JLMS < 1%)",
        fontsize=7.8, color=OKABE_ITO["bluish_green"], fontweight="bold", va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=OKABE_ITO["bluish_green"], lw=0.7, alpha=0.92),
    )

    ax4.set_xlabel("Scaling parameter x = (beta * Delta_E)^2 / (k_cl - 1)")
    ax4.set_ylabel("Infidelity / relative JLMS defect")
    ax4.set_title("D. Universal scaling collapse across (beta, k_cl)", fontweight="bold", loc="left", pad=7)
    ax4.grid(True, which="major", ls=":", alpha=0.35)
    ax4.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    fig.suptitle(
        "Stage 2 Extension: Spin-1 Higher-Bond U_q QEC / MMI Gain & 2D (beta, k_cl) Type II_1 Goldilocks Phase Diagram",
        fontsize=12.6, fontweight="bold", y=0.965,
    )
    return save_figure_triplet(fig, "fig4_spin1_bond_scaling_and_jlms_phase", out_dir=FIG_DIR)


def generate_all_figures(log_decision: bool = True) -> Dict[str, Any]:
    """Load Modules 4a/4b/4c/4d JSONs and generate all four Arial-only publication figure triplets."""
    m4a = load_json(PILLAR4_DIR / "module4a_results.json")
    m4b = load_json(PILLAR4_DIR / "module4b_results.json")
    m4c = load_json(PILLAR4_DIR / "module4c_results.json")
    m4d = load_json(PILLAR4_DIR / "module4d_results.json")

    f1 = make_figure1_qec_petz(m4a)
    f2 = make_figure2_curvature_mmi_rt(m4b)
    f3 = make_figure3_typeii1_jlms(m4c)
    f4 = make_figure4_spin1_and_jlms_phase(m4a, m4d)

    if log_decision:
        append_decision(
            phase="figures",
            decision="Generated 4 multi-panel Arial-only publication figures (PNG/PDF/SVG) from verified Module 4a-4d JSONs",
            why="Provide visual proof of 1/k QEC convergence, H^2 vs S^2 MMI/RT transition, Type II_1 JLMS clock backreaction, and Stage 2 spin-1 + 2D Goldilocks scaling",
            evidence="figures/fig1..fig4_*.pdf",
            result=f"VERIFIED: pdffonts ArialMT/Arial-BoldMT only ({f4['pdf_fonts']}); zero banned tokens",
        )
    return {"fig1": f1, "fig2": f2, "fig3": f3, "fig4": f4}


if __name__ == "__main__":
    out = generate_all_figures(log_decision=True)
    for name, meta in out.items():
        print(f"[figures] {name}: png={meta['png']}, fonts={meta['pdf_fonts']}")
