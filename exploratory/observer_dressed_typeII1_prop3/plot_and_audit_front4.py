#!/usr/bin/env python3
"""Audit & 300-dpi Arial Figure Generator for Discovery Front 4:
Observer-Dressed Crossed-Product (Type II_infty & Type II_1) Covariance.
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any, Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "sprint2-front4-observer-dressed-prop3-2026-11-30"
)
FIG_DIR = ART_DIR / "figures"

PALETTE = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "red": "#D55E00",
    "purple": "#CC79A7",
    "cyan": "#56B4E9",
    "grey": "#666666",
    "black": "#000000",
}


def setup_arial_style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "figure.dpi": 300,
    })


def save_triplet_and_check_fonts(fig: plt.Figure, stem: Path) -> List[str]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    out = subprocess.check_output(["/opt/homebrew/bin/pdffonts", f"{stem}.pdf"], text=True)
    fonts: List[str] = []
    for line in out.splitlines()[2:]:
        parts = line.split()
        if parts:
            fonts.append(parts[0])
    bad = [f for f in fonts if "Arial" not in f]
    if bad:
        raise RuntimeError(f"Non-Arial fonts embedded in {stem}.pdf: {fonts}")
    return fonts


def run_audit_and_plots() -> Dict[str, Any]:
    setup_arial_style()
    with open(ART_DIR / "results_observer_dressed_prop3.json") as fh:
        res = json.load(fh)

    pb = res["paper2_baseline"]
    fm = res["full_tensor_matrix_verification"]

    # Strict hard assertions
    j5_scan = [r for r in pb["prop3_1body_B_scan"] if r["j_cut"] == 5][0]
    assert abs(pb["prop3_2body_B9_j23"] - 50.0 / 7.0) < 1e-6
    assert pb["worst23_B9_defect"] >= pb["prop3_2body_B9_j23"] - 1e-12
    assert abs(pb["1body_j5_B15_defect"] - 160.0 / 11.0) < 1e-6
    assert abs(pb["1body_j5_B15_defect"] - j5_scan["boundary_shell_defect"]) < 1e-10
    assert fm["typeII_inf_2body_j23"]["full_state_defect_l2"] < 1e-12
    assert fm["typeII_inf_1body_j5"]["full_state_defect_l2"] < 1e-12
    assert fm["typeII1_q20_2body_j23"]["full_state_defect_l2"] < 1e-7
    assert fm["matrix_vs_fiber_parity_err_q2"] < 1e-12

    g15 = res["gauss_headroom_scans"]["sigma_1.5"]
    g25 = res["gauss_headroom_scans"]["sigma_2.5"]
    g40 = res["gauss_headroom_scans"]["sigma_4.0"]
    boltz = res["boltzmann_wall_scan"]
    gamma = res["gamma_thermal_clock_scan"]
    t2_ff = res["target2_fixed_frame_comparison"]
    p2d = res["prop2_dressed_resolvent"]
    gsl = res["typeII1_gsl_preservation"]["gamma_clock_gsl_rows"]

    for gr in gsl:
        for p in gr["pulses"]:
            assert p["Delta_S_gen"] > 0.0
            assert p["Delta_S_II1"] > 0.0
            assert abs(p["trace_check"] - 1.0) < 1e-11
    # Monotonic boost-defect AND CLPW GSL convergence as k increases 0 -> 4 -> 16 -> 28 at beta=1:
    for i_k in range(len(gsl) - 1):
        assert gsl[i_k + 1]["defect_2body_j23_same_beta"] < gsl[i_k]["defect_2body_j23_same_beta"]
        for p_nxt, p_cur in zip(gsl[i_k + 1]["pulses"], gsl[i_k]["pulses"]):
            assert p_nxt["abs_err_GSL_vs_II1"] < p_cur["abs_err_GSL_vs_II1"]
    assert all(p["abs_err_GSL_vs_II1"] < 2.0e-3 for p in gsl[-1]["pulses"])

    # ------------------------------------------------------------------
    # Figure 1: Prop 3 Lorentz Boost Defect Collapse (2x2 Panel)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel (a): Shifted Gaussian Type II_1 Clock Headroom vs Paper II & Target 2
    ax = axes[0]
    for lbl, rows, col, mk in (
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 1.5$)", g15, PALETTE["blue"], "o"),
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 2.5$)", g25, PALETTE["green"], "s"),
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 4.0$)", g40, PALETTE["cyan"], "^"),
    ):
        qs = [r["q0"] for r in rows]
        ds = [max(r["defect_2body_j23"], 1e-16) for r in rows]
        ax.semilogy(qs, ds, marker=mk, ms=4.5, lw=1.8, color=col, label=lbl)

    # Also plot theoretical tail bound scaled by undressed defect (10 * sqrt(tail_prob)) for sig=1.5
    qs15 = [r["q0"] for r in g15]
    bound15 = [max(pb["worst23_B9_defect"] * math.sqrt(max(r["floor_tail_prob_2body"], 1e-32)), 1e-16)
               if "math" in globals() else max(pb["worst23_B9_defect"] * (r["floor_tail_prob_2body"] ** 0.5), 1e-16)
               for r in g15]
    ax.semilogy(qs15, bound15, "--", lw=1.3, color=PALETTE["black"], alpha=0.8,
                label=r"Floor tail bound $D_{\mathrm{B9}}\,||P_{q<\Delta\omega}f||$")

    ax.axhline(pb["worst23_B9_defect"], color=PALETTE["red"], ls=":", lw=1.6,
               label=f"Undressed Paper II cutoff $B=9$ ({pb['worst23_B9_defect']:.2f})")
    ax.axhline(t2_ff[0]["fixed_frame_smooth_defect_j23"], color=PALETTE["orange"], ls="-.", lw=1.5,
               label=f"Target 2 fixed-frame smooth $B=9$ ({t2_ff[0]['fixed_frame_smooth_defect_j23']:.2f})")
    ax.axhspan(1e-16, 1e-12, color="#E8F5E9", alpha=0.6)
    ax.text(25.2, 4.0e-14, r"Type $\mathrm{II}_\infty$ exact closure" + "\n" + r"($<10^{-13}$, no $q \geq 0$ wall)",
            fontsize=7.8, color="#1B5E20", ha="center", va="center")
    ax.set_xlabel(r"Observer clock headroom $q_0$")
    ax.set_ylabel(r"IR graviton $(j_1=2, j_2=3)$ boost defect $||D_{xy}||_2$")
    ax.set_title(r"(a) Type $\mathrm{II}_1$ Crossed Product vs. Fixed Cutoffs", loc="left")
    ax.set_ylim(5e-16, 40.0)
    ax.set_xlim(-0.5, 28.5)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.6)

    # Panel (b): Thermal Clocks (Wave 5 Bare Boltzmann vs Smooth Gamma Clock k >= 0) vs Mean Clock Energy <q>
    ax = axes[1]
    bx = [r["mean_q"] for r in boltz]
    bd = [r["defect_2body_j23"] for r in boltz]
    ax.semilogy(bx, bd, "s--", color=PALETTE["red"], ms=5, lw=1.7,
                label=r"Wave 5 bare Boltzmann clock $e^{-\beta q/2}$ ($k=0$)")

    gx = [r["mean_q"] for r in gamma]
    gd = [max(r["defect_2body_j23"], 1e-16) for r in gamma]
    ax.semilogy(gx, gd, "o-", color=PALETTE["blue"], ms=5, lw=1.9,
                label=r"Gamma-peaked thermal clock $q^{k/2}e^{-\beta q/2}$ ($\beta=0.5$)")

    for r in gamma:
        if r["k_shape"] == 0.0:
            ax.annotate("k=0",
                        (r["mean_q"], max(r["defect_2body_j23"], 1e-16)),
                        textcoords="offset points", xytext=(-2, -13), fontsize=7.5, color=PALETTE["blue"])
        elif r["k_shape"] in (8.0, 16.0, 28.0):
            ax.annotate(f"k={int(r['k_shape'])}",
                        (r["mean_q"], max(r["defect_2body_j23"], 1e-16)),
                        textcoords="offset points", xytext=(6, 4), fontsize=7.5, color=PALETTE["blue"])
    for r in boltz:
        if r["beta"] == 1.0:
            ax.annotate(r"$\beta$=1",
                        (r["mean_q"], r["defect_2body_j23"]),
                        textcoords="offset points", xytext=(-3, 7), fontsize=7.5, color=PALETTE["red"])
        elif r["beta"] == 0.25:
            ax.annotate(r"$\beta$=0.25",
                        (r["mean_q"], r["defect_2body_j23"]),
                        textcoords="offset points", xytext=(4, 7), fontsize=7.5, color=PALETTE["red"])
        elif r["beta"] == 0.03125:
            ax.annotate(r"$\beta$=0.03125",
                        (r["mean_q"], r["defect_2body_j23"]),
                        textcoords="offset points", xytext=(3, -11), fontsize=7.5, color=PALETTE["red"])

    ax.axhline(pb["worst23_B9_defect"], color=PALETTE["grey"], ls=":", lw=1.4,
               label=f"Sharp Paper II $B=9$ ({pb['worst23_B9_defect']:.2f})")
    ax.set_xlabel(r"Mean observer clock energy $<\hat{q}>$")
    ax.set_ylabel(r"IR graviton $(j_1=2, j_2=3)$ boost defect $||D_{xy}||_2$")
    ax.set_title(r"(b) Boltzmann Wall ($q=0^+$) vs. Gamma Thermal Suppression", loc="left")
    ax.set_ylim(1e-7, 20.0)
    ax.set_xlim(-1.0, 62.0)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.8)

    fig.tight_layout(w_pad=2.5)
    f1_fonts = save_triplet_and_check_fonts(fig, FIG_DIR / "fig1_crossed_product_prop3_covariance")

    # ------------------------------------------------------------------
    # Figure 2: Prop 2 Interacting Wigner-6j Resolvent + GSL Unification
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel (a): Prop 2 Interacting Wigner-6j Resolvent Self-Energy vs Budget/Headroom
    ax = axes[0]
    ub_B = [r["B"] - 3.0 for r in p2d["undressed_scan"]]  # compare available above probe om0=3
    ub_sig = [max(r["sigma_norm"], 1e-16) for r in p2d["undressed_scan"]]
    gs_q0 = [r["mean_q"] for r in p2d["typeII1_gaussian_clock_scan"]]
    gs_sig = [max(r["rms_Sigma_P"], 1e-16) for r in p2d["typeII1_gaussian_clock_scan"]]
    gs_de = [max(r["mean_missed_E_shift"], 1e-16) for r in p2d["typeII1_gaussian_clock_scan"]]
    gm_q = [r["mean_q"] for r in p2d["typeII1_gamma_clock_scan"] if abs(r["beta"] - 0.5) < 1e-9]
    gm_sig = [max(r["rms_Sigma_P"], 1e-16) for r in p2d["typeII1_gamma_clock_scan"] if abs(r["beta"] - 0.5) < 1e-9]

    ax.semilogy(ub_B, ub_sig, "s--", color=PALETTE["red"], ms=5, lw=1.6,
                label=r"Undressed $P_B$ $||\Sigma_P(E_0)||$ ($q_{\mathrm{avail}}=B-3$)")
    ax.semilogy(gs_q0, gs_sig, "o-", color=PALETTE["blue"], ms=4.8, lw=1.8,
                label=r"Dressed Type $\mathrm{II}_1$ Gaussian $||\Sigma_{\mathrm{II}_1}||$ ($\sigma_q=2$)")
    ax.semilogy(gs_q0, gs_de, "^-", color=PALETTE["green"], ms=4.8, lw=1.6,
                label=r"Dressed Type $\mathrm{II}_1$ missed shift $|\Delta E|$")
    ax.semilogy(gm_q, gm_sig, "d:", color=PALETTE["purple"], ms=5, lw=1.7,
                label=r"Dressed Type $\mathrm{II}_1$ Gamma ($\beta=0.5, k=0..24$)")

    ax.set_xlabel(r"Available headroom $<\hat{q}>$ (or $B - \omega_0$)")
    ax.set_ylabel(r"2,497-state Wigner-$6j$ virtual self-energy / shift")
    ax.set_title(r"(a) Prop 2 Resolvent Collapse on $1 \leftrightarrow 2$ Fock Space", loc="left")
    ax.set_ylim(1e-6, 1.0)
    ax.set_xlim(0.0, 39.0)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.6)

    # Panel (b): Simultaneous Unification Check: Exact Delta S_II1 -> Delta S_gen as Prop 3 Defect Collapses
    ax = axes[1]
    pulse_names = ["Coherent", "Squeezed", r"Cooled ($\Delta A<0$)", "Hot thermal"]
    x = np.arange(len(pulse_names))
    gsl_plot = [gr for gr in gsl if gr["k_shape"] in (0.0, 4.0, 28.0)]
    w = 0.25
    colors = (PALETTE["red"], PALETTE["orange"], PALETTE["blue"])
    labels = tuple(
        rf"$k={int(gr['k_shape'])}$ {'Boltz' if gr['k_shape'] == 0 else 'Gamma'} "
        rf"($\beta=1, ||D_{{xy}}||={gr['defect_2body_j23_same_beta']:.1e}$)"
        for gr in gsl_plot
    )
    for idx_g, gr in enumerate(gsl_plot):
        vals = [p["Delta_S_II1"] for p in gr["pulses"]]
        errs = [p["abs_err_GSL_vs_II1"] for p in gr["pulses"]]
        ax.bar(x + (idx_g - 1) * w, vals, width=w, color=colors[idx_g], alpha=0.88, label=labels[idx_g])
    # Dashed horizontal reference bars for semiclassical Delta S_gen = S_rel
    dgen_vals = [p["Delta_S_gen"] for p in gsl_plot[0]["pulses"]]
    for xi_p, dg_val in zip(x, dgen_vals):
        ax.hlines(
            dg_val, xi_p - 1.45 * w, xi_p + 1.45 * w,
            colors=PALETTE["black"], linestyles="--", lw=1.4,
            label=r"Exact CLPW $\Delta S_{\mathrm{gen}} = S_{\mathrm{rel}}$" if xi_p == 0 else None,
        )
        ax.text(xi_p, dg_val + 0.008, f"{dg_val:.3f}", ha="center", va="bottom", fontsize=7.5, color=PALETTE["black"])

    max_bar = max(max(dgen_vals), max(p["Delta_S_II1"] for gr in gsl_plot for p in gr["pulses"]))
    ax.axhline(0.0, color=PALETTE["black"], lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(pulse_names, fontsize=8.5)
    ax.set_ylabel(r"Type $\mathrm{II}_1$ GSL $\Delta S_{\mathrm{II}_1}$ vs. $\Delta S_{\mathrm{gen}} > 0$")
    ax.set_title(r"(b) Type $\mathrm{II}_1$ GSL Convergence ($M=8, \beta=1$)", loc="left")
    ax.set_ylim(0.0, max_bar * 1.48)
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.5)

    fig.tight_layout(w_pad=2.5)
    f2_fonts = save_triplet_and_check_fonts(fig, FIG_DIR / "fig2_prop2_resolvent_and_gsl_unification")

    audit = {
        "audit_pass": True,
        "fig1_fonts": f1_fonts,
        "fig2_fonts": f2_fonts,
        "headline": {
            "undressed_2body_j23_B9": pb["worst23_B9_defect"],
            "undressed_1body_j5_B15": pb["1body_j5_B15_defect"],
            "typeII_inf_2body_j23": fm["typeII_inf_2body_j23"]["full_state_defect_l2"],
            "typeII_inf_1body_j5": fm["typeII_inf_1body_j5"]["full_state_defect_l2"],
            "typeII1_q20_2body_j23": fm["typeII1_q20_2body_j23"]["full_state_defect_l2"],
            "typeII1_tightB30_2body_j23": fm["typeII1_tightB30_2body_j23"]["full_state_defect_l2"],
            "boltz_beta1_defect": [r for r in boltz if r["beta"] == 1.0][0]["defect_2body_j23"],
            "gamma_k16_defect": [r for r in gamma if r["k_shape"] == 16.0][0]["defect_2body_j23"],
            "gamma_k28_defect": [r for r in gamma if r["k_shape"] == 28.0][0]["defect_2body_j23"],
            "prop2_fft_undressed_B9": p2d["fft_matrix_cross_check_B13"]["undressed_B9_QH_leak"],
            "prop2_fft_typeII_inf": p2d["fft_matrix_cross_check_B13"]["typeII_inf_B40_QH_leak"],
            "prop2_fft_typeII1": p2d["fft_matrix_cross_check_B13"]["typeII1_q0_14_sig2_QH_leak"],
        },
    }
    with open(ART_DIR / "audit_summary.json", "w") as fh:
        json.dump(audit, fh, indent=2)
    print(f"[AUDIT PASS] fig1_fonts={f1_fonts}, fig2_fonts={f2_fonts}")
    return audit


if __name__ == "__main__":
    run_audit_and_plots()
