#!/usr/bin/env python3
"""Generate publication Arial-only PDF/SVG figures for Paper II v0.6.0 (Sprint 2 Front 4).

Reads curated JSON results from `paper2/verification/sprint2_20261130/observer_dressed_prop3/`
and writes Figures 11 and 12 into `paper2/figs/` with embedded Arial TrueType fonts only.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
from pathlib import Path
from typing import List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
PAPER2_ROOT = HERE.parent
RESULTS_JSON = (
    PAPER2_ROOT
    / "verification"
    / "sprint2_20261130"
    / "observer_dressed_prop3"
    / "results_observer_dressed_prop3.json"
)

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
        "legend.fontsize": 7.6,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#CCCCCC",
        "figure.dpi": 300,
    })


def save_fig_outputs(
    fig: plt.Figure,
    stem: Path,
    preview_dir: Path | None = None,
) -> List[str]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_dir / f"{stem.name}.png", dpi=300, bbox_inches="tight")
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


def build_figures(preview_dir: Path | None = None) -> None:
    setup_arial_style()
    with open(RESULTS_JSON, encoding="utf-8") as fh:
        res = json.load(fh)

    pb = res["paper2_baseline"]
    g15 = res["gauss_headroom_scans"]["sigma_1.5"]
    g25 = res["gauss_headroom_scans"]["sigma_2.5"]
    g40 = res["gauss_headroom_scans"]["sigma_4.0"]
    boltz = res["boltzmann_wall_scan"]
    gamma = res["gamma_thermal_clock_scan"]
    t2_ff = res["target2_fixed_frame_comparison"]
    p2d = res["prop2_dressed_resolvent"]
    gsl = res["typeII1_gsl_preservation"]["gamma_clock_gsl_rows"]

    # ------------------------------------------------------------------
    # Figure 11: Prop 3 Lorentz Boost Defect Collapse
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax = axes[0]
    for lbl, rows, col, mk in (
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 1.5$)", g15, PALETTE["blue"], "o"),
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 2.5$)", g25, PALETTE["green"], "s"),
        (r"Dressed Type $\mathrm{II}_1$ ($\sigma_q = 4.0$)", g40, PALETTE["cyan"], "^"),
    ):
        qs = [r["q0"] for r in rows]
        ds = [max(r["defect_2body_j23"], 1e-16) for r in rows]
        ax.semilogy(qs, ds, marker=mk, ms=4.5, lw=1.8, color=col, label=lbl)

    qs15 = [r["q0"] for r in g15]
    bound15 = [
        max(pb["worst23_B9_defect"] * math.sqrt(max(r["floor_tail_prob_2body"], 1e-32)), 1e-16)
        for r in g15
    ]
    ax.semilogy(
        qs15,
        bound15,
        "--",
        lw=1.3,
        color=PALETTE["black"],
        alpha=0.8,
        label=r"Floor tail bound $D_{\mathrm{B9}}\,||P_{q<\Delta\omega}f||$",
    )
    ax.axhline(
        pb["worst23_B9_defect"],
        color=PALETTE["red"],
        ls=":",
        lw=1.6,
        label=f"Undressed Paper II cutoff $B=9$ ({pb['worst23_B9_defect']:.2f})",
    )
    ax.axhline(
        t2_ff[0]["fixed_frame_smooth_defect_j23"],
        color=PALETTE["orange"],
        ls="-.",
        lw=1.5,
        label=f"Fixed-frame smooth $B=9$ ({t2_ff[0]['fixed_frame_smooth_defect_j23']:.2f})",
    )
    ax.axhspan(1e-16, 1e-12, color="#E8F5E9", alpha=0.6)
    ax.text(
        24.8,
        4.0e-14,
        r"Type $\mathrm{II}_\infty$ exact closure" + "\n" + r"($<10^{-13}$, no $q \geq 0$ wall)",
        fontsize=7.8,
        color="#1B5E20",
        ha="center",
        va="center",
    )
    ax.set_xlabel(r"Observer clock headroom $q_0$")
    ax.set_ylabel(r"IR graviton $(j_1=2, j_2=3)$ boost defect $||D_{xy}||_2$")
    ax.set_title(r"(a) Type $\mathrm{II}_1$ Crossed Product vs. Fixed Cutoffs", loc="left")
    ax.set_ylim(5e-16, 40.0)
    ax.set_xlim(-0.5, 28.5)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.5)

    ax = axes[1]
    bx = [r["mean_q"] for r in boltz]
    bd = [r["defect_2body_j23"] for r in boltz]
    ax.semilogy(
        bx,
        bd,
        "s--",
        color=PALETTE["red"],
        ms=5,
        lw=1.7,
        label=r"Wave 5 bare Boltzmann clock $e^{-\beta q/2}$ ($k=0$)",
    )
    gx = [r["mean_q"] for r in gamma]
    gd = [max(r["defect_2body_j23"], 1e-16) for r in gamma]
    ax.semilogy(
        gx,
        gd,
        "o-",
        color=PALETTE["blue"],
        ms=5,
        lw=1.9,
        label=r"Gamma-peaked thermal clock $q^{k/2}e^{-\beta q/2}$ ($\beta=0.5$)",
    )
    for r in gamma:
        if r["k_shape"] == 0.0:
            ax.annotate(
                "k=0",
                (r["mean_q"], max(r["defect_2body_j23"], 1e-16)),
                textcoords="offset points",
                xytext=(-2, -13),
                fontsize=7.5,
                color=PALETTE["blue"],
            )
        elif r["k_shape"] in (8.0, 16.0, 28.0):
            ax.annotate(
                f"k={int(r['k_shape'])}",
                (r["mean_q"], max(r["defect_2body_j23"], 1e-16)),
                textcoords="offset points",
                xytext=(6, 4),
                fontsize=7.5,
                color=PALETTE["blue"],
            )
    for r in boltz:
        if r["beta"] == 1.0:
            ax.annotate(
                r"$\beta$=1",
                (r["mean_q"], r["defect_2body_j23"]),
                textcoords="offset points",
                xytext=(-3, 7),
                fontsize=7.5,
                color=PALETTE["red"],
            )
        elif r["beta"] == 0.25:
            ax.annotate(
                r"$\beta$=0.25",
                (r["mean_q"], r["defect_2body_j23"]),
                textcoords="offset points",
                xytext=(4, 7),
                fontsize=7.5,
                color=PALETTE["red"],
            )
        elif r["beta"] == 0.03125:
            ax.annotate(
                r"$\beta$=0.03125",
                (r["mean_q"], r["defect_2body_j23"]),
                textcoords="offset points",
                xytext=(3, -11),
                fontsize=7.5,
                color=PALETTE["red"],
            )
    ax.axhline(
        pb["worst23_B9_defect"],
        color=PALETTE["grey"],
        ls=":",
        lw=1.4,
        label=f"Sharp Paper II $B=9$ ({pb['worst23_B9_defect']:.2f})",
    )
    ax.set_xlabel(r"Mean observer clock energy $<\hat{q}>$")
    ax.set_ylabel(r"IR graviton $(j_1=2, j_2=3)$ boost defect $||D_{xy}||_2$")
    ax.set_title(r"(b) Boltzmann Wall ($q=0^+$) vs. Gamma Thermal Suppression", loc="left")
    ax.set_ylim(1e-7, 20.0)
    ax.set_xlim(-1.0, 62.0)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.6)

    fig.tight_layout(w_pad=2.5)
    f11_fonts = save_fig_outputs(fig, HERE / "fig11_crossed_product_prop3_covariance", preview_dir)

    # ------------------------------------------------------------------
    # Figure 12: Prop 2 Resolvent Collapse & Simultaneous Type II_1 GSL
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax = axes[0]
    ub_B = [r["B"] - 3.0 for r in p2d["undressed_scan"]]
    ub_sig = [max(r["sigma_norm"], 1e-16) for r in p2d["undressed_scan"]]
    gs_q0 = [r["mean_q"] for r in p2d["typeII1_gaussian_clock_scan"]]
    gs_sig = [max(r["rms_Sigma_P"], 1e-16) for r in p2d["typeII1_gaussian_clock_scan"]]
    gs_de = [max(abs(r["mean_missed_E_shift"]), 1e-16) for r in p2d["typeII1_gaussian_clock_scan"]]
    gm_q = [r["mean_q"] for r in p2d["typeII1_gamma_clock_scan"] if abs(r["beta"] - 0.5) < 1e-9]
    gm_sig = [
        max(r["rms_Sigma_P"], 1e-16)
        for r in p2d["typeII1_gamma_clock_scan"]
        if abs(r["beta"] - 0.5) < 1e-9
    ]

    ax.semilogy(
        ub_B,
        ub_sig,
        "s--",
        color=PALETTE["red"],
        ms=5,
        lw=1.6,
        label=r"Undressed $P_B$ $||\Sigma_P(E_0)||$ ($q_{\mathrm{avail}}=B-3$)",
    )
    ax.semilogy(
        gs_q0,
        gs_sig,
        "o-",
        color=PALETTE["blue"],
        ms=4.8,
        lw=1.8,
        label=r"Dressed Type $\mathrm{II}_1$ Gaussian $||\Sigma_{\mathrm{II}_1}||$ ($\sigma_q=2$)",
    )
    ax.semilogy(
        gs_q0,
        gs_de,
        "^-",
        color=PALETTE["green"],
        ms=4.8,
        lw=1.6,
        label=r"Dressed Type $\mathrm{II}_1$ missed shift $|\Delta E|$",
    )
    ax.semilogy(
        gm_q,
        gm_sig,
        "d:",
        color=PALETTE["purple"],
        ms=5,
        lw=1.7,
        label=r"Dressed Type $\mathrm{II}_1$ Gamma ($\beta=0.5, k=0..24$)",
    )
    ax.set_xlabel(r"Available headroom $<\hat{q}>$ (or $B - \omega_0$)")
    ax.set_ylabel(r"2,497-state Wigner-$6j$ virtual self-energy / shift")
    ax.set_title(r"(a) Prop 2 Resolvent Collapse on $1 \leftrightarrow 2$ Fock Space", loc="left")
    ax.set_ylim(1e-6, 1.0)
    ax.set_xlim(0.0, 39.0)
    ax.grid(True, which="major", ls=":", alpha=0.35)
    ax.legend(loc="lower left", fontsize=7.5)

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
        ax.bar(x + (idx_g - 1) * w, vals, width=w, color=colors[idx_g], alpha=0.88, label=labels[idx_g])

    dgen_vals = [p["Delta_S_gen"] for p in gsl_plot[0]["pulses"]]
    for xi_p, dg_val in zip(x, dgen_vals):
        ax.hlines(
            dg_val,
            xi_p - 1.45 * w,
            xi_p + 1.45 * w,
            colors=PALETTE["black"],
            linestyles="--",
            lw=1.4,
            label=r"Exact CLPW $\Delta S_{\mathrm{gen}} = S_{\mathrm{rel}}$" if xi_p == 0 else None,
        )
        ax.text(
            xi_p,
            dg_val + 0.008,
            f"{dg_val:.3f}",
            ha="center",
            va="bottom",
            fontsize=7.5,
            color=PALETTE["black"],
        )

    max_bar = max(max(dgen_vals), max(p["Delta_S_II1"] for gr in gsl_plot for p in gr["pulses"]))
    ax.axhline(0.0, color=PALETTE["black"], lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(pulse_names, fontsize=8.5)
    ax.set_ylabel(r"Type $\mathrm{II}_1$ GSL $\Delta S_{\mathrm{II}_1}$ vs. $\Delta S_{\mathrm{gen}} > 0$")
    ax.set_title(r"(b) Type $\mathrm{II}_1$ GSL Convergence ($M=8, \beta=1$)", loc="left")
    ax.set_ylim(0.0, max_bar * 1.48)
    ax.grid(True, axis="y", ls=":", alpha=0.35)
    ax.legend(loc="upper right", fontsize=7.4)

    fig.tight_layout(w_pad=2.5)
    f12_fonts = save_fig_outputs(fig, HERE / "fig12_prop2_resolvent_and_gsl_unification", preview_dir)
    print(f"[SPRINT2_FIGS_OK] fig11_fonts={f11_fonts}, fig12_fonts={f12_fonts}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--preview-dir", type=Path, default=None)
    args = parser.parse_args()
    build_figures(preview_dir=args.preview_dir)


if __name__ == "__main__":
    main()
