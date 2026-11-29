#!/usr/bin/env python3
"""Render Paper I Figure 8 (`figs/fig8_nonpert_4pt_and_fuzzy_hmc.{pdf,svg,png}`)
from verified Wave 4 Track W4-4 H100/H200 nonperturbative 4-point HMC results
(`results_nonpert_4pt_hmc_gpu.json`).

Follows Paper I's exact 178 mm vector figure style without modifying any
archived numerical artifact or launching GPU jobs.
"""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent  # paper1/
FIGS_DIR = ROOT / "figs"

BLUE = "#0072B2"
RUST = "#B44F00"
TEAL = "#007D67"
PURPLE = "#8064A2"
INK = "#20262B"
GRAY = "#65717A"
LIGHT = "#EAF2F5"
GRID = "#D6DEE3"
WIDTH = 178.0 / 25.4


def apply_paper1_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.5,
        "legend.fontsize": 7.2,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "mathtext.fontset": "stixsans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "axes.grid": False,
        "lines.linewidth": 1.4,
        "lines.markersize": 4.2,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "savefig.transparent": False,
    })


def label_panel(ax: plt.Axes, letter: str, title: str) -> None:
    ax.set_title(title, loc="left", pad=9, fontweight="medium", fontsize=9.2)
    ax.text(
        -0.17,
        1.045,
        letter,
        transform=ax.transAxes,
        weight="bold",
        fontsize=11.0,
        ha="right",
        va="bottom",
        clip_on=False,
    )


def save_figure(fig: plt.Figure, stem: str) -> list[Path]:
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bounds = fig.bbox
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        b = t.get_window_extent(renderer)
        if b.x0 < -3 or b.y0 < -3 or b.x1 > bounds.x1 + 3 or b.y1 > bounds.y1 + 3:
            warnings.warn(f"{stem}: text near/outside canvas: {t.get_text()!r}")
    written: list[Path] = []
    for ext in ("pdf", "svg", "png"):
        out_path = FIGS_DIR / f"{stem}.{ext}"
        fig.savefig(out_path, dpi=300, facecolor="white", bbox_inches=None)
        if ext == "svg":
            out_path.write_text(
                "\n".join(line.rstrip() for line in out_path.read_text().splitlines()) + "\n"
            )
        written.append(out_path)
    plt.close(fig)
    return written


def build_fig8() -> list[Path]:
    data = json.loads((HERE / "results_nonpert_4pt_hmc_gpu.json").read_text(encoding="utf-8"))
    t1_fits = data["task1_kappa_extrapolation_and_1loop"]
    ensembles = data["task1_4pt_ensembles"]
    t2 = data["task2_w0_phase_diagram"]
    t4_runs = data["task4_fuzzy_s2n_runs"]
    t4_sum = data["task4_fuzzy_s2n_scaling_summary"]

    apply_paper1_style()
    fig = plt.figure(figsize=(WIDTH, 6.90))
    positions = [
        [0.105, 0.64, 0.35, 0.235],
        [0.605, 0.64, 0.35, 0.235],
        [0.105, 0.175, 0.35, 0.235],
        [0.605, 0.175, 0.35, 0.235],
    ]
    axes = [fig.add_axes(p) for p in positions]

    # Panel A: Full-lattice connected 4-pt W_tree & O_V3ex kappa^2 -> 0 extrapolation across L=6,8,10
    ax = axes[0]
    k2_pts = np.array([0.04**2, 0.06**2, 0.08**2, 0.12**2], dtype=float)
    k2_grid = np.linspace(0.0, 0.0152, 120)
    styles = [
        ("6", BLUE, "o", r"$L=6$"),
        ("8", TEAL, "s", r"$L=8$"),
        ("10", PURPLE, "^", r"$L=10$"),
    ]
    for L_s, col, mrk, lbl in styles:
        fl = t1_fits[L_s]["full_lattice_channel_fits"]
        wt = fl["W_tree"]
        ov = fl["O_V3ex"]
        y_wt = np.array(wt["hmc_gamma4_conn_over_k2"], dtype=float)
        se_wt = np.array(wt["hmc_gamma4_conn_over_k2_se"], dtype=float)
        y_ov = np.array(ov["hmc_gamma4_conn_over_k2"], dtype=float)
        se_ov = np.array(ov["hmc_gamma4_conn_over_k2_se"], dtype=float)
        ax.errorbar(k2_pts, y_wt, yerr=se_wt, fmt=mrk, color=col, ms=3.8, capsize=2.0, label=fr"{lbl} $W_{{\mathrm{{tree}}}}$ ($z={wt['z_O_k4_nonzero']:.1f}\sigma$)")
        ax.plot(k2_grid, wt["kappa_to_0_intercept_fit"] + wt["O_k4_slope_fit"] * k2_grid, color=col, lw=1.1, ls="-")
        ax.errorbar(k2_pts, y_ov, yerr=se_ov, fmt=mrk, color=col, mfc="white", ms=3.8, capsize=2.0)
        ax.plot(k2_grid, ov["kappa_to_0_intercept_fit"] + ov["O_k4_slope_fit"] * k2_grid, color=col, lw=0.95, ls="--", label=fr"{lbl} $\mathcal{{O}}_{{V3}}$ ($z={ov['z_O_k4_nonzero']:.1f}\sigma$)")
    ax.axhline(0.0, color=GRAY, lw=0.7, ls=":")
    ax.set_xlim(-0.0008, 0.0156)
    ax.set_xticks([0.0, 0.005, 0.010, 0.015])
    ax.set_xticklabels(["0.000", "0.005", "0.010", "0.015"])
    ax.set_ylim(-590.0, 560.0)
    ax.set_xlabel(r"Squared gravitational coupling $\kappa^2$")
    ax.set_ylabel(r"Connected $\Gamma^{(4)}_{\mathrm{HMC}}/\kappa^2$")
    ax.text(
        0.97,
        0.04,
        "Tampers: no-$V_3$ $5.3$–$24.3\\sigma$\n"
        "no-Wick $466$–$830\\sigma$; $V_4^{\\mathrm{lich}}\\,5.2\\sigma$",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.5,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 2.4},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.26), ncol=2, columnspacing=0.45, handletextpad=0.35, fontsize=6.6)
    label_panel(ax, "A", r"Connected 4-pt $\kappa^2\!\to\!0$ & $O(\kappa^4)$")

    # Panel B: w0 -> 0+ confining phase diagram & runaway boundary
    ax = axes[1]
    k_cfgs = [
        ("0.05", BLUE, "o", r"$\kappa=0.05$"),
        ("0.08", TEAL, "s", r"$\kappa=0.08$"),
        ("0.12", PURPLE, "^", r"$\kappa=0.12$"),
        ("0.18", RUST, "D", r"$\kappa=0.18$"),
    ]
    for k_s, col, mrk, lbl in k_cfgs:
        rows = sorted(t2[k_s]["w0_rows"], key=lambda r: r["w0"])
        w0_a = np.array([r["w0"] for r in rows], dtype=float)
        exact_k = float(t2[k_s]["exact_oneloop_dG0_over_k2"])
        ratio_a = np.array([r["dG0_over_k2"] / exact_k for r in rows], dtype=float)
        ratio_se = np.array([r["dG0_over_k2_se"] / abs(exact_k) for r in rows], dtype=float)
        ax.errorbar(w0_a, ratio_a, yerr=ratio_se, fmt=mrk + "-", color=col, ms=3.8, capsize=2.0, lw=1.1, label=lbl)
    ax.axhline(1.0, color=GRAY, ls="--", lw=0.9, label=r"Exact 1-loop plateau ($=1$)")
    ax.axvspan(0.05, 1.0, color=LIGHT, alpha=0.75, zorder=-1)
    ax.set_xscale("log")
    ax.set_xticks([1e-3, 1e-2, 1e-1, 1.0])
    ax.minorticks_off()
    ax.set_xlim(7e-4, 1.05)
    ax.set_ylim(-0.16, 1.26)
    ax.set_xlabel(r"Confining threshold $w_0$ ($\log$ scale)")
    ax.set_ylabel(r"$(\Delta G_0/\kappa^2)\, /\, (\Delta G_0/\kappa^2)_{\mathrm{1-loop}}$")
    ax.text(
        0.97,
        0.04,
        r"$w_0 \geq 0.001$: $\min(S/S_{\mathrm{quad}})\geq 0.979$, $0\%$ runaway" "\n"
        r"$w_0=0$ $Q^3$: $100\%$ collapse ($S_{\min}=-2627..-1810$)",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.2,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 2.4},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.26), ncol=2, columnspacing=0.6, handletextpad=0.35)
    label_panel(ax, "B", r"$w_0 \to 0^+$ plateau vs. $w_0=0$ collapse")

    # Panel C: Multi-channel 1g + 2g composite OS reflection positivity vs Stelle tamper
    ax = axes[2]
    L10_ens = [e for e in ensembles if e["config"]["L"] == 10]
    k_vals = np.array([e["config"]["kappa"] for e in L10_ens], dtype=float)
    chs = [
        ("one_graviton_shell1", BLUE, "o", r"1g TT shell-1 $H_{\mathrm{site}}$"),
        ("two_graviton_scalar_conn", TEAL, "s", r"2g scalar $\mathrm{Tr}(Q^2)$ $H_{\mathrm{site}}$"),
        ("two_graviton_spin2_tensor", PURPLE, "^", r"2g spin-2 tensor $H_{\mathrm{site}}$"),
    ]
    for ch_k, col, mrk, lbl in chs:
        z_arr = np.array([e["os_reflection_positivity"][ch_k]["matrices"]["H_site"]["z_below_zero"] for e in L10_ens], dtype=float)
        ax.plot(k_vals, z_arr, color=col, marker=mrk, ms=4.2, lw=1.25, label=lbl)
    st_1g = [e["os_reflection_positivity"]["one_graviton_shell1"]["stelle_tamper"]["z_below_zero"] for e in L10_ens]
    st_2g = [e["os_reflection_positivity"]["two_graviton_scalar_conn"]["stelle_tamper"]["z_below_zero"] for e in L10_ens]
    ax.axhline(3.0, color=RUST, ls="--", lw=1.0, label=r"$3\sigma$ PSD bound ($119/120$)")
    ax.set_xlim(-0.005, 0.128)
    ax.set_ylim(-0.15, 3.65)
    ax.set_xlabel(r"Coupling $\kappa$ ($L=10$ shown; $90/90$ 2g PSD)")
    ax.set_ylabel(r"Hankel defect $\max(0,-\lambda_{\min})/\sigma$")
    ax.text(
        0.04,
        0.72,
        f"Stelle ghost tamper rejected:\n"
        f"1g: ${min(st_1g):.0f}$–${max(st_1g):.0f}\\sigma$; 2g sc.: ${min(st_2g):.0f}$–${max(st_2g):.0f}\\sigma$",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=6.5,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 2.4},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.26), ncol=2, columnspacing=0.5, handletextpad=0.35)
    label_panel(ax, "C", r"Multi-channel 1g+2g OS Hankel PSD")

    # Panel D: Dynamical fuzzy-S^2_N FAHMC scaling O(1/N^2) vs unsymmetrized O(1/N)
    ax = axes[3]
    N_sym = np.array(t4_sum["N_values_sym"], dtype=float)
    div_sym = np.array(t4_sum["sym_div_rms_by_N"], dtype=float)
    N_tmp = np.array(t4_sum["N_values_tamper"], dtype=float)
    div_tmp = np.array(t4_sum["tamper_div_rms_by_N"], dtype=float)
    g0_err = np.array(t4_sum["sym_G0_rel_err_by_tail_N"], dtype=float)
    v4_err = np.array(t4_sum["sym_V4_lich_rel_err_by_tail_N"], dtype=float)
    sym_runs = {r["N_label"]: r for r in t4_runs if r["parity_sym"]}
    w_cont = float(sym_runs["continuum"]["W_tree_fuzzy_mean"])
    w_err = np.array([abs(sym_runs[str(int(n))]["W_tree_fuzzy_mean"] - w_cont) / abs(w_cont) for n in N_sym], dtype=float)

    ax.loglog(N_tmp, div_tmp, color=RUST, marker="s", ls="--", label=fr"Unsym $\mathrm{{div}}_{{\mathrm{{rms}}}}$ ($N^{{-{t4_sum['tamper_div_rms_exponent']:.2f}}}$)")
    ax.loglog(N_sym, div_sym, color=BLUE, marker="o", label=fr"Sym $\mathrm{{div}}_{{\mathrm{{rms}}}}$ ($N^{{-{t4_sum['sym_div_rms_exponent']:.2f}}}$)")
    ax.loglog(N_sym, w_err, color=PURPLE, marker="^", label=r"Sym $W_{\mathrm{tree}}$ rel err")
    ax.loglog(N_sym[1:], v4_err, color=TEAL, marker="D", label=r"Sym $V_{4,\mathrm{lich}}^{\mathrm{red}}$ err")
    ax.loglog(N_sym[1:], g0_err, color=INK, marker="v", ls=":", label=r"Sym $G_0$ rel err ($0.031\%$)")
    ax.set_xticks([8, 12, 16, 24, 32])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.minorticks_off()
    ax.set_xlabel(r"Fuzzy-sphere rank $N$ ($N_t=8, \kappa=0.08$)")
    ax.set_ylabel(r"Rel. error / div. residual", labelpad=3)
    ax.text(
        0.97,
        0.72,
        r"$N=32$: $135.5\times$ div drop," "\n"
        r"$100\%$ OS PSD ($76\sigma$ Stelle)",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.5,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 2.4},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(-0.03, -0.26), ncol=2, columnspacing=0.45, handletextpad=0.35, fontsize=6.5)
    label_panel(ax, "D", r"$S_{\mathrm{redTT\_fuzzyN}}$ $O(N^{-2})$ FAHMC")

    fig.text(
        0.5,
        0.972,
        "NONPERTURBATIVE 4-POINT HMC: 1-LOOP RUNNING, w0 BOUNDARY & FUZZY-S2 SCALING",
        ha="center",
        va="top",
        fontsize=7.3,
        color=GRAY,
        weight="bold",
    )
    return save_figure(fig, "fig8_nonpert_4pt_and_fuzzy_hmc")


if __name__ == "__main__":
    paths = build_fig8()
    for p in paths:
        print(f"Wrote {p}")
