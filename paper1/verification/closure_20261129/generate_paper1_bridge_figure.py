#!/usr/bin/env python3
"""Render Paper I Figure 7 (`figs/fig7_hmc_oneloop_bridge.{pdf,svg,png}`)
from verified Wave-2 Modal H100 HMC + 1-loop observable-map results
(`results_hmc_map.json`).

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
        "legend.fontsize": 7.4,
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


def build_fig7() -> list[Path]:
    data = json.loads((HERE / "results_hmc_map.json").read_text())
    cmp = data["oneloop_vs_hmc_comparison"]
    sweep = [r for r in cmp["coupling_sweep"] if r["kappa"] > 0.0]
    extrap = cmp["kappa_to_zero_extrapolation"]["all_mode_dt0"]
    w0_ind = cmp["w0_regulator_independence"]
    fuzzy = data["fuzzy_s2n_compatibility_audit"]
    run_005 = next(r for r in data["gpu_hmc_ensembles"] if r["label"] == "kappa_0.05_w0_0.50")
    run_000 = next(r for r in data["gpu_hmc_ensembles"] if r["label"] == "kappa_0.00_w0_0.50")
    run_010 = next(r for r in data["gpu_hmc_ensembles"] if r["label"] == "kappa_0.10_w0_0.50")

    apply_paper1_style()
    fig = plt.figure(figsize=(WIDTH, 6.75))
    positions = [
        [0.105, 0.64, 0.355, 0.24],
        [0.605, 0.64, 0.355, 0.24],
        [0.105, 0.17, 0.355, 0.24],
        [0.605, 0.17, 0.355, 0.24],
    ]
    axes = [fig.add_axes(p) for p in positions]

    # Panel A: Nonperturbative GPU HMC vs exact 1-loop self-energy & kappa -> 0 fit
    ax = axes[0]
    k2_pts = np.array([r["kappa"] ** 2 for r in sweep], dtype=float)
    y_hmc = np.array([r["all_mode_dG0_over_k2_hmc"] for r in sweep], dtype=float)
    y_se = np.array([r["all_mode_dG0_over_k2_se"] for r in sweep], dtype=float)
    y_dyson = np.array([r["all_mode_dG0_over_k2_dyson"] for r in sweep], dtype=float)
    exact_1loop = float(extrap["exact_1loop_theory"])
    fit_int = float(extrap["intercept_1loop_fit"])
    fit_se = float(extrap["intercept_1loop_se"])
    fit_slope = float(extrap["slope_O_k4_fit"])

    k2_grid = np.linspace(0.0, 0.0108, 120)
    ax.plot(k2_grid, fit_int + fit_slope * k2_grid, color=BLUE, ls="-", label=r"HMC $\kappa^2\!\to\!0$ linear fit")
    ax.plot(k2_pts, y_dyson, color=TEAL, ls="--", marker="^", ms=4.0, label="1PI Dyson resummation")
    ax.axhline(exact_1loop, color=RUST, ls=":", lw=1.2, label="Exact 1-loop ($-0.9696$)")
    ax.errorbar(
        [0.0],
        [fit_int],
        yerr=[fit_se],
        fmt="D",
        color=PURPLE,
        ms=4.8,
        capsize=2.5,
        zorder=5,
        label=fr"Extrap: ${fit_int:.4f}\pm{fit_se:.4f}$",
    )
    ax.errorbar(
        k2_pts,
        y_hmc,
        yerr=y_se,
        fmt="o",
        color=BLUE,
        ms=4.3,
        capsize=2.5,
        zorder=6,
        label=r"21$\times$ H100 HMC ($\pm 1\sigma$)",
    )
    ax.set_xlim(-0.0007, 0.0110)
    ax.set_ylim(-1.14, -0.84)
    ax.set_xlabel(r"Squared gravitational coupling $\kappa^2$")
    ax.set_ylabel(r"All-mode $\Delta G_{\mathrm{TT}}(0)/\kappa^2$")
    ax.text(
        0.97,
        0.07,
        "Ablation at $\\kappa=0.05$:\n"
        "no $V_3$ sunset: $73.6\\sigma$\n"
        "no kin $T_4$: $10.5\\sigma$\n"
        "no Lichnerowicz: $6.8\\sigma$",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.0,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 3.0},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.25), ncol=2, columnspacing=0.7, handletextpad=0.4)
    label_panel(ax, "A", r"GPU HMC $\to$ 1-loop self-energy")

    # Panel B: Confining regulator w_0 independence (relative shift in ppm/%)
    ax = axes[1]
    w0_vals = np.array(w0_ind["0.050"]["w0_values"], dtype=float)
    x_idx = np.arange(len(w0_vals), dtype=float)
    offsets = [-0.14, +0.14]
    for idx, (k_key, col, mrk, lbl) in enumerate([
        ("0.050", BLUE, "o", r"$\kappa=0.05$ (96 ch/pt, spread $0.062\%$)"),
        ("0.080", RUST, "s", r"$\kappa=0.08$ (64 ch/pt, spread $0.044\%$)"),
    ]):
        info = w0_ind[k_key]
        wmean = float(info["all_mode_const_test"]["weighted_mean"])
        means = np.array(info["all_mode_G0_means"], dtype=float)
        ses = np.array(info["all_mode_G0_ses"], dtype=float)
        rel_pct = 100.0 * (means - wmean) / wmean
        rel_se_pct = 100.0 * ses / wmean
        ax.errorbar(
            x_idx + offsets[idx],
            rel_pct,
            yerr=rel_se_pct,
            fmt=mrk,
            color=col,
            capsize=2.8,
            label=lbl,
        )
    ax.axhline(0.0, color=GRAY, ls="--", lw=0.9)
    ax.axhspan(-0.05, 0.05, color=LIGHT, zorder=-1)
    ax.set_xticks(x_idx)
    ax.set_xticklabels([f"$w_0={v:.2f}$" for v in w0_vals])
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(-0.135, 0.085)
    ax.set_xlabel(r"Confining threshold $w_0$ ($27.3\times$ $1/w_0^4$ change)")
    ax.set_ylabel(r"Shift $(G_{\mathrm{all}}-\overline{G}_{\mathrm{all}})/\overline{G}_{\mathrm{all}}$ (%)")
    ax.text(
        0.04,
        0.05,
        "Min damping ≥ 0.999914; OS Hankel ≤ 1.63$\\sigma$\n"
        + "(Stelle tamper rejected 29–49$\\sigma$)",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=6.8,
        bbox={"facecolor": LIGHT, "edgecolor": GRID, "linewidth": 0.6, "pad": 2.8},
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.25), ncol=1, handletextpad=0.4)
    label_panel(ax, "B", r"$w_0$ invariance & OS positivity")

    # Panel C: 9-shell effective dispersion omega_eff(|k|)
    ax = axes[2]
    shells = sorted(run_005["dispersion"].keys(), key=lambda s: int(s))
    kmag = np.array([float(run_005["dispersion"][s]["k_norm"]) for s in shells], dtype=float)
    w_free = np.array([float(run_005["dispersion"][s]["omega_free_lat"]) for s in shells], dtype=float)
    w_000 = np.array([float(run_000["dispersion"][s]["omega_eff_dt01"]) for s in shells], dtype=float)
    w_005 = np.array([float(run_005["dispersion"][s]["omega_eff_dt01"]) for s in shells], dtype=float)
    se_005 = np.array([float(run_005["dispersion"][s]["omega_eff_dt01_se"]) for s in shells], dtype=float)
    w_005_dys = np.array([float(run_005["dispersion"][s]["omega_dyson_1loop_dt01"]) for s in shells], dtype=float)
    w_010 = np.array([float(run_010["dispersion"][s]["omega_eff_dt01"]) for s in shells], dtype=float)
    se_010 = np.array([float(run_010["dispersion"][s]["omega_eff_dt01_se"]) for s in shells], dtype=float)

    ax.plot(kmag, w_005 - w_free, color=BLUE, marker="o", ms=4.0, ls="-", label=r"$\kappa=0.05$ HMC")
    ax.errorbar(kmag, w_005 - w_free, yerr=se_005, fmt="none", ecolor=BLUE, capsize=2.0)
    ax.plot(kmag, w_005_dys - w_free, color=TEAL, ls="--", marker="^", ms=3.8, label=r"$\kappa=0.05$ 1-loop Dyson")
    ax.plot(kmag, w_010 - w_free, color=RUST, marker="s", ms=3.8, ls="-", label=r"$\kappa=0.10$ HMC ($+41.7\sigma$ sh.1)")
    ax.errorbar(kmag, w_010 - w_free, yerr=se_010, fmt="none", ecolor=RUST, capsize=2.0)
    ax.axhline(0.0, color=GRAY, ls=":", lw=0.9, label=r"Free lattice ($\kappa=0$)")
    ax.plot(kmag, w_000 - w_free, color=GRAY, marker=".", ms=4.5, ls="none")
    ax.set_xlabel(r"Spatial shell momentum $|\mathbf{k}|$")
    ax.set_ylabel(r"Renormalized shift $\omega_{\mathrm{eff}} - \omega_{\mathrm{free}}$")
    ax.set_ylim(-0.022, 0.092)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.25), ncol=2, columnspacing=0.7, handletextpad=0.4)
    label_panel(ax, "C", r"9-shell dispersion shift ($\kappa=0.05, 0.10$)")

    # Panel D: Fuzzy-S^2_N vertex convergence (O(1/N^2) vs unsymmetrized O(1/N) tamper)
    ax = axes[3]
    sym_rows = fuzzy["parity_symmetrized_rows"]
    unsym_rows = fuzzy["unsymmetrized_tamper_rows"]
    N_arr = np.array([r["N"] for r in sym_rows], dtype=float)
    ax.loglog(N_arr, [r["rel_err"]["V3"] for r in sym_rows], color=BLUE, marker="o", label=r"Sym $V_3$ err ($N^{-2.01}$)")
    ax.loglog(N_arr, [r["rel_err"]["V4_lich"] for r in sym_rows], color=TEAL, marker="^", label=r"Sym $V_{4,\mathrm{lich}}$ err ($N^{-1.99}$)")
    ax.loglog(N_arr, [r["div_rms"] for r in sym_rows], color=PURPLE, marker="D", label=r"Sym $\mathrm{div}_{\mathrm{rms}}$ ($N^{-2.01}$)")
    ax.loglog(N_arr, [r["div_rms"] for r in unsym_rows], color=RUST, marker="s", ls="--", label=r"Unsym $\mathrm{div}_{\mathrm{rms}}$ ($N^{-1.00}$)")
    ax.loglog(N_arr, [abs(r["V3_imag"]) for r in unsym_rows], color=INK, marker="x", ls=":", label=r"Unsym $|\mathrm{Im}\,V_3|$ ($N^{-0.98}$)")
    ax.set_xlabel(r"Fuzzy-sphere matrix rank $N$ ($S_{\mathrm{redTT\_fuzzyN}}$)")
    ax.set_ylabel(r"Relative error / leakage", labelpad=3)
    ax.set_xticks([6, 8, 12, 16, 24, 32])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.minorticks_off()
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.25), ncol=2, columnspacing=0.5, handletextpad=0.3)
    label_panel(ax, "D", r"$S_{\mathrm{redTT\_fuzzyN}}$ $O(N^{-2})$ vs tamper")

    fig.text(
        0.5,
        0.968,
        "DISTINCT REDUCED-TT HMC BRIDGE: NONPERTURBATIVE 1-LOOP MAP, OS POSITIVITY & FUZZY-S2 CONVERGENCE",
        ha="center",
        va="top",
        fontsize=7.8,
        color=GRAY,
        weight="bold",
    )
    return save_figure(fig, "fig7_hmc_oneloop_bridge")


if __name__ == "__main__":
    paths = build_fig7()
    for p in paths:
        print(f"Wrote {p}")
