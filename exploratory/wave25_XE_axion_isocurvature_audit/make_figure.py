#!/usr/bin/env python3
"""Generate 300-dpi Arial-only PNG and PDF audit figure from results/audit_results.json."""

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
RESULTS_PATH = HERE / "results" / "audit_results.json"
FIG_DIR = HERE / "figures"
PNG_PATH = FIG_DIR / "axion_isocurvature_corridor_audit.png"
PDF_PATH = FIG_DIR / "axion_isocurvature_corridor_audit.pdf"


def _strict_constant(name: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {name}")


def _plain_log_fmt(val: float, _pos: int) -> str:
    if val <= 0 or not math.isfinite(val):
        return ""
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        e = int(round(exp))
        if -2 <= e <= 3:
            return f"{val:g}"
        return f"1e{e}"
    return f"{val:g}"


def make_figures() -> None:
    results = json.loads(RESULTS_PATH.read_text(encoding="utf-8"), parse_constant=_strict_constant)
    p3 = results["probes"]["P3_independent_numeric_replay"]
    p4 = results["probes"]["P4_adversarial_edge_and_physics_scope"]

    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "axes.labelsize": 10,
            "axes.titlesize": 10.5,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.2,
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), constrained_layout=True)

    # Panel A: H_inf vs f_I corridor (F_a = 1, D = 2)
    f_i = np.logspace(10, 17, 200)
    a_s = 2.1e-9
    h_ceil_pr4 = np.pi * f_i * math.sqrt(a_s * 0.0245 / (1.0 - 0.0245))
    h_ceil_pr3 = np.pi * f_i * math.sqrt(a_s * 0.038 / (1.0 - 0.038))
    h_tgh = 2.0 * np.pi * f_i  # T_GH = H_* / (2 pi) = f_I
    h_bk18 = p3["comparisons"]["tensor_H_inf_GeV"]["decimal_float"]
    h_s4 = math.pi * 2.435e18 * math.sqrt(a_s * 0.002 / 2.0)

    ax1.fill_between(f_i, h_tgh, 1e15, color="#f4a261", alpha=0.22, label="PQ restored (T_GH > f_I): outside pre-inf EFT")
    ax1.fill_between(f_i, h_bk18, 1e15, color="#d62728", alpha=0.14)
    ax1.fill_between(f_i, 1e5, np.minimum(h_ceil_pr4, h_tgh), color="#2a9d8f", alpha=0.16, label="Allowed pre-inf CDI (F_a=1, D=2)")

    ax1.loglog(f_i, h_ceil_pr4, color="#1d3557", lw=2.2, label="Planck PR4 NPIPE (beta_iso < 0.0245)")
    ax1.loglog(f_i, h_ceil_pr3, color="#457b9d", lw=1.5, ls="--", label="Planck 2018 PR3 (beta_iso < 0.038)")
    ax1.loglog(f_i, h_tgh, color="#e76f51", lw=1.8, ls="-.", label="PQ boundary T_GH = H_*/(2 pi) = f_I")
    ax1.axhline(h_bk18, color="#d62728", lw=1.8, ls="-", label="BK18 current bound (r < 0.036)")
    ax1.axhline(h_s4, color="#7f7f7f", lw=1.3, ls=":", label="CMB-S4 target (r < 0.002)")

    h_ref = p3["comparisons"]["axion_H_inf_ceiling_GeV"]["decimal_float"]
    ax1.scatter([1e12], [h_ref], color="#1d3557", zorder=5, s=36)
    ax1.annotate(
        "Ref (1e12, 2.28e7 GeV)",
        xy=(1e12, h_ref),
        xytext=(1.4e10, 4.5e8),
        fontsize=8.2,
        arrowprops={"arrowstyle": "->", "color": "#1d3557", "lw": 1.0},
    )

    ax1.set_xlim(1e10, 1e17)
    ax1.set_ylim(1e5, 1e15)
    ax1.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_xlabel("Inflationary axion scale f_I (GeV)")
    ax1.set_ylabel("Inflationary Hubble scale H_* (GeV)")
    ax1.set_title("A. Pre-Inflationary Axion CDI Corridor and EFT Scope", fontweight="bold")
    ax1.grid(True, which="major", ls=":", lw=0.6, alpha=0.55)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel B: Linearized vs Exact Harmonic Misalignment Power
    sweep = p4["harmonic_sweep"]
    s_vals = np.asarray(sweep["sigma_over_theta"], dtype=float)
    lin_vals = np.asarray(sweep["linearized_power_over_Fa2"], dtype=float)
    exact_vals = np.asarray(sweep["exact_harmonic_power_over_Fa2"], dtype=float)
    s_cross = float(p4["overshoot_threshold_sigma_over_theta"])

    ax2.loglog(s_vals, lin_vals, color="#d62728", lw=2.0, ls="--", label="Target linearized: 4 (sigma_theta / theta_i)^2")
    ax2.loglog(s_vals, exact_vals, color="#1d3557", lw=2.2, label="Exact harmonic: 2 s^2 (2 + s^2) / (1 + s^2)^2")
    ax2.axhline(2.0, color="#264653", lw=1.4, ls=":", label="Exact non-Gaussian ceiling = 2 (Lean-proved)")
    ax2.axvline(s_cross, color="#6c757d", lw=1.3, ls="-.", label="Linearized > 2 crossover (s = 1/sqrt(2))")

    ax2.fill_between(
        s_vals,
        exact_vals,
        lin_vals,
        where=s_vals > s_cross,
        color="#d62728",
        alpha=0.14,
        label="Unphysical false-exclusion overshoot",
    )

    ax2.annotate(
        "Counterexample (F_a=1e-6, theta_i=1e-6):\nTarget beta_iso=0.9998 (EXCLUDED) vs\nExact beta_iso=9.51e-4 (SURVIVES)",
        xy=(1.5, 2.0),
        xytext=(0.0022, 600.0),
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.35", "fc": "#fff8f0", "ec": "#d62728", "lw": 0.9},
        arrowprops={"arrowstyle": "->", "color": "#d62728", "lw": 0.9, "connectionstyle": "arc3,rad=-0.12"},
    )

    ax2.set_xlim(1e-3, 1e2)
    ax2.set_ylim(1e-6, 1e5)
    ax2.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.set_xlabel("Fluctuation ratio s = sigma_theta / theta_i")
    ax2.set_ylabel("Normalized CDI power A_I / F_a^2")
    ax2.set_title("B. Small-theta_i Linearization Breakdown and Exact Saturation", fontweight="bold")
    ax2.grid(True, which="major", ls=":", lw=0.6, alpha=0.55)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH)
    plt.close(fig)


if __name__ == "__main__":
    make_figures()
    print("WROTE", PNG_PATH.name, PDF_PATH.name)
