#!/usr/bin/env python3
"""Generate publication-quality Arial figures for Wave 8 Track W2 (Wall 2)."""

from __future__ import annotations

import json
import math
import shutil
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall2-matrix-gravity-2026-12-01"
)
FIG_REPO = REPO_DIR / "figures"
FIG_SCR = SCRATCH_DIR / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
)


def _save_both(fig: plt.Figure, stem: str) -> None:
    FIG_REPO.mkdir(parents=True, exist_ok=True)
    FIG_SCR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        out_r = FIG_REPO / f"{stem}.{ext}"
        fig.savefig(out_r, bbox_inches="tight", dpi=300)
        shutil.copy2(out_r, FIG_SCR / f"{stem}.{ext}")
    plt.close(fig)


def make_fig1(d1: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    fig.subplots_adjust(wspace=0.31, top=0.84, bottom=0.14)
    fig.suptitle(
        "Planar N = \u221e Brauer-Schur SDP Bootstrap (Sign-Problem-Free)",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    # Panel A: BIPZ single-well & double-well convergence L=4..24
    ax = axes[0]
    pc1 = d1["positive_control_1_bipz"]
    Ls = [4, 6, 8, 10, 12, 16, 20, 24]
    w_single = [pc1["single_well_m2_+1"]["brackets"][f"L{L}"]["t2_width"] for L in Ls]
    e_single = [pc1["single_well_m2_+1"]["brackets"][f"L{L}"]["t2_midpoint_err"] for L in Ls]
    w_double = [pc1["double_well_m2_-1"]["brackets"][f"L{L}"]["t2_width"] for L in Ls]
    e_double = [pc1["double_well_m2_-1"]["brackets"][f"L{L}"]["t2_midpoint_err"] for L in Ls]

    ax.semilogy(Ls, w_single, "o-", color="#1b4f72", lw=2.0, ms=5.5, label="Single well (m²=+1) width")
    ax.semilogy(Ls, e_single, "o--", color="#5dade2", lw=1.4, ms=4.5, label="Single well midpoint err")
    ax.semilogy(Ls, w_double, "s-", color="#a93226", lw=2.0, ms=5.5, label="Double well (m²=-1) width")
    ax.semilogy(Ls, e_double, "s--", color="#ec7063", lw=1.4, ms=4.5, label="Double well midpoint err")
    ax.annotate(
        f"L=24 width:\n{w_single[-1]:.2e}",
        xy=(24, w_single[-1]),
        xytext=(15.5, 4e-7),
        arrowprops={"arrowstyle": "->", "color": "#1b4f72", "lw": 1.1},
        fontsize=8.5,
        color="#1b4f72",
        fontweight="bold",
    )
    ax.set_xlabel("Loop truncation level L")
    ax.set_ylabel("SDP bracket width / midpoint error")
    ax.set_title("A. BIPZ 1-Matrix Calibration (Exact Inside)")
    ax.set_xticks(Ls)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel B: SO(D) D=4,6,10 L8 brackets at m2=0.0 & m2=1.0 + HMC N=12 + chi2/chi0 LR ratio
    ax = axes[1]
    core = d1["core_soD_comparison"]
    Ds = ["D4", "D6", "D10"]
    x = np.arange(len(Ds))
    w_bar = 0.25
    for mkey, lbl, col, off in [
        ("m2_0.0", "Massless (m²=0.0) L=8", "#117864", -w_bar / 2 - 0.03),
        ("m2_1.0", "Massive (m²=1.0) L=8", "#2471a3", w_bar / 2 + 0.03),
    ]:
        mins = [core[D][mkey]["L8"]["t2_min"] for D in Ds]
        maxs = [core[D][mkey]["L8"]["t2_max"] for D in Ds]
        heights = [hi - lo for lo, hi in zip(mins, maxs)]
        ax.bar(
            x + off,
            heights,
            bottom=mins,
            width=w_bar,
            color=col,
            alpha=0.78,
            edgecolor="#1c2833",
            linewidth=1.0,
            label=lbl,
        )
        if mkey == "m2_0.0":
            for xi, D_name in enumerate(Ds):
                D_val = int(D_name[1:])
                lb = 1.0 / math.sqrt(2.0 * (D_val - 1))
                ax.hlines(lb, xi + off - w_bar * 0.55, xi + off + w_bar * 0.55, colors="#0b5345", linestyles=":", lw=1.8)

    hmc_y = [core[D]["hmc_N12_m2_1.0"]["t2_mean"] for D in Ds]
    hmc_se = [core[D]["hmc_N12_m2_1.0"]["t2_se"] for D in Ds]
    ax.errorbar(
        x + w_bar / 2 + 0.03,
        hmc_y,
        yerr=hmc_se,
        fmt="D",
        color="#d35400",
        ms=6,
        capsize=3,
        label="U(12) HMC (m²=1.0)",
        zorder=5,
    )
    for xi, D in enumerate(Ds):
        lr = core[D]["linear_response_m2_1.0"]
        ratio = lr["spin2_L6"]["chi2_LR_midpoint"] / lr["spin0"]["L8"]["chi0_LR_midpoint"]
        hi = core[D]["m2_0.0"]["L8"]["t2_max"]
        ax.text(
            xi - w_bar / 2 - 0.03 if xi == 0 else xi,
            hi + 0.03,
            f"χ2/χ0 = {ratio:.2f}",
            ha="center",
            va="bottom",
            fontsize=8.5,
            color="#5b2c6f",
            fontweight="bold",
        )
    ax.set_xticks(x)
    ax.set_xticklabels(["D = 4", "D = 6", "D = 10"])
    ax.set_ylabel("Allowed t2 = (1/N) Tr(Xi²)")
    ax.set_ylim(0.15, 1.15)
    ax.set_title("B. SO(D) L=8 Brackets & Spin-2 Response")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel C: D=4 Myers (SO(3) x Z2) M3 asymmetry & ratio_t2s_over_t20
    ax = axes[2]
    myers = d1["core_d4_myers"]["m2_1.0"]
    alphas = [0.0, 0.15, 0.3, 0.45, 0.6]
    akeys = [f"alpha_{a}" for a in alphas]
    m3_min = [myers[k]["M3"]["min"] for k in akeys]
    m3_max = [myers[k]["M3"]["max"] for k in akeys]
    rat_max = [myers[k]["ratio_t2s_over_t20"]["max"] for k in akeys]
    rat_min = [myers[k]["ratio_t2s_over_t20"]["min"] for k in akeys]

    ax.fill_between(alphas, m3_min, m3_max, color="#2e86c1", alpha=0.20, label="M3 allowed interval")
    ax.plot(alphas, m3_min, "o-", color="#1b4f72", lw=1.9, label="M3 min (flux vac.)")
    ax.plot(alphas, m3_max, "s-", color="#5499c7", lw=1.7, label="M3 max")
    ax.axhline(0.0, color="#7f8c8d", lw=0.9, ls="--")
    ax.set_xlabel("Myers flux parameter α (m² = 1.0, D = 4)")
    ax.set_ylabel("Myers cubic trace M3 bounds", color="#1b4f72")
    ax.tick_params(axis="y", labelcolor="#1b4f72")
    ax.set_ylim(-4.9, 1.9)
    ax.set_title("C. D=4 Myers Parity Skew & Spatial/Time Ratio")
    ax.grid(True, alpha=0.25)

    ax2 = ax.twinx()
    ax2.plot(alphas, rat_max, "^--", color="#c0392b", lw=1.8, ms=5.5, label="max(t2_s / t2_0)")
    ax2.plot(alphas, rat_min, "v:", color="#e67e22", lw=1.4, ms=5.0, label="min(t2_s / t2_0)")
    ax2.set_ylabel("Spatial / Euclidean variance ratio", color="#c0392b")
    ax2.tick_params(axis="y", labelcolor="#c0392b")
    ax2.set_ylim(0.0, 8.2)
    ax2.text(0.42, 7.65, "α = 1.0: runaway", fontsize=8.5, color="#922b21", ha="center", fontweight="bold")

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=8.0, frameon=True, framealpha=0.92)

    _save_both(fig, "fig1_largeN_sdp_bootstrap")


def make_fig2(d2: Dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 10.3))
    fig.subplots_adjust(hspace=0.34, wspace=0.26, top=0.91, bottom=0.07)
    fig.suptitle(
        "Gauge-Cooled NT Lorentzian Complex Langevin: Trust Audit, Causality & Spin-2 Gap",
        fontsize=13,
        fontweight="bold",
        y=0.97,
    )

    sw = d2["lorentzian_sweep"]

    # Panel A: NNS p_drift vs eps across D=4 and D=10
    ax = axes[0, 0]
    styles = [
        ("D4", 4, "#85c1e9", "o--", "D=4, N=4"),
        ("D4", 6, "#2e86c1", "o-", "D=4, N=6"),
        ("D4", 8, "#1b4f72", "s-", "D=4, N=8"),
        ("D4", 12, "#0b5345", "D-", "D=4, N=12 (trusted)"),
        ("D10", 6, "#ec7063", "^:", "D=10, N=6"),
        ("D10", 12, "#922b21", "v-", "D=10, N=12"),
    ]
    for Dk, Nv, col, fmt, lbl in styles:
        xs, ys = [], []
        for eps in (1.0, 0.6, 0.4, 0.2, 0.1):
            key = f"N{Nv}_eps{eps:.2f}"
            if key in sw[Dk] and not sw[Dk][key].get("diverged", False):
                xs.append(eps)
                ys.append(sw[Dk][key]["nns"]["p_drift"])
        ax.plot(xs, ys, fmt, color=col, lw=1.8, ms=5.5, label=lbl)

    naive_p = d2["calibrations"]["naive_lor_control"]["N3_eps0.20"]["nns"]["p_drift"]
    ax.scatter([0.20], [naive_p], marker="x", s=75, linewidths=2.2, color="#7d3c98", zorder=6, label=f"Naive Lor N=3 (p={naive_p:.2f})")
    ax.axhline(3.0, color="#c0392b", lw=1.4, ls="--", label="NNS trust floor (p = 3)")
    ax.invert_xaxis()
    ax.set_xlabel("Nishimura-Tsuchiya contour angle ε (Lorentzian limit -> 0)")
    ax.set_ylabel("NNS drift tail exponent p_drift")
    ax.set_title("A. NNS Drift-Decay Audit Across N and ε")
    ax.set_ylim(0, 26.0)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.9, frameon=True, framealpha=0.92, ncol=2)

    # Panel B: Spatial anisotropy D=4 (l1/l3) vs D=10 (l3/l4) as function of N
    ax = axes[0, 1]
    Ns = [4, 6, 8, 12]
    d4_e1 = [sw["D4"][f"N{n}_eps1.00"]["spatial_inertia_herm"]["anisotropy_l1_over_lLast"] for n in Ns]
    d4_e04 = [sw["D4"][f"N{n}_eps0.40"]["spatial_inertia_herm"]["anisotropy_l1_over_lLast"] for n in Ns]
    d4_euc = [sw["D4"][f"N{n}_euclidean_ctrl"]["spatial_inertia_herm"]["anisotropy_l1_over_lLast"] for n in Ns]
    d10_e06 = [sw["D10"][f"N{n}_eps0.60"]["spatial_inertia_herm"]["anisotropy_l3_over_l4"] for n in Ns]
    d10_e1 = [sw["D10"][f"N{n}_eps1.00"]["spatial_inertia_herm"]["anisotropy_l3_over_l4"] for n in Ns]

    ax.plot(Ns, d4_e1, "o-", color="#1b4f72", lw=2.0, ms=6, label="D=4 Lorentzian λ1/λ3 (ε=1.00)")
    ax.plot(Ns, d4_e04, "s-", color="#2e86c1", lw=1.8, ms=5.5, label="D=4 Lorentzian λ1/λ3 (ε=0.40)")
    ax.plot(Ns, d4_euc, "^--", color="#5d6d7e", lw=1.5, ms=5.5, label="D=4 Euclidean ctrl λ1/λ3")
    ax.plot(Ns, d10_e06, "D-", color="#b03a2e", lw=2.0, ms=5.5, label="D=10 Lorentzian λ3/λ4 (ε=0.60)")
    ax.plot(Ns, d10_e1, "v:", color="#e67e22", lw=1.7, ms=5.5, label="D=10 Lorentzian λ3/λ4 (ε=1.00)")
    ax.axhline(1.0, color="#7f8c8d", lw=1.0, ls=":")
    ax.annotate(
        "D=10 λ3/λ4 -> 1.12 (no SO(9)->SO(3) breaking)",
        xy=(12.0, d10_e06[-1]),
        xytext=(11.8, 1.38),
        ha="right",
        arrowprops={"arrowstyle": "->", "color": "#922b21", "lw": 1.1},
        fontsize=8.2,
        color="#922b21",
        fontweight="bold",
    )
    ax.set_xlabel("Matrix size N")
    ax.set_ylabel("Spatial inertia eigenvalue ratio")
    ax.set_title("B. Spatial Isotropy (D=4) vs Absent Breaking (D=10)")
    ax.set_xticks(Ns)
    ax.set_ylim(0.8, 5.7)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.92)

    # Panel C: Causality / band-diagonal decay across D=4,6,10
    ax = axes[1, 0]
    cats = ["D=4\nε=0.6", "D=4\nε=0.4", "D=6\nε=0.6", "D=6\nε=0.4", "D=10\nε=0.6", "D=10\nε=0.4"]
    keys = [
        ("D4", "N12_eps0.60"),
        ("D4", "N12_eps0.40"),
        ("D6", "N12_eps0.60"),
        ("D6", "N12_eps0.40"),
        ("D10", "N12_eps0.60"),
        ("D10", "N12_eps0.40"),
    ]
    bdec = [sw[D][k]["causality_locality"]["band_decay_last_over_diag"] for D, k in keys]
    wN = [sw[D][k]["causality_locality"]["w_band_over_N_mean"] for D, k in keys]
    xp = np.arange(len(cats))
    bw = 0.35
    ax.bar(xp - bw / 2, bdec, width=bw, color="#117864", alpha=0.82, edgecolor="#1c2833", label="Band tail / diag ratio")
    ax.bar(xp + bw / 2, wN, width=bw, color="#2471a3", alpha=0.82, edgecolor="#1c2833", label="Width w_band / N")
    ax.axhline(1.0 / math.sqrt(6.0), color="#7d3c98", lw=1.4, ls="--", label="Uniform matrix w_band/N = 0.408")
    ax.set_xticks(xp)
    ax.set_xticklabels(cats)
    ax.set_ylabel("Locality / width metric (N = 12, trusted)")
    ax.set_title("C. Causal Band-Diagonal Decay vs Dimension (N=12)")
    ax.set_ylim(0, 0.94)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=8.2, frameon=True, framealpha=0.92)

    # Panel D: Spin-2 vs Spin-0 mass gap ratio m2/m0 across trusted ensembles
    ax = axes[1, 1]
    entries = [
        ("D4 Euc\nN12", sw["D4"]["N12_euclidean_ctrl"]),
        ("D4 ε=0.6\nN12", sw["D4"]["N12_eps0.60"]),
        ("D4 ε=0.4\nN12", sw["D4"]["N12_eps0.40"]),
        ("D4 ε=0.2\nN12", sw["D4"]["N12_eps0.20"]),
        ("D4 Myers\nN8", d2["d4_nonstring_variants"]["myers_alpha0.15_eps0.60_N8"]),
        ("D4 Aniso\nN8", d2["d4_nonstring_variants"]["aniso_k0_0.2_ks_0.8_eps0.60_N8"]),
        ("D6 ε=0.6\nN12", sw["D6"]["N12_eps0.60"]),
        ("D10 ε=0.6\nN12", sw["D10"]["N12_eps0.60"]),
        ("D10 ε=0.4\nN12", sw["D10"]["N12_eps0.40"]),
    ]
    labels = [e[0] for e in entries]
    susc = [e[1]["spin2_vs_spin0"]["m2_over_m0_susceptibility"] for e in entries]
    susc_se = [e[1]["spin2_vs_spin0"]["m2_over_m0_susceptibility_se"] for e in entries]
    dir_m = [e[1]["spin2_vs_spin0"]["m2_over_m0_direct"] for e in entries]
    xi = np.arange(len(labels))

    ax.axhspan(0.0, 0.15, color="#abebc6", alpha=0.40, label="Gapless spin-2 target (< 0.15)")
    ax.errorbar(xi - 0.12, susc, yerr=susc_se, fmt="o", color="#922b21", ms=6.5, capsize=3.5, lw=1.6, label="m2/m0 (susceptibility ± SE)")
    ax.scatter(xi + 0.12, dir_m, marker="s", s=38, color="#1f618d", label="m2/m0 (direct correlator)")
    ax.axhline(1.0, color="#7f8c8d", lw=0.9, ls=":")
    ax.set_xticks(xi)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("Spin-2 / Spin-0 gap ratio m2 / m0")
    ax.set_title("D. Wall 2 Core Test: Spin-2 Tensor Remains Gapped")
    ax.set_ylim(0.0, 1.90)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)

    _save_both(fig, "fig2_lorentzian_clm_causality_and_spin2")


def main() -> None:
    d1 = json.loads((REPO_DIR / "prong1_largeN_sdp_results.json").read_text(encoding="utf-8"))
    d2 = json.loads((REPO_DIR / "prong2_clm_lorentzian_results.json").read_text(encoding="utf-8"))
    make_fig1(d1)
    make_fig2(d2)
    print("Generated Wall 2 figures cleanly in repo and scratch.")


if __name__ == "__main__":
    main()
