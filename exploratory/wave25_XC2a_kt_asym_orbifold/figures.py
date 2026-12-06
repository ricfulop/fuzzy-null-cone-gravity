"""Generate 3-panel 300-dpi Arial-only summary figure for Wave 25 X-C2a KT Asymmetric Orbifold Audit."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from spectra import load_strict_json, sha256_file

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
PNG_PATH = FIG_DIR / "xc2a_kt_asym_orbifold_summary.png"
PDF_PATH = FIG_DIR / "xc2a_kt_asym_orbifold_summary.pdf"


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#1A1A1A",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
        }
    )


def build_figure() -> dict[str, Any]:
    _configure_arial()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    k2 = load_strict_json(HERE / "k2_gs_anomalies.json")
    k3 = load_strict_json(HERE / "k3_dflat_parity.json")
    k4 = load_strict_json(HERE / "k4_dilaton_stabilization.json")

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
    fig.subplots_adjust(left=0.055, right=0.955, top=0.84, bottom=0.145, wspace=0.40)

    # ------------------------------------------------------------------
    # PANEL A: Exact 4D Green-Schwarz Cubic Universality (F1/F5 vs F2/F6)
    # ------------------------------------------------------------------
    ax = axes[0]
    f1_cub = k2["models"]["F1"]["cubic_traces"]
    f2_cub = k2["models"]["F2"]["cubic_traces"]
    f1_act = [float(v["actual"]) for v in f1_cub.values()]
    f1_pred = [float(v["predicted"]) for v in f1_cub.values()]
    f2_act = [float(v["actual"]) for v in f2_cub.values()]
    f2_pred = [float(v["predicted"]) for v in f2_cub.values()]

    lims = [-900, 650]
    ax.plot(lims, lims, linestyle="--", color="#666666", linewidth=1.1, zorder=1, label="Exact GS ratio = 2")
    ax.scatter(
        f1_pred,
        f1_act,
        s=52,
        color="#0072B2",
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=3,
        label="F1 / F5 (20 traces, 12 nonzero)",
    )
    ax.scatter(
        f2_pred,
        f2_act,
        s=62,
        marker="D",
        color="#D55E00",
        edgecolor="#FFFFFF",
        linewidth=0.6,
        zorder=4,
        label="F2 / F6 (20 traces, 4 nonzero)",
    )
    ax.axhline(0, color="#CCCCCC", linewidth=0.7, zorder=0)
    ax.axvline(0, color="#CCCCCC", linewidth=0.7, zorder=0)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("GS Predicted Tr(Qa Qb Qc) [ratio = 2]")
    ax.set_ylabel("Exact Spectrum Tr(Qa Qb Qc)")
    ax.set_title("A. Exact 4D Green-Schwarz Universality (K2)")
    ax.legend(loc="upper left", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=8.3)
    ax.text(
        0.97,
        0.05,
        "80/80 traces exact (residual = 0)\nF1/F5: Tr(QA) = 1152, c = (3/2,-9/2,-3/2,0)\nF2/F6: Tr(Q3) = 72, c = (0,0,3,0)",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F9FC", edgecolor="#B0C4DE", linewidth=0.8),
    )

    # ------------------------------------------------------------------
    # PANEL B: Exhaustive D-Flat / Full-Rank Discrete Parity No-Go (K3)
    # ------------------------------------------------------------------
    ax = axes[1]
    models = ["F1", "F2", "F5", "F6"]
    dflat_counts = [k3["models"][m]["dflat_fi_feasible_subsets"] for m in models]
    full_rank_counts = [k3["models"][m]["full_rank_dflat_fi_subsets"] for m in models]
    disc_counts = [k3["models"][m]["full_rank_nontrivial_discrete_on_su5_mod_z5_any_order"] for m in models]

    y = np.arange(len(models))
    h = 0.26
    ax.barh(y + h, dflat_counts, height=h, color="#56B4E9", label="D-flat + FI singlet subsets")
    ax.barh(y, full_rank_counts, height=h, color="#0072B2", label="Full-rank (0 massless Z')")
    ax.barh(y - h, disc_counts, height=h, color="#D55E00", label="Nontrivial Z_k (k>=2) on SU(5)")

    for i in range(len(models)):
        ax.text(dflat_counts[i] + 0.6, y[i] + h, f"{dflat_counts[i]}", va="center", ha="left", fontsize=8.5)
        ax.text(full_rank_counts[i] + 0.6, y[i], f"{full_rank_counts[i]}", va="center", ha="left", fontsize=8.5)
        ax.text(0.6, y[i] - h, "0  (OBSTRUCTED)", va="center", ha="left", fontsize=8.3, color="#B22222", fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(["F1\n(SU3)", "F2\n(SU2xSU2)", "F5\n(SU3+T2)", "F6\n(SU2^2+T2)"])
    ax.invert_yaxis()
    ax.set_xlim(0, 31)
    ax.set_xlabel("Count of Singlet VEV Subsets")
    ax.set_title("B. Full-Rank C2 Discrete Parity No-Go (K3)")
    ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=8.0)
    ax.text(
        0.97,
        0.65,
        "0 / 41 full-rank vacua keep Z_k (k>=2)\nAll U(1)_chi singlets/mesons odd (+-5, +-15)\nF2 deg-4 RPV & F1 Q2-Q3 Farkas proven",
        transform=ax.transAxes,
        ha="right",
        va="center",
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF6F4", edgecolor="#E6A199", linewidth=0.8),
    )

    # ------------------------------------------------------------------
    # PANEL C: F2 Coupled SUGRA Runaway & Racetrack EFT Obstruction (K4)
    # ------------------------------------------------------------------
    ax = axes[2]
    prof = k4["f2_racetrack_and_coupled_sugra"]["coupled_sugra_dflat_slice_profile"]
    ag_prof = [r["alpha_gut_inv"] for r in prof]
    v_min = [r["V_sugra_min"] for r in prof]
    v_asymp = [r["asymp_4pi_exp_minus_2pi_s"] for r in prof]

    ax.axvspan(20.0, 30.0, color="#EEF5EA", alpha=0.85, zorder=0, label="GUT window (20 <= 1/a_GUT <= 30)")
    l1 = ax.semilogy(
        ag_prof,
        v_min,
        "o-",
        color="#0072B2",
        linewidth=1.8,
        markersize=5.2,
        label="F2 coupled SUGRA V_min(s) (runaway)",
    )
    l2 = ax.semilogy(
        ag_prof,
        v_asymp,
        "--",
        color="#009E73",
        linewidth=1.3,
        label="Asymptote 4*pi*exp(-2*pi*s)",
    )
    ax.set_xlabel("Inverse GUT Coupling  1 / alpha_GUT = 3 s")
    ax.set_ylabel("Coupled F2 SUGRA V_min  [M_P^4]", color="#0072B2")
    ax.tick_params(axis="y", labelcolor="#0072B2")
    ax.set_xlim(2.0, 31.0)
    ax.set_ylim(1e-28, 1e1)
    ax.set_title("C. C1 Dilaton Runaway & EFT Control (K4)")

    ax2 = ax.twinx()
    s_grid = np.linspace(1.0, 10.2, 120)
    ag_grid = 3.0 * s_grid
    # Exact v_b_req / Lambda_b at m_ab = 1, v_0 = 1/sqrt(4*pi*s)
    vb_ratio = []
    for s0 in s_grid:
        v0 = 1.0 / math.sqrt(4.0 * math.pi * s0)
        R_req = ((2.0 * math.pi * s0 + 1.0) / (4.0 * math.pi * s0 + 1.0)) * math.exp(math.pi * s0)
        A1_eff = 2.0 * math.sqrt(v0)
        M_req = (v0**2) / (R_req * A1_eff)
        vb_req = math.sqrt(M_req)
        lam_b = (v0 ** (2.0 / 5.0)) * math.exp(-2.0 * math.pi * s0 / 5.0)
        vb_ratio.append(vb_req / lam_b)

    l3 = ax2.semilogy(
        ag_grid,
        vb_ratio,
        "-",
        color="#D55E00",
        linewidth=1.8,
        label="Fixed-A racetrack v_b,req / Lambda_b",
    )
    l4 = ax2.axhline(1.0, linestyle=":", color="#B22222", linewidth=1.2, label="Canonical Kahler bound v_b / Lambda_b = 1")
    ax2.set_ylabel("Racetrack EFT Ratio  v_b,req / Lambda_b", color="#D55E00")
    ax2.tick_params(axis="y", labelcolor="#D55E00")
    ax2.set_ylim(1e-3, 1e1)
    ax2.scatter([24.0], [0.035972], color="#D55E00", edgecolor="#111111", s=46, zorder=5)
    ax2.annotate(
        "1/a_GUT = 24:\nR = 4.15e10\nv_b/Lam_b = 0.036\n(F1: 0 local minima)",
        xy=(24.0, 0.035972),
        xytext=(15.5, 1.85),
        fontsize=7.8,
        color="#8B1A1A",
        arrowprops=dict(arrowstyle="->", color="#8B1A1A", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF8F0", edgecolor="#D55E00", lw=0.8),
    )

    lines = l1 + l2 + l3 + [l4]
    labels = [ln.get_label() for ln in lines]
    ax.legend(lines, labels, loc="lower left", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", fontsize=7.3)

    fig.suptitle(
        "Wave 25 X-C2a: Kakushadze-Tye Asymmetric Z_6 SU(5)_3 Orbifolds (F1, F2, F5, F6) — Overall Verdict: SCOPED_OBSTRUCTION",
        fontsize=12.0,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.5,
        0.905,
        "Cross-family audit of @swift-basalt (86e8d08) + complete Table V/VII GS anomalies (K2), C2 discrete parity no-go (K3), C1 dilaton runaway (K4), & 24 Lean 4.36.0 theorems (K5)",
        ha="center",
        fontsize=8.8,
        color="#444444",
    )

    fig.savefig(PNG_PATH, dpi=300)
    fig.savefig(PDF_PATH, dpi=300)
    plt.close(fig)

    return {
        "png_path": str(PNG_PATH.relative_to(HERE)),
        "pdf_path": str(PDF_PATH.relative_to(HERE)),
        "png_sha256": sha256_file(PNG_PATH),
        "pdf_sha256": sha256_file(PDF_PATH),
    }


def main() -> None:
    info = build_figure()
    print(f"Figure built: png={info['png_sha256'][:16]} pdf={info['pdf_sha256'][:16]}")


if __name__ == "__main__":
    main()
