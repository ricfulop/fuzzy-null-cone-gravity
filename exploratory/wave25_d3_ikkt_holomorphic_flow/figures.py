"""Publication-grade Arial-only 300-dpi PNG+PDF figure generator for Wave 25 Lane D3.

Strictly no '$' mathtext and plain-text log-axis tick formatters so pdffonts
reports only ArialMT / Arial-BoldMT.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
    }
)


def _plain_log_fmt(val: float, _pos: int) -> str:
    if val <= 0:
        return ""
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        k = int(round(exp))
        if -2 <= k <= 3:
            return f"{val:g}"
        return f"1e{k}"
    return f"{val:g}"


def _save(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def draw_all() -> list[str]:
    k_doc = json.loads((ROOT / "kernel_checks.json").read_text())
    s2_doc = json.loads((ROOT / "su2_control.json").read_text())
    s3_doc = json.loads((ROOT / "su3_reality_and_ref.json").read_text())
    s4_doc = json.loads((ROOT / "su4_flow.json").read_text())

    # Figure 1: Cost scaling (CPU & DGX Spark projection) and dual-kernel verification.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.2))
    sc = s4_doc["scaling"]
    d_meas = np.array(sc["D_values"], dtype=float)
    t_meas = np.array(sc["measured_flow_jac_cpu_sec"], dtype=float)
    d_grid = np.array([30.0, 80.0, 150.0, 240.0, 350.0])
    slope = float(sc["fitted_D_exponent"])
    t_fit = t_meas[0] * (d_grid / d_meas[0]) ** slope
    t_dgx = t_fit / float(sc["dgx_spark_fp64_speedup_assumed"])

    ax1.loglog(d_meas, t_meas, "o-", color="#1f4e79", lw=2.0, ms=6.5, label="Measured flow + tangent Jac (CPU)")
    ax1.loglog(d_grid[2:], t_fit[2:], "--", color="#1f4e79", lw=1.4, label=f"Power-law fit (slope {slope:.2f})")
    ax1.loglog(d_grid, t_dgx, "s:", color="#c0392b", lw=1.6, ms=5.5, label="DGX Spark conservative 15x FP64")
    pq_times = [k_doc["per_N"][str(n)]["pq_eval_cpu_sec"] for n in (2, 3, 4)]
    ax1.loglog(d_meas, pq_times, "^-", color="#2e7d32", lw=1.6, ms=6.0, label="Real-axis PQ eval (CPU)")
    ax1.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_xlabel("Complexified dimension D = 10(N^2 - 1)")
    ax1.set_ylabel("CPU seconds per evaluation")
    ax1.set_title("A. Holomorphic Flow + Jacobian Cost Scaling")
    ax1.legend(loc="upper left", frameon=True)

    ns = [2, 3, 4]
    grad_errs = [k_doc["per_N"][str(n)]["max_grad_rel"] for n in ns]
    hess_errs = [k_doc["per_N"][str(n)]["max_hess_fd_rel"] for n in ns]
    sb_errs = [k_doc["per_N"][str(n)]["max_sb_err"] for n in ns]
    x_pos = np.arange(len(ns))
    w = 0.25
    ax2.bar(x_pos - w, sb_errs, width=w, color="#1f4e79", label="Boson action abs err")
    ax2.bar(x_pos, grad_errs, width=w, color="#2e7d32", label="Holomorphic grad rel err")
    ax2.bar(x_pos + w, hess_errs, width=w, color="#d35400", label="Analytic vs FD Hessian rel err")
    ax2.set_yscale("log")
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(["SU(2)\nD=30", "SU(3)\nD=80", "SU(4)\nD=150"])
    ax2.set_ylabel("Max dual-kernel residual")
    ax2.set_title("B. Dual-Kernel Verification Residuals")
    ax2.legend(loc="upper left", frameon=True)
    fig.tight_layout()
    _save(fig, "fig1_kernel_and_cost_scaling")

    # Figure 2: SU(2) zero-bias active-Jacobian control & SU(3) real-subspace obstruction.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.2))
    wc = s2_doc["ward_checks"]
    ts2 = [row["T"] for row in wc]
    w2 = [row["ward_rw"] for row in wc]
    se2 = [row["ward_se"] for row in wc]
    lj2 = [row["logdet_j_mean"] for row in wc]

    ax1.errorbar(ts2, w2, yerr=se2, fmt="o-", color="#1f4e79", lw=1.8, capsize=4, label="Flowed 4<S_B> (full det J_T)")
    ax1.axhline(54.0, color="#c0392b", ls="--", lw=1.4, label="Exact Ward target = 54")
    ax1.set_xlabel("Flow time T (SU(2))")
    ax1.set_ylabel("4 <S_B(phi_T)>")
    ax1.set_title("A. SU(2) Active-Jacobian Zero-Bias Control")
    ax1_r = ax1.twinx()
    ax1_r.plot(ts2, lj2, "s--", color="#2e7d32", lw=1.4, label="Mean log|det J_T|")
    ax1_r.set_ylabel("Mean log|det J_T|", color="#2e7d32")
    ax1_r.grid(False)
    ax1.legend(loc="lower left", frameon=True)

    obs3 = s3_doc["real_subspace_obstruction"]
    bars_lbl = ["max|Im Pf|", "max|Im G|", "max|Im phi_T|"]
    bars_val = [
        max(obs3["max_abs_im_pf_unit"], 1e-16),
        max(obs3["max_abs_im_grad"], 1e-16),
        max(obs3["max_abs_im_z_flowed"], 1e-16),
    ]
    ax2.bar(np.arange(3), bars_val, color=["#1f4e79", "#2e7d32", "#8e44ad"], width=0.5)
    ax2.axhline(1e-11, color="#c0392b", ls="--", lw=1.3, label="Certification bound 1e-11")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-17, 1e-9)
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.set_xticks(np.arange(3))
    ax2.set_xticklabels(bars_lbl)
    ax2.set_ylabel("Observed magnitude on R^80 (32 configs)")
    ax2.set_title("B. SU(3) Real-Subspace Invariance Obstruction")
    ax2.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    _save(fig, "fig2_su2_control_and_su3_obstruction")

    # Figure 3: SU(4) two-start tempered holomorphic flow phase decomposition & Cauchy Ward.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.2))
    pooled = s4_doc["pooled_by_T"]
    ts4 = [row["T"] for row in pooled]
    tot_ph = [row["total_phase_re"] for row in pooled]
    tot_se = [row["total_phase_se"] for row in pooled]
    act_ph = [row["action_phase_re"] for row in pooled]
    act_se = [row["action_phase_se"] for row in pooled]
    jac_ph = [row["jac_phase_re"] for row in pooled]
    jac_se = [row["jac_phase_se"] for row in pooled]

    ax1.errorbar(ts4, tot_ph, yerr=tot_se, fmt="o-", color="#1f4e79", lw=2.0, capsize=4, label="Total Re<w_T>")
    ax1.errorbar(ts4, act_ph, yerr=act_se, fmt="s--", color="#2e7d32", lw=1.5, capsize=3, label="Action phase Re<exp(-i Im S)>")
    ax1.errorbar(ts4, jac_ph, yerr=jac_se, fmt="^:", color="#d35400", lw=1.5, capsize=3, label="Jacobian phase Re<det J/|det J|>")
    ax1.set_xlabel("Flow time T (SU(4), pooled 2 starts)")
    ax1.set_ylabel("Average phase real part")
    ax1.set_title("A. SU(4) Tempered Flow Phase Decomposition")
    ax1.legend(loc="best", frameon=True)

    w4 = [row["ward_rw"] for row in pooled]
    w4_se = [row["ward_se"] for row in pooled]
    ax2.errorbar(ts4, w4, yerr=w4_se, fmt="o-", color="#1f4e79", lw=1.8, capsize=4, label="Reweighted 4<S_B(phi_T)>")
    ax2.axhline(270.0, color="#c0392b", ls="--", lw=1.4, label="Exact Cauchy Ward = 270")
    ax2.set_xlabel("Flow time T (SU(4), pooled 2 starts)")
    ax2.set_ylabel("4 <S_B(phi_T)>_full")
    ax2.set_title("B. SU(4) Cauchy-Theorem Complex Ward Check")
    ax2.legend(loc="best", frameon=True)
    fig.tight_layout()
    _save(fig, "fig3_su4_tempered_flow_phase_and_ward")

    return [
        "fig1_kernel_and_cost_scaling",
        "fig2_su2_control_and_su3_obstruction",
        "fig3_su4_tempered_flow_phase_and_ward",
    ]


if __name__ == "__main__":
    stems = draw_all()
    print("Generated figures:", stems)
