"""Generate 300-dpi Arial-only PNG + PDF figures for Wave 25 C2b (no $ mathtext)."""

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
FIG_DIR = HERE / "figures"


def _setup_arial() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "text.usetex": False,
        "mathtext.default": "regular",
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
    })


def _plain_log_fmt(val: float, _pos: int) -> str:
    if val <= 0:
        return ""
    exp = math.log10(val)
    if abs(exp - round(exp)) < 1e-6:
        e = int(round(exp))
        if -2 <= e <= 2:
            return f"{val:g}"
        return f"1e{e}"
    return f"{val:g}"


def make_figures() -> list[Path]:
    _setup_arial()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    res = json.loads((HERE / "results.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # Figure 1: Loop control (left) & Unit-stretch comparison (right)
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    # Panel A: pLVS 1-loop / BBHL dominance ratio vs g_s
    t2 = res["T2_plvs_loop_control_and_axion_nogo"]
    gs_grid = np.linspace(0.01, 0.36, 200)
    cY = t2["coeff_8zeta2_over_3zeta3"]
    cV = t2["coeff_2zeta2_over_3zeta3"]
    cY_ex = t2["coeff_26zeta2_over_3zeta3"]
    ax1.axhspan(0.0, 0.5, color="#e6f4ea", alpha=0.85, label="Controlled regime (<= 0.5)")
    ax1.axhspan(1.0, 2.75, color="#fce8e6", alpha=0.80, label="Uncontrolled 1-loop > BBHL (> 1.0)")
    ax1.axhline(0.5, color="#137333", linestyle="--", linewidth=1.1)
    ax1.axhline(1.0, color="#c5221f", linestyle="--", linewidth=1.2)
    ax1.plot(gs_grid, 1.0 + cY_ex * gs_grid ** 2, color="#b31412", linewidth=2.2,
             label="|dY_1loop|/|dY_BBHL| (exact P3, b=16/3)")
    ax1.plot(gs_grid, 1.0 + cY * gs_grid ** 2, color="#e37400", linewidth=1.8, linestyle="--",
             label="|dY_1loop|/|dY_BBHL| (LS22 Eq.3.27, b=7/3)")
    ax1.plot(gs_grid, 1.0 + cV * gs_grid ** 2, color="#7c4dff", linewidth=1.6, linestyle=":",
             label="|V_1loop|/|V_BBHL| (LS22 Eq.3.27)")

    s_rows = res["T3_poly249_exact_sugra_and_np_lifting"]["ls22_table3_audit"]
    ax1.scatter(
        [r["g_s"] for r in s_rows],
        [r["abs_dY_1loop_over_dY_BBHL_4x4"] for r in s_rows],
        color="#1a73e8", edgecolor="#111111", s=38, zorder=5,
        label="Polytope 249 S1-S9 (exact 4x4 SUGRA)",
    )
    ax1.set_xlim(0.0, 0.37)
    ax1.set_ylim(0.0, 2.75)
    ax1.set_xlabel("String coupling g_s")
    ax1.set_ylabel("Loop-to-BBHL ratio at minimum")
    ax1.set_title("A. pLVS 1-loop strictly exceeds BBHL for all g_s > 0", fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.95)

    # Panel B: Unit-stretch comparison across non-diagonal fibered mechanisms
    t1_dec = res["T1_fibred_lvs_inheritance"]["decoupled_fibred_lvs"]
    m_rows = res["T3_poly249_exact_sugra_and_np_lifting"]["bcls24_table1_audit"]
    kklt = res["T4_nondiagonal_kklt_racetrack_and_coupled"]["nondiag_kklt_benchmarks"]

    labels = [
        "BCLS24 M1\n(pLVS Infl.)",
        "BCLS24 M7\n(pLVS Infl.)",
        "Fibred LVS\nchi=-224, P2",
        "Fibred LVS\nchi=-420 (App.A)",
        "Non-diag KKLT\nP4[12]",
        "Non-diag KKLT\nPoly249 Nc=8",
        "LS22 S9\n(pLVS AdS)",
    ]
    vals = [
        m_rows[0]["tau_str_f"],
        m_rows[6]["tau_str_f"],
        t1_dec[0]["u_exact_fibred_3mod"],
        t1_dec[1]["u_exact_fibred_3mod"],
        min(kklt[3]["tau_str"]),
        min(kklt[0]["tau_str"]),
        s_rows[8]["tau_str"],
    ]
    colors = ["#c5221f", "#c5221f", "#ea8600", "#1a73e8", "#137333", "#137333", "#9334e6"]
    y_pos = np.arange(len(labels))
    ax2.barh(y_pos, vals, color=colors, edgecolor="#222222", height=0.62)
    ax2.axvline(2.0, color="#111111", linestyle="--", linewidth=1.4, label="Unit stretch tau_str = 2")
    ax2.set_xscale("log")
    ax2.xaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax2.set_xlim(0.003, 1800.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.set_xlabel("Smallest string-frame 4-cycle volume tau_str = g_s * tau_min")
    ax2.set_title("B. Unit-stretch control across fibered IIB mechanisms", fontweight="bold")
    ax2.grid(True, axis="x", alpha=0.25)
    for y, val in zip(y_pos, vals):
        if 1.1 < val < 2.0:
            ax2.text(val * 0.86, y, f"{val:.3g}", va="center", ha="right", fontsize=8.5, fontweight="bold", color="#111111")
        else:
            ax2.text(val * 1.18, y, f"{val:.3g}", va="center", ha="left", fontsize=8.5, fontweight="bold")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95)

    fig.tight_layout(pad=1.4)
    out_paths = []
    for ext in ("png", "pdf"):
        p = FIG_DIR / f"fig1_plvs_vs_nondiag_kklt_control.{ext}"
        fig.savefig(p, dpi=300)
        out_paths.append(p)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: Non-diagonal KKLT spectra (left) & Tadpole budgets (right)
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    # Panel A: Minimum canonical m^2 L_AdS^2 across T4 KKLT benchmarks
    b_labels = [
        "Poly249\nNc=8, gs=0.25",
        "Poly249\nNc=8, gs=0.20",
        "Poly249\nE3, gs=0.25",
        "P4[12]\nNc=(4,16)",
        "P4[8]\nNc=(4,16)",
    ]
    min_m2 = [min(b["canonical_m2L2"]) for b in kklt]
    max_m2 = [max(b["canonical_m2L2"]) for b in kklt]
    x_pos = np.arange(len(b_labels))
    ax1.bar(x_pos - 0.18, min_m2, width=0.34, color="#137333", edgecolor="#222222", label="min(m^2 L_AdS^2)")
    ax1.bar(x_pos + 0.18, max_m2, width=0.34, color="#1a73e8", edgecolor="#222222", label="max(m^2 L_AdS^2)")
    ax1.set_yscale("log")
    ax1.set_ylim(120.0, 5.5e4)
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_fmt))
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(b_labels)
    ax1.set_ylabel("Canonical mass-squared m^2 L_AdS^2 (all > 0)")
    ax1.set_title("A. Non-diagonal KKLT 2*h11 spectra (strictly pos. Hessian)", fontweight="bold")
    ax1.grid(True, axis="y", alpha=0.25)
    for x, mn, b in zip(x_pos, min_m2, kklt):
        ax1.text(x - 0.18, mn * 1.18, f"{mn:.1f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95)

    # Panel B: Covering D3 tadpole budget vs X23G (2/3)*(h21_- + 1) threshold
    t5 = res["T5_chiral_d7_tadpole_and_link4_handoff"]
    x7 = t5["poly249_involutions"]["x7_flip"]
    x1 = t5["poly249_involutions"]["x1_flip"]
    o12 = t5["other_k3_fibered_orientifolds"]["p11226_12_z5_flip"]
    o8 = t5["other_k3_fibered_orientifolds"]["p11222_8_quadric"]

    t_labels = [
        "X23G\n(11,491)",
        "X23G\nApp. A",
        "Poly249\nx1-flip",
        "Poly249 x7\npost-rigid",
        "Poly249 x7\n3-stack",
        "Poly249 x7\nSO(8)",
        "P4[12]\nz5-flip",
        "P4[8]\nquadric",
    ]
    q_cov = [
        24.0,
        20.0,
        float(x1["Q_D3_cover_SO8"]),
        float(x7["remaining_cover_after_rigid"]),
        float(x7["Q_D3_cover_3stack"]),
        float(x7["Q_D3_cover_SO8"]),
        float(o12["Q_D3_cover_SO8"]),
        float(o8["Q_D3_cover_SO8"]),
    ]
    tc_req = [
        168.0,
        77.3333,
        x1["tc_cover_threshold_2_3"],
        x7["tc_cover_threshold_2_3"],
        x7["tc_cover_threshold_2_3"],
        x7["tc_cover_threshold_2_3"],
        o12["tc_cover_threshold_2_3"],
        o8["tc_cover_threshold_2_3"],
    ]
    xt = np.arange(len(t_labels))
    w = 0.36
    ax2.bar(xt - w / 2, q_cov, width=w, color="#1a73e8", edgecolor="#222222", label="Q_D3_cover budget")
    ax2.bar(xt + w / 2, tc_req, width=w, color="#d93025", alpha=0.82, edgecolor="#222222", label="(2/3)(h21_- + 1) TC inference")
    ax2.set_xticks(xt)
    ax2.set_xticklabels(t_labels, fontsize=7.5)
    ax2.set_ylabel("Covering-space D3 charge units")
    ax2.set_title("B. Covering D3 tadpole vs X23G refined TC inference", fontweight="bold")
    ax2.grid(True, axis="y", alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95)

    fig.tight_layout(pad=1.4)
    for ext in ("png", "pdf"):
        p = FIG_DIR / f"fig2_nondiag_kklt_spectra_and_tadpoles.{ext}"
        fig.savefig(p, dpi=300)
        out_paths.append(p)
    plt.close(fig)

    return out_paths


if __name__ == "__main__":
    paths = make_figures()
    for p in paths:
        print("Wrote:", p)
