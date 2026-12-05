"""Generate publication-quality 300-dpi Arial-only PNG + PDF figures for Wave 25 D1-direct.

Strict figure hygiene (COMMON_ADDENDUM Section C):
- Arial font only (verified via /opt/homebrew/bin/pdffonts -> ArialMT / Arial-BoldMT only).
- Zero '$' mathtext strings; plain-text Unicode labels and explicit plain-text log formatters.
- 300-dpi PNG + PDF pairs saved in exploratory/wave25_D_ikkt_su5_readiness/figures/.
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def _configure_arial() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.default": "regular",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
        }
    )


def _plain_log_tick(val: float, _pos: int) -> str:
    if val <= 0:
        return "0"
    exp = int(round(math.log10(val)))
    if abs(val - 10.0 ** exp) / max(1e-30, 10.0 ** exp) < 1e-6:
        return f"1e{exp}"
    return f"{val:.2g}"


def _plain_ms_tick(val: float, _pos: int) -> str:
    if val >= 1000:
        return f"{val / 1000.0:.1f} s"
    if val >= 1:
        return f"{val:.0f} ms"
    return f"{val:.2f} ms"


def make_all_figures() -> list[Path]:
    _configure_arial()
    cv = json.loads((ROOT / "cross_verify_24i_n2_to_n6.json").read_text(encoding="utf-8"))
    ns = [2, 3, 4, 5, 6]
    dims = [cv["per_N"][str(n)]["dim_M"] for n in ns]

    # --- Figure 1: Three-Engine Parity (N=2..6) and Per-Sweep Timing ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))

    log_24i = [max(1e-17, cv["per_N"][str(n)]["cross_24i_logpf_rel"]) for n in ns]
    grad_24i = [max(1e-17, cv["per_N"][str(n)]["cross_24i_grad_rel"]) for n in ns]
    phase_24i = [max(1e-17, cv["per_N"][str(n)]["cross_24i_phase_eq_abs"]) for n in ns]
    grad_torch = [max(1e-17, cv["per_N"][str(n)]["torch_fp64_grad_rel"]) for n in ns]
    hh_pr_phase = [max(1e-17, cv["per_N"][str(n)]["dual_pfaffian_hh_vs_pr_phase_abs"]) for n in ns]

    ax1.semilogy(ns, log_24i, "o-", color="#1b9e77", lw=1.8, ms=6, label="Octonion vs 24I: log|Pf| rel")
    ax1.semilogy(ns, grad_24i, "s-", color="#d95f02", lw=1.8, ms=6, label="Octonion vs 24I: force rel")
    ax1.semilogy(ns, phase_24i, "^-", color="#7570b3", lw=1.8, ms=6, label="Octonion vs 24I: phase |dw|")
    ax1.semilogy(ns, grad_torch, "D--", color="#e7298a", lw=1.5, ms=5, label="PyTorch FP64 vs CPU: force rel")
    ax1.semilogy(ns, hh_pr_phase, "v:", color="#66a61e", lw=1.5, ms=5, label="Householder vs Parlett-Reid: |dw|")
    ax1.axhline(1e-11, color="#444444", ls="--", lw=1.2, label="Frozen gate tolerance (1e-11)")
    ax1.set_xticks(ns)
    ax1.set_xticklabels([f"SU({n})\nD={d}" for n, d in zip(ns, dims)])
    ax1.set_ylim(1e-17, 1e-9)
    ax1.yaxis.set_major_formatter(FuncFormatter(_plain_log_tick))
    ax1.set_ylabel("Maximum residual (floor 1e-17 for exact 0)")
    ax1.set_title("Three-Engine Representation Parity (N = 2..6)", fontweight="bold")
    ax1.grid(True, which="major", ls=":", alpha=0.5)
    ax1.legend(loc="upper left", frameon=True, fontsize=7.8, ncol=1)

    t_ours = [cv["per_N"][str(n)]["timing_ms"]["ours_lu_solve_11step_plus_pf"] for n in ns]
    t_zgetri = [cv["per_N"][str(n)]["timing_ms"]["model24i_zgetri_11step_plus_pf"] for n in ns]
    t_torch1 = [cv["per_N"][str(n)]["timing_ms"]["torch_cpu_fp64_11step_force_per_chain"]["1"] for n in ns]
    # Dense cubic reference anchored at N=4 zgetri
    d4 = float(dims[2])
    t4_z = t_zgetri[2]
    t_cubic = [t4_z * ((float(d) / d4) ** 3) for d in dims]

    ax2.loglog(dims, t_ours, "o-", color="#1f78b4", lw=1.8, ms=6, label="Octonion lu_solve (11-step + Pf)")
    ax2.loglog(dims, t_zgetri, "s-", color="#e31a1c", lw=2.0, ms=6, label="24I zgetri (11-step + Pf)")
    ax2.loglog(dims, t_torch1, "D--", color="#ff7f00", lw=1.5, ms=5, label="PyTorch CPU FP64 B=1 (11-step)")
    ax2.loglog(dims, t_cubic, "k:", lw=1.4, label="Dense cubic D^3 ref (anchored SU(4))")
    ax2.set_xticks(dims)
    ax2.set_xticklabels([f"{d}\n(N={n})" for n, d in zip(ns, dims)])
    ax2.xaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_ms_tick))
    ax2.yaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.set_ylim(0.5, 3500)
    ax2.set_xlabel("Fermion matrix dimension D = 16(N^2 - 1)")
    ax2.set_ylabel("Wall time per 11-step sweep (2 threads)")
    ax2.set_title("Local CPU Sweep Cost vs Matrix Dimension", fontweight="bold")
    ax2.annotate(
        "SU(6) cache cliff\nq_56 = 4.07",
        xy=(550, t_zgetri[4]),
        xytext=(135, 900),
        arrowprops={"arrowstyle": "->", "color": "#b2182b", "lw": 1.3},
        fontsize=8.5,
        color="#b2182b",
        fontweight="bold",
    )
    ax2.grid(True, which="major", ls=":", alpha=0.5)
    ax2.legend(loc="lower right", frameon=True)

    fig.tight_layout()
    out1_png = HERE / "fig1_three_engine_parity.png"
    out1_pdf = HERE / "fig1_three_engine_parity.pdf"
    fig.savefig(out1_png, dpi=300)
    fig.savefig(out1_pdf)
    plt.close(fig)

    # --- Figure 2: Empirical Scaling Exponents (L2 Cache Cliff) & Spark GB10 Roofline ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))

    steps = ["N2_to_N3", "N3_to_N4", "N4_to_N5", "N5_to_N6"]
    labels = ["SU(2)->SU(3)\n48->128", "SU(3)->SU(4)\n128->240", "SU(4)->SU(5)\n240->384", "SU(5)->SU(6)\n384->560"]
    q_ours = [cv["scaling_exponents"][s]["ours_q"] for s in steps]
    q_zgetri = [cv["scaling_exponents"][s]["model24i_zgetri_q"] for s in steps]
    x_pos = np.arange(len(steps))
    width = 0.34

    b1 = ax1.bar(x_pos - width / 2, q_ours, width, color="#1f78b4", label="Octonion lu_solve")
    b2 = ax1.bar(x_pos + width / 2, q_zgetri, width, color="#e31a1c", label="24I zgetri")
    ax1.axhline(3.0, color="#222222", ls="--", lw=1.3, label="Dense cubic exponent (q = 3.0)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.08, f"{h:.2f}", ha="center", va="bottom", fontsize=8)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(labels)
    ax1.set_ylim(0, 4.7)
    ax1.set_ylabel("Empirical scaling exponent q in t ~ D^q")
    ax1.set_title("Sub-Cubic to Super-Cubic L2 Cache Cliff", fontweight="bold")
    ax1.grid(True, axis="y", ls=":", alpha=0.5)
    ax1.legend(loc="upper left", frameon=True)

    # Panel 2: Measured CPU vs Analytic GB10 Roofline (clearly labelled ROOFLINE_ESTIMATE)
    roof = cv["gb10_roofline_spec"]["per_N_memory_and_flops"]
    t_roof_500 = [roof[str(n)]["roofline_ms_at_500gflops_eff"] for n in ns]
    t_roof_100 = [roof[str(n)]["roofline_ms_at_100gflops_eff"] for n in ns]
    mat_mb = [roof[str(n)]["single_matrix_complex128_mb"] for n in ns]

    ax2.semilogy(ns, t_zgetri, "s-", color="#e31a1c", lw=2.0, ms=6, label="Measured CPU zgetri (2 thr)")
    ax2.semilogy(ns, t_ours, "o-", color="#1f78b4", lw=1.6, ms=5, label="Measured CPU lu_solve (2 thr)")
    ax2.fill_between(
        ns,
        t_roof_500,
        t_roof_100,
        color="#33a02c",
        alpha=0.22,
        label="GB10 FP64 ROOFLINE_ESTIMATE (100-500 GF/s eff)",
    )
    ax2.semilogy(ns, t_roof_500, "^--", color="#33a02c", lw=1.3, ms=5)
    ax2.semilogy(ns, t_roof_100, "v--", color="#33a02c", lw=1.3, ms=5)
    ax2.set_xticks(ns)
    ax2.set_xticklabels([f"SU({n})\n{mb:.2f} MB" for n, mb in zip(ns, mat_mb)])
    ax2.yaxis.set_major_formatter(FuncFormatter(_plain_ms_tick))
    ax2.yaxis.set_minor_formatter(FuncFormatter(lambda _v, _p: ""))
    ax2.set_ylabel("Time per 11-step sweep (log scale)")
    ax2.set_title("CPU Measured vs GB10 Roofline (Not GPU Measured)", fontweight="bold")
    ax2.grid(True, which="major", ls=":", alpha=0.5)
    ax2.legend(loc="lower right", frameon=True, fontsize=8.0)

    fig.tight_layout()
    out2_png = HERE / "fig2_scaling_and_gb10_roofline.png"
    out2_pdf = HERE / "fig2_scaling_and_gb10_roofline.pdf"
    fig.savefig(out2_png, dpi=300)
    fig.savefig(out2_pdf)
    plt.close(fig)

    return [out1_png, out1_pdf, out2_png, out2_pdf]


if __name__ == "__main__":
    paths = make_all_figures()
    for p in paths:
        print(f"Wrote {p.name} ({p.stat().st_size} bytes)")
