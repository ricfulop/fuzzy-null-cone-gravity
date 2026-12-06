#!/usr/bin/env python3
"""Generate 300-dpi Arial-only PNG and PDF figure for Wave 25 X-D1 audit (P2/P3)."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RES_PATH = HERE / "results" / "audit_p1_p3.json"
FIG_DIR = HERE / "figures"


def _strict(val: str) -> None:
    raise ValueError(f"non-JSON constant {val}")


def main() -> None:
    data = json.loads(RES_PATH.read_text(encoding="utf-8"), parse_constant=_strict)
    p2 = data["P2"]
    p3 = data["P3"]

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "text.color": "#111111",
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: D(N) vs per-sweep CPU cost and SU(5) extrapolations
    dims_measured = np.array([48.0, 128.0, 240.0])
    costs_measured = np.array(
        [
            p2["sweep_costs_s"]["su2"],
            p2["sweep_costs_s"]["su3"],
            p2["sweep_costs_s"]["su4_spread"],
        ]
    )
    ax1.plot(dims_measured, costs_measured, "o-", color="#1f4e78", lw=2.0, ms=6.5, label="Measured 24I spread ladder (N=2..4)")
    ax1.plot([240.0], [p2["sweep_costs_s"]["su4_commuting"]], "s", color="#2a9d8f", ms=6.5, label="Measured 24I commuting (N=4)")

    d_grid = np.linspace(240.0, 384.0, 40)
    c4 = p2["sweep_costs_s"]["su4_spread"]
    ax1.plot(d_grid, c4 * (d_grid / 240.0) ** 3.0, "--", color="#b22222", lw=1.6, label="Dense D-cubic (q=3.0: 0.623 s)")
    ax1.plot(d_grid, c4 * (d_grid / 240.0) ** p2["exponents"]["q34_spread"], "-", color="#d97706", lw=1.6, label="Central D-law (q34=2.45: 0.481 s)")
    ax1.plot([240.0, 384.0], [c4, p2["c5_s_per_sweep"]["N_law_planning_cubic"]], ":", color="#6b7280", lw=1.8, label="Planning N-cubic (5/4)^3 (0.297 s)")
    ax1.scatter(
        [384.0, 384.0, 384.0],
        [
            p2["c5_s_per_sweep"]["D_law_dense_cubic"],
            p2["c5_s_per_sweep"]["D_law_q34_spread_central"],
            p2["c5_s_per_sweep"]["N_law_planning_cubic"],
        ],
        color=["#b22222", "#d97706", "#6b7280"],
        zorder=5,
        s=36,
    )
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xticks([48, 128, 240, 384])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_yticks([0.01, 0.03, 0.1, 0.3, 0.6])
    ax1.get_yaxis().set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
    ax1.minorticks_off()
    ax1.set_xlabel("Fermion matrix dimension D = 16(N^2 - 1)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("Per-sweep CPU time (s)", fontsize=10, fontweight="bold")
    ax1.set_title("A. SU(2)-SU(4) Ladder and SU(5) Cost Laws", fontsize=10.5, fontweight="bold", pad=8)
    ax1.grid(True, linestyle=":", alpha=0.4)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel B: SNR sensitivity under assumed sd=0.751 vs worst-case sd_max=sqrt(1-phi5^2)=0.920
    labels = [
        "20-min 7-15\nDense",
        "20-min 7-15\nCentral",
        "40-min 7-15\nDense",
        "40-min 7-15\nCentral",
    ]
    snr_assumed = [
        p3["pilot_20min_under_sdmax"]["dense_7_15_snr_assumed_sd"],
        next(
            r["snr"]
            for r in p2["pilot_rows_7_15"]
            if r["cost_law"] == "D_law_q34_spread_central" and r["tau_scenario"] == "measured_su4_spread"
        ),
        p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_snr"] * (p3["variance_models"]["sd_real_worst_case_sqrt_1_minus_phi5sq"] / p3["variance_models"]["sd_assumed_by_d959b63"]),
        p3["pilot_40min_single_setting_under_sdmax"]["central_7_15_snr"] * (p3["variance_models"]["sd_real_worst_case_sqrt_1_minus_phi5sq"] / p3["variance_models"]["sd_assumed_by_d959b63"]),
    ]
    snr_sdmax = [
        p3["pilot_20min_under_sdmax"]["dense_7_15_snr_sdmax"],
        p3["pilot_20min_under_sdmax"]["central_7_15_snr"],
        p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_snr"],
        p3["pilot_40min_single_setting_under_sdmax"]["central_7_15_snr"],
    ]

    x = np.arange(len(labels))
    width = 0.34
    b1 = ax2.bar(x - width / 2, snr_assumed, width, color="#3b82f6", label="d959b63 assumed sd = 0.751")
    b2 = ax2.bar(x + width / 2, snr_sdmax, width, color="#dc2626", label="24I worst-case sd_max = 0.920")
    ax2.axhline(5.0, color="#111111", linestyle="--", lw=1.4, label="PASS threshold (SNR = 5.0)")
    for bars, is_sdmax in ((b1, False), (b2, True)):
        for bar in bars:
            h = bar.get_height()
            if is_sdmax and 4.0 < h < 5.0:
                ax2.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h - 0.55,
                    f"{h:.2f}",
                    ha="center",
                    va="center",
                    fontsize=8.0,
                    fontweight="bold",
                    color="white",
                )
            else:
                ax2.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h + 0.18,
                    f"{h:.2f}",
                    ha="center",
                    va="bottom",
                    fontsize=7.8,
                )

    ax2.annotate(
        "Flips QUALIFIES -> MARGINAL",
        xy=(0.17, snr_sdmax[0] - 0.85),
        xytext=(0.15, 1.55),
        ha="center",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#fef2f2", "edgecolor": "#991b1b", "lw": 0.9},
        arrowprops={"arrowstyle": "->", "color": "#991b1b", "lw": 1.2},
        fontsize=7.6,
        fontweight="bold",
        color="#991b1b",
    )
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylim(0.0, 11.8)
    ax2.set_ylabel("Projected phase SNR at SU(4) tau = 5.81", fontsize=10, fontweight="bold")
    ax2.set_title("B. Pilot SNR Flip Under Exact Unit-Modulus Variance", fontsize=10.5, fontweight="bold", pad=8)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.4)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.tight_layout()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "xd1_su5_readiness_audit.png"
    pdf_path = FIG_DIR / "xd1_su5_readiness_audit.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
