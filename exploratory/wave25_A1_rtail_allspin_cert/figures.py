"""Wave 25 A1-Rtail-AllSpin: Generate 300-dpi Arial-only publication figures (PNG + PDF)."""
from __future__ import annotations

import json
import math
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from flint import arb, ctx

from t2_global_cinf_arb import C0_arb, hankel_env_params_arb

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"

# Strict Arial-only styling (zero DejaVu, zero Computer Modern, zero STIX)
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def make_fig1(t4: dict) -> list[Path]:
    """Fig 1: Region II all-spin margin ratio landscape (c1=28.01) + 12/12 finite-l Arb soundness checks."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=300)

    r2801 = t4["per_rung"]["2801/100"]
    prof1 = r2801["ig1_details"]["b_margin_profile"]
    prof2 = r2801["ig2_details"]["b_margin_profile"]

    b1 = np.array([p["b_mid"] for p in prof1])
    y1 = np.array([p["ratio_lower"] for p in prof1])
    b2 = np.array([p["b_mid"] for p in prof2])
    y2 = np.array([p["ratio_lower"] for p in prof2])

    ax1.axhspan(1.0, 200.0, color="#e8f5e9", alpha=0.55, zorder=0)
    ax1.axhline(1.0, color="#b71c1c", linestyle="--", linewidth=1.2, label="Certification floor (margin = 1.0)", zorder=2)
    ax1.loglog(b1, y1, color="#1565c0", linewidth=2.0, label="Ig1 (even l >= 202, q = 1)", zorder=3)
    ax1.loglog(b2, y2, color="#e65100", linewidth=2.0, label="Ig2 (all l >= 201, q = 4 convex)", zorder=3)

    i1_min = int(np.argmin(y1))
    i2_min = int(np.argmin(y2))
    ax1.scatter([b1[i1_min]], [y1[i1_min]], color="#1565c0", s=36, zorder=5)
    ax1.scatter([b2[i2_min]], [y2[i2_min]], color="#e65100", s=36, zorder=5)
    ax1.annotate(
        f"Ig1 min: {r2801['ig1_min_margin_ratio_float']:.2f}x\n(b ~ {b1[i1_min]:.1f})",
        xy=(b1[i1_min], y1[i1_min]),
        xytext=(58.0, 22.0),
        fontsize=8.0,
        color="#0d47a1",
        arrowprops={"arrowstyle": "->", "color": "#1565c0", "lw": 0.9},
    )
    ax1.annotate(
        f"Ig2 min: {r2801['ig2_min_margin_ratio_float']:.2f}x\n(b ~ {b2[i2_min]:.1f})",
        xy=(b2[i2_min], y2[i2_min]),
        xytext=(115.0, 0.62),
        fontsize=8.0,
        color="#bf360c",
        arrowprops={"arrowstyle": "->", "color": "#e65100", "lw": 0.9},
    )
    ax1.set_xlim(10, 2000)
    ax1.set_ylim(0.5, 180)
    ax1.set_xlabel("Impact-parameter scale b = 2 nu alpha (log scale)")
    ax1.set_ylabel("Certified all-nu margin ratio N_min(b) / D_max(b)")
    ax1.set_title("A. Region II Uniform Margin Ratio (c1 = 28.01, forall l > 200)")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Direct 45-digit Arb spot checks vs certified analytic lower bounds
    spots = t4["spot_checks"]
    idx = np.arange(len(spots))
    true_vals = np.array([float(s["true_value_mid"]) for s in spots])
    lb_vals = np.array([float(s["certified_lower_bound"]) for s in spots])
    labels = [f"{s['kind']} l={s['ell']}\nx={s['x']}" for s in spots]

    ax2.axvline(5.5, color="#757575", linestyle=":", linewidth=1.0)
    for k in range(len(spots)):
        col = "#1565c0" if spots[k]["kind"] == "Ig1" else "#e65100"
        ax2.plot([k, k], [lb_vals[k], true_vals[k]], color=col, linewidth=1.3, alpha=0.65, zorder=2)
    ax2.semilogy(idx, true_vals, "o", color="#1b5e20", markersize=5.5, label="Direct 45-digit Arb true value", zorder=4)
    ax2.semilogy(
        idx, lb_vals, "^", color="#d84315", markerfacecolor="white", markeredgewidth=1.4, markersize=5.8,
        label="Certified analytic lower bound (> 0)", zorder=5,
    )
    ax2.set_xticks(idx)
    ax2.set_xticklabels(labels, fontsize=7.0, rotation=40, ha="right")
    ax2.set_ylim(5e-6, 4.5e-1)
    ax2.set_ylabel("m^4 Lambda_1[Ig_i](l, x; c1 = 28.01)")
    ax2.set_title("B. Direct 45-Digit Arb Soundness Checks (12/12 Pass)")
    ax2.grid(True, which="major", axis="y", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout(pad=1.4)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths = [
        FIG_DIR / "fig1_rtail_allspin_margin_landscape.png",
        FIG_DIR / "fig1_rtail_allspin_margin_landscape.pdf",
    ]
    for p in paths:
        fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return paths


def make_fig2(t2: dict, t3: dict, t4: dict) -> list[Path]:
    """Fig 2: Multi-rung margin summary (Region I & II) + c1=28.01 vs refuted c1=28.0033 trough."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=300)

    rungs = ["2801/100", "281/10", "29", "30"]
    rung_labels = ["28.01", "28.1", "29", "30"]
    x = np.arange(len(rungs))
    w = 0.19

    r1_ig1 = [t3["per_rung"][r]["ig1_min_margin_ratio_float"] for r in rungs]
    r1_ig2 = [t3["per_rung"][r]["ig2_min_margin_ratio_float"] for r in rungs]
    r2_ig1 = [t4["per_rung"][r]["ig1_min_margin_ratio_float"] for r in rungs]
    r2_ig2 = [t4["per_rung"][r]["ig2_min_margin_ratio_float"] for r in rungs]

    ax1.axhline(1.0, color="#b71c1c", linestyle="--", linewidth=1.2, label="Certification floor (1.0)", zorder=2)
    b_a = ax1.bar(x - 1.5 * w, r1_ig1, width=w, color="#1565c0", label="Region I: Ig1 [3/20, 1]", zorder=3)
    b_b = ax1.bar(x - 0.5 * w, r1_ig2, width=w, color="#42a5f5", label="Region I: Ig2 [3/20, 1]", zorder=3)
    b_c = ax1.bar(x + 0.5 * w, r2_ig1, width=w, color="#2e7d32", label="Region II: Ig1 (0, 3/20]", zorder=3)
    b_d = ax1.bar(x + 1.5 * w, r2_ig2, width=w, color="#ef6c00", label="Region II: Ig2 (0, 3/20]", zorder=3)

    for bars in (b_a, b_b, b_c, b_d):
        for rect in bars:
            h = rect.get_height()
            ax1.text(
                rect.get_x() + rect.get_width() / 2.0,
                h * 1.06,
                f"{h:.2f}",
                ha="center",
                va="bottom",
                fontsize=6.8,
                rotation=0,
            )

    ax1.set_yscale("log")
    ax1.set_ylim(0.7, 55.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"c1 = {lbl}" for lbl in rung_labels])
    ax1.set_ylabel("Certified minimum margin ratio (log scale)")
    ax1.set_title("A. Certified All-Spin Margins Across All 4 Frozen Rungs")
    ax1.grid(True, which="major", axis="y", linestyle=":", alpha=0.45)
    ax1.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", framealpha=0.92, fontsize=7.6)

    # Panel B: b^3 * C_inf(b; c1) on zoomed trough window b in [270, 345] (240 smooth points, zero aliasing!)
    old_dps = ctx.dps
    ctx.dps = 25
    try:
        bs = np.linspace(270.0, 345.0, 240)
        c_pos = arb(2801) / arb(100)
        c_neg = arb(280033) / arb(10000)
        A3, A5, A7, ad = hankel_env_params_arb(c_pos)
        s2p = (arb(2) / arb.pi()).sqrt()

        y_pos = []
        y_neg = []
        y_env = []
        for bv in bs:
            ba = arb(f"{bv:.6f}")
            u = arb(1) / ba
            y_pos.append(float(((ba**3) * C0_arb(ba, c_pos, T_cut=60.0)).mid()))
            y_neg.append(float(((ba**3) * C0_arb(ba, c_neg, T_cut=60.0)).mid()))
            env_v = (
                A3
                + A5 * (u**2)
                + A7 * (u**4)
                - s2p
                * (
                    ad[0] * arb(6) * (u ** (arb(3) / arb(2)))
                    + ad[1] * arb(24) * (u ** (arb(5) / arb(2)))
                    + ad[2] * arb(120) * (u ** (arb(7) / arb(2)))
                    + ad[3] * arb(720) * (u ** (arb(9) / arb(2)))
                )
            )
            y_env.append(float(env_v.lower()))
    finally:
        ctx.dps = old_dps

    ax2.axhline(0.0, color="#212121", linestyle="-", linewidth=1.0, zorder=2)
    ax2.plot(bs, y_pos, color="#1565c0", linewidth=1.7, label="c1 = 28.01 (certified > 0)", zorder=4)
    ax2.plot(bs, y_env, color="#1565c0", linestyle="--", linewidth=1.4, alpha=0.9, label="c1 = 28.01 Hankel lower envelope", zorder=5)
    ax2.plot(bs, y_neg, color="#c62828", linewidth=1.5, alpha=0.9, label="c1 = 28.0033 (refuted negative)", zorder=3)

    b_wit = float(t2["c1_280033_witness"]["b"])
    y_wit = float(t2["c1_280033_witness"]["b3_C0_mid"])
    ax2.scatter([b_wit], [y_wit], color="#b71c1c", s=44, zorder=6)
    ax2.annotate(
        f"Refuted witness: b = {b_wit:.2f}\nb^3 C_inf = {y_wit:.3e} < 0",
        xy=(b_wit, y_wit),
        xytext=(314.0, -0.056),
        fontsize=7.8,
        color="#b71c1c",
        arrowprops={"arrowstyle": "->", "color": "#b71c1c", "lw": 0.9},
    )
    ax2.set_xlim(270, 345)
    ax2.set_ylim(-0.072, 0.36)
    ax2.set_xlabel("Impact-parameter scale b")
    ax2.set_ylabel("b^3 C_inf(b; c1)")
    ax2.set_title("B. Sharp Threshold: c1 = 28.01 Certified vs 28.0033 Refuted")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)

    fig.tight_layout(pad=1.4)
    paths = [
        FIG_DIR / "fig2_multirung_certification_and_refutation.png",
        FIG_DIR / "fig2_multirung_certification_and_refutation.pdf",
    ]
    for p in paths:
        fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return paths


def run_figures() -> dict:
    t2 = json.loads((RESULTS_DIR / "t2_results.json").read_text(encoding="utf-8"))
    t3 = json.loads((RESULTS_DIR / "t3_results.json").read_text(encoding="utf-8"))
    t4 = json.loads((RESULTS_DIR / "t4_results.json").read_text(encoding="utf-8"))
    p1 = make_fig1(t4)
    p2 = make_fig2(t2, t3, t4)
    return {"figures": [str(p.relative_to(HERE)) for p in (p1 + p2)]}


if __name__ == "__main__":
    out = run_figures()
    print("FIGURES GENERATED:", out["figures"])
