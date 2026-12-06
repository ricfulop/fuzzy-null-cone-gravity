"""X24P figures (Arial only, plain-text tick labels, 300-dpi PNG plus PDF).

    python3 figures.py             # reads results/analysis.json, writes figures/*.png|pdf
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.formatter.use_mathtext": False, "mathtext.default": "regular",
                     "axes.unicode_minus": False, "svg.fonttype": "none"})
COL = {"spread": "#1f77b4", "near-commuting": "#d62728", "pooled": "#444444", "audit": "#2ca02c"}


def plain(v, _pos=None):
    if v == 0:
        return "0"
    if abs(v) >= 1 or abs(v) < 1e-3:
        return f"{v:g}"
    return f"{v:.3g}"


def logaxis(ax, which="y"):
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_formatter(FuncFormatter(plain))
    axis.set_minor_formatter(NullFormatter())


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=300, metadata={"CreationDate": None} if ext == "pdf" else None)
    plt.close(fig)


def radial(a):
    bins = a["probe_c"]["radial_bins"]
    x = list(range(len(bins)))
    labels = [f"{int(b['quantiles'][0] * 100)}-{int(b['quantiles'][1] * 100)}%" for b in bins]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for s in ("spread", "near-commuting", "pooled"):
        axes[0].plot(x, [b[s]["phase_re"] for b in bins], "o-", color=COL[s], label=s, ms=4)
        axes[1].plot(x, [b[s]["commutator_ratio"] for b in bins], "o-", color=COL[s], label=s, ms=4)
    axes[0].set_ylabel("mean Re w in bin")
    axes[1].set_ylabel("mean S_B / (N r2)^2 in bin")
    for ax in axes:
        ax.set_xticks(x, labels)
        ax.set_xlabel("pooled radius quantile bin (24P production)")
    axes[0].axhline(0, color="0.7", lw=0.6)
    axes[0].legend(frameon=False, fontsize=7)
    axes[0].set_title("Probe C: phase rises with radius", fontsize=9)
    axes[1].set_title("large radius = small commutator ratio", fontsize=9)
    fig.tight_layout()
    save(fig, "radial_stratification")


def refinement(a):
    b = a["probe_b"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    lv = [1, 2, 4]
    for t in b["trajectories"]:
        c = COL["near-commuting"] if t["kind"] == "high" else COL["spread"]
        axes[0].plot(lv, [max(abs(v), 1e-6) for v in t["dH"]], "-", color=c, alpha=0.45, lw=0.8)
        axes[1].plot(lv, t["max_inc"], "-", color=c, alpha=0.45, lw=0.8)
    ref = [b["median_abs_dH_control"][0] / s ** 2 for s in lv]
    axes[0].plot(lv, ref, "k--", lw=1, label="eps^2 slope (control median)")
    axes[0].plot([], [], color=COL["near-commuting"], label="high-jump (node increment > pi/2)")
    axes[0].plot([], [], color=COL["spread"], label="control")
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    logaxis(axes[0], "y")
    logaxis(axes[0], "x")
    axes[0].set_xticks(lv, ["eps", "eps/2", "eps/4"])
    axes[0].set_ylabel("|dH| of re-integrated trajectory")
    axes[0].legend(frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.5, loc="lower left")
    axes[0].set_title("Probe B: energy error vs step", fontsize=9)
    axes[1].axhline(3.14159 / 2, color="0.5", ls=":", lw=0.8)
    axes[1].set_xscale("log")
    logaxis(axes[1], "x")
    axes[1].set_xticks(lv, ["eps", "eps/2", "eps/4"])
    axes[1].set_ylabel("max phase increment between nodes (rad)")
    axes[1].set_title("node increment shrinks with step", fontsize=9)
    fig.tight_layout()
    save(fig, "step_refinement")


def phases(a):
    st = a["probe_c"]["starts"]
    pd = a["probe_d"]
    rows = [("24P spread", st["spread"]["doubled"]["observables"]["phase_modulus"], COL["spread"]),
            ("24P near-commuting", st["near-commuting"]["doubled"]["observables"]["phase_modulus"], COL["near-commuting"]),
            ("24P pooled", a["probe_c"]["pooled_phase_modulus_doubled"], COL["pooled"])]
    if pd.get("phase_modulus"):
        rows.append(("X24P independent chain", pd["phase_modulus"], COL["audit"]))
    e = a["probe_e"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for i, (lab, (m, s), c) in enumerate(rows):
        axes[0].errorbar([m], [i], xerr=[s], fmt="o", color=c, capsize=3, ms=4)
    f2 = e["fits"]["24p_only"]["F2"]["pred"]["5"]
    f3 = e["fits"]["24p_only"]["F3"]["pred"]["5"]
    axes[0].axvline(f2, color="0.4", ls="--", lw=0.8)
    axes[0].axvline(f3, color="0.4", ls=":", lw=0.8)
    axes[0].text(f2, -0.45, " F2 refit", fontsize=7, color="0.3")
    axes[0].text(f3, 0.0, "F3 ", fontsize=7, color="0.3", ha="right")
    axes[0].set_ylim(-0.6, len(rows) - 0.5)
    axes[0].set_yticks(range(len(rows)), [r[0] for r in rows])
    axes[0].set_xlabel("|<w>| at SU(5), doubled-block SE")
    title = "SU(5) phase modulus" if pd.get("phase_modulus") else "SU(5) phase modulus (Probe D blocked)"
    axes[0].set_title(title, fontsize=9)
    an = e["anchors"]
    pts = [(3, an["N3_real_sign"]), (4, an["N4"]), (5, an["N5_24p_doubled_pool"])]
    if pd.get("phase_modulus"):
        pts.append((5.08, pd["phase_modulus"]))
    for N, (m, s) in pts:
        axes[1].errorbar([N * N if N != 5.08 else 25.6], [m], yerr=[s], fmt="o",
                         color=COL["audit"] if N == 5.08 else "k", capsize=3, ms=4)
    xs = list(range(5, 66))
    for tag, ls in (("F1", "-."), ("F2", "--"), ("F3", ":")):
        f = e["fits"]["pooled"][tag]
        import math
        axes[1].plot(xs, [math.exp(f["intercept"] + f["slope"] * (x - 4)) for x in xs], ls, color="0.4", lw=0.8, label=tag)
    axes[1].set_yscale("log")
    logaxis(axes[1], "y")
    axes[1].set_xlabel("N squared")
    axes[1].set_ylabel("|<w>| (N = 3: real sign)")
    axes[1].legend(frameon=False, fontsize=7)
    axes[1].set_title("multi-N decay and refits", fontsize=9)
    fig.tight_layout()
    save(fig, "phase_and_scaling")


def main():
    FIG.mkdir(exist_ok=True)
    a = json.loads((HERE / "results" / "analysis.json").read_text())
    radial(a)
    refinement(a)
    phases(a)
    print(sorted(p.name for p in FIG.iterdir()))


if __name__ == "__main__":
    main()
