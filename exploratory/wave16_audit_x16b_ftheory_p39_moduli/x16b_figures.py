"""Figure for Audit X16B: the stretched-cone window, the convention table and the GKSW c3 ratio.

Reads x16b_control.json (written by reproduce.py). Arial only, no mathtext, 300-dpi PNG plus PDF.
    python3 x16b_figures.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
plt.rcParams.update({
    "font.family": "Arial", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.3,
    "axes.formatter.use_mathtext": False, "text.usetex": False, "mathtext.default": "regular",
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
})
BLUE, ORANGE, GREEN, GREY, RED = "#0072B2", "#E69F00", "#009E73", "#7f7f7f", "#D55E00"


def plain(v, _pos=None):
    if v >= 1:
        return f"{v:g}"
    return f"{v:.3g}"


def main():
    d = json.loads((HERE / "x16b_control.json").read_text())
    ex = d["exact"]
    tau_star = float(ex["tauK_star"])
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)

    # (a) max-min curve area vs alpha^-1 = tau_K
    ax = axes[0]
    taus = [5 + 0.5 * i for i in range(191)]
    ax.axvspan(24, 26, color=ORANGE, alpha=0.25, lw=0, label="matching window 24-26")
    ax.plot(taus, [math.sqrt(t / tau_star) for t in taus], color=BLUE, lw=1.3,
            label="exact sqrt(tau_K / 84)")
    nm = d["maxmin_numeric"]
    ax.plot([m["tau"] for m in nm], [m["numeric_maxmin"] for m in nm], "o", ms=3.5, mfc="white", mec="black",
            mew=0.8, label="SLSQP, 60 starts")
    ax.axhline(1.0, color=GREY, ls="--", lw=0.8)
    ax.text(6, 1.02, "unit stretch c = 1", color=GREY, fontsize=6.3, va="bottom")
    ax.annotate("tau_K = 84", xy=(84, 1.0), xytext=(60, 0.62), fontsize=6.3,
                arrowprops=dict(arrowstyle="->", lw=0.6))
    w26 = next(w for w in ex["window"] if w["alpha_inv"] == "26")
    ax.annotate(f"c_max(26) = {w26['cmax']:.4f}\nexp(-2 pi c) = {w26['worldsheet_factor']:.3f}",
                xy=(26, w26["cmax"]), xytext=(34, 0.36), fontsize=6.3, arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel("alpha^-1 = tau_K  (Einstein frame, l_s units)")
    ax.set_ylabel("largest min curve area  (l_s^2)")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.02), frameon=False, handlelength=1.6)
    ax.text(-0.2, 1.04, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")

    # (b) required alpha^-1 for c = 1 under each convention
    ax = axes[1]
    conv = [("E: Einstein, tr_f = 1/2", tau_star, BLUE),
            ("S / E': string frame, g_s = 0.3", tau_star / 0.3, BLUE),
            ("S / E': string frame, g_s = 0.1", tau_star / 0.1, BLUE),
            ("Q / Q': QSM g^2 = 2/vol", 2 * math.pi * tau_star, BLUE),
            ("M: mixed units, A >= alpha'", tau_star / (4 * math.pi ** 2) ** 2, RED),
            ("divisor criterion tau_D >= 1 (num.)", d["divisor_criterion_numeric"][0]["best"]["tauK"], GREEN)]
    ys = list(range(len(conv)))[::-1]
    ax.axvspan(24, 26, color=ORANGE, alpha=0.25, lw=0)
    for y, (lab, v, col) in zip(ys, conv):
        ax.barh(y, v, color=col, height=0.6, left=0.01)
        ax.text(v * 1.15, y, f"{v:.3g}", va="center", fontsize=6.3)
    ax.set_xscale("log")
    ax.set_xlim(0.01, 5000)
    ax.text(25, len(conv) - 0.45, "24-26", color="#b07800", fontsize=6.0, ha="center")
    ax.xaxis.set_major_locator(FixedLocator([0.01, 0.1, 1, 10, 100, 1000]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.set_yticks(ys)
    ax.set_yticklabels([c[0] for c in conv], fontsize=6.0)
    ax.set_xlabel("smallest alpha^-1 compatible with the criterion")
    ax.text(-0.95, 1.04, "b", transform=ax.transAxes, fontsize=9, fontweight="bold")

    # (c) GKSW c3 ratio infimum vs tau
    ax = axes[2]
    ts = [10 + i for i in range(91)]
    for lab, s2, col in (("s = 1", 1.0, ORANGE), ("s = 2 pi (16B)", 4 * math.pi ** 2, BLUE),
                         ("s = (2 pi)^2 (X16B)", 16 * math.pi ** 4, GREEN)):
        ax.plot(ts, [45 / (8 * s2 * t) for t in ts], color=col, lw=1.3)
        below = s2 == 1.0  # keep the s = 1 label clear of the threshold line
        ax.text(98, 45 / (8 * s2 * 98) * (0.5 if below else 2.3), lab, color=col, fontsize=6.3, ha="right",
                va="top" if below else "bottom")
    ax.axhline(0.2, color=GREY, ls="--", lw=0.8)
    ax.text(98, 0.26, "control threshold 0.2", color=GREY, fontsize=6.3, ha="right")
    ax.axvspan(24, 26, color=ORANGE, alpha=0.25, lw=0)
    for g in d["gks"]:
        if g["tau"] == 26:
            for v in (g["s_1"], g["s_2pi"], g["s_4pi2"]):
                ax.plot([26], [v], "o", ms=3, mfc="white", mec="black", mew=0.8)
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 2)
    ax.yaxis.set_major_locator(FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: {1e-5: "0.00001", 1e-4: "0.0001"}.get(v, plain(v))))
    ax.set_xlim(10, 100)
    ax.set_xlabel("tau_K")
    ax.set_ylabel("inf |chi_b| / (96 V_b)  over the Kähler cone")
    ax.text(-0.25, 1.04, "c", transform=ax.transAxes, fontsize=9, fontweight="bold")

    for ext in ("png", "pdf"):
        fig.savefig(HERE / f"fig_x16b_control.{ext}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
