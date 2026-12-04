"""Audit X17E figure: corotation phase vs spin and the local small-gap count.

Reads spin_scan_results.json only. Arial only, plain-text labels, no mathtext.
"""

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

HERE = Path(__file__).resolve().parent
plt.rcParams.update({
    "font.family": "Arial", "font.sans-serif": ["Arial"], "mathtext.default": "regular",
    "axes.unicode_minus": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False,
})
BLUE, ORANGE, GREY, GREEN = "#0072B2", "#D55E00", "#7F7F7F", "#009E73"


def split_normal_pdf(x, median, lo, hi):
    z90 = 1.6448536269514722
    sigma = (median - lo) / z90 if x < median else (hi - median) / z90
    norm = 2 / (math.sqrt(2 * math.pi) * ((median - lo) / z90 + (hi - median) / z90))
    return norm * math.exp(-0.5 * ((x - median) / sigma) ** 2)


def main():
    d = json.loads((HERE / "spin_scan_results.json").read_text())
    grid = d["spin_grid"]
    a_c = d["critical_spin_22_numerical"]
    post = d["posterior_surrogate"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.7), constrained_layout=True)

    for key, color, lw, label in (("2,2", BLUE, 1.6, "l=2, m=2"), ("3,3", GREEN, 1.0, "l=3, m=3"),
                                  ("4,4", GREY, 1.0, "l=4, m=4"), ("2,1", GREY, 0.8, "l=2, m=1")):
        style = "-" if key in ("2,2", "3,3") else (":" if key == "2,1" else "--")
        ax1.plot(grid, d["phi_scan"][key], style, color=color, lw=lw, label=label)
    ax1.axhline(0, color="black", lw=0.6)
    ax1.axvline(a_c, color=ORANGE, lw=0.9, ls="--")
    ax1.text(a_c - 0.004, 0.30, "a_c = 0.7488", color=ORANGE, fontsize=7, ha="right")
    for (event, p), y, col in zip(post.items(), (-1.25, -1.38), (BLUE, "black")):
        lo, hi = p["interval_90"]
        ax1.plot([lo, hi], [y, y], color=col, lw=2.2, solid_capstyle="butt")
        ax1.plot([p["median"]], [y], "o", color="white", mec=col, ms=3.5)
        ax1.text(hi + 0.004, y, event.split("_")[0] + " 90%", va="center", fontsize=6.5)
    ax1.set_xlabel("Remnant spin a (dimensionless)")
    ax1.set_ylabel("Corotation phase arg B(0) (rad)")
    ax1.set_xlim(0.6, 0.9)
    ax1.set_ylim(-1.45, 0.8)
    ax1.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax1.legend(loc="upper left", frameon=False, ncol=2)
    ax1.text(-0.16, 1.02, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10)

    xs = [0.55 + 0.001 * i for i in range(401)]
    for (event, p), col in zip(post.items(), (BLUE, "black")):
        ys = [split_normal_pdf(x, p["median"], *p["interval_90"]) for x in xs]
        ax2.plot(xs, ys, color=col, lw=1.2, label=event.split("_")[0] + " surrogate")
        ax2.fill_between([x for x in xs if x < a_c], [y for x, y in zip(xs, ys) if x < a_c],
                         color=col, alpha=0.12, lw=0)
    ax2.axvline(a_c, color=ORANGE, lw=0.9, ls="--")
    ax2.text(0.765, 15.2, "adopted port: count 0 left of a_c, 1 right", fontsize=6.5)
    ax2.text(0.765, 14.2, "flipped port (B to -B): 1 left, 0 right", fontsize=6.5)
    p19 = post["GW190519_153544"]["surrogate_prob_spin_below_a_c"]
    p15 = 1 - post["GW150914"]["surrogate_prob_spin_below_a_c"]
    ax2.text(0.765, 12.9, f"P(a < a_c), GW190519: {p19:.2f}", fontsize=6.5)
    ax2.text(0.765, 11.9, f"P(a > a_c), GW150914: {p15:.3f}", fontsize=6.5)
    ax2.set_xlabel("Remnant spin a (dimensionless)")
    ax2.set_ylabel("Split-normal surrogate density")
    ax2.set_xlim(0.55, 0.95)
    ax2.set_ylim(0, 16.2)
    ax2.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax2.legend(loc="center right", bbox_to_anchor=(1.0, 0.56), frameon=False)
    ax2.text(-0.14, 1.02, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10)

    for ext in ("png", "pdf"):
        fig.savefig(HERE / f"spin_phase.{ext}", dpi=300, metadata={"CreationDate": None} if ext == "pdf" else None)
    plt.close(fig)


if __name__ == "__main__":
    main()
