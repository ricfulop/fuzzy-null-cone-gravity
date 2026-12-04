"""Plot finite-mass SU(N) partition weights directly from the sector ledger."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parent
ARIAL_PATH = "/System/Library/Fonts/Supplemental/Arial.ttf"
COLORS = ("#28678c", "#e2a137", "#8465a2", "#5b9c82", "#abb2b8")


def main():
    font_manager.fontManager.addfont(ARIAL_PATH)
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42,
                         "pdf.use14corefonts": False, "text.usetex": False,
                         "font.size": 9, "mathtext.default": "regular",
                         "axes.spines.right": False, "axes.spines.top": False})
    data = json.loads((ROOT/"real_benchmarks.json").read_text())["sectors"]
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.6), constrained_layout=True, sharey=True)
    masses = (2.0, 4.2, 8.0)
    for ax, n in zip(axes, (3, 4)):
        ordered = [r for r in data if sum(r["partition"]) == n]
        parts = sorted({tuple(r["partition"]) for r in ordered}, key=lambda key: (len(key), key))
        totals = {m: sum(r["methods"]["gauss"]["Z"] for r in ordered if r["omega"] == m)
                  for m in masses}
        cumulative = [0.0]*len(masses)
        for i, part in enumerate(parts):
            fractions = [next(r["methods"]["gauss"]["Z"]/totals[m] for r in ordered
                              if tuple(r["partition"]) == part and r["omega"] == m)
                         for m in masses]
            ax.bar(range(len(masses)), fractions, width=0.66, bottom=cumulative, color=COLORS[i],
                   edgecolor="white", linewidth=0.45, label="+".join(map(str, part)))
            cumulative = [lo + value for lo, value in zip(cumulative, fractions)]
        ax.set_xticks(range(len(masses)), [f"{m:g}" for m in masses])
        ax.set(xlabel=f"Mass Ω, SU({n})", ylim=(0, 1.02), yticks=(0, .25, .5, .75, 1))
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        ax.legend(ncols=3, loc="lower center", bbox_to_anchor=(0.5, 1.02),
                  fontsize=8, frameon=False, handlelength=1, columnspacing=0.9)
    axes[0].set_ylabel("Share of partition function")
    fig.savefig(ROOT/"sector_shares.png", dpi=300)
    fig.savefig(ROOT/"sector_shares.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
