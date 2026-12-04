"""Render the fixed-radius numerical count for the two median remnants."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

HERE = Path(__file__).resolve().parent


def make():
    font_manager.fontManager.addfont("/System/Library/Fonts/Supplemental/Arial.ttf")
    font_manager.fontManager.addfont("/System/Library/Fonts/Supplemental/Arial Bold.ttf")
    matplotlib.rcParams.update({
        "font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelpad": 5, "axes.linewidth": .7,
    })
    data = json.loads((HERE / "winding_results.json").read_text())
    fig, ax = plt.subplots(figsize=(6.4, 3.15), layout="constrained")
    ax.axvspan(6e-15, 1e-7, facecolor=".94", edgecolor="none")
    for (event, results), color, marker in zip(data["events"].items(), ("#0072B2", "#AB4200"), ("o", "s")):
        series = results["by_offset"][-1]["counts"]
        ax.plot([p["threshold_M"] for p in series], [p["numerical_winding"] for p in series],
                ls="none", marker=marker, markersize=4.5, label=event.replace("_153544", ""),
                color=color, markeredgecolor="white", markeredgewidth=.35)
    ax.set_xscale("log")
    ax.set(xlim=(6e-15, .38), ylim=(-1.4, 34.5), xlabel="Threshold (in units of 1/M)",
           ylabel="Numerical winding")
    ax.xaxis.set_major_locator(FixedLocator([10.**-exp for exp in (14, 12, 10, 8, 6, 4, 2)]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.0e}".replace("e-0", "e-")))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.grid(axis="y", alpha=.22, linewidth=.6)
    ax.text(1e-13, 15, "Upper contour uses\nlocal extrapolation", color=".31")
    ax.legend(loc="upper left", frameon=False)
    fig.savefig(HERE / "winding.png", dpi=300)
    fig.savefig(HERE / "winding.pdf")
    plt.close(fig)


if __name__ == "__main__":
    make()
