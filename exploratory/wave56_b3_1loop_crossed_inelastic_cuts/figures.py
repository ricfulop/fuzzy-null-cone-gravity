"""Publication plots with Arial and vector geometry, plus 300-dpi previews."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parent
FIGS = ROOT / "figures"
RESULTS = ROOT / "results"
SIZES = (6.9, 3.3)
COLORS = ("#243f72", "#b34f0c", "#337259")


def initialize():
    face = font_manager.FontProperties(family="Arial")
    font_manager.findfont(face, fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 10, "axes.labelsize": 11,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.axisbelow": True, "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "wave56", "figure.dpi": 120,
        "axes.labelcolor": "#1e2630", "text.color": "#1e2630",
    })


def save(fig, name):
    fig.savefig(FIGS / (name + ".pdf"), metadata={"CreationDate": None})
    svg = FIGS / (name + ".svg")
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(FIGS / (name + ".png"), dpi=300)
    plt.close(fig)


def delay_census():
    with (RESULTS / "summary.json").open() as file:
        counts = json.load(file)["census_by_alpha_and_impact"]
    alphas = list(dict.fromkeys(r["alpha"] for r in counts))
    fig, ax = plt.subplots(figsize=SIZES, layout="constrained")
    for i, (key, label) in enumerate((
            ("planar", "Planar exponent"), ("symmetric", "Symmetric exponent"),
            ("prefactor", "Symmetric prefactor"))):
        totals = [sum(r[key][0] for r in counts if r["alpha"] == a) for a in alphas]
        ax.bar([k + 0.25 * (i - 1) for k in range(len(alphas))], totals, width=0.22,
               color=COLORS[i], label=label)
    ax.set_xticks(range(len(alphas)), ["0.001", "0.01", "0.1", "0.5", "1", "2.5", "10", "32", "100", "316", "1000"])
    ax.set(xlabel="Normalized squared energy, α", ylabel="Negative toy delays (of 20)", ylim=(0, 22))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.grid(axis="y", color="#dae0e8", linewidth=0.6)
    ax.legend(frameon=False, fontsize=9, ncol=3, loc="upper left", bbox_to_anchor=(0, 1.14))
    save(fig, "01_toy_delay_census")


def angular_support():
    with (RESULTS / "cut_controls.json").open() as file:
        rows = json.load(file)["forward"]
    fig, ax = plt.subplots(figsize=SIZES, layout="constrained")
    ax.loglog([r["alpha"] for r in rows], [r["truncated_fraction"] for r in rows],
              marker="o", markersize=5, linewidth=1.7, color=COLORS[0])
    ax.set(xlabel="Normalized squared energy, α",
           ylabel="Retained / full forward cut",
           ylim=(1e-11, 1e-4))
    ax.grid(which="major", color="#dae0e8", linewidth=0.6)
    ax.text(0.97, 0.94, "Equal helicity gravitons\nRetained spins 2J ≤ 12",
            transform=ax.transAxes, ha="right", va="top")
    save(fig, "02_forward_cut_support")


if __name__ == "__main__":
    initialize()
    delay_census()
    angular_support()
