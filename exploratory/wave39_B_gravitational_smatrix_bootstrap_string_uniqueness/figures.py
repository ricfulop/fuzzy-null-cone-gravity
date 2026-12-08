"""Render two reproducible report figures from the audited result data."""

from pathlib import Path
from fractions import Fraction

from matplotlib import font_manager, pyplot as plt, rcParams
from matplotlib.ticker import MaxNLocator

BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERMILION = "#D55E00"


def initialize():
    font_file = font_manager.findfont(font_manager.FontProperties(family="Arial"),
                                       fallback_to_default=False)
    assert Path(font_file).is_file()
    rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "pdf.fonttype": 42,
        "pdf.use14corefonts": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelpad": 5,
        "axes.axisbelow": True,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
    })


def canvas():
    fig, ax = plt.subplots(figsize=(5.4, 3.15), layout="constrained")
    ax.grid(axis="y", color="#DDDDDD", linewidth=0.55)
    return fig, ax


def output(fig, name):
    fig.savefig(name.with_suffix(".png"), dpi=300)
    fig.savefig(name.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw(data, target):
    initialize()
    fig, ax = canvas()
    counts, ratios = zip(*[(int(n), float(Fraction(ratio))) for n, ratio in
                           data["spectral"]["finite_product_regge_t_minus_half"].items()])
    grid = list(range(1, max(counts)+1))
    ax.plot(grid, [2/(2*n+1) for n in grid], color=BLUE, linewidth=1.7)
    ax.scatter(counts, ratios, marker="o", s=21, zorder=3, color=VERMILION,
               edgecolor="white", linewidth=0.5)
    for n in (1, 8, 128):
        value = Fraction(2, 2*n+1)
        ax.annotate(str(value), (n, float(value)), xytext=(5, 6), textcoords="offset points")
    ax.set(xscale="log", yscale="log", xlim=(0.8, 210), ylim=(0.005, 1.1),
           xlabel="Number of product factors, N",
           ylabel="Residual Regge coefficient at t = −1/2")
    ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128],
                  labels=["1", "2", "4", "8", "16", "32", "64", "128"])
    output(fig, target/"finite_product_regge")

    fig, ax = canvas()
    rows = data["regimes"]["d10_curves"]
    e = [row["energy"] for row in rows]
    for name, label, color, style in (
        ("eikonal", "Unit eikonal phase", BLUE, "-"),
        ("capture", "Light capture", VERMILION, "--"),
        ("schwarzschild", "Schwarzschild radius", GREEN, "-."),
        ("string_spreading", "String spreading", ORANGE, ":"),
    ):
        ax.plot(e, [row[name] for row in rows], label=label, color=color,
                linestyle=style, linewidth=1.7)
    ax.axvline(996.58**0.5, color="#555555", linewidth=0.8, linestyle=(0, (2, 3)))
    ax.set(xlabel="Center-of-mass energy (Planck units)",
           ylabel="Impact parameter (Planck lengths)", xlim=(4, 70), ylim=(0, 13))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    ax.legend(loc="upper left", frameon=True, framealpha=1, edgecolor="#BBBBBB",
              fontsize=7.5, ncol=2, columnspacing=1.0)
    output(fig, target/"d10_impact_scales")
