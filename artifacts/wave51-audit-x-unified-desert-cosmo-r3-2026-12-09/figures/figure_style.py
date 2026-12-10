"""Single-column subset of the shared figure typography and palette."""
import matplotlib as mpl

TEXT = 5.5
PALETTE = {"blue": "#0072B2", "orange": "#E69F00"}


def use_style():
    mpl.rcParams.update({
        "font.size": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": .6,
        "axes.axisbelow": True,
        "grid.color": "#D9D9D9",
        "grid.linewidth": .6,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": .6,
        "ytick.major.width": .6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    })
