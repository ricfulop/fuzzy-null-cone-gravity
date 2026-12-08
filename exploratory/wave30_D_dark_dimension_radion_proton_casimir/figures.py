"""Render the deterministic N4 figure at its final print size."""

from math import log10
import os
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator


def render(data, destination):
    default_arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    path = Path(os.environ.get("ARIAL_TTF", default_arial))
    if path.is_file():
        font_manager.fontManager.addfont(path)
    font_manager.findfont("Arial", fallback_to_default=False)

    settings = {
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "axes.linewidth": 0.7, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": "#dddddd",
        "grid.linewidth": 0.45, "axes.formatter.use_mathtext": False,
    }
    with mpl.rc_context(settings):
        fig, (left, right) = plt.subplots(1, 2, figsize=(5.5, 2.48))
        fig.subplots_adjust(left=0.10, right=0.98, bottom=0.18, top=0.88, wspace=0.38)
        rows = data["figure_data"]
        radius = [row["radius_um"] for row in rows]
        left.plot(radius, [log10(row["m_Cas_ev"]) for row in rows],
                  color="#0072b2", label="Casimir mass ceiling")
        left.axhline(log10(data["cassini_point_mass_screen_ev"]),
                     color="#3d3d3d", ls="--", label="Solar-limb screen")
        left.set(xlabel="Compactification radius (µm)", ylabel="log10 radion mass (eV)")
        left.legend(loc="center", frameon=False, fontsize=7)
        right.plot(radius, [log10(row["tower_potential"]) for row in rows],
                   color="#0072b2", label="Full tower")
        right.plot(radius, [log10(row["first_pole"]) for row in rows],
                   color="#d55e00", ls=(0, (1, 4)), label="First pole")
        right.set(xlabel="Compactification radius (µm)",
                  ylabel="log10 potential correction at 52 µm")
        right.legend(loc="lower right", frameon=False, fontsize=7)
        for label, axis in zip(("a", "b"), (left, right)):
            axis.set_xlim(1, 10)
            axis.axvline(5, color="#a0a0a0", alpha=0.8, linewidth=0.7)
            axis.xaxis.set_major_locator(MultipleLocator(2))
            axis.text(0, 1.04, label, transform=axis.transAxes, fontsize=9)
        fig.savefig(destination / "radion_and_kk.png", dpi=300)
        fig.savefig(destination / "radion_and_kk.pdf",
                    metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)
