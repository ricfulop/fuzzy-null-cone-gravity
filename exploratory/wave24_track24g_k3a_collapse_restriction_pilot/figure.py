"""Plot mutually exclusive outcomes for each phase's toric prime inventory."""

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent


def create():
    outer = json.loads((HERE / "stage1_rows.json").read_text())
    rows = outer["phases"]
    font = "/System/Library/Fonts/Supplemental/Arial.ttf"
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "mathtext.default": "regular", "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(7.0, 1.4+0.25*len(rows)))
    labels = [p["slot_phase"].removesuffix("/corrected") for p in rows]
    positions = list(range(len(rows)))
    blocked = [sum(m["grades"]["restriction"] == "CERTIFIED_OBSTRUCTION" for m in p["marks"]) for p in rows]
    walls = [sum(m["orientifold_contraction"]["wall"] is not None for m in p["marks"]) for p in rows]
    other = [len(p["marks"])-r-w for p, r, w in zip(rows, blocked, walls)]
    ax.barh(positions, blocked, color="#45617f", height=0.66, label="Disjoint stencil excluded")
    ax.barh(positions, other, left=blocked, color="#d2d6db", height=0.66, label="Other screened primes")
    ax.barh(positions, walls, left=[r+o for r, o in zip(blocked, other)],
            color="#cd7b25", height=0.66, label="Rank-one point wall")
    for i, row in enumerate(rows):
        if not row["marks"]:
            ax.text(2, i, "No prime rows", va="center")
    ax.set_yticks(positions, labels)
    ax.invert_yaxis()
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    ax.set_xlabel("Toric prime marks (count)")
    ax.grid(axis="x", alpha=0.25, zorder=0)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.01), ncols=3, borderaxespad=0)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.86, bottom=0.16)
    folder = HERE / "figures"
    folder.mkdir(exist_ok=True)
    os.environ["SOURCE_DATE_EPOCH"] = "1796342400"
    fig.savefig(folder / "prime-inventory.pdf")
    fig.savefig(folder / "prime-inventory.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    create()
