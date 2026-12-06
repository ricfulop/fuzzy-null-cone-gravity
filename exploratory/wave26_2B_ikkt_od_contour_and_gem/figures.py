"""Arial-only summary at its final printed size."""
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np

from summarize import CONTOURS, read

BLUE, ORANGE, GREY = "#12618A", "#B04A04", "#555555"


def main():
    candidates = [Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
                  Path.home() / "Library/Fonts/Arial.ttf"]
    for path in candidates:
        if path.is_file():
            font_manager.fontManager.addfont(path)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8,
        "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": .65,
        "xtick.direction": "out", "ytick.direction": "out", "pdf.fonttype": 42,
        "figure.dpi": 300, "savefig.dpi": 300, "axes.unicode_minus": False,
    })
    contour = [read(name + ".json") for name, _ in CONTOURS]
    names = ["E SU(3)", "E SU(4)", "E SU(5)", "L SU(4), 0.5", "L SU(4), 1.0", "L SU(4), 1.25"]
    summary = read("summary.json")
    roots = summary["gem_order3"]

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.8, 3.05), layout="constrained",
                                      gridspec_kw={"width_ratios": [1.02, 1]})
    y = np.arange(len(names))
    for key, dy, fallback, color, marker in [("real", -.11, "Real axis", GREY, "o"),
                                            ("deformed", .11, "Tuned contour", BLUE, "s")]:
        values = [r[key]["phase"] for r in contour]
        se = [r[key]["phase_se"] for r in contour]
        left.errorbar(values, y+dy, xerr=se, fmt=marker, ms=3, lw=.75, capsize=2.3,
                      color=color, label=fallback, linestyle="none")
    left.set_xlabel("Phase modulus under phase quenching")
    left.set(yticks=y, yticklabels=names, xlim=(0, 1.03))
    left.invert_yaxis()
    left.legend(loc="lower right", ncol=1, frameon=True, fontsize=7)
    left.text(-.18, 1.02, "a", transform=left.transAxes, fontweight="bold")

    for field, color, marker, label in [
        ("lowest_extended_root", ORANGE, "x", "Lowest extended root"),
        ("comparison_window_root", BLUE, "o", "Extent-window root"),
    ]:
        r = [(x["d"], float(x[field]["f"])) for x in roots if x[field]]
        right.plot(*zip(*r), marker, color=color, label=label, ms=5,
                   markerfacecolor="none" if marker == "o" else color)
    right.axhline(np.log(8)-.75, color=GREY, lw=.65, linestyle=":", label="KNS reference")
    right.set_xticks([2, 3, 4, 5, 6, 7, 10])
    right.set(xlabel="Preserved SO(d) dimension, d", ylabel="Third-order planar free-energy density")
    right.legend(frameon=True, fontsize=7, loc="lower right")
    right.text(-.14, 1.02, "b", transform=right.transAxes, fontweight="bold")
    right.annotate("Singular Gaussian", (10, -1), xytext=(-5, 0), textcoords="offset points",
                   ha="right", color=GREY, fontsize=7)
    stamp = datetime(2026, 12, 6, tzinfo=timezone.utc)
    fig.savefig("summary.pdf", metadata={"CreationDate": stamp, "ModDate": stamp})
    fig.savefig("summary.png", metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
