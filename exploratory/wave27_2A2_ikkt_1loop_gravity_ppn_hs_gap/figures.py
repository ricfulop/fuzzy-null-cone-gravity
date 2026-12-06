"""Generate the compact one-loop audit summary using installed Arial."""

from datetime import datetime, timezone
from fractions import Fraction
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt


def draw(result, folder: Path):
    arial = Path(os.environ.get("W27_ARIAL", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    font_manager.fontManager.addfont(str(arial))
    matplotlib.rcParams.update({
        "font.family": font_manager.FontProperties(fname=str(arial)).get_name(),
        "pdf.fonttype": 42, "font.size": 9, "axes.labelcolor": "#24334a",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#8591a0", "text.color": "#19283d",
        "axes.axisbelow": True, "figure.facecolor": "#ffffff",
    })
    blue, orange = "#1b628f", "#ad531a"
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.35))
    fig.subplots_adjust(left=.115, right=.98, top=.77, bottom=.30, wspace=.55)
    labels = ["A  Undeformed", "B  Signed mass", "C  Polarized"]
    for axis, label in zip(axs, labels, strict=True):
        axis.text(0, 1.10, label, transform=axis.transAxes, fontsize=10, color="#182c45")
        axis.grid(axis="y", color="#dce3e8", linewidth=.65)
        axis.tick_params(length=2.5, labelsize=8)

    a = axs[0]
    for geometry, label, color, marker in (("S2xS2", "Two spheres", blue, "o"),
                                          ("CP2_six", "Squashed CP2", orange, "s")):
        rows = [r for r in result["A"]["compact_rows"] if r["geometry"] == geometry]
        a.plot([r["N"] for r in rows],
               [float(Fraction(r["mixed_sum_at_zero_fiber_mass"])) for r in rows],
               marker=marker, ms=4.0, lw=1.45, color=color, label=label)
    a.set(xlabel="Representation N", ylabel="Compact mixed sum", xticks=[2, 3, 4, 5])
    a.legend(fontsize=7, frameon=False, loc="upper left", labelspacing=.45)

    b = axs[1]
    diagonal = [r for r in result["B"]["compact_rows"]
                if r["compact_dimensions"][0] == r["compact_dimensions"][1]]
    b.plot([r["compact_dimensions"][0] for r in diagonal],
           [r["compact_dilation_log_tadpole_over_Omega4_before_external_density"]/1000
            for r in diagonal], "o-", color=blue, ms=4.0, lw=1.45)
    b.set(xlabel="Each sphere dimension", ylabel="Log tadpole (10^3 Omega^4)", xticks=[2, 3, 4, 5])

    c = axs[2]
    for radius, label, color, marker in (("1/8", "a / Omega = 1/8", orange, "s"),
                                          ("3/8", "a / Omega = 3/8", blue, "o")):
        rows = [r for r in result["C"]["compact_rows"] if r["radius_over_Omega"] == radius]
        c.plot([r["N"] for r in rows], [r["compact_transverse_tree_negative_count"] for r in rows],
               marker=marker, ms=4.0, lw=1.45, color=color, label=label)
    c.set(xlabel="Sphere dimension", ylabel="Negative tree modes",
          xticks=[2, 3, 4, 5, 6], yticks=[0, 4, 8, 12, 16], ylim=(-1, 18))
    c.legend(fontsize=7, loc="upper left", frameon=False, labelspacing=.45)
    fig.text(.115, .135, "A uses the leading mixed term. B assumes a local four-dimensional heat kernel.",
             fontsize=8, color="#3b4b60")
    fig.text(.115, .087, "C counts compact tree eigenvalues. The reduced one-loop pole spectra remain open.",
             fontsize=8, color="#3b4b60")
    fig.savefig(folder/"summary.png", dpi=300, metadata={"Software": "Matplotlib"})
    epoch = datetime(2000, 1, 1, tzinfo=timezone.utc)
    fig.savefig(folder/"summary.pdf", metadata={"CreationDate": epoch, "ModDate": epoch})
    plt.close(fig)
