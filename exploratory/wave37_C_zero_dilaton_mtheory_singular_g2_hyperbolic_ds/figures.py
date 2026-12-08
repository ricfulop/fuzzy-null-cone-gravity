"""Deterministic, two-column figures from the local replay."""
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt  # noqa: E402
from matplotlib.ticker import FormatStrFormatter  # noqa: E402

from hyperbolic import potential

TEXT_WIDTH = 7.05
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
GRAY = "#666666"


def configure():
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if arial.is_file():
        font_manager.fontManager.addfont(arial)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.65, "xtick.major.width": 0.65, "ytick.major.width": 0.65,
        "legend.fontsize": 7, "pdf.fonttype": 42, "text.parse_math": False,
        "axes.formatter.use_mathtext": False, "figure.dpi": 120,
    })


def make_figure():
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_WIDTH, 2.57), layout="constrained")
    for i, ax in enumerate(axes):
        ax.text(0, 1.04, "ab"[i], transform=ax.transAxes, fontsize=10)
        ax.grid(axis="y", alpha=0.22, linewidth=0.5)
        ax.set_axisbelow(True)
    return fig, axes


def save(fig, directory, stem):
    date = datetime(2000, 1, 1, tzinfo=timezone.utc)
    fig.savefig(directory / (stem + ".pdf"), metadata={
        "CreationDate": date, "ModDate": date, "Creator": "Wave 37 C", "Producer": "Matplotlib"})
    fig.savefig(directory / (stem + ".png"), dpi=300, metadata={"Software": "Wave 37 C"})
    plt.close(fig)


def g2_figure(directory, data):
    fig, (left, right) = make_figure()
    series = [
        ("One modulus", ("one_negative_tilt", "one_tuned", "one_positive_tilt"),
         GRAY, "s", ":"),
        ("Two moduli, aligned phase", ("two_negative_tilt", "two_tuned", "two_positive_tilt"),
         ORANGE, "v", "--"),
        ("Two moduli, opposite phase", ("two_opposite_phase_negative_tilt",
                                       "two_opposite_phase_tuned", "two_opposite_phase_positive_tilt"),
         BLUE, "o", "-"),
    ]
    for name, keys, color, marker, style in series:
        rows = [data["g2"][k] for k in keys]
        left.plot([-0.1, 0, 0.1], [1000*row["V_over_m32_squared_M4_squared"] for row in rows],
                  color=color, marker=marker, ls=style, lw=1.15, ms=4, label=name)
        right.plot([-0.1, 0, 0.1], [1000*row["mass_squared_over_m32_squared"][0]
                                    for row in rows],
                   color=color, marker=marker, ls=style, lw=1.15, ms=4)
    left.legend(loc="upper left", frameon=False)
    left.set_ylabel("Normalized vacuum energy (×1000)")
    right.set_ylabel("Normalized lowest mass² (×1000)")
    for ax in (left, right):
        ax.set_xlabel("Change in condensate coefficient A2 (%)")
        ax.set_xticks([-0.1, 0, 0.1])
        ax.set_ylim(-1.83, 1.83)
    save(fig, directory, "g2_racetrack")


def hyperbolic_figure(directory, data):
    fig, (left, right) = make_figure()
    hyperbolic = data["hyperbolic"]
    xs = np.linspace(0.96, 1.43, 360)
    left.plot(xs, potential(xs), color=BLUE, lw=1.5)
    volume = hyperbolic["volume"]
    left.plot([1, volume["barrier_x"]], [1/6, volume["barrier_v"]],
              ls="none", marker="o", color=ORANGE, ms=4)
    left.set_xlabel("Radius / stationary reference radius")
    left.set_ylabel("Reduced volume potential (dimensionless)")
    left.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    patch = hyperbolic["radial_patch"]["mesh_sequence"][-1]
    right.plot(patch["profile_y_over_ell_from_filled_end"], patch["profile_warp_mean_one"],
               color=GREEN, lw=1.55)
    right.axhline(1, lw=0.7, color=GRAY, ls="--", label="Volume-weighted mean")
    right.legend(loc="lower right", frameon=False)
    right.set_xlim(0, .5)
    right.set_xlabel("Distance from cusp tip / curvature radius")
    right.set_ylabel("Warp factor u (mean normalized to one)")
    save(fig, directory, "hyperbolic_volume_and_warp")


def generate(directory, data):
    configure()
    g2_figure(directory, data)
    hyperbolic_figure(directory, data)
