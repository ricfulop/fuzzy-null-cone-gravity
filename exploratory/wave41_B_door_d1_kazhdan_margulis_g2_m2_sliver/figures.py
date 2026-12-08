"""Regenerate the fixed-radius geometry and fixed-ansatz reheating figures."""
from datetime import datetime, timezone
from pathlib import Path
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import mpmath as mp
import numpy as np

from calculations import scale_values

BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
RED = "#D55E00"
GREY = "#535353"
WIDTH = 7.0
DPI = 300


def configure():
    path = Path(os.environ.get("W41_ARIAL_PATH", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    if not path.is_file():
        raise FileNotFoundError("Set W41_ARIAL_PATH to an Arial TrueType file")
    font_manager.fontManager.addfont(path)
    plt.rcParams.update({
        "font.family": font_manager.FontProperties(fname=path).get_name(),
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelsize": 9,
        "axes.grid": True,
        "grid.color": "#DCDCDC",
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.parse_math": False,
        "figure.dpi": DPI,
    })


def set_log_ticks(axis, exponents):
    axis.set_major_locator(FixedLocator([10.0**exponent for exponent in exponents]))
    axis.set_major_formatter(FuncFormatter(lambda value, _: f"1e{round(np.log10(value))}"))
    axis.set_minor_formatter(NullFormatter())


def save(figure, output, stem):
    figure.savefig(output / f"{stem}.png", dpi=DPI, metadata={"Software": "Matplotlib"},
                   pil_kwargs={"compress_level": 9})
    stamp = datetime(2026, 12, 7, tzinfo=timezone.utc)
    figure.savefig(output / f"{stem}.pdf", metadata={"CreationDate": stamp, "ModDate": stamp})
    plt.close(figure)


def generate(data, output):
    configure()
    geo = data["geometry"]
    vv_ball = geo["embedded_ball_half_volume_floor"]
    vv_core = geo["retained_core_half_volume_floor"]
    radii = np.linspace(5, 10, 100)
    r0 = mp.mpf("1.3632491951")
    fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 2.85), layout="constrained")
    for vol, color, lab in [(vv_ball, BLUE, "Retained ball floor"), (vv_core, GREEN, "Retained core floor")]:
        left.plot(radii, [float(scale_values(mp.mpf(float(r)), vol, r0)["weyl_ceiling_gev"])
                         for r in radii], color=color, label=lab)
    for e, color, lab in [(246.22, ORANGE, "EW target"), (3.29e15, RED, "GUT target")]:
        left.axhline(e, color=color, linestyle="--", label=lab)
    left.set(yscale="log", xlabel="Short-circle radius (11D action units)",
             ylabel="Leading Weyl ceiling (GeV)", xlim=(5, 10))
    left.set_xticks([5, 6, 7, 8, 9, 10])
    set_log_ticks(left.yaxis, range(-4, 17, 4))
    left.legend(loc="upper right", bbox_to_anchor=(0.99, 0.965))
    lower = np.logspace(-36, 0, 250)
    right.plot(lower, lower*float(vv_ball), color=BLUE, label="Ball floor")
    right.plot(lower, lower*float(vv_core), color=GREEN, label="Core floor")
    right.axhline(1e-35, color=RED, linestyle="--", label="W40 small-volume point")
    right.set(xscale="log", yscale="log", xlabel="Lower bound on warp factor",
              ylabel="Floor on warped volume (dimensionless)", xlim=(1e-36, 1))
    set_log_ticks(right.xaxis, [-36, -24, -12, 0])
    set_log_ticks(right.yaxis, [-60, -45, -30, -15, 0])
    right.legend(loc="lower right")
    save(fig, output, "hyperbolic_bounds")

    data_bbn = data["bbn"]
    mgrav = np.linspace(0.5, 5, 120)
    r_bbn = float(data_bbn["gravity_only_gravitino_mass_gev"])/1e6
    mass_factor = mgrav*1e6/81746.92
    fig, (left, right) = plt.subplots(1, 2, figsize=(WIDTH, 2.6), layout="constrained")
    left.plot(mgrav, 4.1*(mgrav/r_bbn)**1.5, color=BLUE, label="Gravity-only decay")
    left.axhline(4.1, color=RED, linestyle="--", label="BBN threshold")
    left.axvline(r_bbn, color=GREY, linestyle=":")
    left.set(xlabel="Gravitino mass (PeV)", ylabel="Visible reheat temperature (MeV)", xlim=(0.5, 5))
    left.legend(loc="upper left")
    right.plot(mgrav, 3.686e-89/mass_factor, color=BLUE, label="Real M2 prefactor")
    right.plot(mgrav, 1.012e-91/mass_factor**2, color=GREEN, label="Kähler coefficient")
    right.axvline(r_bbn, color=GREY, linestyle=":", label="BBN crossing")
    right.set(yscale="log", xlabel="Gravitino mass (PeV)",
              ylabel="Post-tuning coefficient tolerance", xlim=(0.5, 5))
    set_log_ticks(right.yaxis, range(-94, -88))
    right.legend(loc="center right")
    save(fig, output, "bbn_and_tolerances")
