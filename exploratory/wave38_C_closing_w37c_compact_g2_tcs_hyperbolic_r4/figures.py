"""Deterministic figures of the perturbation and throat calculations."""
import os
from pathlib import Path
from subprocess import check_output

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter

BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"


def design():
    explicit = os.environ.get("W38_ARIAL_PATH")
    if explicit:
        font_manager.fontManager.addfont(explicit)
    else:
        system_arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
        if system_arial.exists():
            font_manager.fontManager.addfont(system_arial)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": ["Arial"],
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#555555",
        "axes.labelcolor": "#222222",
        "axes.labelpad": 7,
        "axes.axisbelow": True,
        "axes.grid": True,
        "axes.grid.axis": "y",
        "grid.color": "#D7DEE4",
        "grid.linewidth": 0.55,
        "xtick.color": "#333333",
        "ytick.color": "#333333",
        "lines.linewidth": 1.7,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "axes.unicode_minus": True,
        "axes.formatter.use_mathtext": False,
    })


def panel(ax, letter, label):
    ax.text(0.0, 1.04, f"{letter}   {label}", transform=ax.transAxes, fontsize=9.4)


def save(fig, destination, name):
    pdf = destination / f"{name}.pdf"
    fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(destination / f"{name}.png", dpi=300)
    plt.close(fig)
    listing = check_output(["pdffonts", pdf], text=True).splitlines()[2:]
    rows = [line.split() for line in listing if line.strip()]
    if not rows or any("Arial" not in row[0] or "yes" not in row[4:7] for row in rows):
        raise ValueError("PDF fonts must be embedded Arial only")
    if any(row[-5] != "yes" for row in rows):
        raise ValueError("PDF has an unembedded font")
    return sorted({row[0].split("+")[-1] for row in rows})


def g2_plot(out, changes, thermal):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.3), layout="constrained")
    cp_samples = [item for item in changes["finite_cp_samples"] if item["c"] == 0]
    points = [(item["A_real"], 1e3*item["light_m2_over_fixed_m32_squared"]) for item in cp_samples]
    points.append((0, 1e3*changes["m2_norm_threshold_over_m32_squared"]))
    points.sort()
    a.plot(*zip(*points), marker="o", color=BLUE, label="Stationary samples")
    a.axhline(0, lw=0.9, color="#202020", ls="--")
    a.axvspan(1.27, 1.29, color=ORANGE, alpha=.24, label="Sign-change bracket")
    a.set(xlabel="Real M2 prefactor A", ylabel="Lightest mass² / gravitino mass² (×0.001)")
    a.legend(fontsize=8, loc="upper right", bbox_to_anchor=(.91, 1))
    panel(a, "a", "Stationary CP branch")

    ratio = np.geomspace(1, 2e5, 200)
    temp = thermal["axion_gravity_MeV_diagnostic"] * np.sqrt(ratio)
    b.loglog(ratio, temp, color=GREEN, label="Visible-only decay")
    b.axhline(thermal["bbn_MeV"], color=ORANGE, ls="--", lw=1.2, label="BBN threshold")
    b.scatter([thermal["width_boost_visible_only_min"]], [thermal["bbn_MeV"]],
              color=ORANGE, zorder=3, s=21)
    b.set(xlabel="Total width / gravity benchmark width", ylabel="Visible reheat temperature (MeV)")
    b.legend(fontsize=8, loc="upper left")
    panel(b, "b", "Axion-dominated reheating")
    return save(fig, out, "g2_stability_and_reheating")


def power_ticks(value, _):
    if value <= 0:
        return ""
    exponent = round(np.log10(value))
    return f"1e{exponent}"


def hyper_plot(out, rows, hyper):
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 3.1), layout="constrained")
    names = [
        (("warped_pure_r4_over_abs_R11", "Warped tip", BLUE, "-"),
         ("cap_pure_r4_over_abs_R", "Fiducial tip", ORANGE, "--")),
        (("mkk_GeV_at_unit_warped_v7", "KK estimate", BLUE, "-"),
         ("species_GeV_at_unit_warped_v7", "Species scale", GREEN, "--")),
        (("N7_per_v7_fixed_dimensionless_volume", "Bulk-volume scaling", PURPLE, "-"),),
    ]
    ylabels = ["Pure correction / |Einstein term|", "Mass scale (GeV)", "Flux / dimensionless volume"]
    subtitles = ["Curvature correction", "Physical scales", "Continuous flux target"]
    r = [point["radius_over_ell_D"] for point in rows]
    for i, (ax, config, ylabel, subtitle) in enumerate(zip(axes, names, ylabels, subtitles)):
        for key, label, color, line in config:
            ax.semilogy(r, [point[key] for point in rows], color=color, ls=line, label=label)
        ax.axvline(5, color="#666666", lw=.75, ls=":")
        ax.set(xlabel="Cusp radius / 11D length", ylabel=ylabel, xticks=[2, 5, 8, 10])
        ax.yaxis.set_major_formatter(FuncFormatter(power_ticks))
        panel(ax, "abc"[i], subtitle)
    axes[1].axhline(hyper["m_yukawa_meV"] * 1e-12, color=ORANGE, ls=":", label="Yukawa limit")
    for ax in axes[:2]:
        ax.legend(fontsize=7, loc="best")
    return save(fig, out, "hyperbolic_rescaling")


def generate(out, data, points):
    design()
    return {
        "g2_stability_and_reheating": g2_plot(out, data["stability"], data["thermal"]),
        "hyperbolic_rescaling": hyper_plot(out, points, data["hyperbolic"]),
        "png_dpi": 300,
    }
