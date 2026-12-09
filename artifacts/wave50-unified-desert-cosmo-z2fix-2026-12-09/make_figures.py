"""Plot measured box thresholds and cosmology checks at print size."""
from pathlib import Path
import json
import os

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
BLUE = "#23618a"
ORANGE = "#a95718"
GRAY = "#666666"


def use_arial():
    path = Path(os.environ.get("W50_ARIAL_FONT", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    if path.is_file():
        font_manager.fontManager.addfont(path)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "axes.labelpad": 4, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "legend.frameon": False, "legend.fontsize": 7,
    })


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(FIGURES / f"{name}.png", dpi=300)
    svg = FIGURES / f"{name}.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


def grid_figure(data):
    rows = data["rge"]["grids"]["3"]
    strong = range(-3, 4)
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 2.65), layout="constrained")
    for j, (field, scale, label) in enumerate((
        ("M_U", 1e16, "Unification scale (10^16 GeV)"),
        ("min_lambda_H", 1, "Minimum Higgs quartic"),
    )):
        ax = axes[j]
        points = [[row[field] / scale for row in rows if row["offsets"][1] == k] for k in strong]
        minima, medians, maxima = map(np.array, zip(*[(min(p), np.median(p), max(p)) for p in points]))
        ax.fill_between(strong, minima, maxima, color=BLUE, alpha=0.20)
        ax.plot(strong, medians, "o-", color=BLUE, ms=3, lw=1.0, label="Median and full range")
        if not j:
            ax.axhline(1.11, color=ORANGE, ls="--", lw=1, label="Required lower limit")
            ax.legend(loc="upper left")
        ax.set(xlabel="Strong coupling offset (σ)", ylabel=label, xticks=list(strong))
        ax.text(-0.15, 1.04, f"({chr(97+j)})", transform=ax.transAxes)
        formatter = ScalarFormatter(useOffset=False)
        ax.yaxis.set_major_formatter(formatter)
    save(fig, "input_boxes")


def cosmology_figure(data):
    c, k = data["cosmology"], data["kinetics"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.9, 2.65), layout="constrained")
    fa = [row["fa_GeV"] / 1e11 for row in c["axion"]["scan"]]
    omega = [row["Omega_h2"] for row in c["axion"]["scan"]]
    a.axhspan(0.1176, 0.1224, color=GRAY, alpha=0.16)
    a.plot(fa, omega, color=BLUE, lw=1.1, marker="o", ms=3)
    a.scatter([c["axion"]["fa_GeV"] / 1e11], [c["axion"]["Omega_h2"]], color=ORANGE, s=22, zorder=5)
    a.set(xlabel="Axion scale (10^11 GeV)", ylabel="Misalignment relic Omega_a h^2")
    y = np.arange(3)
    values = [row["Radau"]["Delta_N_eff"] for row in
              (k["warm_thermal_reference"], k, k["instantaneous_reheat_empty_Phi1"])]
    b.axvspan(0.018, 0.025, color=GRAY, alpha=0.16)
    b.barh(y, values, color=[GRAY, BLUE, ORANGE], height=0.43)
    b.set(xlim=(0, 0.026), xlabel="Extra radiation ΔN_eff", yticks=y,
          yticklabels=["Warm reference", "Reheat, equilibrium Phi1", "Reheat, empty Phi1"])
    b.invert_yaxis()
    for ax, label in ((a, "a"), (b, "b")):
        ax.text(-0.13, 1.04, f"({label})", transform=ax.transAxes)
    save(fig, "cosmology")


if __name__ == "__main__":
    use_arial()
    evidence = json.loads((HERE / "results/evidence.json").read_text())
    grid_figure(evidence)
    cosmology_figure(evidence)
