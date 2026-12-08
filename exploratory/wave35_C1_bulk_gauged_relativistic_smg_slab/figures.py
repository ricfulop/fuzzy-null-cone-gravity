"""Build and audit the deterministic Arial/Okabe–Ito figures."""

from datetime import datetime, timezone
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


BLUE, VERMILION, GREEN = "#0072B2", "#D55E00", "#009E73"
INK, GRID = "#333333", "#DBDBDB"
PANELS = ["coupled_slab", "wilson_dispersion"]


def configure():
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font_manager.fontManager.addfont(arial)
    font_manager.fontManager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.labelsize": 9, "axes.linewidth": .7,
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": .5,
        "legend.frameon": False, "legend.fontsize": 8, "pdf.fonttype": 42,
        "svg.fonttype": "path", "svg.hashsalt": "wave35-c1", "figure.dpi": 300,
    })


def save(fig, directory, stem):
    fig.savefig(directory / f"{stem}.png", dpi=300)
    stamp = datetime(2026, 12, 7, tzinfo=timezone.utc)
    fig.savefig(directory / f"{stem}.pdf", metadata={"CreationDate": stamp, "ModDate": stamp})
    plt.close(fig)


def validate(directory):
    evidence = {}
    for stem in PANELS:
        with Image.open(directory / f"{stem}.png") as image:
            dpi = image.info["dpi"]
            assert all(abs(d - 300) < .01 for d in dpi)
            assert image.width >= 1900 and image.height >= 800
            pixels = list(image.size)
        table = subprocess.check_output(["pdffonts", str(directory / f"{stem}.pdf")], text=True)
        fonts = [line.split() for line in table.splitlines()[2:] if line.strip()]
        assert fonts and all(f[0].split("+")[-1].startswith("Arial") and f[-5] == "yes" for f in fonts), table
        evidence[stem] = {"font_names": sorted({f[0].split("+")[-1] for f in fonts}),
                          "dpi": 300, "pixel_dimensions": pixels}
    return evidence


def draw(directory, slab, wilson):
    configure()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.25), layout="constrained")
    for p, color, marker, label in (
        ("uniform", BLUE, "o", "Uniform"),
        ("tapered_magnetic_stiffness", VERMILION, "s", "Tapered stiffness"),
    ):
        scan = [r for r in slab["spectra"] if r["width"] == 4 and r["profile"] == p]
        a.plot([r["coupling"] for r in scan], [r["neutral_gap"] for r in scan],
               color=color, marker=marker, label=label)
        scan = [g for g in slab["dressed_green"] if g["profile"] == p and g["twist_radians"] == 0]
        b.semilogy([r["width"] for r in scan],
                   [r["responses"][0]["between_wall_elementary_magnitude"] for r in scan],
                   color=color, marker=marker, label=label)
    a.set(xlabel="Mirror pair coupling (lattice units)", ylabel="Neutral gap (lattice units)")
    b.set(xlabel="Slab width (slices)", ylabel="Between-wall response (inverse energy)", xticks=[2,3,4])
    a.legend(loc="upper left", bbox_to_anchor=(0.08, 1))
    a.set_ylim(bottom=-0.008)
    a.text(.01, .985, "a", transform=a.transAxes, va="top", ha="left", fontweight="bold")
    b.text(.985, .985, "b", transform=b.transAxes, va="top", ha="right", fontweight="bold")
    save(fig, directory, "coupled_slab")

    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.25), layout="constrained")
    cut = [r for r in wilson["axis_cut_width4"] if r["dimension"] == 1 and r["face"] == "physical"]
    p = np.array([r["p"] for r in cut])
    energies = np.array([r["poles"] for r in cut])
    weights = np.array([r["amplitudes"]["real"][0] for r in cut])**2
    a.plot(p, energies, color=GRID, lw=.9)
    # Marker size encodes the physical-face spectral weight.
    for direction, color, label in ((3, BLUE, "Lower central band"), (4, VERMILION, "Upper central band")):
        a.scatter(p, energies[:, direction], s=6 + 38*weights[:, direction],
                  color=color, alpha=.8, linewidths=0, label=label)
    a.legend(loc="upper center", bbox_to_anchor=(.54, 1), ncol=1)
    a.set(xlabel="Momentum (radians)", ylabel="Free pole energy (lattice units)")
    for width, color, marker in ((2, BLUE, "o"), (3, VERMILION, "s"), (4, GREEN, "^")):
        row = next(r for r in wilson["width_corners"] if r["width"] == width and r["dimension"] == 3)
        unique = {sum(c["corner_over_pi"]): c["lowest_positive_E"] for c in row["corners"]}
        keys = sorted(unique)
        b.semilogy(keys, [unique[k] for k in keys], color=color, marker=marker, label=f"Width {width}")
    b.set(xlabel="Components at pi (count)", ylabel="Lowest corner energy (lattice units)", xticks=[0,1,2,3])
    b.legend(loc="center right")
    a.text(.01, .985, "a", transform=a.transAxes, va="top", ha="left", fontweight="bold")
    b.text(.01, .985, "b", transform=b.transAxes, va="top", ha="left", fontweight="bold")
    save(fig, directory, "wilson_dispersion")
    return validate(directory)
