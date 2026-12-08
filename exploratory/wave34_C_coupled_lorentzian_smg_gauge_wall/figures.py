"""Deterministic Arial figures from the computed wall and spectral data."""

from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt, ticker
import numpy as np
from PIL import Image

BLUE, VERMILION, GREEN = "#0072B2", "#D55E00", "#009E73"


def setup():
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if arial.exists():
        font_manager.fontManager.addfont(arial)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9,
        "axes.spines.right": False, "axes.spines.top": False,
        "pdf.fonttype": 42, "mathtext.default": "regular",
        "axes.unicode_minus": False,
    })


def save(fig, prefix):
    png = prefix.with_suffix(".png")
    pdf = prefix.with_suffix(".pdf")
    fig.savefig(png, dpi=300, metadata={"Software": "Matplotlib"})
    fig.savefig(pdf, metadata={"Creator": "Matplotlib", "CreationDate": None, "ModDate": None})
    plt.close(fig)
    with Image.open(png) as bitmap:
        if bitmap.width < 1800 or any(abs(dpi-300) > 0.01 for dpi in bitmap.info["dpi"]):
            raise ArithmeticError("Unexpected PNG dimensions or resolution")
    fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
    names = [row.split()[0] for row in fonts]
    if not names or any(not re.search(r"\+Arial(?:MT|-.+)?$", name) for name in names):
        raise ArithmeticError(f"Unexpected PDF fonts: {names}")


def wall_figure(wall, directory):
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 2.8), layout="constrained")
    width = [point["width"] for point in wall]
    left.semilogy(width, [point["ssh_tunneling"] for point in wall], "o-", color=BLUE,
                  label="SSH endpoint hopping")
    left.semilogy(width, [point["ssh_trial_bound"] for point in wall], "--", color=GREEN,
                  label="Variational upper bound")
    left.set(ylabel="Endpoint hopping (energy units)", xlabel="Slab width (sites)")
    left.legend(frameon=False, loc="upper right", fontsize=8)
    right.plot(width, [point["above_band_gap"] for point in wall], "s-", color=VERMILION,
               label="Above six-state band")
    right.set(ylabel="Spectral gap (energy units)", xlabel="Slab width (sites)", ylim=(0, 0.35))
    right.legend(frameon=False, loc="lower right", fontsize=8)
    for axis in (left, right):
        axis.set_xticks(width)
    # Keep log tick glyphs in the Arial text renderer.
    left.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, _: f"{y:g}"))
    save(fig, directory/"wall_width")


def spatial_figure(spatial, directory):
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 2.8), layout="constrained")
    p = np.linspace(-np.pi, np.pi, 129)
    poles = spatial["probes"]["left"]["poles"]
    hop = spatial["hopping"][0]
    for q, color in [("1", BLUE), ("-1", VERMILION)]:
        group = np.array(poles[q])
        low = group[group[:, 0] < 2*hop]
        energy = np.average(low[:, 0], weights=low[:, 1])
        left.plot(p, int(q)*(energy+2*hop*np.cos(p)), color=color,
                  label="Addition" if q == "1" else "Removal")
    left.axhline(0, color="#555555", linewidth=0.7, linestyle=":")
    left.set(xlabel="Longitudinal momentum (rad/site)", ylabel="Low pole energy (energy units)")
    left.legend(frameon=False, fontsize=8)
    rows = [row for row in spatial["rows"] if row["face"] == "left"]
    right.plot(p, [row["R00"] for row in rows], color=BLUE, label="Elementary R00")
    right.plot(p, [row["determinant"] for row in rows], color=GREEN, label="Combined determinant")
    right.set(xlabel="Longitudinal momentum (rad/site)", ylabel="Zero-frequency value (lattice units)", ylim=(-1.15, 0.22))
    right.legend(frameon=False, fontsize=8, loc="center")
    save(fig, directory/"spatial_poles")
