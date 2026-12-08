"""Build projected moment polygons and a continuum threshold control."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import os
import subprocess

import matplotlib as mpl
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.spatial import ConvexHull
from flint import arb

from control import moment_weight
from figure_style import BASELINE, PALETTE, TEXT, WIDE, _audit, use_style


def save(fig, root, stem):
    problems = _audit(fig)
    if problems:
        raise ValueError(", ".join(problems))
    fig.savefig(root / f"{stem}.pdf", metadata={"CreationDate": None})
    fig.savefig(root / f"{stem}.png", dpi=300)
    svg = root / f"{stem}.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)
    pdf_rows = subprocess.check_output(
        ["pdffonts", str(root / f"{stem}.pdf")], text=True
    ).splitlines()[2:]
    if len(pdf_rows) != 1 or "+ArialMT" not in pdf_rows[0] or "yes yes" not in " ".join(
        pdf_rows[0].split()
    ):
        raise ArithmeticError(f"PDF font inventory failed: {pdf_rows}")
    with Image.open(root / f"{stem}.png") as png:
        if any(abs(dpi - 300) > 0.01 for dpi in png.info["dpi"]):
            raise ArithmeticError("PNG is not 300 dpi")


def moment_figure(data, root):
    final = data["control_sdp"][-1]
    spins = final["spins"]
    cap = float(Fraction(final["finite_lambda_max"]))
    corners = np.array(list(product((0, 1), repeat=len(spins))))
    weights = np.array([[float(moment_weight(j, n)) for n in (1, 2, 3)] for j in spins])
    coords = corners @ weights
    fig, axes = plt.subplots(1, 3, figsize=(WIDE, 2.28), layout="constrained")
    for ax, (i, j) in zip(axes, ((0, 1), (0, 2), (1, 2)), strict=True):
        points = coords[:, [i, j]]
        hull = ConvexHull(points)
        polygon = points[np.r_[hull.vertices, hull.vertices[0]]]
        ax.fill(*polygon.T, color=PALETTE["blue"], alpha=0.24)
        ax.plot(*polygon.T, color=PALETTE["blue"], label="All energies")
        ax.plot(*(cap*polygon).T, color=PALETTE["red"], linestyle="--",
                label="5 collocation energies")
        ax.set_xlabel(f"Control moment m{i+1} [1]")
        ax.set_ylabel(f"Control moment m{j+1} [1]")
        ax.locator_params(nbins=4)
    axes[0].legend(loc="upper left")
    save(fig, root, "control_moment_projections")


def spectral_figure(data, root):
    rows = data["spectral_control"]
    energy = [float(Fraction(row["energy"])) for row in rows]
    weight = [float(arb(row["weight_arb"])) for row in rows]
    fig, ax = plt.subplots(figsize=(TEXT, 2.85), layout="constrained")
    ax.axvspan(0, 1, color=PALETTE["blue"], alpha=0.09)
    ax.axvline(1, color=BASELINE, linestyle=":", label="Planck threshold at M = M_P")
    ax.plot(energy, weight, color=PALETTE["blue"], label="J = 4 continuum, λ = 1")
    ax.axhline(0, linewidth=0.75, color=PALETTE["red"], linestyle="--",
               label="J = 4 decoupled, λ = 0")
    ax.set_xlim(0, 2)
    ax.set_xlabel("Upper energy E / M [1]")
    ax.set_ylabel("Cumulative absorptive weight [1]")
    ax.legend(loc="upper left")
    save(fig, root, "control_high_spin_continuum")


def make_figures(data, root):
    use_style()
    arial = Path(os.environ.get("ARIAL_TTF", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    font_manager.fontManager.addfont(arial)
    if font_manager.FontProperties(fname=arial).get_name() != "Arial":
        raise ValueError("ARIAL_TTF must point to Arial Regular")
    mpl.rcParams.update({"font.family": "Arial", "axes.unicode_minus": False,
                         "svg.hashsalt": "w29-r3a", "text.parse_math": False})
    moment_figure(data, root)
    spectral_figure(data, root)
