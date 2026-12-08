"""Generate deterministic Arial publication graphics from the certificates."""
from datetime import datetime, timezone
from fractions import Fraction
import os
from pathlib import Path

from flint import arb, ctx
import matplotlib as mpl
from matplotlib import font_manager, pyplot as plt
import numpy as np

from dispersion import MODELS, ball, subtraction_moment
from figure_style import WIDE, _audit, figure_grid, panel_labels, use_style


def render(directory, optical, dispersion):
    arial = Path(os.environ.get("ARIAL_TTF", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    if not arial.is_file():
        raise FileNotFoundError("Set ARIAL_TTF to the installed Arial Regular font.")
    font_manager.fontManager.addfont(arial)
    use_style()
    mpl.rcParams.update({
        "font.family": "Arial", "savefig.dpi": 300,
        "svg.hashsalt": "wave43-fusion-a", "pdf.fonttype": 42,
    })
    fig, axes = figure_grid(1, 2, width=WIDE, ratio=0.49)
    left, right = axes
    labels = ("Finite band", "Threshold form factor", "Fractional tail")
    with ctx.workprec(96):
        cutoff = np.geomspace(0.01, 5.0, 192)
        for shape, label, ls in zip(MODELS, labels, ("--", "-", "-."), strict=True):
            frontier = [
                float(((arb(1)/32 - subtraction_moment(ball(str(x)), shape)) /
                       (2*arb(2).log())).mid())
                for x in cutoff
            ]
            left.semilogx(cutoff, frontier, ls=ls, label=label)
    last = list(dispersion["benchmarks"].values())[-1]
    left.axvline(float(last["lambda"]), linewidth=0.7, color="0.5", linestyle=":")
    left.axhline(0, color="0.5", linewidth=0.7)
    left.set(xlabel="Matter bandwidth / reduced Planck mass",
             ylabel="Gravitational cut coefficient at threshold", ylim=(-0.015, 0.025))
    left.set_xticks([0.01, 0.1, 1, 5], ["0.01", "0.1", "1", "5"])
    left.legend(loc="lower left")

    d = float(Fraction(optical["normalized_real_difference"]))
    floor = float(Fraction(optical["optimal_local_max_absorption_floor"]))
    shift = np.linspace(-6, 6, 181)
    b0, b4 = (shift + d/2)**2, (shift - d/2)**2
    right.plot(shift, b0, label="J = 0", color="#0072B2")
    right.plot(shift, b4, "--", label="J = 4", color="#D55E00")
    right.plot(shift, np.maximum(b0, b4), color="0.25", linewidth=0.8, label="Binding floor")
    right.scatter([0], [floor], color="0.25", s=13, zorder=5)
    right.set(xlabel="Common finite shift (unit-residue normalization)",
              ylabel="Required leading absorption", ylim=(0, 110))
    right.legend(loc="upper center")
    panel_labels(axes)
    fixed = datetime(2026, 12, 7, tzinfo=timezone.utc)
    directory.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    audit = _audit(fig)
    print("Figure layout audit:", audit or "clean")
    if audit:
        raise ValueError("Figure layout audit found defects.")
    stem = directory / "cut_window_and_optical_bound"
    fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": fixed, "ModDate": fixed})
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    svg = stem.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date": "2026-12-07"})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)
