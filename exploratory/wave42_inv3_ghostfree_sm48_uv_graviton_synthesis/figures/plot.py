"""Render the Euclidean inverse dispersion and scalar control spectra."""

from datetime import datetime, timezone
import os
from pathlib import Path

from flint import acb, ctx
import matplotlib as mpl
from matplotlib import font_manager, pyplot as plt, ticker
import numpy as np

from dispersion import model
from figures.figure_style import WIDE, figure_grid, panel_labels, use_style

DEFAULT_ARIAL = "/System/Library/Fonts/Supplemental/Arial.ttf"


def make_figure(out, continuum):
    arial = Path(os.environ.get("ARIAL_TTF", DEFAULT_ARIAL))
    if arial.is_file():
        font_manager.fontManager.addfont(arial)
    use_style()
    mpl.rcParams.update({
        "font.family": "Arial", "axes.unicode_minus": True, "savefig.dpi": 300,
        "svg.hashsalt": "inverse-dispersion", "pdf.fonttype": 42,
    })
    fig, axes = figure_grid(1, 2, width=WIDE, ratio=0.47)
    left, right = axes
    xs = np.geomspace(4, 48, 161)
    opacity = {"matter": "-", "log_enhanced": "--", "regge_tail": "-.", "fractional_power": ":"}
    names = {"matter": "Matter cut", "log_enhanced": "Log-enhanced",
             "regge_tail": "Regge-like tail", "fractional_power": "Fractional power"}
    with ctx.workprec(96):
        for key, style in opacity.items():
            ys = [float((model(acb(-x), True, key)[0] + 1 / acb(x)).real.mid()) for x in xs]
            left.plot(xs, ys, style, label=names[key])
    left.axhline(0, color="0.5", lw=0.6)
    left.legend(loc="upper right")
    left.set(xlabel="Euclidean x (s = −x, Planck units)", ylabel="Inverse F(−x) (Planck units)",
             xscale="log")
    left.set_xticks([4, 8, 16, 32], ["4", "8", "16", "32"])
    left.xaxis.set_minor_formatter(ticker.NullFormatter())
    right.axvline(1, color="0.5", lw=0.6)
    spectra = continuum["spectra"]
    for j, style in zip((0, 2, 4, 6), ("-", "--", "-.", ":"), strict=True):
        right.loglog(np.array(spectra["s"], dtype=float), np.array(spectra[str(j)], dtype=float),
                     style, label=f"J = {j}")
    right.set(xlabel="s (Planck units)", ylabel="Scalar absorptive eigenvalue Im F(J)")
    right.legend(loc="lower right")
    panel_labels(axes)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / "dispersion_and_continuum"
    fixed = datetime(2026, 12, 7, tzinfo=timezone.utc)
    fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": fixed, "ModDate": fixed})
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    svg = stem.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date": "2026-12-07"})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)
