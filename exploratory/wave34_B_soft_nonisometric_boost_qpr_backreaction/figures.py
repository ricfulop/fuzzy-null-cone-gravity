"""Reproduce the Arial-only deterministic evidence figures and audit outputs."""

from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")

from matplotlib import font_manager
from matplotlib import pyplot as plt
import numpy as np
from PIL import Image

COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"]
STAMP = datetime(2026, 12, 6, tzinfo=timezone.utc)


def style():
    configured = os.environ.get("W34B_ARIAL")
    if configured:
        font_manager.fontManager.addfont(configured)
    elif Path("/System/Library/Fonts/Supplemental/Arial.ttf").is_file():
        font_manager.fontManager.addfont("/System/Library/Fonts/Supplemental/Arial.ttf")
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "axes.axisbelow": True, "grid.alpha": 0.28,
                         "figure.dpi": 120, "legend.frameon": False})


def save(fig, path):
    fig.savefig(path.with_suffix(".png"), dpi=300, metadata={"Software": "Matplotlib"})
    fig.savefig(path.with_suffix(".pdf"), dpi=300,
                metadata={"CreationDate": STAMP, "ModDate": STAMP, "Creator": "Wave 34 B"})
    plt.close(fig)


def boost_plot(data, path):
    fig, (ax, second) = plt.subplots(1, 2, figsize=(7.6, 3.05), layout="constrained")
    rows = data["rows"]
    n = max(r["N"] for r in rows)
    for i, (method, label, marker) in enumerate(
        (("sandwich", "Sandwich", "o"), ("success_Petz", "Petz success", "D"))
    ):
        sweep = [r for r in rows if r["method"] == method and r["N"] == n]
        ax.scatter([r["eps_edge"] for r in sweep], [r["lie_opnorm"] for r in sweep],
                   marker=marker, color=COLORS[i], label=label, zorder=3, s=29)
        second.scatter([r["eps_edge"] for r in sweep], [r["first_action_opnorm"] for r in sweep],
                       marker=marker, color=COLORS[i], s=29, zorder=3)
    z = np.linspace(0., 1., 301)
    edge = np.maximum(3*z, 4*z**(16/9))
    u, v = z*z, z**(32/9)
    diagonal = (50/7) - 2*u - (36/7)*v
    exact = np.sqrt(diagonal**2 + (15/7)**2*(1-u)**2 + (172/147)*z**(98/9)*(u-v)**2)
    ax.plot(edge, exact, "--", color=COLORS[2], linewidth=1.1, label="Exact sandwich frontier")
    for panel in (ax, second):
        panel.set(xlabel="Descendant energy error (cost units)", xlim=(-0.18, 4.18))
    ax.set(ylabel="Boost commutator defect (norm)")
    second.set(ylabel="Encoded first-action error (norm)")
    ax.legend(fontsize=8)
    save(fig, path)


def qpr_plot(data, path):
    fig, (ax, second) = plt.subplots(1, 2, figsize=(7.6, 3.05), layout="constrained")
    g = [r["g"] for r in data["rows"]]
    for i, (mode, label, marker, style) in enumerate((
        ("shared", "Shared parent · pair", "o", "-"), ("closed", "Closed diamonds · pair", "s", "-"),
        ("closed", "Closed diamonds · triple", "^", "--"),
    )):
        key = "triple_max_L1_spectral" if i == 2 else "pair_max_L1_spectral"
        ax.plot(g, [r[mode][key] for r in data["rows"]], marker=marker, linestyle=style,
                color=COLORS[i], label=label, linewidth=1.2, markersize=4)
    for i, (key, label) in enumerate((("otoc_all_to_all", "All to all"), ("otoc_chain", "Chain"))):
        second.plot(g, [r[key] for r in data["rows"]], marker=["o", "s"][i],
                    color=COLORS[i], label=label, linewidth=1.2, markersize=4)
    ax.set(xlabel="Interaction strength (model units)", ylabel="Maximum spectral L1 error")
    second.set(xlabel="Interaction strength (model units)", ylabel="Squared commutator (normalized)")
    ax.legend(fontsize=8)
    second.legend(fontsize=8)
    save(fig, path)


def entropy_plot(data, path):
    from fractions import Fraction

    fig, ax = plt.subplots(figsize=(5.3, 3.05), layout="constrained")
    q = [float(Fraction(r["q"])) for r in data["rows"]]
    ax.plot(q, [r["linear_Sgen_delta_nats"] for r in data["rows"]], "o-",
            color=COLORS[0], label="Fixed modular slope")
    ax.plot(q, [r["nonlinear_area_delta_nats"] for r in data["rows"]], "s-",
            color=COLORS[1], label="Running modular area response")
    ax.axhline(0, color=COLORS[2], linestyle="--", linewidth=1.1, label="Running response Sgen change")
    ax.set(xlabel="Final stress probability q", ylabel="Entropy or area change (nats)")
    ax.legend(fontsize=8, loc="lower left")
    save(fig, path)


def render(results, directory):
    style()
    directory.mkdir()
    args = (("boost_frontier", boost_plot, "boost"),
            ("triple_diamond", qpr_plot, "qpr"), ("entropy_jump", entropy_plot, "entropy"))
    audit = {}
    for name, plot, key in args:
        path = directory/name
        plot(results[key], path)
        pdffonts = subprocess.check_output(["pdffonts", str(path.with_suffix(".pdf"))], text=True)
        rows = [line.split() for line in pdffonts.splitlines()[2:] if line.strip()]
        fonts = [line[0].split("+")[-1] for line in rows]
        if not fonts or set(fonts) != {"ArialMT"} or any(line[-5] != "yes" for line in rows):
            raise ValueError(pdffonts)
        with Image.open(path.with_suffix(".png")) as im:
            if any(abs(dpi-300) > 0.01 for dpi in im.info["dpi"]):
                raise ValueError(f"PNG resolution differs from 300 dpi: {im.info}")
            audit[name] = {"pdf_fonts": fonts, "all_embedded": True, "png_dpi": 300,
                           "png_pixels": list(im.size)}
    return audit
