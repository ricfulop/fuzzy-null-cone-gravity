"""Render the two finite-model comparisons from computed evidence."""
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np
from PIL import Image

BLUE, ORANGE, GREEN, VERMILION = "#0072B2", "#E69F00", "#009E73", "#D55E00"


def render(path, qpr, boost):
    directory = path/"figures"
    directory.mkdir()
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if arial.exists():
        font_manager.fontManager.addfont(str(arial))
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 10, "axes.unicode_minus": False,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "savefig.dpi": 300,
    })

    def save(fig, label):
        fig.savefig(directory/f"{label}.png", dpi=300)
        fig.savefig(directory/f"{label}.pdf", metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 3.5), layout="constrained")
    styles = (("paired_spectral_l1", "Paired fibers", BLUE, "o"),
              ("unpaired_spectral_l1", "Perturbed control", VERMILION, "s"))
    times = sorted({s["time"] for r in qpr for s in r["samples"] if s["time"] > 0})
    for field, label, color, marker in styles:
        vals = [np.array([s[field] for r in qpr for s in r["samples"] if s["time"] == t]) for t in times]
        lo, mid, hi = [np.maximum([f(values) for values in vals], 1e-16) for f in (np.min, np.median, np.max)]
        ax.fill_between(times, lo, hi, color=color, alpha=0.16)
        ax.plot(times, mid, marker=marker, color=color, label=label)
    ax.set(yscale="log", xlabel="Comparison time (model time units)", ylabel="Overlap spectral L1 distance")
    ax.legend(frameon=False)
    ax.grid(axis="y", color="#DDDDDD", linewidth=0.6)
    save(fig, "qpr_overlap")

    fig, ax = plt.subplots(figsize=(6.2, 3.55), layout="constrained")
    rows = boost["codes"]
    d = [r["dimension"] for r in rows]
    styles = (("ceiling_probe", "Ceiling: stretched probe", VERMILION, "s", "-"),
              ("ceiling_edge", "Ceiling: low-spin edge", ORANGE, "v", "-"),
              ("entropy_target", "Entropy target", "#555555", None, "--"),
              ("retained_probe", "Word-preserving: stretched probe", BLUE, "o", "-"),
              ("fourier_probe", "Fourier transport: stretched probe", GREEN, "^", "-"))
    for field, label, color, marker, linestyle in styles:
        ax.plot(d, [max(r[field], 1e-16) for r in rows], label=label,
                color=color, marker=marker, linestyle=linestyle)
    ax.set(xscale="log", yscale="log", xlabel="Fundamental Hilbert-space dimension",
           ylabel="Boost commutator defect (dimensionless)")
    ax.set_xticks(d, [str(n) for n in d])
    ax.set_xticks([], minor=True)
    ax.set_ylim(7e-16, 80)
    ax.legend(loc="center right", ncol=1, frameon=True)
    ax.grid(axis="y", color="#DDDDDD", linewidth=0.6)
    save(fig, "boost_compression")

    audits = {}
    for png in sorted(directory.glob("*.png")):
        with Image.open(png) as im:
            dpi = im.info["dpi"]
            size = im.size
        pdf = png.with_suffix(".pdf")
        output = subprocess.check_output(["pdffonts", str(pdf)], text=True)
        rows = output.splitlines()[2:]
        fonts = [row.split()[0].split("+")[-1] for row in rows]
        if not fonts or any(not font.startswith("Arial") for font in fonts) or any("Type 3" in row for row in rows):
            raise ValueError(f"Unexpected fonts in {pdf.name}: {output}")
        if any(abs(x-300) > 0.05 for x in dpi):
            raise ValueError(f"Unexpected PNG resolution in {png.name}: {dpi}")
        audits[png.stem] = {"fonts": fonts, "png_size": size, "png_dpi": dpi}
    return audits
