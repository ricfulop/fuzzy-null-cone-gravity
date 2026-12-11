"""Draw deterministic single-state diagnostics at final print width."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
from PIL import Image

HERE = Path(__file__).resolve().parent
WIDTH = 6.9
BLUE = "#0072b2"
ORANGE = "#d55e00"
DARK = "#343a40"


def configure():
    candidates = [os.environ.get("W56_ARIAL"), "/System/Library/Fonts/Supplemental/Arial.ttf"]
    for item in candidates:
        if item and Path(item).is_file():
            font_manager.fontManager.addfont(item)
            break
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "wave56-b2-audit", "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .6, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "axes.formatter.use_mathtext": False, "grid.color": "#ccd0d4",
    })


def save(fig, name):
    dpi = 300
    clock = datetime(2026, 12, 10, tzinfo=timezone.utc)
    fig.savefig(HERE / f"{name}.pdf", metadata={"CreationDate": clock, "ModDate": clock})
    svg = HERE / f"{name}.svg"
    fig.savefig(svg, metadata={"Date": "2026-12-10"})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(HERE / f"{name}.png", dpi=dpi)
    plt.close(fig)


def state_figure(e):
    state = e["stress"]
    base = e["sweeps"]["128/3"]["baseline"]
    independent = [base["joint"], state["l0"]["joint"], state["l2"]["joint"],
                   state["mixed_l1_l2"]["joint"], state["excited_omega4"]["joint"],
                   state["entangled_matter"]["joint"], state["angular_wall_l3"]["joint"]]
    labels = ["Headline, l=1", "l=0", "l=2", "l=1 + l=2", "Excited geometry",
              "Entangled matter", "Angular wall, l=3"]
    fig, ax = plt.subplots(figsize=(WIDTH, 3.1), layout="constrained")
    ys = range(len(labels))
    ax.scatter(independent, ys, facecolors=BLUE, edgecolors="black", linewidths=.4,
               label="Independent dressing clock", s=34, zorder=3)
    ax.scatter([state["shared_headline"]["joint"], state["shared_excited"]["joint"]], [0, 4],
               color=ORANGE, marker="D", linewidths=.4, edgecolors="black",
               label="Shared radial clock", s=35, zorder=3)
    ax.axvline(1e-6, color=DARK, linestyle="--", linewidth=.8, label="Target tolerance")
    ax.set(yticks=list(ys), yticklabels=labels, xscale="log", xlim=(1e-8, 1e9),
           xlabel="Maximum all-15 state residual / (4π ‖T‖ / A)")
    ax.invert_yaxis()
    ax.grid(axis="x", linewidth=.55)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="lower center", bbox_to_anchor=(.51, 1.015), ncols=3, frameon=False)
    save(fig, "clock_state_dependence")


def spike_figure(e):
    grids = e["sweeps"]
    sizes = [16, 32, 64, 128, 160]
    rows = [grids[f"{n}/3"] for n in sizes]
    fig, ax = plt.subplots(figsize=(WIDTH, 3.1), layout="constrained")
    ax.plot(sizes, [m["spike"]["lanczos"] for m in rows], "o-", color=BLUE,
            linewidth=1.25, label="Full operator, l max = 3", zorder=3)
    ax.scatter(160, grids["160/4"]["spike"]["lanczos"], facecolors="none", edgecolors=ORANGE, marker="D",
               label="Full operator, l max = 4", s=75, zorder=4)
    ax.plot([128, 160], [e["stress"]["angular_wall_l3"]["joint"], grids["160/3"]["wall"]["joint"]],
            "s--", color=DARK, linewidth=1.1, label="State at l max = 3")
    ax.scatter(160, grids["160/4"]["wall"]["joint"], facecolors="none", edgecolors=ORANGE, marker="v",
               label="State at l max = 4", s=75, zorder=4)
    ax.set(xlabel="Radial grid size K", ylabel="Residual norm / (4π ‖T‖ / A)",
           xticks=sizes, yscale="log", ylim=(1e7, 7e9), xlim=(8, 171))
    ax.grid(axis="y", linewidth=.55)
    ax.legend(loc="upper left", frameon=False)
    save(fig, "clock_cutoff_norm")


def audit():
    output = []
    for pdf in sorted(HERE.glob("*.pdf")):
        font_rows = subprocess.check_output(["pdffonts", pdf.name], cwd=HERE, text=True).splitlines()[2:]
        images = subprocess.check_output(["pdfimages", "-list", pdf.name], cwd=HERE, text=True).splitlines()[2:]
        png = pdf.with_suffix(".png")
        svg = pdf.with_suffix(".svg")
        with Image.open(png) as image:
            dpi = image.info["dpi"]
            pixels = image.size
        svg_text = svg.read_text()
        fonts = sorted({line.split()[0].split("+")[-1] for line in font_rows})
        if (not fonts or not all("Arial" in name for name in fonts)
                or not all(line.split()[-5] == "yes" for line in font_rows)
                or images or any(abs(d-300) > .1 for d in dpi) or "<image" in svg_text
                or "Arial" not in svg_text):
            raise ValueError(f"Figure encoding: {pdf.name}")
        output.append(dict(stem=pdf.stem, fonts=fonts, embedded_rasters=len(images),
                           png_dpi=[round(d, 2) for d in dpi], png_pixels=list(pixels),
                           svg_vector=True))
    if len(output) != 2:
        raise ValueError("Expected two figures")
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    dest = HERE.parent / "results/figures.json"
    if not args.check:
        configure()
        e = json.loads((HERE.parent / "results/physics.json").read_text())["e3b"]
        state_figure(e)
        spike_figure(e)
        dest.write_text(json.dumps(audit(), sort_keys=True, indent=2) + "\n")
    elif audit() != json.loads(dest.read_text()):
        raise ValueError("figure audit drift")
