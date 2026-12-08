"""Render deterministic figures and audit the placement of visible labels."""
import argparse
from fractions import Fraction
from io import BytesIO
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import NullFormatter

HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1] / "artifacts" / "wave32-N6-4d-ir-finite-graviton-sm-bootstrap-2026-12-06"
BLUE, ORANGE, GREEN, PURPLE = "#0072B2", "#D55E00", "#009E73", "#CC79A7"


def style():
    font_file = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if font_file.exists():
        font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial"],
        "font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
        "axes.spines.right": False, "axes.linewidth": 0.7,
        "savefig.dpi": 300, "text.color": "#222222",
        "axes.labelcolor": "#222222", "xtick.color": "#222222", "ytick.color": "#222222",
    })
    selected = font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]),
                                    fallback_to_default=False)
    if font_manager.FontProperties(fname=selected).get_name() != "Arial":
        raise ValueError("Arial was not selected")


def render(fig, ax, name, check):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels = [ax.xaxis.label, ax.yaxis.label, *ax.get_xticklabels(), *ax.get_yticklabels(),
              *ax.legend_.get_texts()]
    boxes = [(label.get_text(), label.get_window_extent(renderer)) for label in labels
             if label.get_visible() and label.get_text()]
    canvas = fig.bbox
    for i, (name_a, box_a) in enumerate(boxes):
        if (box_a.x0 < canvas.x0 or box_a.x1 > canvas.x1
                or box_a.y0 < canvas.y0 or box_a.y1 > canvas.y1):
            raise ValueError(f"Clipped label {name_a}")
        for name_b, box_b in boxes[i+1:]:
            if box_a.overlaps(box_b):
                raise ValueError(f"Overlapping labels {name_a} and {name_b}")
    for suffix, metadata in [("png", {"Software": "Matplotlib"}),
                             ("pdf", {"CreationDate": None, "ModDate": None, "Creator": "Matplotlib"})]:
        stream = BytesIO()
        fig.savefig(stream, format=suffix, metadata=metadata)
        data = stream.getvalue()
        path = ARTIFACTS / f"{name}.{suffix}"
        if check:
            if path.read_bytes() != data:
                raise ValueError(f"Figure byte mismatch: {path}")
        else:
            path.write_bytes(data)
    plt.close(fig)
    print(f"{name}: Arial, {len(boxes)} labels within canvas, zero overlaps")


def plot_soft(rows, check):
    values = [float(Fraction(row["energy_floor"])) for row in rows]
    fig, ax = plt.subplots(figsize=(5.2, 3.15))
    fig.subplots_adjust(left=0.17, right=0.96, bottom=0.18, top=0.91)
    ax.loglog(values, [float(Fraction(row["gram"])) for row in rows], color=BLUE,
              linewidth=1.65, label="Unweighted loss")
    ax.loglog(values, [float(Fraction(row["soft_weighted_gram"])) for row in rows], color=ORANGE,
              marker="o", markersize=4, linewidth=1.65, label="Energy-weighted loss")
    ax.set_xlim(0.8e-8, 0.16)
    ax.set_ylim(0.5e-8, 2.8)
    ax.set_xticks([1e-8, 1e-6, 1e-4, 1e-2], ["1e−8", "1e−6", "1e−4", "1e−2"])
    ax.set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1], ["1e−8", "1e−6", "1e−4", "1e−2", "1"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Fraction of event energy assigned to radiation")
    ax.set_ylabel("Loss or weighted loss")
    ax.grid(axis="y", color="#DDDDDD", linewidth=0.6)
    ax.legend(loc="lower right", frameon=False)
    render(fig, ax, "soft-loss", check)


def plot_cone(rows, check):
    fig, ax = plt.subplots(figsize=(5.2, 3.15))
    fig.subplots_adjust(left=0.17, right=0.96, bottom=0.18, top=0.91)
    for j, color, marker in [(4, BLUE, "o"), (8, ORANGE, "s"),
                              (16, GREEN, "^"), (32, PURPLE, "D")]:
        group = [row for row in rows if row["orbital_J"] == j]
        grid = [row["energy_cells"] for row in group]
        widths = [float(Fraction(row["upper"]) - Fraction(row["lower"])) for row in group]
        ax.plot(grid, widths, color=color, marker=marker, linewidth=1.5, markersize=5,
                label=f"J = {j}")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks([8, 32, 128], ["8", "32", "128"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(0.024, 1.85)
    ax.set_yticks([0.03, 0.1, 0.3, 1], ["0.03", "0.1", "0.3", "1"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Energy cells")
    ax.set_ylabel("Width of support enclosure")
    ax.grid(axis="y", color="#DDDDDD", linewidth=0.6)
    ax.legend(loc="upper right", ncol=2, frameon=False)
    render(fig, ax, "cone-refinement", check)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = json.loads((ARTIFACTS / "scorecard.json").read_text())
    style()
    plot_soft(data["operator_error_controls"]["weighted_loss"], args.check)
    plot_cone(data["coupled_cone_controls"], args.check)


if __name__ == "__main__":
    main()
