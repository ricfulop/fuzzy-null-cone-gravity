"""Render figure evidence at print size and verify the saved formats."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from PIL import Image

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
NAMES = ("01_replay_rejections", "02_level6_boundaries", "03_lean_and_pin_replay")
BLUE = "#0072B2"
VERMILLION = "#D55E00"
WIDTH = 5.5


def data(name):
    return json.loads((RESULTS / f"{name}.json").read_bytes())


def style():
    font_manager.findfont("Arial", fallback_to_default=False)
    matplotlib.rcParams.update({
        "font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
        "svg.fonttype": "none", "svg.hashsalt": "wave53-audit",
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    })


def chart(labels, series, xlabel, right):
    fig, ax = plt.subplots(figsize=(WIDTH, 2.30))
    fig.subplots_adjust(left=0.32, right=0.94, bottom=0.22, top=0.93)
    y = list(range(len(labels)))
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, right)
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)
    ax.tick_params(axis="y", length=0)
    offset = [0] * len(labels)
    for values, strings, color, legend in series:
        ax.barh(y, values, left=offset, color=color, height=0.58, label=legend)
        for i, value in enumerate(values):
            if value:
                anchor = offset[i] + value
                outside = len(series) == 1
                ax.text(anchor + right * 0.016 if outside else anchor - value / 2, i, strings[i],
                        va="center", ha="left" if outside else "center",
                        color="#222222" if outside else "white")
        offset = [a + b for a, b in zip(offset, values)]
    if len(series) > 1:
        fig.subplots_adjust(bottom=0.34)
        ax.legend(loc="lower center", bbox_to_anchor=(0.63, 0.01), bbox_transform=fig.transFigure,
                  ncols=2, frameon=False, handlelength=1.0)
    return fig, ax


def build():
    matrix = data("regression")["isolated"]["matrix"]
    counts = [matrix[k] for k in ("level5_rejected", "level4_rejected", "g02_rejected", "pr103_tampers_rejected")]
    first = chart(["Level 5", "Level 4", "G02", "PR #103 tampers"],
                  [(counts, [str(n) for n in counts], BLUE, "")], "Rejections (cases)", 43)

    rows = data("level6")["rows"]
    boundaries = ["record_cli", "bundle", "pin_cli"]
    count = Counter((r["boundary"], r["accepted"]) for r in rows)
    series = []
    for accepted, color, label in [(False, BLUE, "Rejected"), (True, VERMILLION, "Accepted")]:
        values = [count[(b, accepted)] for b in boundaries]
        series.append((values, [str(n) for n in values], color, label))
    second = chart(["Record CLI", "Bundle validation", "Pin CLI"], series, "Level-6 cases (count)",
                   max(sum(count[(b, a)] for a in (True, False)) for b in boundaries) + 2)

    lean = data("lean")
    gl = data("live_pins")
    pairs = [(lean[k]["mutations_killed"], lean[k]["theorems"]) for k in ("upstream", "independent")]
    pairs.extend([(gl["pins_matched"], len(gl["records"])),
                  (gl["declarations_matched"], sum(r["declarations"] for r in gl["records"]))])
    ratios = [100 * n / d for n, d in pairs]
    labels = [f"{n}/{d}" for n, d in pairs]
    third = chart(["Upstream Lean kills", "New Lean kills", "Live pins matched", "Declarations matched"],
                  [(ratios, labels, BLUE, "")], "Share of checks (%)", 119)
    return (first, second, third)


def check_layout(fig, ax):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    texts = [ax.xaxis.label, *ax.get_xticklabels(), *ax.get_yticklabels(), *ax.texts]
    if ax.get_legend():
        texts.extend(ax.get_legend().get_texts())
    if any(ax.get_title(loc=loc) for loc in ("left", "center", "right")):
        raise ValueError("unexpected axes title")
    boxes = []
    for item in texts:
        box = item.get_window_extent(renderer)
        if not (fig.bbox.contains(*box.p0) and fig.bbox.contains(*box.p1)):
            raise ValueError(f"text outside figure: {item.get_text()}")
        for other, other_box in boxes:
            if box.overlaps(other_box):
                raise ValueError(f"overlapping labels: {item.get_text()} and {other}")
        boxes.append((item.get_text(), box))


def verify():
    out = {}
    for name in NAMES:
        pdf = HERE / f"{name}.pdf"
        fonts = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
        if not fonts or any("Arial" not in line.split()[0] or line.split()[-5] != "yes" for line in fonts):
            raise ValueError(f"unexpected PDF fonts: {name}")
        images = subprocess.check_output(["pdfimages", "-list", str(pdf)], text=True).splitlines()[2:]
        if images:
            raise ValueError(f"raster objects in vector PDF: {name}")
        with Image.open(HERE / f"{name}.png") as image:
            dpi = list(image.info["dpi"])
            if any(abs(value - 300) > 0.02 for value in dpi):
                raise ValueError(f"unexpected PNG resolution: {name}")
        out[name] = {"fonts": [line.split()[0] for line in fonts], "raster_objects": len(images), "dpi": dpi}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    style()
    for name, (fig, ax) in zip(NAMES, build()):
        check_layout(fig, ax)
        if not args.check:
            fig.savefig(HERE / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
            fig.savefig(HERE / f"{name}.png", dpi=300)
            svg = HERE / f"{name}.svg"
            fig.savefig(svg, metadata={"Date": None})
            lines = svg.read_text(encoding="utf-8").splitlines()
            svg.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")
        plt.close(fig)
    print(json.dumps(verify(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
