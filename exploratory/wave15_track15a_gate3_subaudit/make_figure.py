"""Render the independent Attack 1 results at report size with Arial fonts."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent


def draw():
    font_dir = Path("/System/Library/Fonts/Supplemental")
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(font_dir / name)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42, "svg.fonttype": "path",
        "axes.unicode_minus": False, "svg.hashsalt": "wave15-gate3-phase-one",
    })
    data = json.loads((HERE / "attack1_results.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(7.05, 3.05), layout="constrained")
    blue, rust, gray = "#12658c", "#aa431a", "#72777e"
    left, right = axes
    caps = np.arange(40,46)
    for sign, color, style, marker, label in [
        ("1",blue,"-","o","Physical pole"), ("-1",rust,"--","s","Inverted pole"),
    ]:
        distance = [data["scan"][str(k)]["phase"][sign]["relative_distance"] for k in caps]
        left.plot(caps, distance, color=color, linestyle=style, marker=marker,
                  markersize=4.5, label=label)
    left.set(yscale="log", xlabel="Impact cutoff (inverse gap units)",
             ylabel="Relative phase-1 distance", ylim=(1e-9,4))
    left.set_xticks(caps)
    left.set_yticks([1,1e-2,1e-4,1e-6,1e-8])
    left.yaxis.set_major_formatter(FuncFormatter(lambda x,p: "1" if x==1 else f"1e{int(np.log10(x))}"))
    left.axhspan(1e-6,1e-4,color=gray,alpha=.13)
    left.legend(loc="center right", frameon=False, fontsize=8)

    fixed = sorted((float(a),row["phase"]["relative_distance"]) for a,row in data["fixed"].items())
    right.plot(*zip(*fixed),color=blue, marker="o", linewidth=1.4, markersize=4.5)
    right.axhline(1e-6,color=gray,linestyle="--",linewidth=1)
    right.axvline(data["schur_max"][1]["a3"],color=rust,linestyle=":",linewidth=1.2)
    right.annotate("Schur estimate",xy=(2.9954,2e-7),xytext=(2.981,2e-7),color=rust,
                   ha="left",va="center",arrowprops={"arrowstyle":"-","color":rust, "lw":0.75})
    right.set(yscale="log",ylim=(5e-9,6e-6),xlabel="Fixed amplitude coupling a3",
              ylabel="Relative phase-1 distance")
    right.set_yticks([1e-8,1e-7,1e-6])
    right.yaxis.set_major_formatter(FuncFormatter(lambda x,p: f"1e{int(np.log10(x))}"))
    for axis, panel in zip(axes, ("a","b")):
        axis.text(.01,1.03,panel,transform=axis.transAxes,fontweight="bold")
        axis.grid(axis="y",color="#d9dce0",linewidth=.55,zorder=0)
    fig.savefig(HERE / "phase_one.pdf", metadata={"CreationDate": None, "ModDate": None})
    svg = HERE / "phase_one.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    fig.savefig(HERE / "phase_one.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    draw()
