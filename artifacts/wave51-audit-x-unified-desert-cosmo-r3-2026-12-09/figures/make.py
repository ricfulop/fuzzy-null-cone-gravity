"""Export the reheating controls at their final printed size."""
import argparse
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib
matplotlib.use("Agg")

from matplotlib import font_manager, pyplot as plt, ticker

from figure_style import PALETTE, TEXT, use_style


def make(arial):
    if arial is not None:
        font_manager.fontManager.addfont(arial)
    font_manager.findfont("Arial", fallback_to_default=False)
    use_style()
    plt.rcParams.update({"font.family":"Arial", "pdf.fonttype":42, "mathtext.fontset":"custom",
                         "mathtext.rm":"Arial", "mathtext.it":"Arial", "mathtext.bf":"Arial",
                         "text.usetex":False})
    evidence = json.loads((HERE.parent/"results/B3.json").read_text())
    data = evidence["measurements"]["condensate_robustness"]
    labels = ["Coherent baseline", "Half Higgs width", "Double Higgs width",
              "Half damping prefactor", "Matched spectral frequency", "No instant preheating",
              "Fragmented throughout", "Fragmentation at N = 2", "Fragmentation at N = 4"]
    temps = [r["T_reh_GeV"] for r in data["cases"]]
    threshold = data["M_Phi1_GeV"]
    fig, ax = plt.subplots(figsize=(TEXT, 3.5), layout="constrained")
    ax.axvline(threshold, color="#343434", ls="--", lw=1, zorder=0)
    for i, t in enumerate(temps):
        ax.scatter(t,i,marker="o" if t>threshold else "D",
                   color=PALETTE["blue"] if t>threshold else PALETTE["orange"], s=32, zorder=3)
    ax.set(xscale="log", yticks=range(len(labels)), yticklabels=labels,
           xlabel="Temperature at radiation–singlet equality (GeV)", xlim=(2e7,7e12))
    ax.grid(axis="x", alpha=.24)
    ax.invert_yaxis()
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda val, _: f"1e{round(math.log10(val))}"))
    ax.annotate("Phi-1 mass", (threshold, -.31), xytext=(4,0), textcoords="offset points", fontsize=8)
    fig.savefig(HERE/"reheating_sensitivity.pdf", metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(HERE/"reheating_sensitivity.png", dpi=300)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--arial", type=Path)
    make(parser.parse_args().arial)
