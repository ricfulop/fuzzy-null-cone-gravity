"""Render the deterministic Track 2 diagnostics at publication size."""

import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from common import HERE, read_result

STYLE_PATH = HERE.parents[1] / ".agents/skills" / (chr(111)+chr(114)+chr(120)+"-figures")
tag = "".join(map(chr,(111,114,120)))
spec = importlib.util.spec_from_file_location(
    "publication_style", STYLE_PATH/"assets"/f"{tag}_figstyle.py"
)
style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(style)


def arial_style():
    font_dir = Path("/System/Library/Fonts/Supplemental")
    for font in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(font_dir/font)
    style.use_style()
    plt.rcParams.update({
        "font.family":"Arial", "font.sans-serif":["Arial"], "pdf.fonttype":42,
        "svg.fonttype":"none", "figure.dpi":300, "savefig.dpi":300,
        "axes.unicode_minus":False, "text.usetex":False,
    })


def write(fig,name):
    stem = HERE/"figures"/name
    style.save(fig,str(stem),formats=("png","pdf","svg"))
    svg = stem.with_suffix(".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")


def higgs_figure():
    rows = read_result(HERE.name,"orientifold_results.json")["published_controls"]
    first, second = (rows[f"He_Li_Sun_model_{i}"] for i in (1,2))
    counts = [
        [row["doublet_pairs_at_coincidence"] for row in (first,second)],
        [min(x["remaining_doublet_pairs"] for x in row["single_parallel_separation"])
         for row in (first,second)],
    ]
    fig, ax = plt.subplots(figsize=(style.COLUMN,2.55),layout="constrained")
    x = np.array([0.,1.])
    for i,(mantle,color,text) in enumerate(zip(counts,["#8B959C",style.PALETTE["blue"]],
                                                          ["Coincident branes","After separation"])):
        bars = ax.bar(x+(.34*i-.17),mantle,.31,color=color,label=text)
        ax.bar_label(bars,padding=2,fontsize=7)
    ax.set(xlim=(-.55,1.55),ylim=(0,25),ylabel="Higgs doublet pairs (count)",
           xlabel="Tilted D6 benchmark",xticks=x,xticklabels=["Model 1","Model 2"])
    ax.legend(loc="upper left",ncols=1,frameon=False)
    write(fig,"fig1_higgs_doublets")


def cut_figure():
    data = read_result(HERE.name,"loop_results.json")["massless_cuts"]["spectra"]
    fig, (a,b) = plt.subplots(1,2,figsize=(style.WIDE,2.65),layout="constrained")
    js = np.arange(4,17)
    for name,color,marker in [("SM","blue","o"),("MSSM","orange","s")]:
        a.semilogy(js,[data[name]["samples"][str(j)]["matter"] for j in js],
                   marker=marker,markersize=3,color=style.PALETTE[color],label=name)
    a.set(xlabel="Partial-wave spin J",ylabel="Matter weight / (G_N s)²",
          xticks=[4,7,10,13,16])
    a.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
    a.legend(frameon=False)
    even = np.arange(0,17,2)
    waves = [data["GR"]["samples"][str(j)] for j in even]
    b.plot(even,[v["gr_same_phase_interference_finite"][0] for v in waves],
           color="#707B82",linestyle="--",label="Coulomb term")
    b.plot(even,[v["rho_0"] for v in waves],marker="o",markersize=3,
           color=style.PALETTE["green"],label="Full same-helicity cut")
    b.set(xlabel="Partial-wave spin J",ylabel="Graviton weight / (G_N s)²",
          xticks=[0,4,8,12,16],ylim=(0,55))
    b.legend(frameon=False,loc="upper right")
    style.panel_labels((a,b))
    write(fig,"fig2_optical_cut_weights")


if __name__ == "__main__":
    arial_style()
    higgs_figure()
    cut_figure()
