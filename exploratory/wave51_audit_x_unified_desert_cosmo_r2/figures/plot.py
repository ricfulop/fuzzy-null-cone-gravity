"""Render the Spark intervals and the two independent closure diagnostics."""
import argparse
import json
import os
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import MaxNLocator
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from figure_style import TEXT, use_style

BLUE = "#097997"
ORANGE = "#b66021"
CHARCOAL = "#32333a"


def save(fig,name):
    fig.savefig(HERE/f"{name}.pdf",metadata={"Creator":"Wave 51 audit"})
    fig.savefig(HERE/f"{name}.png",dpi=300)
    svg = HERE/f"{name}.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    plt.close(fig)


def gauge(source, measured):
    fig,ax = plt.subplots(figsize=(TEXT,2.88),layout="constrained")
    fig.get_layout_engine().set(w_pad=.1,h_pad=.10)
    ax.axvspan(1.11,3.98903,color="#edf4f5",zorder=0)
    ax.axvline(1.049,color=ORANGE,linestyle="--",linewidth=1.2)
    ax.axvline(1.11,color=CHARCOAL,linestyle=":",linewidth=1.1)
    ax.axvline(3.98903,color=CHARCOAL,linestyle=":",linewidth=1.1)
    ax.axvline(4.01219,color=CHARCOAL,linestyle="--",linewidth=.8)
    values = [("±2σ", [r for r in measured["rows"] if max(map(abs,r["offsets"]))<=2],
               source["grids"]["2"]),
              ("±3σ", measured["rows"],source["grids"]["3"]),
              ("Degenerate",measured["controls"],source["controls"]["degenerate_rQD1_cube"])]
    for rank,(_,new,old) in enumerate(values):
        for y, rows, color, shape in [(rank-.10,new,BLUE,"o"),(rank+.10,old,"#555762","s")]:
            masses = [r["M_U"]/1e16 for r in rows]
            ax.hlines(y,min(masses),max(masses),color=color,lw=2.4)
            ax.plot([min(masses),max(masses)],[y,y],shape,c=color,ms=3)
    for color,shape,text in [(BLUE,"o","Independent gauge sweep"),("#555762","s","Source archive")]:
        ax.plot([],[],shape+"-",ms=3,color=color,label=text)
    ax.annotate("Extended ceiling",xy=(1.049,-.52),xytext=(.70,-.76),ha="left",va="bottom",
                color=ORANGE,arrowprops={"arrowstyle":"-","color":ORANGE,"lw":.7},fontsize=7)
    ax.text(3.97,-.71,"Canonical ceilings",ha="right",va="bottom",color=CHARCOAL,fontsize=7)
    ax.set(xlim=(.65,4.2),ylim=(2.45,-.88),yticks=[0,1,2],yticklabels=[r[0] for r in values],
           xlabel="Unification scale (10^16 GeV)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y",length=0)
    ax.legend(loc="center right",bbox_to_anchor=(.92,.46),frameon=False)
    save(fig,"unification_intervals")


def closure(physics):
    fig,axes = plt.subplots(1,2,figsize=(TEXT,2.70),layout="constrained")
    fig.get_layout_engine().set(w_pad=.12,h_pad=.10,wspace=.13)
    thermal = physics["thermal"]["scenarios"]
    ax = axes[0]
    for index, name in enumerate(["equilibrium","empty"]):
        sol = thermal["1_"+name]
        points = [(sol[k]["eta_B_fixed_phase"]/6.12e-10-1)*1e4 for k in ("BDF","Radau")]
        ax.scatter(points,[index-.08,index+.08],color=[BLUE,ORANGE],marker="o",s=14)
    ax.axvline(0,c=CHARCOAL,ls=":",lw=1)
    ax.set(yticks=[0,1],yticklabels=["Equilibrium","Empty"],ylim=(1.38,-.47),
           xlabel="Baryon residual (basis points)")
    ax.xaxis.set_major_locator(MaxNLocator(4,integer=True))
    ax.text(.02,1.02,"a",transform=ax.transAxes,color=CHARCOAL,fontweight="bold")
    ax.scatter([],[],s=14,c=BLUE,label="BDF")
    ax.scatter([],[],s=14,c=ORANGE,label="Radau")
    ax.legend(loc="center left",frameon=False,handletextpad=.25)

    ax = axes[1]
    eft = physics["eft"]
    ratios = [sum(row)/claimed for row,claimed in zip(
        eft["hg_moments_scalar_dirac"]+eft["hf_moments_heavy_scalar_fermion"],
        [1/50400, 11/100800, 1/3200, 13/38400],strict=True)]
    ax.barh(np.arange(4),ratios,color=[BLUE,BLUE,ORANGE,ORANGE],height=.58)
    ax.axvline(1,c=CHARCOAL,ls=":",lw=1)
    ax.set(xlim=(0,2.2),yticks=range(4),yticklabels=["hγ scalar","hγ Dirac","ht scalar","ht fermion"],
           ylim=(3.6,-.6),xlabel="Forward moment / reported prefactor")
    ax.set_xticks([0, 1, 2])
    ax.text(.02,1.02,"b",transform=ax.transAxes,color=CHARCOAL,fontweight="bold")
    save(fig,"closure_diagnostics")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--font",type=Path,required=True)
    parser.add_argument("--source",type=Path,required=True)
    args = parser.parse_args()
    font_manager.fontManager.addfont(str(args.font))
    family = font_manager.FontProperties(fname=args.font).get_name()
    if family != "Arial":
        raise ValueError("Arial font file required")
    for face in ("Arial Bold.ttf","Arial Italic.ttf"):
        path = args.font.with_name(face)
        if path.exists():
            font_manager.fontManager.addfont(str(path))
    use_style()
    mpl.rcParams.update({"font.family":"Arial","pdf.fonttype":42,
                         "svg.fonttype":"none","svg.hashsalt":"wave51","axes.unicode_minus":False})
    os.environ["SOURCE_DATE_EPOCH"] = "0"
    results = HERE.parent/"results"
    read = lambda path: json.loads(path.read_bytes())
    gauge(read(args.source)["rge"],read(results/"spark_sweep.json"))
    closure(read(results/"physics.json"))


if __name__ == "__main__":
    main()
