"""Render vector audit figures and matching 300-dpi previews using Arial."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/"results"
BLUE = "#19758a"
ORANGE = "#a54919"
INK = "#222a34"


def data(name):
    return json.loads((DATA/(name+".json")).read_text())


def style(font):
    if font is not None:
        font_manager.fontManager.addfont(font)
    arial = font_manager.findfont("Arial",fallback_to_default=False)
    assert "Arial" in font_manager.FontProperties(fname=arial).get_name()
    plt.rcParams.update({"font.family":"Arial","font.size":9,"text.color":INK,
                         "axes.labelcolor":INK,"axes.spines.right":False,
                         "axes.spines.top":False,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.axisbelow":True,"savefig.dpi":300,"figure.dpi":130})


def output(fig,name):
    for kind in ("pdf","png"):
        fig.savefig(HERE/f"{name}.{kind}",dpi=300)
    plt.close(fig)


def tamper_figure():
    d = data("level5")
    fig,ax = plt.subplots(figsize=(5.5,2.45),layout="constrained")
    labels = ["Rejected","Accepted"]
    for j,(count,color) in enumerate(zip((d["rejected"],d["survived"]),(BLUE,ORANGE))):
        ax.barh(j,count,color=color,height=.58)
        ax.text(count+.25,j,str(count),va="center",fontweight="normal")
    ax.set(yticks=[0,1],yticklabels=labels,xlabel="Level-5 fixtures",xlim=(0,14))
    ax.invert_yaxis()
    ax.grid(axis="x",alpha=.2)
    output(fig,"01_level5")


def horizon_figure():
    rows = data("spark_core")["data"]["horizon"]["rows"]
    fig,ax = plt.subplots(figsize=(5.5,2.95),layout="constrained")
    x = list(range(len(rows)))
    ax.scatter([r["raw_cross"] for r in rows],x,c=ORANGE,marker="D",label="Raw evr–evd")
    ax.scatter([max(r["evr_evd"],r["evr_evx"]) for r in rows],x,c=BLUE,marker="o",
               label="Identity split, worst driver pair")
    ax.axvline(1e-22,color=INK,ls=":",lw=1,label="Identity-split target")
    labels = [f"A = 2^{r['area'].bit_length()-1}, dim {r['dimension']}" for r in rows]
    ax.set(yticks=x,yticklabels=labels,xscale="log",xlabel="Maximum absolute entry difference",
           xlim=(1e-24,2e-13))
    # Explicit labels avoid fallback to the math-text font for scientific ticks.
    ax.set_xticks([10.**n for n in (-24,-22,-20,-18,-16,-14)],
                 [f"1e{n}" for n in (-24,-22,-20,-18,-16,-14)])
    ax.invert_yaxis()
    ax.grid(axis="x",alpha=.2)
    ax.legend(loc="center",frameon=True,edgecolor="#e1e5ea",fontsize=8)
    output(fig,"02_horizon")


def page_figure():
    rows = data("spark_core")["data"]["page"]["rows"]
    fig,axes = plt.subplots(1,2,figsize=(6.8,3.1),sharey=True,layout="constrained")
    labels = [f"W={r['W']}, k={r['level']}" for r in rows]
    for ax,key,xlabel in zip(axes,("full_mi","trace_norm"),
                             ("Step-7 full mutual information (nats)","Step-7 ablation trace norm")):
        for i,row in enumerate(rows):
            v,w = [row[order+"_step7"][key] for order in ("original","alternate")]
            ax.plot([v,w],[i,i],color="#9a9fa7",lw=1,zorder=1)
            ax.scatter(v,i,c=BLUE,zorder=2,label="Original order" if i==0 else None)
            ax.scatter(w,i,c=ORANGE,marker="D",zorder=2,label="First two swaps reversed" if i==0 else None)
        ax.set(xlabel=xlabel,yticks=list(range(len(rows))),yticklabels=labels,ylim=(3.55,-.55))
        ax.grid(axis="x",alpha=.2)
    axes[0].legend(loc="lower center",bbox_to_anchor=(.5,1.0),frameon=False,fontsize=8)
    output(fig,"03_page_protocol")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arial",type=Path)
    args = parser.parse_args()
    style(args.arial)
    tamper_figure()
    horizon_figure()
    page_figure()
