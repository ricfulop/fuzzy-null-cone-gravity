"""Render measured horizon and scattering diagnostics as 300 dpi PNG and vector PDF."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, PURPLE, GREY = "#136891", "#b4441c", "#6250a0", "#5b6171"


def style():
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family":"Arial", "font.size":8, "axes.labelsize":8,
        "axes.spines.top":False, "axes.spines.right":False, "axes.linewidth":.7,
        "xtick.labelsize":7, "ytick.labelsize":7, "legend.fontsize":7,
        "legend.frameon":False, "pdf.fonttype":42, "savefig.dpi":300,
    })


def annotate(ax,letter):
    ax.text(-.12,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.grid(axis="y",alpha=.18,linewidth=.5)
    ax.set_axisbelow(True)


def save(fig, name):
    target=HERE/"figures"
    target.mkdir(exist_ok=True)
    for ext in ("pdf","png"):
        kw={"metadata":{"CreationDate":None,"ModDate":None}} if ext=="pdf" else {}
        fig.savefig(target/f"{name}.{ext}",**kw)
    plt.close(fig)


def horizon(data):
    fig,axes=plt.subplots(1,2,figsize=(7.0,2.6),layout="constrained")
    for idx,(row,color) in enumerate(zip(data["page"],(BLUE,ORANGE),strict=True)):
        mark=("o","s")[idx]
        full,control=(np.array(row[key]) for key in ("full","control"))
        axes[0].plot(range(9),full,marker=mark,ms=3,color=color,label="W = "+str(row["W"]))
        axes[0].plot(range(9),control,ls="--",color=color,lw=1)
        axes[1].plot(range(9),full-control,marker=mark,color=color,ms=3)
    axes[0].plot([],[],color=GREY,ls="-",label="Full evolution")
    axes[0].plot([],[],color=GREY,ls="--",label="Cross terms removed")
    axes[0].legend(ncols=2)
    axes[0].set_ylabel("Radiation entropy (nats)")
    axes[1].set_ylabel("Full − ablated entropy (nats)")
    axes[1].axhline(0,color=GREY,lw=.7)
    for ax,letter in zip(axes,"ab",strict=True):
        ax.set_xlabel("Emission step")
        ax.set_xticks(range(9))
        annotate(ax,letter)
    save(fig,"page_ablation")


def scattering(data):
    fig,axes=plt.subplots(1,2,figsize=(7.0,2.6),layout="constrained")
    rows=data["coupled"]
    levels=[r["n"] for r in rows]
    for i,(c,mark) in enumerate(((BLUE,"o"),(ORANGE,"s"))):
        axes[0].plot(levels,[r["minima"][i] for r in rows],color=c,marker=mark,ms=4,
                     label=("2 × 2 block","3 × 3 block")[i])
    axes[0].axhline(0,color=GREY,lw=.7)
    axes[0].set_xticks(levels)
    axes[0].set_xlabel("Fixed-tension level")
    axes[0].set_ylabel("Minimum residue eigenvalue")
    axes[0].legend()
    rows=data["central_production_benchmark"]["rows"]
    scale=[-sum(r["t"]) for r in rows]
    gap=[2-r["alpha"] for r in rows]
    limit=[2-r["spectral_endpoint_alpha"] for r in rows]
    axes[1].loglog(scale,gap,color=PURPLE,marker="o",ms=4,label="Last energy interval")
    axes[1].loglog(scale,limit,color=GREY,ls="--",label="Spectral endpoint")
    axes[1].set_xlabel("Sum of absolute transfers (tension units)")
    axes[1].set_ylabel("Gap below intercept 2")
    axes[1].legend()
    for ax,letter in zip(axes,"ab",strict=True):
        annotate(ax,letter)
    save(fig,"residue_and_regge")


if __name__=="__main__":
    style()
    result=json.loads((HERE/"results/spark_payload.json").read_bytes())
    horizon(result["horizon"])
    scattering(result["scattering"])
