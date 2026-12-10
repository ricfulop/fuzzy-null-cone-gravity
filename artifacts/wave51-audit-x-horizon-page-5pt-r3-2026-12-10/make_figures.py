"""Render the deterministic audit plots at publication size."""
import argparse
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from plot_style import WIDE, PALETTE, figure_grid, panel_labels, use_style

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE/"results"/(name+".json")).read_bytes())


def save(fig,name):
    path = HERE/"figures"/name
    fig.savefig(path.with_suffix(".png"),dpi=300,metadata={"Software":"Matplotlib"})
    fig.savefig(path.with_suffix(".pdf"),metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def horizon():
    fig,ax = figure_grid(width=WIDE,ratio=.47)
    panel_labels(ax,weight="normal",pad=3)
    rows = load("rotation")
    grid = [int(np.log2(r["A"])) for r in rows]
    for key,label,color,marker,style in (
        ("comm_defect","Doublet commutator","blue","o","-"),
        ("adapted_intertwiner_defect","Adapted intertwiner","green","^","-"),
        ("cg_intertwiner_defect","Classical intertwiner","orange","s","--"),
        ("high_shell_comm","Spin-3/2 commutator","purple","D",":"),
    ):
        ax[0].semilogy(grid,[r[key] for r in rows],label=label,marker=marker,
                       color=PALETTE[color],ls=style,markevery=2)
    ax[0].plot(grid,[r["boost_exits"][2] for r in rows],ls="-.",color=PALETTE["red"],label="Axial boost leakage")
    ax[0].set(xlabel="Area exponent log2(A)",ylabel="Operator norm")
    ax[0].set_xticks([10,12,14,16,18,20,22,24])
    ax[0].yaxis.set_major_formatter(FuncFormatter(lambda v,_:f"1e{int(np.log10(v))}" if v>0 else ""))
    ax[0].legend(loc="lower left")
    groups = load("page")
    for j,row in enumerate(groups):
        vals = sorted(x["signal"] for x in row["rotated"])
        ax[1].scatter(j+np.linspace(-.16,.16,len(vals)),vals,s=8,c=PALETTE["blue"],
                      alpha=.5,label="SU(2) rotations" if j==0 else None)
        ax[1].scatter(j,row["lapack"]["signal"],marker="s",facecolors="white",
                      edgecolors=PALETTE["orange"],s=25,label="LAPACK" if j==0 else None,zorder=3)
        ax[1].scatter(j,row["canonical"]["signal"],marker="D",color=PALETTE["green"],
                      s=23,label="Lz basis" if j==0 else None,zorder=3)
    ax[1].set_xticks(range(4),["292\nscaled","292\nk = 4","411\nscaled","411\nk = 4"])
    ax[1].set(xlabel="Species weight and cavity level",ylabel="Largest paired entropy difference (nats)",
              ylim=(0,.13))
    ax[1].legend(loc="lower left")
    save(fig,"cavity_page")


def regge():
    fig,ax = figure_grid(width=WIDE,ratio=.47)
    panel_labels(ax,weight="normal",pad=3)
    data = load("regge")
    for sector,label,color in (("hhhhh","Five gravitons","blue"),
        ("hh_g_psipsi","Central photon","orange"),
        ("hh_g_psipsi_central_fermion","Central fermion","green")):
        for width,style in ((1,":"),(2,"-"),(3,"--")):
            r = next(x for x in data["rows"] if x["sector"]==sector and x["width"]==width
                     and x["prescription"]=="fixed" and x["t"]==[-.002,-.0015])
            ax[0].plot(np.arange(1,5),r["slopes"],marker="o",ls=style,
                       color=PALETTE[color],label=label if width==2 else None)
    ax[0].axhline(2,color="#777777",lw=.8,ls="--")
    ax[0].set(xlabel="Adjacent energy interval",ylabel="Local logarithmic slope")
    ax[0].set_xticks(range(1,5))
    ax[0].legend(loc="center left")
    for width,color in ((1,"orange"),(2,"blue"),(3,"green")):
        for T,label,marker in (([1.,0.],"T = 1","o"),([2.,0.],"T = 2","s"),([2.,-.15],"T = 2 − 0.15i","^")):
            r = [x for x in data["direct"] if x["width"]==width and x["tension"]==T]
            if r:
                ax[1].semilogy([x["s"] for x in r],[x["rel_dev"]["hh_g_psipsi"] for x in r],
                               marker=marker,ls="-" if width==2 else ":",c=PALETTE[color],
                               label=label if width==2 else None)
    ax[1].set(xlabel="Real part of total invariant S",ylabel="Central-photon relative disk error")
    ax[1].yaxis.set_major_formatter(FuncFormatter(lambda v,_:f"1e{int(np.rint(np.log10(v)))}" if v>0 else ""))
    ax[1].legend()
    save(fig,"regge_prescriptions")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--horizon-only",action="store_true")
    args=parser.parse_args()
    use_style()
    mpl.rcParams.update({"font.family":"Arial","mathtext.fontset":"custom","mathtext.rm":"Arial",
                         "mathtext.it":"Arial","mathtext.bf":"Arial","mathtext.fallback":None})
    horizon()
    if not args.horizon_only:
        regge()
