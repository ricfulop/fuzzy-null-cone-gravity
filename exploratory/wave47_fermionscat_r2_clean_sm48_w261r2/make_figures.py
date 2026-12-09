"""Render deterministic 300 dpi PNG and Arial-embedded vector PDF."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE/"figures"
DPI = 300
ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
if ARIAL.is_file():
    font_manager.fontManager.addfont(ARIAL)
font_manager.findfont("Arial",fallback_to_default=False)
plt.rcParams.update({
    "font.family":"Arial", "mathtext.fontset":"custom",
    "mathtext.rm":"Arial", "mathtext.it":"Arial:italic", "mathtext.bf":"Arial:bold",
    "mathtext.cal":"Arial", "mathtext.sf":"Arial", "mathtext.tt":"Arial",
    "font.size":8, "axes.labelsize":8, "axes.spines.top":False,
    "axes.spines.right":False, "pdf.fonttype":42, "savefig.dpi":DPI,
    "axes.linewidth":0.55, "xtick.major.width":0.55, "ytick.major.width":0.55,
})
BLUE, ORANGE, GRAY = "#0072B2","#D55E00","#606060"


def read(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text())


def save(fig,name):
    fig.savefig(OUT/f"{name}.png",dpi=DPI)
    fig.savefig(OUT/f"{name}.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def boundaries():
    fig, axes = plt.subplots(1,2,figsize=(7.1,2.65),layout="constrained")
    for key, color, label, mark in (("b",BLUE,"Mechanism B","o"),("c",ORANGE,"Mechanism C","^")):
        d = read(f"dense_{key}")
        rows = [r for r in d["rows"] if 0.85 <= r["alpha"] <= 1.25]
        a = [r["alpha"] for r in rows]
        v = np.array([r["gg_parity_J2"] for r in rows])*1e11
        axes[0].plot(a,v[:,0],color=color,label=label,lw=1.15)
        axes[0].fill_between(a,v[:,0]-10*v[:,1],v[:,0]+10*v[:,1],color=color,alpha=.2)
        high = [(r["alpha"], min(v[1] for v in r["nonlinear_failures"] if v[1]>=70))
                for r in d["rows"] if any(v[1]>=70 for v in r["nonlinear_failures"])]
        if high:
            axes[1].scatter(*zip(*high),s=8,marker=mark,color=color,label=label,alpha=.75,linewidths=0)
    axes[0].axhline(0,color=GRAY,lw=.6)
    axes[0].axvline(1.03,color=GRAY,lw=.6,ls=":")
    axes[0].set(xlabel=r"$\alpha=s/M^2$",ylabel=r"$10^{11}\lambda_{\min}(\mathrm{Im}\,T_2)$")
    axes[0].set_yscale("symlog", linthresh=2)
    axes[0].set_yticks([-2, 0, 2, 10, 100], ["−2", "0", "2", "10", "100"])
    axes[0].legend(frameon=False,loc="upper left")
    axes[1].axvline(36.69,color=GRAY,lw=.65,ls=":")
    axes[1].set(xlabel=r"$\alpha=s/M^2$",ylabel=r"Lowest violating $2J\geq70$",xlim=(28,103))
    axes[1].legend(frameon=False,loc="lower right")
    for label,ax in zip(("a","b"),axes):
        ax.text(-.135,1.015,label,fontweight="bold",transform=ax.transAxes,ha="right")
    save(fig,"partial_wave_boundaries")


def ceilings():
    d = read("species")["horizons"]
    fig,ax = plt.subplots(figsize=(5.4,3.15),layout="constrained")
    for species,color in (("SM48", BLUE),("Nf48", ORANGE)):
        for mode, marker, ls in (("four_state_all_alpha","o" if species == "SM48" else "^","-"),("matter_only_switch","x",":")):
            k = species+"_"+mode
            values = sorted((float(a),v["levels_250"]["root"]) for a,v in d[k].items())
            finite = [(a,v/1e17) for a,v in values if v is not None]
            name = ("SM48" if species=="SM48" else "48 Weyl fermions")+" · "+(
                "explicit graviton state" if mode=="four_state_all_alpha" else "historical control")
            ax.plot(*zip(*finite),color=color,marker=marker,ls=ls,ms=4,lw=1.0,label=name)
    ax.set(xlabel=r"Horizon $\alpha_{\max}$",ylabel=r"First sampled ceiling ($10^{17}$ GeV)")
    ax.legend(frameon=False,fontsize=7,loc="best")
    save(fig,"species_horizon")


if __name__ == "__main__":
    boundaries()
    ceilings()
