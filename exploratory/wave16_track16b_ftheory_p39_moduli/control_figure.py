"""Plot the exact area and curvature bounds recorded in the handoff."""

from pathlib import Path
from fractions import Fraction
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
BLUE = "#005a8d"
RUST = "#a6431c"


def make_figure(data):
    font_manager.fontManager.addfont(str(ARIAL))
    plt.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"font.size":9,
                         "axes.spines.top":False,"axes.spines.right":False})
    stretch=float(Fraction(data["stretch"]["tau_min_at_unit_stretch"]))
    scan=data["control_scan"]
    tau=np.linspace(scan[0]["alpha_inv_tree"],scan[-1]["alpha_inv_tree"],101)
    c4pi2=float(Fraction(scan[-1]["ratio_times_4pi2"]))*tau[-1]
    xlim=(23.85,26.15)
    fig,(left,right)=plt.subplots(1,2,figsize=(7.2,3.05),layout="constrained")
    for panel,ax in (("(a)",left),("(b)",right)):
        ax.set(xlim=xlim,xticks=[24,25,26],xlabel="Tree inverse gauge coupling")
        ax.text(0.02,0.98,panel,va="top",transform=ax.transAxes)
        ax.grid(axis="y",color="#ebebeb",linewidth=0.6)
    left.plot(tau,np.sqrt(tau/stretch),color=BLUE,lw=2)
    left.axhline(1,color=RUST,linestyle="--",linewidth=1.2)
    left.text(25.94,1.013,"Unit stretch",color=RUST,ha="right")
    left.text(25.96,0.565,"Exact upper bound",color=BLUE,ha="right",va="bottom")
    left.set(ylim=(0.43,1.10),ylabel="Smallest invariant curve area (string units)")
    right.set_yscale("log")
    right.set(ylim=(0.004,0.3),yticks=[0.005,0.01,0.05,0.1,0.2],
              ylabel="Relative curvature correction")
    right.yaxis.set_major_formatter(FuncFormatter(lambda value,_:f"{value:g}"))
    right.minorticks_off()
    right.axhspan(0.05,0.2,color=RUST,alpha=0.16,linewidth=0)
    right.text(25.94,0.112,"Test thresholds",color=RUST,ha="right")
    right.plot(tau,c4pi2/(4*np.pi**2*tau),color=BLUE,lw=2)
    right.text(25.96,0.0065,"Exact infimum",color=BLUE,ha="right")
    fig.savefig(ROOT/"control_bounds.png",dpi=300)
    fig.savefig(ROOT/"control_bounds.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=="__main__":
    make_figure(json.loads((ROOT/"moduli_handoff.json").read_text()))
