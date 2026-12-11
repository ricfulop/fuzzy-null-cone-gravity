"""Generate both publication figure triplets from archived results."""
import os
from pathlib import Path
import sys

for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verdict import ROOT, load

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager
import numpy as np

PALETTE = ("#0072b2","#d55e00","#009e73","#a06091","#e69f00","#434343")
LABELS = ("Plus quadratic", "Minus quadratic", "Plus PNGB", "Minus PNGB", "Plus AdS", "Minus AdS")


def setup():
    font_manager.findfont("Arial",fallback_to_default=False)
    plt.rcParams.update({"font.family":"Arial", "font.size":8, "axes.labelsize":8,
                         "axes.spines.right":False, "axes.spines.top":False,
                         "legend.fontsize":7,"axes.unicode_minus":False,
                         "pdf.fonttype":42, "svg.fonttype":"none","svg.hashsalt":"wave58",
                         "savefig.facecolor":"white", "axes.axisbelow":True})


def save(fig, path):
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate":None,"ModDate":None})
    svg = path.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)


def curves(output, design, bg, groups):
    fig, axs = plt.subplots(1,3,figsize=(7.3,2.52),layout="constrained")
    for key,row in bg["refined_crossing_traces"].items():
        trace = row["trace"]
        z = np.array(trace["z"])
        index = design["models"].index(key.split(":")[0])
        name, color = LABELS[index], PALETTE[index]
        axs[0].plot(z,trace["w_apparent"],label=name,color=color,lw=1.4)
        for at in row["crossings_z"]:
            axs[0].plot(at,-1,marker="o",ms=3,color=color)
    axs[0].set(xlim=(0,3), ylim=(-1.35,-.55), xlabel="Redshift",ylabel="Apparent w")
    axs[0].axhline(-1,color=".45",ls=":",lw=.8)
    axs[0].legend(frameon=False,loc="lower left")
    s = groups["theta_rd_DESY5"]
    for model,label,c in zip(design["models"],LABELS,PALETTE):
        row = s[model]["screened"]["background"]["predictions"]
        z = row["z"][:-1]
        axs[1].plot(z,100*(np.array(row["GW_over_EM"][:-1])-1),marker=".",ms=3,label=label,color=c)
        axs[2].plot(z,100*(np.array(row["eta_Phi_over_Psi_high_k"][:-1])-1),marker=".",ms=3,color=c)
    axs[1].set(xlabel="Redshift",ylabel="GW / EM distance - 1 (%)")
    axs[2].set(xlabel="Redshift",ylabel="High-k slip - 1 (%)")
    for ax in axs[1:]:
        ax.axhline(0,color=".45",ls=":",lw=.8)
        ax.set_xscale("symlog",linthresh=.5)
        ax.set_xlim(-.035,21.5)
        ax.set_xticks([0, .5, 1, 2, 5, 10, 20],labels=["0",".5","1","2","5","10","20"])
    axs[1].legend(frameon=False,loc="best")
    save(fig,output/"jordan_crossing_predictions")


def comparison(output, design, groups):
    fig, axs = plt.subplots(1,2,figsize=(7.3,2.72),sharey=True,layout="constrained")
    for ax, cal in zip(axs,design["calibrations"]):
        group = groups[cal+"_DESY5"]
        for i,(model,c) in enumerate(zip(design["models"],PALETTE)):
            for regime,marker,shift,filled in (("unscreened","o",-.13,False),("screened","s",.13,True)):
                row = group[model][regime]
                ax.plot(row["delta_chi2"],i+shift,marker=marker,ms=4.5,linestyle="none",
                        color=c,markerfacecolor=c if filled else "white",
                        label=("Unscreened" if regime=="unscreened" else "Local bounds relaxed") if i==0 else None)
        ax.axvline(group["cpl"]["delta_chi2"],color=".28",linewidth=1,linestyle="--",label="CPL")
        ax.set(xlabel="Delta chi-squared vs. Lambda CDM ("+
               ("Planck drag prior" if cal=="rd_om" else "coupled theta and drag")+")")
        ax.grid(axis="x",alpha=.3)
    axs[0].set_yticks(np.arange(6),labels=LABELS)
    axs[0].invert_yaxis()
    axs[1].legend(loc="best",frameon=False)
    save(fig,output/"desy5_closure")


def run(output=ROOT/"figures"):
    setup()
    design = load(ROOT/"design_gate.json")
    bg = load(ROOT/"results/background.json")
    groups = load(ROOT/"results/likelihood.json")["groups"]
    curves(output,design,bg,groups)
    comparison(output,design,groups)


if __name__ == "__main__":
    run()
