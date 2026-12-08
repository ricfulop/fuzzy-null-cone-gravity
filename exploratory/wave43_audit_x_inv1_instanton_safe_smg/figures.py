"""Generate Arial-only PDF and 300 dpi PNG figures from the audit records."""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager, ticker

COLORS = ("#0072B2","#D55E00","#009E73")


def setup():
    font = Path(os.environ.get("W43_ARIAL","/System/Library/Fonts/Supplemental/Arial.ttf"))
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.labelsize":9,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.grid":True,"axes.axisbelow":True,"grid.color":"#E2E2E2",
                         "grid.linewidth":0.5,"pdf.fonttype":42,"savefig.dpi":300,
                         "axes.formatter.use_mathtext":False,"axes.unicode_minus":False})


def axes_pair():
    fig, axes = plt.subplots(1,2,figsize=(7.1,2.9),layout="constrained")
    for ax,label in zip(axes,("(a)","(b)")):
        ax.text(0.02,0.98,label,transform=ax.transAxes,va="top",ha="left")
    return fig,axes


def export(fig, directory, name):
    directory.mkdir(exist_ok=True,parents=True)
    fig.savefig(directory/f"{name}.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(directory/f"{name}.png",dpi=300)
    plt.close(fig)


def draw(directory, a, b):
    setup()
    fig,(gap,symmetry) = axes_pair()
    rows = a["spectra"]
    couplings = [r["kappa"] for r in rows]
    gap.plot(couplings,[r["sector_gap"] for r in rows],"o-",color=COLORS[0],label="Sector gap")
    gap.plot(couplings,[r["rigorous_gap_floor"] for r in rows],"s--",color=COLORS[1],label="Full-space lower bound")
    gap.set(xlabel="Coupling (kappa)",ylabel="Gap (quartic coupling units)",xticks=couplings,ylim=(0,2.42))
    gap.legend(loc="center left",frameon=False)
    symmetry.plot(couplings[1:],[abs(r["T"]) for r in rows[1:]],"o-",color=COLORS[0],label="Instanton vertex")
    symmetry.plot(couplings[1:],[r["HL_norm"] for r in rows[1:]],"s--",color=COLORS[1],label="Lepton commutator")
    symmetry.set(xlabel="Coupling (kappa)",ylabel="Observable magnitude (model units)",
                 xticks=couplings[1:],ylim=(0,0.0105))
    symmetry.legend(loc="upper center",frameon=False)
    export(fig,directory,"mirror-gap-and-ward")

    fig,(gap,error) = axes_pair()
    rows = b["widths"]
    widths = [r["width"] for r in rows]
    gap.plot(widths,[r["neutral_gap"] for r in rows],"o-",color=COLORS[0],label="Neutral matter + gauge")
    gap.plot(widths,[r["pure_gauge_gap"] for r in rows],"s--",color=COLORS[1],label="Pure gauge")
    gap.axhline(1.04,color="#5A5A5A",linestyle=":",label="Pure-gauge lower bound")
    gap.set(xlabel="Slab width (slices)",ylabel="Gap (bulk hopping units)",xticks=widths,ylim=(1.00,1.37))
    gap.legend(loc="upper right",frameon=False)
    for color,solver,style,label in zip(COLORS,("scipy_default","numpy"),("o-","s--"),("SciPy default","NumPy")):
        error.plot(widths,[r["full_block_maxima"][solver]["unitarity_entry"] for r in rows],
                   style,color=color,label=label)
    error.axhline(1e-13,color="#5A5A5A",linestyle=":",label="Frozen ceiling")
    error.set(xlabel="Slab width (slices)",ylabel="Maximum entrywise unitarity defect",
              xticks=widths,yscale="log",ylim=(1e-15,2e-11))
    error.yaxis.set_major_formatter(ticker.FuncFormatter(lambda n,_:f"{n:.0e}"))
    error.legend(loc="upper right",frameon=False)
    export(fig,directory,"slab-gap-and-solvers")
