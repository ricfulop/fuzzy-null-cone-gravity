"""Render interval audit observations as Arial vector PDF and 300 dpi PNG."""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE=Path(__file__).resolve().parent
SERIES=[
    ("pure_g2","Pure g2","#0072B2","o"),
    ("rn_wgc_2x2","RN 2×2","#D55E00","s"),
    ("rn_wgc_4x4","RN 4×4","#009E73","^"),
    ("rn_wgc_5x5","RN 5×5","#823793","D"),
]
SCALES=[
    ("gate_upper","1e-2","#0072B2","o"),
    ("x26_1_counterexample","1e-3","#D55E00","s"),
    ("w26_1_default","1e-6","#009E73","^"),
    ("a5_shared_1e-10","1e-10","#823793","D"),
    ("H0_over_me","H0/me","#5B5B5B","P"),
]


def render(result_dir, output):
    font=Path(os.environ.get("AUDIT_ARIAL", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42,
                         "axes.spines.right":False,"axes.spines.top":False,
                         "grid.color":"#DBE2E8","grid.linewidth":0.5,
                         "axes.labelcolor":"#242D38","xtick.color":"#242D38","ytick.color":"#242D38"})
    output.mkdir(parents=True,exist_ok=True)
    def save(fig,name):
        fig.savefig(output/f"{name}.pdf",metadata={"CreationDate":None,"ModDate":None})
        fig.savefig(output/f"{name}.png",dpi=300)
        plt.close(fig)
    def decade(value,_):
        return f"{value:.0e}".replace("e-0","e-").replace("e+0","e+")
    seam=json.loads((result_dir/"cells_and_seams.json").read_text())["points"]
    fig,axis=plt.subplots(figsize=(6.9,3.7),layout="constrained")
    for key,label,color,marker in SERIES:
        axis.scatter([r["B"] for r in seam],[float(r["min_pivots"][key]) for r in seam],
                     s=17,alpha=.84,color=color,marker=marker,label=label,linewidths=0)
    for cutoff in (20,130,165):
        axis.axvline(cutoff,color="#64717D",ls=(0,(3,3)),lw=.7,zorder=0)
    axis.set(xlabel="B (dimensionless)",ylabel="Lower bound on minimum LDL pivot",xscale="log",yscale="log")
    axis.yaxis.set_major_formatter(FuncFormatter(decade))
    axis.grid(axis="y")
    axis.set_xticks([4, 8, 20, 40, 130, 165, 400],["4","8","20","40","130","165","400"])
    axis.legend(loc="upper right",ncol=2,frameon=False,fontsize=8)
    save(fig,"seam_pivots")
    rows=json.loads((result_dir/"corridor.json").read_text())
    fig,axis=plt.subplots(figsize=(6.9,3.7),layout="constrained")
    spins=sorted({r["J"] for r in rows})
    for key,label,color,marker in SCALES:
        minima=[min(float(r["min_diagonal"]) for r in rows if r["J"]==j and r["scale"]==key) for j in spins]
        axis.plot(range(len(spins)),minima,color=color,marker=marker,ms=4.5,lw=1.1,label=label)
    axis.set(xlabel="Tested spin J (dimensionless)",ylabel="Lowest tested finite-IR diagonal",yscale="log")
    axis.set_xticks(range(len(spins)), [f"{j:,}" for j in spins])
    axis.yaxis.set_major_formatter(FuncFormatter(decade))
    axis.grid(axis="y")
    axis.legend(title="IR ratio",loc="lower left",frameon=False,ncol=2,fontsize=8)
    save(fig,"corridor_diagonals")


if __name__=="__main__":
    render(HERE/"results",HERE/"figures")
