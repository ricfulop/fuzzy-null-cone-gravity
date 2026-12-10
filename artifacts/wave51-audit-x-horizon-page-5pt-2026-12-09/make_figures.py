"""Vector PDFs and 300-dpi PNGs from the independently harvested results."""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fonts
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
COLORS=("#0072B2","#D55E00","#009E73")


def setup():
    file=Path(os.environ.get("W51_ARIAL","/System/Library/Fonts/Supplemental/Arial.ttf"))
    if file.is_file():
        fonts.fontManager.addfont(file)
    fonts.findfont("Arial",fallback_to_default=False)
    plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.labelsize":9,"pdf.fonttype":42,
                         "axes.axisbelow":True,"svg.fonttype":"none","grid.alpha":.22})


def save(fig,name):
    stem=HERE/"figures"/name
    fig.savefig(stem.with_suffix(".pdf"),metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(stem.with_suffix(".png"),dpi=300)
    plt.close(fig)


def main():
    setup()
    d=json.loads((HERE/"results/spark_payload.json").read_text())
    gate=json.loads((HERE/"design_gate.json").read_text())
    rows=d["regge"]
    xs=[sum(row["scaled_transfers"][-1]) for row in rows]
    bands=[row["tree_proxy_slopes"]["hhhhh/False"] for row in rows]
    fig,ax=plt.subplots(figsize=(5.5,3.05),layout="constrained")
    for j,label,color,marker in ((0,"Einstein tree",COLORS[0],"o"),(1,"Smeared product proxy",COLORS[1],"s")):
        ax.semilogx(xs,[x[j] for x in bands],marker=marker,color=color,ms=4,label=label)
    ax.axhline(gate["tolerances"]["growth_bound"],ls="--",color=".4",lw=.9,label="Frozen cutoff (1.95)")
    ax.set_xlabel("Sum of absolute momentum transfers (tension units)")
    ax.set_ylabel("Fitted exponent of amplitude vs. s")
    ax.grid(axis="y")
    ax.legend(frameon=False,loc="lower left")
    save(fig,"regge_transfer")

    from fractions import Fraction
    rows=d["thresholds"]
    fig,ax=plt.subplots(figsize=(5.5,3.05),layout="constrained")
    markers=("o","s","^","D","v")
    for k,row in enumerate(rows):
        n=row["level"]
        y=[float(Fraction(s)) for s in row["projected_J4_up"][:2*n-1]]
        x=np.arange(len(y))+4
        ax.semilogy(x,y,marker=markers[k],ms=4,label=f"Level {n}",color=(COLORS+("#CC79A7","#000000"))[k])
    ax.set_xticks(np.arange(4,13,1))
    ax.set_xlabel("Elastic Wigner partial-wave spin J")
    ax.set_ylabel("Normalized projection (dimensionless)")
    ax.grid(axis="y")
    ax.legend(frameon=False,ncols=2)
    save(fig,"elastic_projections")


if __name__=="__main__":
    main()
