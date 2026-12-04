"""Render the deterministic cap-normalized separation and premise ablation."""

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, fontManager

HERE = Path(__file__).resolve().parent
FONT = Path("/System/Library/Fonts/Supplemental/Arial.ttf")


def main():
    fontManager.addfont(FONT)
    mpl.rcParams.update({"font.family":FontProperties(fname=FONT).get_name(),
                         "font.size":8,"pdf.fonttype":42,"ps.fonttype":42,
                         "svg.fonttype":"none","svg.hashsalt":"wave14-gate2","axes.spines.top":False,"axes.spines.right":False,
                         "figure.dpi":180,"axes.labelcolor":"#222222"})
    data = json.loads((HERE/"certificate_results.json").read_text())
    fig, (left,right) = plt.subplots(1,2,figsize=(6.75,2.35),layout="constrained",
                                    gridspec_kw={"width_ratios":[1,1.42]})
    blue, grey, orange = "#0072B2","#6C7278","#D55E00"
    factors = [1,4,8]
    margins = [data["bounds"][f"refine{j}"]["margin"] for j in factors]
    left.plot(factors,margins,marker="o",lw=1.4,color=blue)
    left.set(xlim=(-.35,9.35),ylim=(0,max(margins)*1.34),xticks=factors,xticklabels=["1x","4x","8x"],
             xlabel="Heavy-spectrum grid",ylabel="Robust separation margin")
    for x,v in zip(factors,margins):
        left.annotate(f"{v:.6f}",(x,v),xytext=(0,7),textcoords="offset points",ha="center",fontsize=7)
    terms = ("matched","soft_only","hard_only","pole_or_relabelled_g0")
    labels = ("Matched one loop","Soft arc only","Hard arc only","Tree or local log shift")
    values = [data["ablations"][key] for key in terms]
    right.barh(labels,values,color=[blue,blue,orange,grey],height=.6)
    right.invert_yaxis()
    right.axvline(0,lw=.7,color="#333333")
    right.set_xlabel("Signed margin (dimensionless)")
    right.set_xlim(-.012,.057)
    for i,v in enumerate(values):
        right.annotate(f"{v:+.5f}",(max(v,0),i),xytext=(3,0),textcoords="offset points",
                       ha="left",va="center",fontsize=7)
    for label,ax in zip(("(a)","(b)"),(left,right)):
        ax.text(0.,1.02,label,transform=ax.transAxes,va="bottom")
    folder = HERE/"figures"
    folder.mkdir(exist_ok=True)
    for ext in ("pdf","svg","png"):
        metadata = {"CreationDate":None,"ModDate":None} if ext == "pdf" else {"Date":None} if ext == "svg" else None
        target = folder/f"arc_separation.{ext}"
        fig.savefig(target,dpi=300,metadata=metadata)
        if ext == "svg":
            target.write_text("\n".join(line.rstrip() for line in target.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    main()
