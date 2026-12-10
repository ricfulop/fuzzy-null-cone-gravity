"""Render the three vector figures from the verified Spark packets."""
from hashlib import sha256
import json
from math import log10
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from reproduce import check_figure

HERE=Path(__file__).resolve().parent
DIR=HERE/"figures"
RESULTS=HERE/"results"
BLUE="#0072B2"
ORANGE="#D55E00"
GREEN="#009E73"
GRAY="#474747"


def style():
    font=os.environ.get("W55_ARIAL")
    if not font:
        font=font_manager.findfont("Arial",fallback_to_default=False)
    font_manager.fontManager.addfont(font)
    if font_manager.FontProperties(fname=font).get_name()!="Arial":
        raise ValueError("Arial required")
    plt.rcParams.update({"font.family":"Arial","font.size":9.5,"pdf.fonttype":42,
                         "svg.fonttype":"path","svg.hashsalt":"wave55",
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.linewidth":.65,"grid.alpha":.28,"axes.unicode_minus":False})


def save(fig,stem,out):
    files=[DIR/f"{stem}.{suffix}" for suffix in ("pdf","png","svg")]
    fig.savefig(files[0],metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(files[1],dpi=300)
    fig.savefig(files[2],metadata={"Date":None})
    svg=files[2]
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fonts=check_figure(*files)
    out[stem]=dict(sha256={p.suffix[1:]:sha256(p.read_bytes()).hexdigest() for p in files},
                   fonts=fonts,dpi=300,pdf_raster_images=0)
    plt.close(fig)


def render():
    DIR.mkdir(exist_ok=True)
    style()
    docs=json.loads((RESULTS/"spark_results_supplement.json").read_text())["payload"]
    outputs={}
    fig,ax=plt.subplots(figsize=(5.2,2.65),layout="constrained")
    tails=docs["supplement"]["extended_schwinger"]
    for tau,col,shape in [(0.05,ORANGE,"s"),(0.08,BLUE,"o")]:
        series=[r for r in tails if r["tau2"]==tau]
        ax.plot([r["n"] for r in series],[r["cancellation_dex"] for r in series],
                label=f"Proper time = {tau:.2f}",color=col,marker=shape,ms=4,lw=1.35)
    ax.set(xlabel="Maximum oscillator level n",ylabel="Cancellation (dex)")
    ax.grid(axis="y")
    ax.legend(frameon=False,loc="lower right")
    save(fig,"schwinger_cutoff",outputs)

    fig,ax=plt.subplots(figsize=(5.2,2.65),layout="constrained")
    rows=docs["spectrum"]["compact"]["radius_scan"]
    ax.plot([r["radius"] for r in rows],[r["log_uv_over_obs"] for r in rows],
            color=BLUE,marker="o",ms=2.8,lw=1.35)
    ax.axvspan(1,4,color=ORANGE,alpha=.12,label="KK scale below species scale")
    ax.axvline(1,color=GRAY,ls="--",lw=.85)
    ax.set(xlabel="Circle radius (string units)",ylabel="UV vacuum excess (dex)",xlim=(.46,4.04))
    ax.grid(axis="y")
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.legend(frameon=True,facecolor="white",framealpha=1,loc="upper left")
    save(fig,"circle_moduli",outputs)

    fig,ax=plt.subplots(figsize=(5.2,3.4),layout="constrained")
    fits=docs["expansion"]["fits"]
    ids=["H1","H2","H2b","H3","H3b","H4","H5","H5b","H6","interacting","GO_free"]
    names=ids[:9]+["Interacting HDE","Free GO"]
    y=list(range(len(ids)))
    desy=[fits[k]["projection"]["DESI_CMB_DESY5"] for k in ids]
    ax.scatter(desy,y,c=[BLUE]*9+[GREEN]*2,s=[20]*9+[32]*2,zorder=3)
    ax.axvline(6.18,color=ORANGE,ls="--",lw=1.1,label="Frozen 2D threshold")
    ax.set(xlabel="DESY5 calibrated projection distance (delta chi-square)",
           yticks=y,yticklabels=names,xscale="log",xlim=(4,660))
    ax.set_xticks([5,10,20,50,100,200,500],["5","10","20","50","100","200","500"])
    ax.invert_yaxis()
    ax.grid(axis="x")
    ax.legend(loc="lower right",frameon=False)
    save(fig,"desy5_projection",outputs)
    (RESULTS/"figures.json").write_text(json.dumps(outputs,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    render()
