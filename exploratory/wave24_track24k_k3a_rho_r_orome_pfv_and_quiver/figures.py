"""Draw the measured flux distribution and compact rank ceilings."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt


def main(result,root):
    arial=Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font_manager.fontManager.addfont(str(arial))
    plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.unicode_minus":False,"mathtext.default":"regular"})
    folder=root/"figures"
    folder.mkdir(exist_ok=True)
    blue,orange="#236787","#bd5f26"
    meta={"Creator":"Wave 24 Track 24K","CreationDate":None,"ModDate":None}
    if result["stage1_seeds"]:
        fig,ax=plt.subplots(figsize=(6.35,2.65),layout="constrained")
        all_charges=set()
        for (name,row),color,shift in zip(result["stage1_seeds"].items(),
                                           (blue,orange),(-0.20,0.20)):
            counts={int(q):n for q,n in row["Q_histogram"].items()}
            all_charges.update(counts)
            ax.bar([q+shift for q in counts],counts.values(),width=0.38,color=color,label=name)
        ax.axvline(50.5,color="#444444",linewidth=0.85,linestyle="--",label="Budget boundary")
        ax.set_xlim(min(all_charges,default=0)-1,53)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Flux charge Q  (mobile-D3 units)")
        ax.set_ylabel("Certified PFV pairs")
        ax.legend(frameon=False,ncols=3,loc="upper left")
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#dedede",linewidth=0.5)
        save(fig,folder/"pfv_charge_histogram",meta)

    fig,ax=plt.subplots(figsize=(6.35,2.15),layout="constrained")
    rays=[(key.split("/")[-1],row) for key,row in result["orome_alternatives"].items() if "/AdS/" in key]
    ordered=list(reversed(rays))
    values=[row["neutral_rank_deficit"] for _,row in ordered]
    bars=ax.barh(range(len(ordered)),values,color=blue,height=0.53)
    ax.bar_label(bars,padding=4)
    ax.set_yticks(range(len(ordered)),[f"Ray {ray}" for ray,_ in ordered])
    ax.set_xlim(0,max(values,default=2)+0.55)
    ax.set_xticks(range(max(values,default=2)+1))
    ax.set_xlabel("Missing Kähler directions after maximal local FI rank")
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#dedede",linewidth=0.5)
    save(fig,folder/"rank_deficit",meta)


def save(fig,path,metadata):
    fig.savefig(path.with_suffix(".pdf"),metadata=metadata)
    fig.savefig(path.with_suffix(".png"),dpi=300)
    plt.close(fig)
