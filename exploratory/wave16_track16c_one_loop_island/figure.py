"""Render the exact lower/upper radial certificates at their physical angles."""
from fractions import Fraction as F
from math import atan2, degrees, hypot
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt, ticker
import numpy as np

import reproduce as rp


def main():
    for n in ("Arial.ttf","Arial Bold.ttf"):
        font_manager.fontManager.addfont(Path("/System/Library/Fonts/Supplemental")/n)
    plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.spines.top":False,
                         "axes.spines.right":False,"pdf.fonttype":42,"axes.unicode_minus":False})
    rows = rp.read("island_boundary.json")["rays"]
    a, r0, r1, r2 = [],[],[],[]
    for row in rows:
        _,x,y,_ = row["direction"]
        l = hypot(x,y)
        a.append(degrees(atan2(y,x))%360)
        for ls,key in ((r0,"inside"),(r1,"screened_outside"),(r2,"outside")):
            ls.append(l*float(F(row[key])))
    a = np.array(a)
    fig,ax = plt.subplots(figsize=(6.4,3.3),layout="constrained")
    ax.set_yscale("log")
    ax.set_ylim(8, 150000)

    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda x,_: f"{x:,.0f}"))
    ax.yaxis.set_minor_formatter(ticker.NullFormatter())
    ax.vlines(a,r0,r2,color="#9da4ab",lw=.8,zorder=1)
    ax.scatter(a,r2,s=23,marker="x",color="#3b4652",label="Capped system outside")
    ax.scatter(a,r1,s=34,marker="o",facecolors="white",edgecolors="#b65818",
               linewidths=1.1,label="Wave-norm screen outside",zorder=3)
    ax.scatter(a,r0,s=10,marker="o",color="#126973",label="Inside witness",zorder=4)
    ax.set_xticks(np.arange(0,361,45))
    ax.set_xlim(-8,354)
    ax.set_xlabel("Direction in the g2–g3 plane (degrees)")
    ax.set_ylabel("Radial Wilson distance")
    ax.grid(axis="y",which="major",color="#e1e5e8",lw=.5)
    ax.legend(loc="upper center",ncol=3,frameon=False,bbox_to_anchor=(.5,1.13),fontsize=8)
    fig.savefig(rp.HERE/"boundary.png",dpi=300)
    fig.savefig(rp.HERE/"boundary.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
