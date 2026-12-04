"""Render exact released counts at a printed width of 175 mm."""
from pathlib import Path
import json

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
for suffix in ("", " Bold"):
    font_manager.fontManager.addfont(f"/System/Library/Fonts/Supplemental/Arial{suffix}.ttf")
mpl.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "axes.labelsize":9,"figure.dpi":120})

data = json.loads((ROOT/"results.json").read_text())["counts"]
fig, ax = plt.subplots(figsize=(175/25.4, 76/25.4), layout="constrained")
cases = ["V1  Frozen T/U","V2  Dynamical T/U"]
ys = [0, 1]
for offset, values, color, label in (
    (-0.17,[data["v1_dimension"],data["v2_dimension"]],"#356A9F","Complex moduli"),
    (0.17,[data["f_equations"]]*2,"#AD6328","F-term equations after Ward identities"),
):
    bars = ax.barh([y+offset for y in ys],values,0.28,color=color,label=label)
    ax.bar_label(bars,padding=4)
ax.set_yticks(ys,cases)
ax.invert_yaxis()
ax.set_xlim(0,24)
ax.set_xticks([0,4,8,12,16,20,24])
ax.set_xlabel("Complex dimension or equation count")
ax.set_axisbelow(True)
ax.xaxis.grid(color="#DCDFE4",linewidth=0.6)
ax.legend(frameon=False,loc="lower center",bbox_to_anchor=(0.5,1.0),ncol=2)
for fmt in ("png","pdf"):
    target = ROOT/"figures"/f"constraint_counts.{fmt}"
    metadata = {"CreationDate":None,"ModDate":None} if fmt=="pdf" else {"Software":"Matplotlib"}
    fig.savefig(target,dpi=300,metadata=metadata)
