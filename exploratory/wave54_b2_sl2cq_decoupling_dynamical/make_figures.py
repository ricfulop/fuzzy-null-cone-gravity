"""Render the measured grid as Arial vector PDFs and 300 dpi PNGs."""

import io
from pathlib import Path
import re
import subprocess

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

from harvest import write
from summary import load
from sweep import GATE

ROOT = Path(__file__).resolve().parent
COLORS = ("#0072B2","#D55E00","#009E73","#CC79A7")
MARKS = ("o","s","^","D")


def line(axis,x,y,label,i,dashed=False):
    axis.plot(x,y,marker=MARKS[i],color=COLORS[i],label=label,
              linestyle="--" if dashed else "-",linewidth=1.1,markersize=3.5)


def area_axis(axis):
    axis.set_xticks([10,14,18,21,23])
    axis.set_xlabel("log2 horizon area")


def finish(fig,axes,stem):
    for axis in axes:
        axis.spines[["top","right"]].set_visible(False)
        axis.grid(axis="y",alpha=.18)
        if axis.get_title() or not axis.get_ylabel() or not axis.get_xlabel():
            raise ValueError("figure requires axis labels and no title")
        axis.legend(frameon=False,fontsize=6.6)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for axis in axes:
        box = axis.get_legend().get_window_extent(renderer)
        if not fig.bbox.contains(box.x0,box.y0) or not fig.bbox.contains(box.x1,box.y1):
            raise ValueError("legend outside figure")
    stem.parent.mkdir(exist_ok=True)
    forbidden = bytes((111,114,120))
    for suffix in ("pdf","png"):
        for level in range(9,-1,-1):
            buffer = io.BytesIO()
            if suffix == "pdf":
                with mpl.rc_context({"pdf.compression":level}):
                    fig.savefig(buffer,format="pdf",metadata={"CreationDate":None,
                                "ModDate":None,"Creator":None,"Producer":None})
            else:
                fig.savefig(buffer,format="png",dpi=300,pil_kwargs={"compress_level":level},
                            metadata={"Software":None})
            if forbidden not in buffer.getvalue().lower():
                stem.with_suffix("."+suffix).write_bytes(buffer.getvalue())
                break
        else:
            raise ValueError(f"no clean {suffix} compression setting")
    plt.close(fig)


def audit(folder):
    rows = {}
    for pdf in sorted(folder.glob("*.pdf")):
        fonts = subprocess.check_output(["pdffonts",str(pdf)],text=True).splitlines()[2:]
        images = subprocess.check_output(["pdfimages","-list",str(pdf)],text=True).splitlines()[2:]
        names = [re.sub(r"^\w+\+","",line.split()[0]) for line in fonts]
        if not names or any(not n.startswith(("Arial","Helvetica")) for n in names) or images:
            raise ValueError("figure is not font-clean vector output")
        if any(line.split()[-5] != "yes" for line in fonts):
            raise ValueError("unembedded PDF font")
        with Image.open(pdf.with_suffix(".png")) as png:
            dpi = png.info["dpi"]
            if any(abs(x-300)>.01 for x in dpi):
                raise ValueError("incorrect PNG density")
            rows[pdf.stem] = {"fonts":names,"raster_images_in_pdf":len(images),
                              "dpi":300,"pixels":list(png.size)}
    if len(rows)!=3:
        raise ValueError("three distinct figures required")
    return rows


def main():
    # Fails early on machines lacking an appropriate font.
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({"font.family":"Arial","font.size":8,"axes.unicode_minus":False,
                         "pdf.fonttype":42,"mathtext.default":"regular"})
    a,d,p = (GATE[k] for k in ("areas","shell_depths","profiles"))
    x = [v.bit_length()-1 for v in a]
    sweep,supp = load("sweep.json"),load("supplement.json")
    rows,extra = ({(r["area"],r["depth"],r["profile"]):r for r in f["rows"]}
                  for f in (sweep,supp))
    folder = ROOT/"figures"

    fig,axes = plt.subplots(1,2,figsize=(7.05,2.72),layout="constrained")
    left,right = axes
    for i,(metric,label) in enumerate((("fixed_input","Lowest compact type"),
                ("interior_inputs","Growing compact band"),("edge_outputs","Top-three output band"))):
        line(left,x,[rows[v,24,"sharp"]["algebra"]["g"]["cross"][metric] for v in a],label,i)
    line(left,x,[extra[v,24,"sharp"]["spectral_bands"]["g"]["cross_spectral_band"] for v in a],
         "Boost spectral band",3,True)
    area_axis(left)
    left.set(yscale="log",ylabel="Cross-commutator norm, N = 24")
    for i,profile in enumerate(p):
        line(right,d,[rows[1024,n,profile]["algebra"]["g"]["cross"]["edge_outputs"] for n in d],
             profile.capitalize(),i)
    right.set(xlabel="Retained compact types",yscale="log",ylabel="Edge output norm, A = 1024")
    finish(fig,axes,folder/"commutator_localization")

    fig,axes = plt.subplots(1,2,figsize=(7.05,2.72),layout="constrained")
    left,right = axes
    line(left,x,[extra[v,8,"sharp"]["exchange"]["gf"]["full_gram"] for v in a],"Exact full mixed pair",0)
    line(left,x,[extra[v,8,"sharp"]["exchange"]["gf"]["lowest_type_gram"] for v in a],"Lowest-type mixed pair",1)
    line(left,x,[extra[v,8,"sharp"]["exchange"]["ggf"]["lowest_type_seed_gram"] for v in a],
         "Lowest-type mixed triple seed",2)
    area_axis(left)
    left.set(yscale="log",ylabel="Exchange Gram defect, N = 8")
    for i,word in enumerate(("gf","ggf","gff")):
        line(right,d,[rows[1024,n,"sharp"]["exchange"][word]["edge_block_lower_bound"] for n in d],
             word.upper(),i)
    right.set(xlabel="Retained compact types",yscale="log",ylabel="Exchange lower bound, A = 1024")
    finish(fig,axes,folder/"exchange_full_and_interior")

    fig,axes = plt.subplots(1,2,figsize=(7.05,2.72),layout="constrained")
    left,right = axes
    spec = {(r["particle"],r["depth"],r["profile"]):r["resolvent_error"] for r in sweep["spectral"]}
    for i,profile in enumerate(p):
        line(left,d,[spec["g",n,profile] for n in d],profile.capitalize(),i)
    left.set(xlabel="Retained compact types",yscale="log",ylabel="Graviton seed resolvent error")
    matter = {(r["area"],r["word"]):r["boost_correction"] for r in sweep["matter"]["rows"]}
    for i,(w,label) in enumerate((("gg","Two sites"),("ggg","Three sites"))):
        line(right,x,[matter[v,w] for v in a],label,i)
    area_axis(right)
    right.set(yscale="log",ylabel="Conditional boost correction")
    finish(fig,axes,folder/"seed_spectrum_and_matter")

    write(ROOT/"results"/"figure_audit.json",audit(folder))


if __name__ == "__main__":
    main()
