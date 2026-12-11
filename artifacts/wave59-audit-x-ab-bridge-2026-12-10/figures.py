"""Generate two deterministic Arial figures from measured audit data."""
import json
import os
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, fontManager
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
from PIL import Image
import numpy as np

ROOT = Path(__file__).resolve().parent
RANKS = [32, 64, 128, 256, 512]
BLUE, ORANGE, GREEN, GRAY = "#136C9E", "#AD4D13", "#13785D", "#58606C"


def style():
    font = Path(os.environ.get("AUDIT_ARIAL", "/System/Library/Fonts/Supplemental/Arial.ttf"))
    if not font.is_file() or FontProperties(fname=font).get_name() != "Arial":
        raise ValueError("Provide the path to Arial.ttf in AUDIT_ARIAL")
    fontManager.addfont(str(font))
    plt.rcParams.update({"font.family":"Arial","font.size":8,"pdf.fonttype":42,
                         "axes.spines.right":False,"axes.spines.top":False,
                         "axes.unicode_minus":False,"legend.frameon":False,"svg.hashsalt":"wab59",
                         "axes.axisbelow":True,"savefig.dpi":300})


def save(fig, file):
    fig.savefig(file.with_suffix(".pdf"),metadata={"CreationDate":None,"ModDate":None})
    svg = file.with_suffix(".svg")
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(file.with_suffix(".png"))
    plt.close(fig)


def format_log(axis):
    axis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.0e}" if y else "0"))


def create(geo, scattering, output):
    output.mkdir(parents=True,exist_ok=True)
    style()
    fig,(left,right)=plt.subplots(1,2,figsize=(7,2.68),layout="constrained")
    for rank,color,marker in [(64,ORANGE,"s"),(128,GRAY,"^"),(512,BLUE,"o")]:
        series=[row for row in geo["grid"] if row["K"]==rank]
        x = np.log2([r["A"] for r in series])
        left.semilogy(x,[r["norm"] for r in series],color=color,marker=marker,ms=3,label=f"K = {rank}")
    left.set(xlabel="log2(Area / Planck area)",ylabel="Stress-normalized boost residual")
    left.xaxis.set_major_locator(FixedLocator(x))
    left.legend(loc="center right")
    for rows,color,marker,label in [
        (geo["opnorm"],ORANGE,"s","Operator norm"),
        (geo["angular"],BLUE,"o","Angular wall, l = 3"),
    ]:
        right.loglog([r["K"] for r in rows],[r["norm"] for r in rows],
                     color=color,marker=marker,ms=3,label=label)
    right.set(xlabel="Clock rank K",ylabel="Stress-normalized wall residual")
    right.xaxis.set_major_locator(FixedLocator(RANKS))
    right.xaxis.set_major_formatter(FuncFormatter(lambda y,_: str(round(y))))
    right.xaxis.set_minor_formatter(NullFormatter())
    right.legend(loc="upper left")
    for axis in (left,right):
        format_log(axis.yaxis)
        axis.grid(axis="y",alpha=.18)
    save(fig,output/"boost_and_walls")

    fig,(left,right)=plt.subplots(1,2,figsize=(7,2.67),layout="constrained")
    for mode,color in [("sharp",ORANGE),("smooth",BLUE)]:
        left.plot(scattering["regge_grid"],scattering["slope_curves"][mode],color=color,
                  lw=.85,label="Boxcar" if mode=="sharp" else "Friedrichs")
    left.axhline(2,color=GRAY,ls=":",lw=.8)
    left.set(xlabel="Spectral energy squared / mass squared",ylabel="Local log spectral slope")
    left.legend(loc="lower left",frameon=True,framealpha=1,edgecolor="none")
    packets = scattering["packets"]["profiles"]
    names = ["sharp","smooth_same_half_amplitude","smooth_target","smooth_same_l2_bandwidth"]
    labels = ["Boxcar","Smooth, matched half amplitude","Smooth, target bandwidth","Smooth, matched L2 bandwidth"]
    right.barh(range(len(names)),[packets[n]["negative_weight"] for n in names],
               color=[ORANGE,BLUE,BLUE,GREEN],height=.55)
    right.set_yticks(range(len(names)),labels)
    right.invert_yaxis()
    right.set_xscale("log")
    right.set(xlim=(5e-9,1e-3),xlabel="Pulse weight before time -0.5")
    format_log(right.xaxis)
    right.grid(axis="x",alpha=.18)
    save(fig,output/"scattering_controls")


def check(folder):
    outputs = []
    for name in ("boost_and_walls","scattering_controls"):
        pdf,svg,png = (folder/f"{name}.{suffix}" for suffix in ("pdf","svg","png"))
        fonts = subprocess.check_output(["pdffonts",pdf],text=True).splitlines()[2:]
        images = subprocess.check_output(["pdfimages","-list",pdf],text=True).splitlines()[2:]
        if not fonts or images:
            raise ValueError("missing vector fonts or unexpected raster")
        for row in fonts:
            if "Arial" not in row.split()[0] or "yes yes" not in " ".join(row.split()):
                raise ValueError(f"unexpected PDF font row: {row}")
        with Image.open(png) as bitmap:
            if any(abs(d-300)>.05 for d in bitmap.info["dpi"]):
                raise ValueError("PNG resolution")
        svg_text=svg.read_text()
        if "<image" in svg_text or "Arial" not in svg_text or "<path" not in svg_text:
            raise ValueError("non-vector SVG")
        outputs.append(dict(name=name,fonts=[row.split()[0].split("+")[-1] for row in fonts],
                            images=len(images),png_dpi=300))
    return outputs


if __name__=="__main__":
    geo=json.loads((ROOT/"results/geometry.json").read_bytes())
    scattering=json.loads((ROOT/"results/scattering.json").read_bytes())
    create(geo,scattering,ROOT/"figures")
    print(check(ROOT/"figures"))
