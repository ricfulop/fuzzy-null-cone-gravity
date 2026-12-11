"""Make and validate the two audit figures."""
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent


def draw():
    font_manager.findfont("Arial",fallback_to_default=False)
    plt.rcParams.update({
        "font.family":"Arial","font.size":8,"pdf.fonttype":42,"svg.fonttype":"none",
        "svg.hashsalt":"wave57-holst-audit","axes.spines.top":False,"axes.spines.right":False,
        "axes.grid":True,"grid.alpha":0.23,"grid.linewidth":0.45,
        "xtick.direction":"out","ytick.direction":"out","savefig.dpi":300,
    })
    frg = json.loads((ROOT/"results/frg.json").read_bytes())
    m3 = json.loads((ROOT/"results/physics.json").read_bytes())["m3"]
    blue, orange, gray = "#146184", "#9c3e12", "#625d5a"
    fig, (ax,bx) = plt.subplots(1,2,figsize=(7.2,2.7),layout="constrained")
    keys = sorted(frg["ladder_Btot"],key=float)
    x = np.log10([float(k) for k in keys])
    for case,label,color,linestyle in [
        ("plateau","Plateau sign",orange,"-"),("minimal","Minimal",gray,":"),
        ("target","PR #144 sign",blue,"--"),
    ]:
        ax.step(x,[frg["ladder_Btot"][k][case] for k in keys],where="post",
                color=color,label=label,lw=1.45,ls=linestyle)
    ax.axhline(0,color="#252525",lw=.7)
    ax.axvline(np.log10(frg["species_GeV"]),color="#222222",linestyle=":",lw=.8)
    ax.text(np.log10(frg["species_GeV"])-.15,43,"Species ceiling",ha="right",color=gray)
    ax.legend(loc="upper left",frameon=False,fontsize=7)
    ax.set(xlabel="log10 cutoff scale [GeV]",ylabel="Newton-flow coefficient B_tot at lambda = 0")
    bx.axhline(1,color=gray,lw=.8,ls=":",label="One loop")
    for shape,alpha in (("litim",1.0),("exponential",.7)):
        for sign,color,style in ((-1,blue,"--"),(1,orange,"-")):
            run = frg["trajectories"][f"{shape}/{sign}/HR/matched"]
            arr = np.array(run["denominator_samples"])
            sig = "Plateau" if sign==1 else "PR sign"
            bx.plot(np.log10(arr[:,0]),arr[:,1],color=color,lw=1.2,ls=style,alpha=alpha,
                    label=f"{sig}, {shape}",marker="." if shape=="exponential" else None,
                    markevery=5,ms=2.3)
    bx.axvline(np.log10(frg["species_GeV"]),color="#222222",linestyle=":",lw=.8)
    bx.legend(loc="lower left",bbox_to_anchor=(.205,.01),frameon=False,fontsize=7)
    bx.set(ylim=(.91,1.005),xlabel="log10 cutoff scale [GeV]",ylabel="Running denominator 1 - g B2")
    for ax, letter in ((ax,"a"),(bx,"b")):
        ax.text(.0,1.025,letter,transform=ax.transAxes,fontweight="bold",va="bottom")
    save(fig,"01_frg_sign")

    fig, (ax,bx) = plt.subplots(1,2,figsize=(7.2,2.7),layout="constrained")
    choices = [("EC","Einstein-Cartan limit"),("SU2","Canonical SU(2)"),("U1","Canonical U(1)")]
    for i,(k,label) in enumerate(choices):
        a = m3["collider"][k]
        ax.scatter(a["elp_2pi_cross_TeV"],i-.09,marker="o",color=blue,zorder=3,label="2 pi cross term" if i==0 else None)
        ax.scatter(a["elp_4pi_cross_TeV"],i+.09,marker="|",color=orange,zorder=3,label="4 pi cross term" if i==0 else None)
    ax.axvline(40,color=gray,ls=":",lw=1,label="40 TeV reference")
    ax.set(xscale="log",xlim=(10,2e17),ylim=(-.45,3.45),xlabel="Axial contact scale [TeV]")
    ax.set_xticks([1e1,1e6,1e11,1e16],labels=["1e1","1e6","1e11","1e16"])
    ax.set_yticks(range(3),labels=[label for _,label in choices])
    ax.invert_yaxis()
    ax.legend(loc="lower left",frameon=False)

    for i,(event,row) in enumerate(sorted(m3["ringdown"].items())):
        for key,value,color,marker in [
            ("Non-extensive control",row["f_c_nonext_Hz"],gray,"s"),
            ("Kerr 220 mode",row["220"]["f_Hz"],blue,"o"),
            ("Extensive corner",row["f_c_ext_Hz"],orange,"^"),
        ]:
            offset = -.085 if marker=="s" else (.085 if marker=="o" else 0)
            bx.scatter(value,i+offset,color=color,marker=marker,label=key if i==0 else None,zorder=3,s=23)
        bx.hlines(i,row["f_c_nonext_Hz"],row["f_c_ext_Hz"],color="#b9b6b4",linewidth=.75)
    bx.set(xscale="log",xlim=(1,1e44),ylim=(-.45,3.45),xlabel="Source-frame frequency [Hz]")
    bx.set_xticks([1,1e10,1e20,1e30,1e40],labels=["1","1e10","1e20","1e30","1e40"])
    bx.set_yticks(range(3),labels=sorted(m3["ringdown"]))
    bx.invert_yaxis()
    bx.legend(loc="lower left",frameon=False)
    for ax, letter in ((ax,"a"),(bx,"b")):
        ax.text(.0,1.025,letter,transform=ax.transAxes,fontweight="bold",va="bottom")
    save(fig,"02_collider_ringdown")


def save(fig,name):
    out = ROOT/"figures"
    time = datetime(2026,12,10,tzinfo=timezone.utc)
    fig.savefig(out/f"{name}.pdf",metadata={"CreationDate":time,"ModDate":time})
    svg = out/f"{name}.svg"
    fig.savefig(svg,metadata={"Date":"2026-12-10"})
    svg.write_text("".join(line.rstrip()+"\n" for line in svg.read_text().splitlines()))
    fig.savefig(out/f"{name}.png",dpi=300)
    plt.close(fig)


def validate():
    results = {}
    for pdf in sorted((ROOT/"figures").glob("*.pdf")):
        fonts = subprocess.check_output(["pdffonts",pdf],text=True).splitlines()[2:]
        rasters = subprocess.check_output(["pdfimages","-list",pdf],text=True).splitlines()[2:]
        assert fonts and all("Arial" in row and "TrueType" in row for row in fonts)
        assert not rasters
        svg = pdf.with_suffix(".svg")
        parsed = ElementTree.parse(svg)
        assert not list(parsed.iter("{http://www.w3.org/2000/svg}image"))
        texts = list(parsed.iter("{http://www.w3.org/2000/svg}text"))
        assert texts and all("Arial" in label.attrib.get("style","") for label in texts)
        with Image.open(pdf.with_suffix(".png")) as png:
            assert all(abs(dpi-300)<.01 for dpi in png.info["dpi"])
            results[pdf.stem] = {"fonts":[row.split()[0] for row in fonts],"raster_images":0,
                                 "svg_text_count":len(texts),"png_pixels":list(png.size),"dpi":300}
    assert len(results)==2
    return results


if __name__ == "__main__":
    draw()
    print(json.dumps(validate(),sort_keys=True,indent=2))
