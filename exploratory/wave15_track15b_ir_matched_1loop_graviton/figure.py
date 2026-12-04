"""Render the finite-grid Farkas margins in an Arial-only vector figure."""

import json
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import ScalarFormatter

from campaign import HERE, DIAMONDS


def main():
    font_manager.fontManager.addfont("/System/Library/Fonts/Supplemental/Arial.ttf")
    plt.rcParams.update({"font.family":"Arial", "font.size":8, "pdf.fonttype":42,
                         "svg.fonttype":"none", "svg.hashsalt":"wave15b",
                         "axes.spines.top":False, "axes.spines.right":False})
    data = json.loads((HERE/"certificates.json").read_text())
    colors = {"None":"#0072B2","Cutmatched":"#A54906"}
    labels = {"None":"Without EFT interference","Cutmatched":"With reconstructed cut"}
    fig, axes = plt.subplots(1,2,figsize=(6.75,2.42),layout="constrained")
    for mode, mark in (("None","o"),("Cutmatched","s")):
        color = colors[mode]
        factors = [1,4,8]
        for i,r in enumerate((8,10)):
            curve = [data[f"r{r}q1x{f}{mode}"]["deficit"] for f in factors]
            axes[0].plot(factors,curve,marker=mark,ms=4,color=color,
                         linestyle="-" if i==0 else "--",alpha=1 if i==0 else .65,
                         label=labels[mode] if i==0 else None)
        window = data[f"r8q1x8{mode}"]["diamond_deficit"]
        axes[1].plot(DIAMONDS,[window[str(cut)] for cut in DIAMONDS],marker=mark,ms=3,
                     color=color,label=labels[mode])
    axes[0].set_xscale("log",base=2)
    axes[0].set_xticks([1,4,8],["1×","4×","8×"])
    axes[0].set_xlabel("Heavy-grid refinement")
    axes[0].set_ylabel("Certified deficit")
    axes[0].legend(frameon=False,fontsize=7)
    axes[0].text(.96,.49,"Solid R = 8\nDashed R = 10",ha="right",va="center",transform=axes[0].transAxes,fontsize=7)
    axes[1].set_xscale("log")
    axes[1].set_xticks([10,20,45,100,500])
    axes[1].xaxis.set_major_formatter(ScalarFormatter())
    axes[1].set_xlabel("Diamond impact cutoff (1/M)")
    axes[1].set_ylabel("Certified deficit, 8×, R = 8")
    for ax, label in zip(axes,("a","b")):
        ax.annotate(label,(0,1),xycoords="axes fraction",xytext=(-14,3),
                    textcoords="offset points")
    svg = HERE/"diamond_certified_margins.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    with tempfile.TemporaryDirectory() as tmp:
        pdf = Path(tmp)/"font_check.pdf"
        fig.savefig(pdf,metadata={"CreationDate":None,"ModDate":None})
        tool = "/opt/homebrew/bin/pdffonts"
        result = subprocess.run([tool,str(pdf)],check=True,capture_output=True,text=True).stdout
        fonts = result.splitlines()[2:]
        assert fonts and all("Arial" in row.split()[0] for row in fonts)
        (HERE/"figure_fonts.txt").write_text(result)


if __name__ == "__main__":
    main()
