"""Render text-vector figures and audit the companion PDFs in a temporary directory."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt

from common import HERE, dump

FONT = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
FONTS = Path("/opt/homebrew/bin/pdffonts")
COLORS = ("#0072B2","#D55E00","#333333")


def style():
    if FONT.exists():
        font_manager.fontManager.addfont(FONT)
    resolved = Path(font_manager.findfont("Arial",fallback_to_default=False))
    if "Arial" not in resolved.name:
        raise ValueError("Arial is required")
    plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.labelsize":9,
                         "pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"wave15e",
                         "axes.spines.top":False,"axes.spines.right":False,"axes.grid":False,
                         "axes.unicode_minus":False,"lines.linewidth":1.3})


def certify(fig,path):
    pdffonts = shutil.which("pdffonts") or str(FONTS)
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,metadata={"Date":None})
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
    with TemporaryDirectory() as tmp:
        pdf = Path(tmp)/(path.stem+".pdf")
        fig.savefig(pdf,metadata={"CreationDate":None,"ModDate":None})
        output = subprocess.check_output([pdffonts,str(pdf)],text=True)
    plt.close(fig)
    rows = [line.split()[0].split("+")[-1] for line in output.splitlines()[2:] if line.strip()]
    if not rows or any(x not in {"ArialMT","Arial-BoldMT"} for x in rows):
        raise ValueError(f"Unexpected PDF fonts: {rows}")
    return {"pdf_fonts":rows,"pdf_retained":False}


def load(directory,name):
    return json.loads((directory/name).read_text())


def make(directory):
    style()
    ikkt = load(directory,"ikkt_results.json")
    cosmo = load(directory,"cosmology_results.json")
    diamond = load(directory,"diamond_results.json")
    checks = {}
    fig,ax = plt.subplots(figsize=(3.55,2.35),layout="constrained")
    row = ikkt["lorentzian_epsilon_equals_mass2_equals_one"]["gate5a_x0sq"]
    ax.axhline(0,color=COLORS[2],label="Real moments")
    ax.plot([row["re"]]*2,[0,row["im"]],"--",color=COLORS[1],linewidth=1)
    ax.scatter(row["re"],row["im"],color=COLORS[0],label="SU(2) quadrature",marker="D",s=22,zorder=3)
    ax.set(xlabel="Real temporal extent",ylabel="Imaginary temporal extent",
           xlim=(0,.085),ylim=(-.048,.01))
    ax.legend(frameon=False,loc="lower left")
    checks["ikkt_temporal_extent.svg"] = certify(fig,directory/"figures/ikkt_temporal_extent.svg")

    fig,ax = plt.subplots(figsize=(5.7,2.6),layout="constrained")
    names = ["freezing","CPL_nonphantom","thawing","CPL"]
    labels = ["Freezing","Nonphantom CPL","Thawing","Unrestricted CPL"]
    for i,(case,label) in enumerate((("DR2 DES-SN5YR","DES-SN5YR"),("DR2 Pantheon+","Pantheon+"))):
        group = cosmo["groups"][case]
        baseline = group["LambdaCDM"]["chi2"]
        values = [group[m]["chi2"]-baseline for m in names]
        ax.barh([j+(.32*i-.16) for j in range(len(names))],values,height=.30,
                color=COLORS[i],label=label)
    ax.axvline(0,color=COLORS[2],linewidth=.7)
    ax.set_yticks(range(len(names)),labels)
    ax.invert_yaxis()
    ax.set(xlabel="Profile chi-square difference from Lambda CDM")
    ax.legend(frameon=False,loc="upper left")
    checks["cosmology_profiles.svg"] = certify(fig,directory/"figures/cosmology_profiles.svg")

    fig,ax = plt.subplots(figsize=(4.3,2.55),layout="constrained")
    boost = diamond["boost"]["kept_state"]
    eta = [r["rapidity"] for r in boost]
    ax.plot(eta,[r["casimir_projected_weight"] for r in boost],"o-",label="Casimir and total spin",color=COLORS[0])
    ax.plot(eta,[r["equal_time_lab_orbital_l_le_2_weight"] for r in boost],"s--",
            label="Lab orbital projection",color=COLORS[1])
    ax.set(xlabel="Boost rapidity",ylabel="Retained state weight",ylim=(0,1.08))
    ax.set_xticks(eta)
    ax.legend(frameon=False,loc="lower left")
    checks["diamond_boost.svg"] = certify(fig,directory/"figures/diamond_boost.svg")
    dump(directory/"figures_manifest.json",checks)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    make(parser.parse_args().out)
