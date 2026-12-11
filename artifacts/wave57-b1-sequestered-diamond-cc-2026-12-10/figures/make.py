"""Render vector figures and 300 dpi previews from the replay results."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

CACHE = TemporaryDirectory(dir=Path(__file__).resolve().parent, prefix=".render-")
os.environ["MPLCONFIGDIR"] = CACHE.name
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATE = datetime(2026,12,10,tzinfo=timezone.utc)
BLUE, RED, GREY = "#176282", "#a54029", "#646464"
candidate = os.environ.get("ARIAL_FONT")
if not candidate:
    platform_font = Path("/System")/"Library/Fonts/Supplemental/Arial.ttf"
    candidate = str(platform_font) if platform_font.is_file() else fm.findfont("Arial", fallback_to_default=False)
fm.fontManager.addfont(candidate)
assert fm.FontProperties(fname=candidate).get_name() == "Arial"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.labelsize":9,
                     "xtick.labelsize":8,"ytick.labelsize":8,"axes.spines.top":False,
                     "axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none",
                     "svg.hashsalt":"wave57-b1","axes.unicode_minus":False})


def save(fig,name):
    prefix = ROOT/"figures"/name
    fig.savefig(prefix.with_suffix(".pdf"), metadata={"CreationDate":DATE,"ModDate":DATE})
    svg = prefix.with_suffix(".svg")
    fig.savefig(svg, metadata={"Date":DATE.isoformat()})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    fig.savefig(prefix.with_suffix(".png"), dpi=300)
    plt.close(fig)


def result(name):
    return json.loads((ROOT/"results"/(name+".json")).read_text())


def phase():
    records = [r for r in result("s1")["histories"] if r["a_initial"] == 0]
    x = np.arange(len(records))
    fig, ax = plt.subplots(figsize=(5.7,3.3),layout="constrained")
    for label,color,marker in [("EW",BLUE,"o"),("QCD",RED,"s")]:
        for epoch,ls in [("early","--"),("late","-")]:
            seq = np.abs(np.array([r["transitions"][label][epoch+"_residual_over_observed"]
                                   for r in records], dtype=float))
            logged = np.full_like(seq,np.nan)
            np.log10(seq,out=logged,where=seq>0)
            ax.plot(x,logged,ls,color=color,marker=marker,label=f"{label}, {epoch}",linewidth=1.5)
    ax.axhline(0,color=GREY,linewidth=.8)
    ax.set(xticks=x,xticklabels=["1e-14","1e-11","0.01","1","2","10"],
           xlabel="Diamond final scale factor",ylabel="log10 |residual / observed density|")
    ax.legend(frameon=False,ncols=2,loc="center right",bbox_to_anchor=(.99,.65))
    save(fig,"phase_residual")


def schwinger():
    rows = [r for r in result("s2")["schwinger"] if r["dps"]==120]
    fig, ax = plt.subplots(figsize=(5.7,3.3),layout="constrained")
    for tau,color,marker in [("0.08",BLUE,"o"),("0.05",RED,"s")]:
        for tower,ls,tag in [("Z3_quotient_4D","-","4D quotient"),("parent_10D_control","--","10D parent")]:
            records=[r for r in rows if r["tau2"]==tau and r["tower"]==tower]
            ax.plot([r["level"] for r in records],[r["cancellation_dex"] for r in records],ls,
                    color=color,marker=marker,label=f"{tag}, tau2 = {tau}",linewidth=1.4)
    ax.axhline(60,color=GREY,linewidth=.8)
    ax.set(xlabel="Maximum diagonal level",ylabel="log10 (largest term / |sum|)")
    ax.legend(frameon=False,loc="upper right",bbox_to_anchor=(.99,.76))
    save(fig,"schwinger_cutoff")


def likelihood():
    fits=result("s3")["fits"]
    fig, ax = plt.subplots(figsize=(5.7,3.3),layout="constrained")
    models=["rigid","entropic","running","thawing","cpl"]
    for offset, sample, color, mark in [(-.10,"PantheonPlus",BLUE,"o"),(.10,"DESY5",RED,"s")]:
        x=[fits["rd_om_"+sample][name]["delta_chi2"] for name in models]
        ax.scatter(x,np.arange(len(models))+offset,label=sample.replace("Plus","+"),color=color,marker=mark)
    ax.axvline(0,color=GREY,linewidth=.8)
    ax.set(yticks=np.arange(len(models)),yticklabels=["Rigid","Entropic","Running","Thawing","CPL"],
           xlabel="Change in chi-square vs. flat LambdaCDM")
    ax.invert_yaxis()
    ax.legend(frameon=False,loc="upper left")
    save(fig,"distance_likelihood")


if __name__ == "__main__":
    try:
        phase()
        schwinger()
        likelihood()
    finally:
        CACHE.cleanup()
