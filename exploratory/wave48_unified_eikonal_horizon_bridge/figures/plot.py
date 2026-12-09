"""Render the Spark delay, convergence and Principal3D evidence."""
from datetime import datetime, timezone
import json
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np

import figure_style as Style

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE.parent/"results"/f"{name}.json").read_text())


def axes():
    return Style.figure_grid(1, 2, width=Style.WIDE, ratio=0.44)


def save(fig, stem, legends):
    Style.panel_labels(fig.axes)
    handles, labels = legends
    if labels:
        fig.legend(handles, labels, loc="outside lower center", ncol=len(labels), frameon=False)
    for ext, metadata in [
        ("pdf", {"CreationDate": datetime(2026,12,9,tzinfo=timezone.utc),
                 "ModDate": datetime(2026,12,9,tzinfo=timezone.utc)}),
        ("svg", {"Date":"2026-12-09"}),
        ("png", {}),
    ]:
        path = HERE/f"{stem}.{ext}"
        fig.savefig(path, dpi=300, metadata=metadata)
        if ext == "svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
    errors = Style._audit(fig)
    if errors:
        raise RuntimeError(f"{stem} figure audit: {errors}")
    print(f"{stem} figure audit clean")
    plt.close(fig)


def eikonal():
    data = read("eikonal")
    rows = data["rows"]
    masses = sorted({row[1] for row in rows})
    fig, (left,right) = axes()
    colors = [Style.PALETTE[n] for n in ("blue","green","red")]
    labels = ["W47 reference", "SM48 ceiling", "20 M_P endpoint"]
    styles = ["-", "--", "-."]
    for m,color,label,style in zip(masses,colors,labels,styles):
        scan = [row for row in rows if row[1]==m]
        left.plot([r[0] for r in scan], [min(r[6]) for r in scan], style, color=color, label=label)
    left.axhline(0, color=Style.BASELINE, lw=0.8)
    left.set(xscale="log", yscale="symlog", xlabel="α = s / M²",
             ylabel="Minimum phase derivative (1/M_P)")
    left.set_yscale("symlog", linthresh=0.01)
    left.set_ylim(-1000, 3)
    left.yaxis.set_major_locator(FixedLocator([-100, -1, -0.01, 0, 0.01, 1]))
    left.yaxis.set_major_formatter(FuncFormatter(lambda v,_: f"{v:g}"))
    alpha = sorted({row[0] for row in rows})
    checked = [a for i,a in enumerate(alpha,1) if i%20==0 or a in (1,25,32,1000)]
    packed = np.asarray(data["quadrature_errors"]).reshape(-1,2)
    for i,color in enumerate(colors[1:]):
        right.plot(checked, packed[:,i], marker=["o","s"][i],
                   c=color, ls=styles[i+1])
    right.axhline(0.002, color=Style.BASELINE, lw=0.8, ls=":")
    right.set(xscale="log", yscale="log", xlabel="α = s / M²",
              ylabel="Scaled quadrature disagreement")
    right.set_yticks([1e-16,1e-12,1e-8,1e-4,1e-1],
                     ["1e-16","1e-12","1e-8","1e-4","0.1"])
    for ax in (left,right):
        ax.set_xticks([1e-4, 1e-2, 1, 100,1000], ["0.0001","0.01","1","100","1,000"])
    save(fig,"eikonal_evidence",left.get_legend_handles_labels())


def principal_series():
    data = read("horizon")
    fig, (left,right) = axes()
    rows = data["compression"]
    high = [r for r in rows if r["area"] >= data["minimum_area"]]
    area = [r["area"] for r in rows]
    for key,label,color,mark in [
        ("single_subdominance_ratio","One particle",Style.PALETTE["blue"],"o"),
        ("two_subdominance_ratio","Two particles",Style.PALETTE["green"],"s"),
    ]:
        left.plot(area,[r[key] for r in rows],lw=1,marker=mark,color=color,label=label)
        left.scatter([r["area"] for r in high],[r[key] for r in high],s=36,
                     facecolors="none",edgecolors=color,marker=mark)
    left.axhline(1, color=Style.BASELINE,lw=0.8,ls=":")
    left.axvline(data["minimum_area"],color=Style.BASELINE,lw=0.8,ls="--")
    left.set(xscale="log",yscale="log",xlabel="Area A (Planck areas)",
             ylabel="IR commutator defect / (4π / A)")
    left.set_yticks([1e-4,1e-3,1e-2,1e-1,1,10],
                    ["0.0001","0.001","0.01","0.1","1","10"])
    left.set_xticks([128,4096,65536,2097152],["128","4,096","65,536","2.10M"])
    counts = [r for r in data["counting"] if "alpha_dyadic" in r]
    right.axhspan(0.98,1.02,color=Style.MUTED,alpha=0.35,lw=0)
    right.axhline(1,color=Style.BASELINE,lw=0.8,ls=":")
    right.plot([r["area"].bit_length()-1 for r in counts],[r["alpha_dyadic"] for r in counts],
               c=Style.PALETTE["purple"],marker="o",lw=1)
    right.set(xlabel="log2 A (A in Planck areas)",ylabel="Dyadic entropy exponent",
              xticks=[19,20,21,22,23,24,25,26],ylim=(0.80,1.20))
    save(fig,"principal_series_evidence",left.get_legend_handles_labels())


def main():
    Style.use_style()
    for file in ("Arial.ttf","Arial Bold.ttf"):
        p = Path("/System/Library/Fonts/Supplemental")/file
        if p.is_file():
            font_manager.fontManager.addfont(p)
    font_manager.findfont("Arial",fallback_to_default=False)
    mpl.rcParams.update({"font.family":"Arial","axes.formatter.use_mathtext":False,
                         "svg.hashsalt":"wave48","savefig.dpi":300})
    eikonal()
    principal_series()


if __name__ == "__main__":
    main()
