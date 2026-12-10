"""Build Arial vector PDFs and 300 dpi previews from verified result packets."""
import argparse
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np

from summarize import load

DESTINATION = Path(__file__).resolve().parent/"figures"
BLUE, ORANGE, GREEN, GREY = "#0072B2","#D55E00","#008467","#4c535c"


def style(arial):
    if arial:
        font_manager.fontManager.addfont(arial)
    font = font_manager.findfont(font_manager.FontProperties(family="Arial"),
                                 fallback_to_default=False)
    if "Arial" not in font_manager.FontProperties(fname=font).get_name():
        raise ValueError("Arial is required")
    mpl.rcParams.update({
        "font.family":"Arial","font.size":9,"pdf.fonttype":42,"svg.fonttype":"path",
        "svg.hashsalt":"wave53-figures",
        "axes.spines.top":False,"axes.spines.right":False,"axes.formatter.use_mathtext":False,
        "axes.labelcolor":"#252833","axes.edgecolor":"#252833","legend.frameon":False,
        "axes.unicode_minus":True,"text.color":"#252833",
    })


def save(fig, name):
    fig.savefig(DESTINATION/f"{name}.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(DESTINATION/f"{name}.png",dpi=300)
    svg = DESTINATION/f"{name}.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    plt.close(fig)


def cuts(summary):
    order = ["planar_s_exponent","symmetric_exponent","symmetric_prefactor","optical_gram_control"]
    names = ["Planar toy exponent","Symmetric toy exponent","Symmetric toy prefactor","Optical Gram control"]
    rows = [summary["cuts"]["conventions"][key] for key in order]
    fig, ax = plt.subplots(figsize=(6.5,2.7),layout="constrained")
    y = np.arange(len(rows))
    ax.barh(y-.16,[r["negative_delays"] for r in rows],.30,color=BLUE,label="Delay below zero")
    ax.barh(y+.16,[r["positive_log_norms"] for r in rows],.30,color=ORANGE,hatch="//",
            label="Squared norm above 1")
    ax.set_yticks(y,names)
    ax.invert_yaxis()
    ax.set(xlabel="Resolved anchors (out of 212)",xlim=(0,118))
    ax.legend(loc="lower right")
    ax.grid(axis="x",alpha=.18)
    save(fig,"cut_conventions")


def shapiro():
    records = [cell for packet in load("shapiro",[]) for cell in packet
               if 1.65<=cell["alpha"]<=2.45 and cell.get("rows")]
    alphas = sorted({cell["alpha"] for cell in records})
    regulators = sorted({cell["mu_squared"] for cell in records})
    data = {(record["alpha"],record["mu_squared"]):record["rows"][-1] for record in records}
    fig, axes = plt.subplots(1,2,figsize=(6.5,2.7),sharey=True,layout="constrained")
    for label, key, ax in zip(("a   Full","b   Shapiro subtracted"),("full","subtracted"),axes):
        upper = np.array([[data[(a,m)][key]["minimum_upper"] for a in alphas] for m in regulators])
        im = ax.pcolormesh(alphas,regulators,upper,cmap="RdBu",vmin=-1.7,vmax=1.7,shading="nearest")
        if np.min(upper)<0<np.max(upper):
            ax.contour(alphas,regulators,upper,levels=[0],colors="#262833",linewidths=.7)
        ax.set(yscale="log",xlabel="α = s / M²")
        ax.text(.05,.06,label,transform=ax.transAxes,weight="bold",
                bbox={"facecolor":"white","edgecolor":"none","alpha":.9})
    axes[0].set_ylabel("IR regulator μ² / M²")
    colorbar = fig.colorbar(im,ax=axes,label="Minimum delay upper estimate (1 / MP)")
    colorbar.solids.set_rasterized(False)
    save(fig,"shapiro_sign_map")


def species(data):
    root = data["optical_root_curve"]
    fig, axes = plt.subplots(1,2,figsize=(6.5,2.7),layout="constrained")
    a,b = axes
    a.loglog([r["alpha"] for r in root],[r["roots"][-1]["mass_gev"]/1e16 for r in root],
             color=BLUE,lw=1.7,label="Optical root")
    refs = data["mass_references_gev"]
    for key, name, width in (("Lambda_sp_411","Species scale W = 411",1),
                             ("M_U","Unification scale",1),
                             ("W50_root_at_1000_5","Pinned optical root",.7)):
        a.axhline(refs[key]/1e16,color=GREY,ls={"Lambda_sp_411":"--","M_U":"-.","W50_root_at_1000_5":":"}[key],lw=width,label=name)
    a.set(xlabel="Horizon α",ylabel="Mass (10^16 GeV)")
    a.legend(loc="upper right",fontsize=6.4)
    for row in data["eikonal_calibrations"]:
        if row["order"] == 256:
            weight = row["weight"]
            data_rows = row["phase_curve"]
            b.loglog([r["alpha"] for r in data_rows],[r["two_abs_delta"] for r in data_rows],
                     color=GREEN if weight==292 else ORANGE,ls="-" if weight==292 else "--",
                     lw=1.5,label=f"W = {weight}")
    b.axhline(1,color=GREY,lw=1,ls=":")
    b.set(xlabel="Collision α",ylabel="2 max |δ| at b = 5 / √s")
    b.legend(loc="lower right",fontsize=7)
    save(fig,"species_and_eikonal")


def disk(summary):
    disk_data = summary["disk"]["secants"]
    labels = {"hhhhh":"Five gravitons","hhh_gg":"Gravitons + photons",
              "hhh_psipsi":"Gravitons + fermions","hh_g_psipsi":"Central photon",
              "hh_g_psipsi_central_fermion":"Central fermion"}
    fig, axes = plt.subplots(1,2,figsize=(6.65,2.85),sharey=True,layout="constrained")
    for ax, group, names, panel in (
        (axes[0],"fixed",("T=2","T=2-0.15i"),"a   Fixed tension"),
        (axes[1],"contours",("real","source_contour"),"b   Integrated"),
    ):
        for j,name in enumerate(names):
            packet = disk_data[group][name]
            s = packet["s_grid"]
            x = np.sqrt(np.array(s[:-1])*np.array(s[1:]))
            for (sector, slopes), color in zip(packet["slopes"].items(),(BLUE,GREEN,ORANGE,"#ae5995",GREY)):
                ax.plot(x,slopes,marker="o" if j==0 else "s",ms=3,
                        color=color,ls="-" if j==0 else "--",lw=.9,
                        label=labels[sector] if j==0 else None)
        ax.axhline(2,color="black",lw=.75,ls=":")
        ax.text(.56,.93,panel,va="top",transform=ax.transAxes,weight="bold")
        ax.set(xscale="log",xlabel="Geometric midpoint of S interval")
    axes[0].set_ylabel("Adjacent log-amplitude secant")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside lower center",ncol=3,fontsize=6.5)
    save(fig,"disk_contours")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--arial")
    args = parser.parse_args()
    style(args.arial)
    DESTINATION.mkdir(exist_ok=True)
    summary = load("summary")
    cuts(summary)
    shapiro()
    species_data = load("species")
    if species_data:
        species(species_data[0])
    if summary["disk"].get("secants"):
        disk(summary)


if __name__ == "__main__":
    main()
