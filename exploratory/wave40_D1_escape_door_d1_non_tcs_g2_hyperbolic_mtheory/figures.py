"""Publication figures for the analytic diagnostic slices."""

import json
import os
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.text import Text
import numpy as np


BLUE, GREEN, ORANGE, PURPLE, BLACK = "#0072B2", "#009E73", "#E69F00", "#CC79A7", "#222222"


def style():
    system = Path("/System/Library/Fonts/Supplemental")/"Arial.ttf"
    if "W40_ARIAL_PATH" in os.environ or system.is_file():
        font_manager.fontManager.addfont(os.environ.get("W40_ARIAL_PATH",str(system)))
    font = font_manager.findfont("Arial",fallback_to_default=False)
    assert "Arial" in font_manager.FontProperties(fname=font).get_name()
    plt.rcParams.update({
        "font.family":"Arial",
        "font.size":9,
        "xtick.labelsize":8,
        "ytick.labelsize":8,
        "legend.fontsize":8,
        "axes.labelcolor":BLACK,
        "text.color":BLACK,
        "pdf.fonttype":42,
        "axes.spines.top":False,
        "axes.spines.right":False,
    })


def axes_format(ax):
    ax.grid(which="major",color="#dddddd",linewidth=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(which="both",direction="out",length=3)


def ticks(ax, direction, values, labels):
    axis = ax.xaxis if direction=="x" else ax.yaxis
    axis.set_ticks(values, labels)
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def save(fig, out):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels = [(obj.get_text(),obj.get_window_extent(renderer))
              for obj in fig.findobj(match=Text) if obj.get_visible() and obj.get_text().strip()]
    canvas = fig.bbox
    visible = [(label,b) for label,b in labels if b.width and b.height]
    for i,(label,box) in enumerate(visible):
        assert canvas.x0<=box.x0 and box.x1<=canvas.x1 and canvas.y0<=box.y0 and box.y1<=canvas.y1, label
        for other,second in visible[i+1:]:
            assert not box.overlaps(second),(label,other)
    fig.savefig(out.with_suffix(".png"),dpi=300,metadata={"Software":"Wave 40 D1"})
    fig.savefig(out.with_suffix(".pdf"),metadata={"Creator":"Wave 40 D1","CreationDate":None,"ModDate":None})
    plt.close(fig)


def g2_figure(g,out):
    fig,(left,right)=plt.subplots(1,2,figsize=(7.15,3.45),layout="constrained")
    mass=np.geomspace(45,6300,350)
    baseline=g["rows"][0]
    scale=mass/baseline["m32_TeV"]
    boundary=baseline["independent_f_max_GeV_at_dark_cap"]*scale**1.5
    left.fill_between(mass,2e14,boundary,color=BLUE,alpha=0.13,label="Passes BBN at dark cap")
    left.plot(mass,boundary,color=BLUE,lw=1.6)
    left.axhline(2.435e18,color=BLACK,ls=":",lw=1.2,label="Reduced Planck scale")
    left.axvline(baseline["m32_TeV"],color=GREEN,ls="-.",lw=1.25,label="W38 benchmark")
    left.set(xscale="log",yscale="log",xlim=(45,6300),ylim=(2e14,1.6e19),
             xlabel="Gravitino mass (TeV)",ylabel="Effective decay scale (GeV)")
    left.legend(loc="upper left",framealpha=0.95,edgecolor="none")

    threshold=np.mean(baseline["CP_sample_A_crossing_interval_if_only_condensates_rescaled"])*scale
    right.plot(mass,threshold,color=ORANGE,lw=1.6,label="CP-branch threshold")
    right.axhline(1,color=BLACK,ls=":",lw=1.2,label="Unit prefactor")
    right.axvline(baseline["m32_TeV"],color=GREEN,ls="-.",lw=1.25)
    right.set(xscale="log",yscale="log",xlim=(45,6300),ylim=(0.3,200),
              xlabel="Gravitino mass (TeV)",ylabel="Real unit-charge M2 prefactor")
    right.legend(loc="upper left",framealpha=0.95,edgecolor="none")
    for axis in (left,right):
        ticks(axis,"x",[50,100,500,1000,5000],["50","100","500","1000","5000"])
        axes_format(axis)
    ticks(left,"y",[1e15,1e16,1e17,1e18,1e19],["1e15","1e16","1e17","1e18","1e19"])
    ticks(right,"y",[1,10,100],["1","10","100"])
    save(fig,out)


def hyper_figure(h,out):
    fig,ax=plt.subplots(figsize=(6.45,4.03),layout="constrained")
    x=np.geomspace(0.62,20,450)
    y=x/h["r0"]
    def ceiling(scale,threshold,power):
        return (scale/threshold)**2/y**power
    lee = ceiling(h["kk0_GeV"],h["KK_meV"]*1e-12,49.5)
    ew = ceiling(h["species0_GeV"],h["EW_GeV"],38.5)
    gut = ceiling(h["species0_GeV"],h["GUT_GeV"],38.5)
    ax.axvspan(0.62,1,color="#eeeeee",zorder=0)
    ax.axvline(h["r_min_local_R4_with_extrapolation"],color=PURPLE,lw=1.4,ls=":",
               label="Local curvature ratio = 1%")
    ax.axvline(h["short_circle_diagnostic_r_min"],color=ORANGE,lw=1.4,ls="-.",
               label="Short-circle test radius")
    ax.axhline(1,color=BLACK,lw=0.9,ls=(0,(2,3)),label="Unit warped volume")
    ax.plot(x,lee,color=BLACK,ls="--",lw=1.3,label="Lee bound (unit Yukawa)")
    ax.plot(x,ew,color=GREEN,ls="-",lw=1.6,label="EW species cutoff")
    ax.plot(x,gut,color=BLUE,ls="-",lw=1.6,label="GUT species cutoff")
    cap0 = h["at_r5"]["vw_min_regular_product_cap"]
    cap = np.where(x>=h["short_circle_diagnostic_r_min"],
                   cap0*(x/h["short_circle_diagnostic_r_min"])**(-22.5),np.nan)
    ax.plot(x,cap,color=PURPLE,ls="--",lw=1.45,label="Regular product-cap floor")
    ax.fill_between(x,1e-51,np.minimum(gut,lee),where=x>=h["short_circle_diagnostic_r_min"],
                    color=BLUE,alpha=0.13)
    ax.set(xscale="log",yscale="log",xlim=(0.62,20),ylim=(1e-50,1e48),
           xlabel="Short-circle radius in 11D units",ylabel="Dimensionless warped volume")
    ticks(ax,"x",[0.7,1,2,3,5,8,12,20],["0.7","1","2","3","5","8","12","20"])
    ticks(ax,"y",[1e-45,1e-30,1e-15,1,1e15,1e30,1e45],
          ["1e−45","1e−30","1e−15","1","1e15","1e30","1e45"])
    ax.legend(loc="upper right",ncols=2,framealpha=0.96,edgecolor="none")
    axes_format(ax)
    save(fig,out)


if __name__=="__main__":
    r=json.loads(Path(sys.argv[1]).read_text())
    out=Path(sys.argv[2])
    style()
    g2_figure(r["g2"],out/"g2_decay_and_instanton")
    hyper_figure(r["hyperbolic"],out/"hyperbolic_parameter_plane")
