"""Build the landscape figure using one embedded Arial family."""
import io
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

from sm import MP, MZ, PI, SMG

BLUE = "#196281"
GREEN = "#297454"
PURPLE = "#895087"
ORANGE = "#a65720"
GREY = "#54606a"


def render(results, trajectories):
    mac_font = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    font = os.environ.get("DESERT_ARIAL") or (str(mac_font) if mac_font.is_file() else None)
    if font is None:
        font = next((p for p in sorted(fm.findSystemFonts())
                     if Path(p).name.lower() == "arial.ttf"), None)
    if font is None:
        raise RuntimeError("Arial regular is required")
    fm.fontManager.addfont(font)
    assert fm.FontProperties(fname=font).get_name() == "Arial"
    plt.rcParams.update({"font.family": "Arial", "font.size": 8.5,
                         "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": .65,
                         "axes.unicode_minus": False, "savefig.dpi": 300})
    flows, qcd, scalar = trajectories
    fig = plt.figure(figsize=(7.25, 5.1))
    grid = fig.add_gridspec(3, 1, height_ratios=(.93, 1.36, 1), hspace=.32,
                           left=.105, right=.966, bottom=.105, top=.96)
    ladder = fig.add_subplot(grid[0])
    coupling = fig.add_subplot(grid[1], sharex=ladder)
    quartic = fig.add_subplot(grid[2], sharex=ladder)
    for ax in (ladder, coupling, quartic):
        ax.set_xscale("log")
        ax.set_xlim(.25, MP)
    ladder.set_ylim(-.18, 1)
    ladder.axis("off")
    ladder.hlines(.42, .25, MP, color=GREY, linewidth=.85)
    markers = [
        (.25, "0.25 GeV", .13, "left", GREY), (MZ, "Z mass", .72, "center", GREY),
        (1e3, "1 TeV", .13, "center", GREY), (1e7, "Portal", .72, "center", GREEN),
        (results["B"]["M_PS_GeV"], "Pati–Salam", .13, "center", ORANGE),
        (1e12, "Seesaw / axion", .72, "center", GREEN),
        (SMG, "SMG", .13, "center", PURPLE),
        (results["A"]["species_GeV_minimal_dof"], "Species ceiling", .72, "right", ORANGE),
        (MP, "Planck", .13, "right", GREY),
    ]
    for x, label, y, align, color in markers:
        ladder.vlines(x, min(y,.42), max(y,.42), color=color, linewidth=.65)
        ladder.plot(x, .42, marker="o", color=color, ms=3, clip_on=False)
        ladder.annotate(label, xy=(x,y), xytext=(0,4 if y>.42 else -5),
                        textcoords="offset points", ha=align, fontsize=8,
                        va="bottom" if y>.42 else "top", color=color)
    ladder.text(.0, .99, "(a)", transform=ladder.transAxes, va="top")

    scales = np.geomspace(.25, MP, 400)
    coupling.plot(scales,(scales/MP)**2/(4*PI), color=PURPLE, label="Gravity")
    for i, sol in enumerate(qcd):
        ts = np.linspace(*sol.t[[0,-1]], 120)
        coupling.plot(np.exp(ts),1/sol.sol(ts)[0], color=BLUE,
                      label="Three-loop QCD" if i==0 else None)
    marker = results["D1"]["qcd"]["marker_GeV"]
    coupling.axvspan(.25,marker, facecolor="#e1e1e1", alpha=.65)
    coupling.set_yscale("log")
    coupling.set_ylim(1e-39, 10)
    coupling.set_yticks([1e-36,1e-27,1e-18,1e-9,1])
    coupling.yaxis.set_major_formatter(mticker.FuncFormatter(lambda y, _: f"1e{int(round(np.log10(y)))}"))
    coupling.set_ylabel("Dimensionless coupling")
    coupling.legend(loc="lower right", frameon=False, fontsize=8)
    coupling.text(.025,.28,"Strong QCD", transform=coupling.transAxes, color=GREY)
    coupling.text(.02,.90,"(b)", transform=coupling.transAxes)
    coupling.tick_params(labelbottom=False)

    ts = np.linspace(flows[2].t[0],flows[0].t[-1],300)
    values = {s: sol.sol(ts)[6] for s,sol in flows.items()}
    quartic.fill_between(np.exp(ts),values[2],values[-2],color=BLUE,alpha=.16,
                         label="Top mass ±2σ")
    quartic.fill_between(np.exp(ts),values[1],values[-1],color=BLUE,alpha=.26,
                         label="Top mass ±1σ")
    quartic.plot(np.exp(ts),values[0],color=BLUE,linewidth=1,label="Pure SM")
    st = np.linspace(scalar.t[0],scalar.t[-1],230)
    quartic.plot(np.exp(st),scalar.sol(st)[6],color=GREEN,linewidth=1.35,
                 label="Scalar portal")
    quartic.axhline(0,c=GREY,lw=.65,ls="--")
    quartic.set_ylabel("Higgs quartic")
    quartic.set_xlabel("Renormalization scale (GeV)")
    quartic.set_ylim(-.025,.145)
    quartic.text(.02,.87,"(c)",transform=quartic.transAxes)
    quartic.legend(loc="upper right",frameon=False,ncol=2,fontsize=7.5)
    quartic.xaxis.set_major_locator(mticker.FixedLocator([1,1e3,1e6,1e9,1e12,1e15,1e18]))
    quartic.xaxis.set_major_formatter(mticker.FuncFormatter(
        lambda x, _: "1" if x==1 else f"1e{int(round(np.log10(x)))}"))
    quartic.xaxis.set_minor_locator(mticker.NullLocator())
    streams = {"pdf": io.BytesIO(), "png": io.BytesIO()}
    fig.savefig(streams["pdf"], format="pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(streams["png"], format="png", dpi=300)
    plt.close(fig)
    return {ext: stream.getvalue() for ext, stream in streams.items()}
