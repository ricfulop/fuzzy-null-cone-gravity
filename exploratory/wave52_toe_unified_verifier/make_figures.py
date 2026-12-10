"""Render five Arial figures from the pinned numerical records."""
import argparse
import math
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
from PIL import Image

from toe_unified_verify import HERE, MP, REPO, RESULTS, json_file
from verdict import parse, read_sources, require

FIGURES = HERE / "figures"
BLUE = "#245785"
ORANGE = "#bd581b"
GREEN = "#347768"
GREY = "#676e75"


def log_tick(value, _pos):
    exponent = round(math.log10(value))
    return f"1e{exponent}"


def theme():
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 9, "axes.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.axisbelow": True, "axes.grid": True, "grid.alpha": 0.14,
        "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 300,
        "axes.formatter.use_mathtext": False,
    })


def data_for(card,sources):
    evidence = sources["desert"]
    h = card["pillars"]["2_Horizon_Page"]
    sc = card["pillars"]["3_Scattering"]
    eik = card["pillars"]["4_Eikonal_3PM"]
    roots = eik["W292_finite_horizon_roots"]
    rge = evidence["rge"]
    rk = evidence["cosmology"]["reheating"]
    wall = evidence["cosmology"]["wall"]
    stress = rk["tfrag_2to2_sensitivity"]
    return {
        "01_scale_and_species": {
            "energy_anchors_GeV":[[label,val] for label,val in (
                ("Gluon IR",.25), ("Singlet",rge["M_S"]), ("PQ scale",rge["fa_GeV"]),
                ("Unification", rge["M_U"]), ("Scattering endpoint",20*MP))],
            "W292_roots": roots,
            "W48_W411_over_MP": card["calibration"]["W48_W411_GeV"]/MP,
            "Cinf_W411_over_MP": card["calibration"]["Cinf_W411_GeV"]/MP,
        },
        "02_cavity_and_page": {
            "compact_rows": h["rotation"],
            "step7_signed_intervals": h["step7_signed_intervals"],
            "rotated_signal_counts":[len(row["rotated"]) for row in sources["horizon_audit_page"]],
            "page_W":[row["W"] for row in sources["horizon_audit_page"]],
            "page_k":[row["level_k"] for row in sources["horizon_audit_page"]],
        },
        "03_regge_and_klt": {
            "rows": [max(r["local_slopes"]) for r in sources["horizon"]["h2"]["regge"]["rows"]],
            "omitted_maxima": sc["omitted_sector_max_slopes"],
            "KLT_exact_psd_blocks":sc["exact_PSD_blocks"],
            "KLT_determinant":sc["KLT_det"],
        },
        "04_desert_grid": {
            "offset_order":["top_mass","strong_coupling","Higgs_mass"],
            "mass_split":[{"offsets":r["offsets"],"M_U":r["M_U"],"Higgs":r["min_lambda_H"]}
                          for r in sources["desert_boxes"]["3"]],
            "control":[{"offsets":r["offsets"],"M_U":r["M_U"]} for r in rge["controls"]["degenerate_rQD1_cube"]],
            "proton_floor_GeV":1.11e16,
        },
        "05_reheating_and_walls": {
            "fragmentation_ratios":[r["T_over_MPhi1"] for r in stress["rows"]],
            "control_ratio":stress["no_2to2_control"]["T_over_MPhi1"],
            "epoch_temperatures_GeV":{
                "Coherent formation":wall["histories"]["coherent"]["T_form_GeV"],
                "Fragmented formation":wall["histories"]["fragmented"]["T_form_GeV"],
                "Annihilation":wall["T_ann"],
                "Domination threshold":wall["T_dom"],
            },
        },
    }


def panel(ax, letter):
    ax.text(-.10,1.04,letter,transform=ax.transAxes,weight="bold",ha="left",va="bottom")


def draw(name, d):
    fig, (a,b) = plt.subplots(1,2,figsize=(7.5,3.2),layout="constrained")
    panel(a,"a")
    panel(b,"b")
    if name.startswith("01"):
        names, vals = zip(*d["energy_anchors_GeV"],strict=True)
        a.scatter(vals,range(len(names)),color=BLUE,s=22)
        a.set_yticks(range(len(names)),names)
        a.set(xscale="log",xlabel="Energy (GeV)",xlim=(.02,1e21))
        a.xaxis.set_major_formatter(FuncFormatter(log_tick))
        x = [r["alpha"] for r in d["W292_roots"]]
        y = [r["mass_over_MP"] for r in d["W292_roots"]]
        b.loglog(x,y,color=BLUE,marker="o",ms=3,label="SM48 horizon root")
        for key,color,style,label in (
            ("W48_W411_over_MP",GREEN,"--","W411 W48 calibration"),
            ("Cinf_W411_over_MP",ORANGE,":","W411 smooth calibration"),
        ):
            b.axhline(d[key],color=color,ls=style,label=label)
        b.xaxis.set_major_formatter(FuncFormatter(log_tick))
        b.yaxis.set_major_formatter(FuncFormatter(log_tick))
        b.set(xlabel="Horizon α",ylabel="Mass scale (reduced Planck units)")
        b.legend(loc="upper right",fontsize=7)
    elif name.startswith("02"):
        rows = d["compact_rows"]
        for key,color,label in (("comm_defect",BLUE,"Commutator"),
                                ("adapted_intertwiner_defect",GREEN,"Adapted intertwiner"),
                                ("leakage",ORANGE,"Boost leakage")):
            a.loglog([r["A"] for r in rows],[r[key] for r in rows],"-o",ms=3,color=color,label=label)
        a.xaxis.set_major_formatter(FuncFormatter(log_tick))
        a.yaxis.set_major_formatter(FuncFormatter(log_tick))
        a.set(xlabel="Horizon area (Planck areas)",ylabel="Operator defect norm")
        a.legend(loc="lower left",fontsize=7)
        for i,((left,right),w,k) in enumerate(zip(d["step7_signed_intervals"],d["page_W"],d["page_k"],strict=True)):
            b.hlines(i,left,right,color=BLUE if w==292 else GREEN,linewidth=3)
            b.scatter([left,right],[i,i],s=10,color=BLUE if w==292 else GREEN)
        b.set_yticks(range(4),[f"W={w}, k={k:,}" for w,k in zip(d["page_W"],d["page_k"],strict=True)])
        b.set(xlabel="Step-7 entropy difference (nats)")
        b.axvline(0,color=GREY,lw=1)
    elif name.startswith("03"):
        a.scatter(range(1,len(d["rows"])+1),d["rows"],color=BLUE,s=15)
        a.axhline(2,color=GREY,lw=1,ls="--")
        a.set(xlabel="Registered double-Regge row",ylabel="Largest local slope",ylim=(1.15,2.04))
        a.xaxis.set_major_locator(MaxNLocator(integer=True))
        values = d["omitted_maxima"]
        labels = ["Central photon","Central fermion"]
        b.barh(labels,[values["central_photon"],values["central_fermion"]],color=[GREEN,ORANGE],height=.4)
        b.axvline(2,color=GREY,lw=1,ls="--")
        b.set(xlabel="Largest local Regge slope",xlim=(0,2.15),ylim=(-.55,1.72))
        b.text(.03,.92,f"KLT: {d['KLT_exact_psd_blocks']} exact PSD blocks\nNormalized determinant {d['KLT_determinant']}",
               transform=b.transAxes,ha="left",va="top",fontsize=8)
    elif name.startswith("04"):
        for key,color,mark,label in (("mass_split",BLUE,"o","Mass-split model"),("control",ORANGE,"x","Degenerate control")):
            rows=d[key]
            a.scatter([r["offsets"][d["offset_order"].index("strong_coupling")] for r in rows],[r["M_U"]/1e16 for r in rows],
                      alpha=.65,color=color,marker=mark,s=14,label=label)
        a.axhline(d["proton_floor_GeV"]/1e16,color=GREY,lw=1,ls="--",label="Proton-decay floor")
        a.set(xlabel="Strong-coupling input offset (σ)",ylabel="Unification scale (1e16 GeV)",ylim=(.44,2.70))
        a.legend(loc="upper left",fontsize=7)
        rows=d["mass_split"]
        b.scatter([r["offsets"][0] for r in rows],[r["Higgs"] for r in rows],alpha=.55,color=GREEN,s=12)
        b.axhline(0,color=GREY,lw=1,ls="--")
        b.set(xlabel="Top-mass input offset (σ)",ylabel="Minimum Higgs quartic",ylim=(-.001,.026))
    else:
        a.scatter(range(1,25),d["fragmentation_ratios"],color=BLUE,s=17,label="Rate variants")
        a.axhline(d["control_ratio"],color=ORANGE,ls="--",label="No scattering")
        a.set(xlabel="Scattering-rate variant",ylabel="Fragmentation temperature / Φ1 mass",ylim=(3.056,3.092))
        a.legend(loc="upper left",fontsize=7)
        epochs=d["epoch_temperatures_GeV"]
        names=list(epochs)[::-1]
        b.scatter([epochs[k] for k in names],range(len(names)),color=GREEN,s=24)
        b.set_yticks(range(len(names)),names)
        b.set(xlabel="Temperature (GeV)",xscale="log",xlim=(7e4,4e10))
        b.xaxis.set_major_formatter(FuncFormatter(log_tick))
    return fig


def verify_outputs(figures):
    for name in figures:
        png, pdf = (FIGURES / (name+ext) for ext in (".png",".pdf"))
        with Image.open(png) as img:
            require(img.size == (2250,960) and all(abs(d-300)<.02 for d in img.info["dpi"]),
                    "PNG size or DPI")
        command = ["pdffonts",str(pdf)]
        output = subprocess.check_output(command,text=True).splitlines()[2:]
        require(output and all(re.match(r"^\S*\+Arial(?:MT|[-A-Za-z]*)\s",line) for line in output),
                "PDF font other than Arial")


def main(checking=False):
    card=parse((RESULTS/"toe_parameter_card.json").read_bytes())
    values=data_for(card,read_sources(REPO))
    json_file(RESULTS/"figure_data.json",values,checking)
    if not checking:
        theme()
        FIGURES.mkdir(exist_ok=True)
        for name,d in values.items():
            fig=draw(name,d)
            fig.savefig(FIGURES/(name+".png"),dpi=300)
            fig.savefig(FIGURES/(name+".pdf"),metadata={"CreationDate":None,"ModDate":None})
            plt.close(fig)
    verify_outputs(values)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    main(parser.parse_args().check)
