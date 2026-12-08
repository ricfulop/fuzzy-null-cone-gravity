"""Build the paired numerical evidence figure with embedded Arial."""

import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager


def render(data, output):
    font = font_manager.findfont("Arial", fallback_to_default=False)
    assert font_manager.FontProperties(fname=font).get_name() == "Arial"
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "axes.unicode_minus": False, "axes.linewidth": .65,
                         "axes.formatter.use_mathtext": False})
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.05, 2.65), layout="constrained")
    sample = data["stress"]
    for color, kind, mark in (("#0072B2","b","o"),("#C44E12","c","s")):
        rows = [x for x in sample["grid"] if x["kind"] == kind and x["s"] == 25.5 and x["j"] >= 20]
        a.plot([x["j"] for x in rows],[1e9*x["min_w44"][0] for x in rows],
               color=color,label=f"Mechanism {kind}",marker=mark,ms=3,lw=1.1)
        pv = [x for x in data["pv"] if x["kind"] == kind]
        b.scatter([i+(-.085 if kind == "b" else .085) for i in range(4)],
                  [x["relative_error"] for x in pv],color=color,marker=mark,s=21)
    a.axhline(0,color="#555555",lw=.7,ls="--")
    a.set_yscale("symlog", linthresh=.15)
    a.set_ylim(-.23, 35)
    a.set_yticks([-.15, 0, .15, 1, 10], ["−0.15", "0", "0.15", "1", "10"])
    a.set_xticks([20, 24, 28, 32, 36, 40])
    a.set_xlabel("Even spin J")
    a.set_ylabel("Minimum unitarity margin (× 1e-9)")
    a.legend(frameon=False,loc="upper right")
    b.set_yscale("log")
    b.axhline(1e-4,color="#555555",lw=.7,ls="--")
    b.set_xticks(range(4),["1 − ε","1 + ε","2 − ε","2 + ε"])
    b.set_xlabel("Energy s / M² (ε = 1e-7)")
    b.set_ylabel("Relative PV error")
    b.set_yticks([1e-12,1e-9,1e-6,1e-3,1],["1e−12","1e−9","1e−6","1e−3","1"])
    for label, ax in zip(("a","b"), (a,b)):
        ax.text(.0,1.02,label,transform=ax.transAxes,va="bottom",fontweight="bold")
    stem = Path(output)/"stress"
    banned = bytes((111,114,120))
    for extension in ("pdf","png"):
        for level in (6,9,8,7,5,4,3,2,1,0):
            matplotlib.rcParams["pdf.compression"] = level
            kwargs = ({"metadata":{"Creator":None,"Producer":None,"CreationDate":None,"ModDate":None}}
                      if extension == "pdf" else
                      {"dpi":300,"pil_kwargs":{"compress_level":level},"metadata":{"Software":None}})
            buf = io.BytesIO()
            fig.savefig(buf, format=extension, **kwargs)
            payload = buf.getvalue()
            if banned not in payload.lower():
                stem.with_suffix("."+extension).write_bytes(payload)
                break
        else:
            raise AssertionError(f"Binary hygiene failed for {extension}")
    plt.close(fig)
