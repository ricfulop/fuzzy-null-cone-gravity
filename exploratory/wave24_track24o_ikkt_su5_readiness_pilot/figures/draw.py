"""Render the fixed-configuration residuals and measured phase or admission evidence."""
from pathlib import Path
import json

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, FixedLocator, NullFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
FONT = Path("/System/Library/Fonts/Supplemental")
BLUE, GREEN, ORANGE, GRAY = "#17668d", "#087e68", "#be581d", "#46515a"


def get(name):
    return json.loads((OUT / name).read_text())


def figure(width, height):
    fig = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(fig)
    return fig


def save(fig, name):
    target = ROOT / "figures" / name
    fig.savefig(target.with_suffix(".png"), dpi=300)
    fig.savefig(target.with_suffix(".pdf"), metadata={"CreationDate":None, "ModDate":None})


def kernel():
    fig = figure(6.4, 3.05)
    ax = fig.subplots()
    design = json.loads((ROOT / "design_gate.json").read_text())["kernel"]
    cases = get("kernel.json")["cases"]
    keys = [
        ("Action", "action_abs", "matrix_action_phase_limit", BLUE, "o"),
        ("Phase", "phase_abs", "matrix_action_phase_limit", GREEN, "s"),
        ("Pfaffian square", "pf_squared_det_relative", "det_relative_residual_limit", ORANGE, "D"),
        ("Finite-difference force", "richardson_force_relative_max", "force_relative_residual_limit", GRAY, "^"),
    ]
    for index, (label, measure, limit, color, marker) in enumerate(keys):
        x = np.arange(1, len(cases)+1) + .10*(index-1.5)
        # Exact zeros appear at the display floor, which is labelled.
        y = np.array([c[measure]/design[limit] for c in cases])
        ax.scatter(x, np.maximum(y, 1e-5), s=24, color=color, marker=marker, label=label)
    ax.axhline(1, color=GRAY, linewidth=.7, linestyle="--")
    ax.set(yscale="log", ylim=(7e-6, 2.0), xticks=np.arange(1, len(cases)+1),
           xlabel="Fixed SU(5) configuration", ylabel="Residual / frozen tolerance")
    ax.yaxis.set_major_locator(FixedLocator([1e-5, 1e-4, 1e-3, 1e-2, .1, 1]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="y", alpha=.18)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.17), ncols=2, frameon=False)
    save(fig, "kernel_residuals")


def phase():
    fig = figure(6.4, 3.0)
    ax, timing = fig.subplots(1, 2)
    a = get("analysis.json")
    anchors = a["scaling"]["anchors"]
    for point in anchors:
        n = point["N"]
        m, se = point["point"]
        ax.errorbar(n, m, yerr=se, fmt="o", color=BLUE if n < 5 else GREEN, capsize=3, markersize=3)
    for j, (name, fit) in enumerate(a["scaling"].get("models", {}).items()):
        domain = np.linspace(3, 8, 100)
        fit_curve = np.exp(fit["intercept_at_N2"] + fit["slope_N_squared"]*(domain*domain-4))
        ax.plot(domain, fit_curve, label=name, color=[BLUE, GREEN, ORANGE][j], linestyle=["-", "--", ":"][j])
    if len(anchors) > 2:
        ax.legend(frameon=False)
    else:
        ax.text(5,.22,"SU(5) production\nunavailable", ha="center", color=GRAY, fontsize=8)
    ax.set(xlabel="Matrix size N", ylabel="Sign mean or phase modulus", ylim=(0,1),
           xticks=[3,4,5,6,8] if len(anchors)>2 else [3,4,5], xlim=(2.65,8.35 if len(anchors)>2 else 5.45))
    ax.grid(axis="y", alpha=.18)
    records = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    production = [(name, row) for name,row in a["starts"].items() if row["n_post"]]
    if production:
        for j, (name, row) in enumerate(production):
            timing.bar(j, row["c5_cpu_per_sweep"], color=[GREEN,ORANGE][j], width=.55)
        timing.set(xticks=list(range(len(production))), xticklabels=[n for n,_ in production],
                   ylabel="CPU seconds per production sweep", ylim=(0,None))
    else:
        pos = 0
        for row in records:
            if row["stage"] != "chain" or not row.get("load_samples"):
                continue
            samples = row["load_samples"]
            t = (pos+np.arange(len(samples)))*20/60
            timing.plot(t, samples, marker=".", markersize=2, color=ORANGE if row["start"]=="spread" else BLUE,
                        label=row["start"], linewidth=1)
            pos += len(samples) - 1
        timing.axhline(16,color=GRAY,linestyle="--",linewidth=.8,label="Admission limit")
        timing.set(xlabel="Scheduled guard time (minutes)", ylabel="Mac 1-minute load average")
        timing.legend(frameon=False, fontsize=7)
    timing.grid(axis="y", alpha=.18)
    save(fig, "phase_readiness")


def main():
    for font in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(FONT / font)
    mpl.rcParams.update({
        "font.family":"Arial", "font.sans-serif":["Arial"], "font.size":9,
        "pdf.fonttype":42, "axes.spines.top":False, "axes.spines.right":False,
        "axes.formatter.use_mathtext":False, "axes.unicode_minus":False,
        "figure.facecolor":"white", "savefig.facecolor":"white",
    })
    kernel()
    phase()


if __name__ == "__main__":
    main()
