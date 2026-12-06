"""Plot measured fixed-case checks and audited phase points, with local Arial."""
from pathlib import Path
import json

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
FONT = Path("/System/Library/Fonts/Supplemental")
COLORS = ["#17668d", "#087e68", "#be581d", "#46515a"]


def read(path):
    return json.loads(path.read_text())


def canvas(width, height):
    fig = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    ax.grid(axis="y", alpha=.18)
    return fig, ax


def save(fig, name):
    target = ROOT / "figures" / name
    fig.savefig(target.with_suffix(".png"), dpi=300)
    fig.savefig(target.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})


def residuals():
    fig, ax = canvas(6.4, 2.85)
    spark_path = OUT/"kernel.json"
    design = read(ROOT/"design_gate.json")["kernel"]
    if spark_path.exists():
        cases = read(spark_path)["comparison"]["cases"]
        keys = [("Action", "action", "portable_action_phase_limit"),
                ("Signed Pfaffian phase", "phase", "portable_action_phase_limit"),
                ("Analytic force", "force", "portable_force_limit"),
                ("Determinant phase", "determinant_phase", "portable_action_phase_limit")]
        xlabel = "Fixed SU(5) configuration (Spark vs macOS)"
    else:
        cases = read(OUT/"mac_replay.json")["cases"]
        keys = [("Action", "action_abs", "matrix_action_phase_limit"),
                ("Signed Pfaffian phase", "phase_abs", "matrix_action_phase_limit"),
                ("Pfaffian-square/determinant", "pf_squared_det_relative", "det_relative_residual_limit"),
                ("Finite-difference force", "richardson_force_relative_max", "force_relative_residual_limit")]
        xlabel = "Fixed SU(5) configuration (macOS replay)"
    x = np.arange(1, len(cases)+1)
    ceiling = 2.
    for index, (label, measure, limit) in enumerate(keys):
        scaled = np.array([c[measure] / design[limit] for c in cases])
        ax.scatter(x + .09*(index-1.5), np.maximum(scaled, 1e-6), s=24,
                   color=COLORS[index], marker="osD^"[index], label=label)
        ceiling = max(ceiling, float(scaled.max())*1.8)
    ax.axhline(1, color=COLORS[-1], linewidth=.7, linestyle="--")
    ax.set(yscale="log", ylim=(6e-7, ceiling), xticks=x, xlabel=xlabel,
           ylabel="Residual / frozen tolerance")
    ax.yaxis.set_major_locator(FixedLocator([1e-6, 1e-4, 1e-2, 1]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.20), ncols=2, frameon=False)
    save(fig, "kernel_residuals")


def phase():
    fig, ax = canvas(6.4, 2.85)
    analysis = read(OUT/"analysis.json")
    scale = analysis["scaling"]
    for row in scale["anchors"]:
        n = row["N"]
        point, se = row["point"]
        ax.errorbar(n, point, yerr=se, fmt="o", color=COLORS[int(n == 5)], capsize=4)
    for j, (name, fit) in enumerate(scale.get("models", {}).items()):
        domain = np.linspace(3, 8, 100)
        curve = np.exp(fit["intercept_at_N2"] + fit["slope_N_squared"]*(domain*domain-4))
        ax.plot(domain, curve, label=name, color=COLORS[j], linestyle=["-", "--", ":"][j])
    if scale.get("models"):
        ax.legend(frameon=False)
    else:
        ax.text(5, .24, "SU(5) production\nunavailable", ha="center", color=COLORS[-1])
    extended = bool(scale.get("models"))
    ax.set(xlabel="Matrix size N", ylabel="Mean sign or phase modulus", ylim=(0, 1),
           xticks=[3, 4, 5, 6, 8] if extended else [3, 4, 5], xlim=(2.65, 8.35 if extended else 5.45))
    save(fig, "phase_readiness")


def main():
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(FONT/name)
    mpl.rcParams.update({
        "font.family": "Arial", "font.sans-serif": ["Arial"], "font.size": 9,
        "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
        "axes.formatter.use_mathtext": False, "axes.unicode_minus": False,
    })
    residuals()
    phase()


if __name__ == "__main__":
    main()
