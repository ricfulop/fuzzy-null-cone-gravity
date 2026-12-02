"""Regenerate the local comparison figures as PNG, PDF, and SVG."""

from pathlib import Path
import json

import matplotlib as mpl
import matplotlib.font_manager as fonts
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import numpy as np

import figure_style as style

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXPORTS = ("png", "pdf", "svg")
COLORS = ("#236B91", "#A54825", "#36414D")


def load(name):
    return json.loads((ROOT/name).read_text())


def arial():
    folder = Path("/System/Library/Fonts/Supplemental")
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        path = folder/name
        if path.is_file():
            fonts.fontManager.addfont(str(path))
    fonts.findfont(fonts.FontProperties(family=["Arial"]), fallback_to_default=False)
    style.SANS = ["Arial"]
    style.use_style()
    mpl.rcParams.update({
        "font.family": "Arial", "font.sans-serif": ["Arial"],
        "savefig.dpi": 300, "axes.formatter.use_mathtext": False,
        "text.parse_math": False, "svg.fonttype": "none", "svg.hashsalt": "wave13-track3",
    })


def label_log_ticks(axis, x=None, y=None):
    for obj, ticks in ((axis.xaxis, x), (axis.yaxis, y)):
        if ticks:
            obj.set_major_locator(FixedLocator(ticks))
            obj.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            obj.set_minor_formatter(NullFormatter())


def save_figure(fig, name):
    style.save(fig, str(HERE/name), formats=EXPORTS)
    svg = HERE/f"{name}.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")


def phase_and_drift():
    saddle = load("saddle_results.json")["wave11_replay"]
    preflight = load("preflight_results.json")["points"]
    fig, axes = style.figure_grid(1, 2, width=6.75, ratio=0.40)
    ax_phase, ax_tail = axes
    for label, name, color, marker in (
        ("N = 4, coupled", "N4_S2_4_X0_nonzero_6D_flux", COLORS[0], "o"),
        ("N = 6, coupled", "N6_X0_coupled_H_chiral_6D", COLORS[1], "^"),
        ("N = 6, factorized", "N6_factorized_X0_ext_only", COLORS[2], "s"),
    ):
        rows = saddle[name]["E"]["scan"]
        factorized = "factorized" in label
        ordinates = [
            p["phase_relative_to_lambda_zero"] if not factorized else (
                np.nan if p["lambda"] == 0 else np.arctan2(p["phase_absolute"]["im"], p["phase_absolute"]["re"])
            ) for p in rows
        ]
        abscissae = [p["lambda"] for p in rows]
        ax_phase.plot(abscissae, ordinates, color=color, marker=marker, label=label, lw=1)
    ax_phase.set(xlabel="Exterior amplitude (dimensionless)", ylabel="Pfaffian phase (radians)")
    ax_phase.legend(loc="upper right", handletextpad=0.5)
    choices = [
        (("E", 2), "Euclidean, N = 2", COLORS[0], "o"),
        (("E", 4), "Euclidean, N = 4", COLORS[1], "^"),
        (("L", 2), "Damped Lorentzian, N = 2", COLORS[2], "s"),
    ]
    for (sig, n), label, color, marker in choices:
        row = next(p for p in preflight if (p["signature"], p["n"]) == (sig, n))
        tail = row["fine"]["drift_tail"]
        edges = np.array(tail["histogram_edges"])
        density = np.array(tail["histogram_mass"])/np.diff(edges)
        values = np.sqrt(edges[1:]*edges[:-1])
        density[density == 0] = np.nan
        ax_tail.plot(values, density, color=color, marker=marker, lw=0.85,
                     ms=2, label=label)
    ax_tail.set(xscale="log", yscale="log", xlabel="RMS drift (model units)",
                ylabel="Density (per drift unit)")
    label_log_ticks(ax_tail, x=[1, 2, 5, 10, 20, 50, 100], y=[1, 0.01, 0.0001, 0.000001])
    ax_tail.legend(loc="lower left", handletextpad=0.5)
    style.panel_labels(axes)
    save_figure(fig, "phase_and_drift")


def overlap_and_trace():
    rows = [r for r in load("ensemble_results.json")["points"] if r["config"]["mode"] == "hessian"]
    fig, axes = style.figure_grid(1, 2, width=6.75, ratio=0.40)
    ax_phase, ax_trace = axes
    for d, color, marker, offset in zip((4, 6, 10), COLORS, ("o", "s", "^"), (-0.13, 0.0, 0.13)):
        d_rows = sorted((r for r in rows if r["config"]["dimension"] == d),
                        key=lambda r: r["config"]["n"])
        positions = [r["config"]["n"]+offset for r in d_rows]
        ax_phase.plot(positions, [r["overlap"]["abs_mean"] for r in d_rows], color=color, lw=1)
        ax_phase.plot([], [], color=color, marker=marker, lw=1, label=f"D = {d}")
        for x, item in zip(positions, d_rows):
            resolved = item["phase_full_denominator_resolved"]
            ax_phase.errorbar(x, item["overlap"]["abs_mean"],
                              yerr=item["overlap"]["mean"]["se_re"],
                              ls="none", marker=marker, color=color, mew=0.9,
                              mfc=color if resolved else "white", capsize=2)
            if not resolved:
                continue
            for channel, direction, filled in (("mk2_e", -0.10, True), ("mk2_i", 0.10, False)):
                estimate = item["phase_full"][channel]
                if estimate:
                    ax_trace.errorbar(item["config"]["n"]+offset+direction/2,
                                      estimate["re"], yerr=estimate["se_re"],
                                      ls="none", color=color, marker=marker,
                                      mfc=color if filled else "white", mew=0.85, capsize=2)
    ax_phase.set(xlabel="Matrix size N", ylabel="Absolute signed phase mean",
                 xticks=(4, 6, 8), ylim=(-0.09, 1.12))
    ax_phase.axhline(0, color="#9098A2", lw=0.7)
    ax_phase.legend(loc="upper right", ncol=3)
    ax_trace.set(xlabel="Matrix size N", ylabel="Reweighted Hessian trace per N²",
                 xticks=(4, 6, 8))
    ax_trace.axhline(0, color="#9098A2", lw=0.7)
    ax_trace.plot([], [], ls="none", marker="o", color="#36414D", label="Exterior")
    ax_trace.plot([], [], ls="none", marker="o", mec="#36414D", mfc="white",
                  color="#36414D", label="Interior")
    ax_trace.legend(loc="best", handletextpad=0.5)
    style.panel_labels(axes)
    save_figure(fig, "overlap_and_trace")


if __name__ == "__main__":
    arial()
    phase_and_drift()
    if (ROOT/"ensemble_results.json").exists():
        overlap_and_trace()
