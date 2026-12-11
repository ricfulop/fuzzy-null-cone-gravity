"""Two Arial figures drawn from numerical audit receipts."""
import argparse
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


ROOT = Path(__file__).resolve().parent
COLORS = ("#24599E", "#A94B16", "#275D46", "#753664")


def style():
    location = os.environ.get("AUDIT_ARIAL")
    if location:
        font_manager.fontManager.addfont(location)
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42,
        "svg.fonttype": "none", "svg.hashsalt": "wave58-audit",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelsize": 8.5, "axes.linewidth": .65, "axes.unicode_minus": False,
        "savefig.facecolor": "white", "legend.frameon": False,
    })


def save(fig, stem, folder):
    for ext in ("pdf", "svg", "png"):
        metadata = {"CreationDate": None} if ext == "pdf" else {"Date": None} if ext == "svg" else {}
        path = folder / f"{stem}.{ext}"
        fig.savefig(path, dpi=300, metadata=metadata)
        if ext == "svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
    plt.close(fig)


def dispersion_figure(receipt, folder):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.85, 2.65), layout="constrained")
    slopes = receipt["slopes"]
    q2 = [r["q2"] for r in slopes]
    a.plot(q2, [r["fixed_q2_bound_exponent"] for r in slopes], color=".45", linestyle="--",
           linewidth=1.2, label="Asymptotic bound")
    a.plot(q2, [r["slope"] for r in slopes], color=COLORS[0], marker="o", ms=3.5,
           label="Finite slope, 64 to 128")
    a.set(xlabel="Momentum transfer, -t / M²", ylabel="Heavy spectral exponent", ylim=(0., 2.12))
    a.axhline(2, linewidth=.65, color=".7")
    a.legend(loc="lower left", fontsize=7)
    c2 = [r for r in receipt["c2_cutoffs"] if not r.get("continued_n1")]
    b.plot([r["cutoff"] for r in c2], [r["sensitivity"] for r in c2],
           color=COLORS[1], marker="s", ms=4, linewidth=1.4)
    b.set(xlabel="Dispersion cutoff, d / M²", ylabel="Relative c2 sensitivity", ylim=(0, 10.5))
    b.text(2500, 9.25, "8.916", ha="left", color=COLORS[1], fontsize=8)
    b.text(6000, 4.65, "4.086", ha="right", color=COLORS[1], fontsize=8)
    for ax, letter in ((a, "a"), (b, "b")):
        ax.text(.01, 1.025, letter, transform=ax.transAxes, weight="bold")
    save(fig, "heavy_dispersion", folder)


def ews_figure(receipt, folder):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.85, 3.20), layout="constrained")
    families = {"causal": "PSD base and W", "signed_base": "Signed base",
                "weak_dark_dressing": "Weak dark dressing", "moving_basis": "Moving basis"}
    for name, color in zip(families, COLORS):
        groups = [[r for r in receipt["rows"] if r["family"] == name and r["width"] == width]
                  for width in (.04, .2, 1.)]
        for ax, field in ((a, "dressed_projected"), (b, "one_sided")):
            ax.plot((.04, .2, 1.), [min(r[field] for r in g) for g in groups],
                    color=color, marker="o", ms=3.2, linewidth=1.2, label=families[name])
    for ax, field, letter in ((a, "Projected elastic delay", "a"), (b, "One-sided delay", "b")):
        ax.axhline(0, color=".5", linewidth=.8, linestyle="--")
        ax.set(xscale="log", xlabel="Resonance width (model units)", ylabel=field + " (inverse energy)")
        ax.set_xticks([.04, .2, 1.], ["0.04", "0.2", "1"])
        ax.set_yscale("symlog", linthresh=.3)
        ticks = [-20, -5, -1, -.3, 0, .3]
        ax.set_yticks(ticks, [str(t) for t in ticks])
        ax.set_ylim(-33, .48)
        ax.text(.01, 1.025, letter, transform=ax.transAxes, weight="bold")
    handles, labels = a.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncols=4, fontsize=7)
    save(fig, "ews_multichannel", folder)


def generate(folder):
    style()
    dispersion_figure(json.loads((ROOT / "results/dispersion.json").read_bytes()), folder)
    ews_figure(json.loads((ROOT / "results/ews.json").read_bytes()), folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    generate(args.folder)
