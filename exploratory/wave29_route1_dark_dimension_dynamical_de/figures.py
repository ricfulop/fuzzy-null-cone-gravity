"""Render the certified radius boxes and the deterministic CPL projections."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def plot(repo, arial):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager as fonts
    from matplotlib import pyplot as plt

    style_path = repo/".agents/skills/orx-figures/assets/orx_figstyle.py"
    spec = importlib.util.spec_from_file_location("figure_style", style_path)
    style = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(style)
    style.use_style()
    fonts.fontManager.addfont(arial)
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none",
                         "svg.hashsalt": "wave29-route-i", "axes.formatter.use_mathtext": False, "axes.unicode_minus": False,
                         "font.weight": "normal", "axes.labelweight": "normal"})

    evidence = json.loads((HERE/"results.json").read_text())
    fig, (radius, eos) = plt.subplots(1, 2, figsize=(style.WIDE, 2.65), layout="constrained")
    blue, orange, gray = "#0072B2", "#B54C00", "#555555"
    boxes = [row for row in evidence["dd_boxes"] if row["n"] == 2]
    for i, row in enumerate(boxes):
        radius.hlines(i, *row["radius_um_5pct"], lw=3, color=blue)
    radius.set_yticks(range(len(boxes)), [row["lambda_dd"] for row in boxes])
    radius.set(xscale="log", xlim=(0.005, 60), xlabel="Common KK radius (µm)",
               ylabel="Dark-dimension coefficient λ")
    references = [(0.0095, "NS halo (n = 2)", orange, ":"),
                  (0.1973269804/0.6, "SN cooling (n = 2)", orange, "--"),
                  (38.6, "Yukawa, α = 1", gray, "-.")]
    for threshold, label, color, linestyle in references:
        radius.axvline(threshold, label=label, color=color, ls=linestyle, lw=1)
    radius.legend(loc="lower right", fontsize=6, frameon=True)

    rows = evidence["cosmology"]["rows"]
    for kind, label, marker, color in (
        ("exponential", "Thawing exponential", "o", blue),
        ("radion_taylor", "Radion near minimum", "^", orange),
    ):
        points = [row for row in rows if row["family"] == kind and "w0" in row]
        eos.scatter([row["w0"] for row in points], [row["wa"] for row in points],
                    label=label, s=17, marker=marker, facecolors="none", edgecolors=color, lw=0.65)
    eos.set(xlabel="Present equation of state, w0", ylabel="Local CPL slope, wa")
    eos.legend(loc="upper left", frameon=True, fontsize=6)
    for tag, ax in zip("ab", (radius, eos), strict=True):
        ax.text(0, 1.035, tag, transform=ax.transAxes, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.16, linewidth=0.45)
    fig.savefig(HERE/"gate_screens.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE/"gate_screens.png", dpi=300)
    svg = HERE/"gate_screens.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, default=HERE.parents[1])
    cli.add_argument("--arial", default="/System/Library/Fonts/Supplemental/Arial.ttf")
    opts = cli.parse_args()
    with TemporaryDirectory(dir=HERE) as cache:
        os.environ["MPLCONFIGDIR"] = cache
        plot(opts.repo, opts.arial)
