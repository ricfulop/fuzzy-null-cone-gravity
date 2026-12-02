"""Generate vector Arial plots from results.json."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np

from hidden_moduli import gap_ratio


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arial", type=Path,
                        default=Path("/System/Library/Fonts/Supplemental/Arial.ttf"))
    args = parser.parse_args()
    fm.fontManager.addfont(str(args.arial))
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "svg.fonttype": "path", "svg.hashsalt": "wave14-gate4",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.labelsize": 8})
    data = json.loads((root/"results.json").read_text())
    out = root/"figures"
    out.mkdir(exist_ok=True)
    blue, ochre, green = "#0072B2", "#A64B00", "#007F63"

    fig, ax = plt.subplots(figsize=(3.3, 2.35), layout="constrained")
    x = np.linspace(0.025, 0.065, 401)
    for h, label, color, ls in [(30, "Unbroken E8", blue, "-"), (14, "D8", ochre, "--"),
                                (9, "A8", green, ":")]:
        ax.semilogy(x, [gap_ratio(a, h) for a in x], label=label, color=color, linestyle=ls)
    ax.axvline(0.04, color="#777777", linestyle=":", linewidth=0.8)
    ax.set(xlabel="Hidden coupling at matching (dimensionless)",
           ylabel="Strong scale / matching scale")
    ax.legend(frameon=False)
    save(fig, out/"hidden_confinement")

    fig, ax = plt.subplots(figsize=(3.3, 2.35), layout="constrained")
    scale, a1, a2, a3 = np.array(data["running"]["curve_GeV_invalpha"]).T
    region = scale > 1e12
    for y, label, color, ls in [(a1, "U(1)", blue, "-"), (a2, "SU(2)", ochre, "--"),
                                (a3, "SU(3)", green, ":")]:
        ax.semilogx(scale[region], y[region], label=label, color=color, linestyle=ls)
    crossing = data["running"]["points"]["alpha1_alpha2_crossing"]["scale_GeV"]
    ax.axvline(crossing, color="#777777", linestyle=":", linewidth=0.8)
    ax.set(xlabel="Renormalization scale (GeV)", ylabel="Inverse gauge coupling")
    ax.legend(frameon=False)
    save(fig, out/"gauge_running")


def save(figure, path):
    figure.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None})
    svg = path.with_suffix(".svg")
    figure.savefig(svg, metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(figure)


if __name__ == "__main__":
    main()
