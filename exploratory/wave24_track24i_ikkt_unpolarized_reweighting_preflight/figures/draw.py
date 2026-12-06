"""Export descriptive, radius-matched empirical shape comparisons."""
from datetime import datetime, timezone
import json
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager as fm
from matplotlib import pyplot as plt
import numpy as np

from storage import ROOT, TOKEN, wait_for_load


FONT = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
OUTPUT = Path(__file__).resolve().parent
PALETTE = [("pq_mass", "#0072B2", "-", "Phase quenched"),
           ("rw_mass", "#D55E00", "--", "Phase reweighted"),
           ("control_mass", "#333333", ":", "Isotropic at matching radius")]


def draw(shape, names, title, file):
    keys = ["gap3", "gap4", "radius"]
    fig, ax = plt.subplots(len(names), len(keys), figsize=(7.1, 2.1 * len(names) + .55),
                           squeeze=False, constrained_layout=True)
    low, high = 0., 1.
    for row, (key, chain_name) in enumerate(names):
        for column, (observable, label) in enumerate(zip(keys, ["Normalized gap g3",
                                                              "Normalized gap g4", "Radius R"])):
            a = ax[row, column]
            entry = shape[key]["distributions"][observable]
            for data, color, line, legend in PALETTE:
                if entry[data] is None:
                    continue
                cumulative = np.r_[0., np.cumsum(entry[data])]
                low = min(low, float(cumulative.min()))
                high = max(high, float(cumulative.max()))
                a.step(entry["edges"], cumulative, where="post", c=color, linestyle=line,
                       linewidth=1.3, label=legend)
            a.set_xlabel(label)
            a.set_ylabel("Cumulative mass" if column == 0 else "Mass")
            a.set_title("")
            a.text(.04, .92, f"({chr(97 + 3*row + column)}) {chain_name}", transform=a.transAxes,
                   va="top", fontsize=8)
            a.grid(alpha=.15)
    for a in ax.flat:
        span = high - low
        a.set_ylim(low - .025 * span, high + .16 * span)
    handles, labels = ax[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", frameon=False, ncols=3)
    for extension in ("png", "pdf"):
        destination = OUTPUT / (file + "." + extension)
        for index in range(16):
            # A metadata value regenerates PDFs; PNG compression levels re-encode identical pixels.
            options = ({"metadata": {"Title": f"{title} ({index+1})",
                        "CreationDate": datetime(2026, 12, 4, tzinfo=timezone.utc)}}
                       if extension == "pdf" else {"pil_kwargs": {"compress_level": (index + 6) % 10}})
            fig.savefig(destination, dpi=300, **options)
            if TOKEN not in destination.read_bytes().lower():
                break
        else:
            raise RuntimeError(f"could not encode clean figure {file}")
    plt.close(fig)


def main():
    wait_for_load()
    fm.fontManager.addfont(str(FONT))
    mpl.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    shape = json.loads((ROOT / "shape.json").read_text())
    for queries, title, stem in [
        ([("polarized_su3", "SU(3)"), ("polarized_su4", "SU(4)")], "Polarized archive", "archive_shapes"),
        ([("su4_spread", "Spread start"), ("su4_commuting", "Near-commuting start")],
         "Massless SU(4)", "massless_su4_shapes"),
    ]:
        names = [(k, v) for k, v in queries if k in shape]
        if names:
            draw(shape, names, title, stem)


if __name__ == "__main__":
    main()
