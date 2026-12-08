"""Print-sized Arial figures from measured finite operators."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ticker

PALETTE = ("#23578A", "#AC4A27", "#187C6A")


def style():
    system = Path("/System/Library/Fonts/Supplemental")
    for file in sorted(system.glob("Arial*.ttf")):
        font_manager.fontManager.addfont(file)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.unicode_minus": False,
        "axes.labelsize": 8.5, "text.parse_math": False, "legend.fontsize": 7.5,
    })


def panels():
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.65), layout="constrained")
    for letter, ax in zip("ab", axs):
        ax.annotate(letter, (-.13, 1.02), xycoords="axes fraction", weight="bold")
        ax.grid(axis="y", color=".89", linewidth=.5)
    return fig, axs


def log_axis(ax, axis):
    ax.set(xscale="log") if axis == "x" else ax.set(yscale="log")
    selector = ax.xaxis if axis == "x" else ax.yaxis
    selector.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    selector.set_minor_formatter(ticker.NullFormatter())


def save(fig, folder, name):
    fig.savefig(folder/(name+".pdf"), metadata=dict(CreationDate=None, ModDate=None, Creator=None, Producer=None))
    fig.savefig(folder/(name+".png"), dpi=300, metadata={"Software": None})
    plt.close(fig)


def render(data, output):
    style()
    output.mkdir(parents=True, exist_ok=True)
    fig, (a, b) = panels()
    ps = sorted(map(int, data["pairing"]))
    a.set(xlabel="Deformation scale p", ylabel="Operator-norm defect")
    for i, (key, label) in enumerate((("full_defect", "Full R†R − I"),
                                      ("ir_columns_defect", "Lowest two K-types"),
                                      ("ir_gram_defect", "Input Gram defect"))):
        series = []
        for p in ps:
            row = data["pairing"][str(p)]
            series.append(row[key] if key in row else max(abs(x-1) for x in row["ir_squared_norm_range"]))
        a.plot(ps, series, marker=("o", "^", "s")[i], color=PALETTE[i], label=label, lw=1.25, ms=4)
    log_axis(a, "x")
    log_axis(a, "y")
    a.legend(frameon=False)
    b.set(xlabel="Three-particle sector", ylabel="Squared output norm range")
    for i, word in enumerate(("ggg", "ggf", "gff")):
        rows = data["triple_braids"]["34"][word]
        for col, (key, label) in enumerate((("small_full", "2 K-types, full input"),
                                            ("large_lowest_input", "4 K-types, lowest input"))):
            lo, hi = rows[key]["squared_norm_range"]
            x = i + .18*(2*col-1)
            b.vlines(x, lo, hi, linewidth=2, colors=PALETTE[col], label=label if i == 0 else None)
            b.scatter([x, x], [lo, hi], marker=("o", "s")[col], s=17, color=PALETTE[col])
    b.axhline(1, color="0.45", linestyle="--", linewidth=.8)
    b.set_xticks(range(3), ["ggg", "ggf", "gff"])
    log_axis(b, "y")
    b.legend(frameon=False, loc="best")
    save(fig, output, "braid_norms")

    fig, (a, b) = panels()
    rows = data["rho"]["34"]
    rhos = list(map(float, rows))
    order = sorted(range(len(rhos)), key=lambda i:rhos[i])
    for j, p in enumerate(("34", "16386")):
        a.plot([rhos[i] for i in order], [list(data["rho"][p].values())[i]["A"]["gap"] for i in order],
               marker=("o","^")[j], color=PALETTE[j], label=f"Real q, p = {p}", lw=1, ms=4.5,
               markerfacecolor="white" if j else PALETTE[j])
    a.set(xlabel="Principal-series parameter ρ", ylabel="Weyl Casimir gap")
    a.set_xticks([0, 1, 4, 10])
    a.legend(frameon=False)
    areas = [int(x) for x in sorted(data["ladder"], key=int)]
    for j, which in enumerate(("cap", "16")):
        values = []
        for area in areas:
            cap = str(min(area.bit_length()-3,10)) if which == "cap" else "16"
            values.append(max(data["ladder"][str(area)]["A"]["centrality"][cap].values()))
        b.plot(areas, values, marker=("s", "o")[j], color=PALETTE[j],
               label="Literal two-particle cap" if j == 0 else "16 shell offsets", lw=1.25, ms=4)
    b.set(xlabel="Area A (Planck units)", ylabel="IR Casimir commutator norm")
    log_axis(b, "x")
    log_axis(b, "y")
    b.legend(frameon=False)
    save(fig, output, "chirality_cutoff")
