"""Render the pinned data and regulator dictionary at manuscript width."""

from pathlib import Path
import argparse
import sys
from math import log2

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reproduce import GEOMETRY, TRACE, STEMS, archive, sharp_rows

BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
INK = "#222222"


def style():
    for weight in ("normal", "bold"):
        font_manager.findfont(font_manager.FontProperties(family="Arial", weight=weight),
                              fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.65, "axes.axisbelow": True,
        "axes.labelcolor": INK, "axes.edgecolor": INK,
        "axes.unicode_minus": False, "text.color": INK,
        "xtick.labelsize": 7, "ytick.labelsize": 7,
        "legend.fontsize": 7, "legend.frameon": True,
        "legend.framealpha": 1, "legend.edgecolor": "none",
        "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "ncqg-six",
    })


def panel(ax, label, subtitle):
    ax.text(0, 1.05, f"{label}   {subtitle}", transform=ax.transAxes,
            fontweight="bold", va="bottom", fontsize=8)


def log_axis(ax, ticks):
    ax.set_yscale("log")
    ax.set_yticks([10.0**x for x in ticks], [f"1e{x}" for x in ticks])
    ax.minorticks_off()
    ax.grid(axis="y", color="#DCDCDC", linewidth=0.55)


def area_axis(ax, areas):
    ax.set_xticks([log2(area) for area in areas])
    ax.set_xlabel("Log2 area (Planck units)")


def save(fig, directory, stem):
    for ext, options in (
        ("pdf", {"metadata": {"CreationDate": None}}),
        ("svg", {"metadata": {"Date": None}}),
        ("png", {"dpi": 300}),
    ):
        path = directory / f"{stem}.{ext}"
        fig.savefig(path, **options)
        if ext == "svg":
            path.write_text("".join(line.rstrip() + "\n" for line in path.read_text().splitlines()))
    plt.close(fig)


def shell_figure(directory):
    sweep = sharp_rows(archive(GEOMETRY, "sweep"), 24)
    band = sharp_rows(archive(GEOMETRY, "supplement"), 24)
    deep = sharp_rows(archive(TRACE, "probe2_" + "sp" + "ark_sweep"), 32)
    diagnostic = archive(TRACE, "probe2_analysis")["stress_test_n32"][
        "coarse_area_conditioning_diagnostic"]

    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(6.6, 2.47))
    fig.subplots_adjust(left=.100, right=.984, bottom=.19, top=.85, wspace=.53)
    areas = [row["area"] for row in sweep]
    x = [log2(area) for area in areas]
    panel(ax, "a", "State selection")
    ax.plot(x, [r["spectral_bands"]["g"]["cross_spectral_band"] for r in band],
            color=ORANGE, marker="s", label="Low boost band", ms=3)
    ax.plot(x, [r["algebra"]["g"]["cross"]["interior_inputs"] for r in sweep],
            color=BLUE, marker="o", label="Compact interior", ms=3)
    area_axis(ax, areas)
    log_axis(ax, [-12, -8, -4, 0, 2])
    ax.set_ylim(3e-13, 900)
    ax.set_ylabel("Cross-commutator norm")
    ax.legend(loc="center right", handlelength=1.1)

    panel(bx, "b", "Exchange near the edge")
    for word, color, marker in (("gf", BLUE, "o"), ("ggf", GREEN, "^")):
        y = [r["exchange"][word]["edge_block_lower_bound"] for r in deep]
        bx.plot(x[1:], y[1:], color=color, marker=marker, label=word, ms=3)
        bx.plot(x[:2], y[:2], color=color, linestyle=":", linewidth=1)
        bx.plot(x[0], y[0], color=color, marker=marker, mfc="white", ms=4)
    area_axis(bx, areas)
    log_axis(bx, [-6, -2, 2, 6, 10, 14])
    bx.set_ylim(2e-7, 4e14)
    bx.set_ylabel("Gram-defect lower bound")
    bx.legend(loc="upper right", handlelength=1.2)

    panel(cx, "c", "Coarse-area sensitivity")
    depths = sorted(int(key.split("_")[0][1:]) for key in diagnostic)
    values = [diagnostic[f"N{n}_A1024_sharp_gf"]["noise_amplification_factor"] for n in depths]
    cx.plot(depths, values, color=PURPLE, marker="D", ms=3, linewidth=1.25)
    cx.set_xticks(depths)
    cx.set_xlabel("Shell count N")
    cx.set_ylabel("Perturbation gain")
    log_axis(cx, [0, 5, 10, 15, 20])
    cx.set_ylim(.5, 3e20)
    save(fig, directory, STEMS[0])


def trace_figure(directory):
    data = archive(TRACE, "probe4_inv1_deformation")
    matter = data["fixed_site_matter_scaling"]["rows"]
    case_data = data["coordinated_deformation_obstruction"]
    fig = plt.figure(figsize=(6.6, 4.02))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.3, 1], hspace=.57, wspace=.38,
                            left=.095, right=.97, top=.89, bottom=.055)
    ax, bx = (fig.add_subplot(grid[0, i]) for i in range(2))
    cx = fig.add_subplot(grid[1, :])
    panel(ax, "a", "Matter insertion")
    for length, marker, color in ((2, "o", BLUE), (3, "^", ORANGE)):
        series = [r for r in matter if r["word"] == "g" * length]
        areas = [r["area"] for r in series]
        words = list(dict.fromkeys(r["word"] for r in matter if len(r["word"]) == length))
        ax.plot([log2(a) for a in areas], [r["boost_correction"] for r in series],
                color=color, marker=marker, label=", ".join(words), ms=3)
    area_axis(ax, areas)
    log_axis(ax, [-5, -4, -3, -2, -1])
    ax.set_ylabel("Boost shift norm")
    ax.legend(loc="lower left")

    panel(bx, "b", "Cost of interior cancellation")
    labels, minima, observed = [], [], []
    for case, row in case_data.items():
        fit = row["tier3_hermitian_interior_and_edge_amplification"]
        if fit is None:
            continue
        species, depth = case.split("_")
        labels.append(f"{species}, N = {depth[1:]}")
        minima.append(row["geom_dim"] / (row["geom_dim"] - row["interior_dim"]))
        observed.append(fit["complement_edge_Rxy_op_norm"])
    for i, (lower, upper) in enumerate(zip(minima, observed)):
        bx.plot([i, i], [lower, upper], color="#999999", lw=1)
    bx.scatter(range(len(labels)), minima, facecolors="white", edgecolors=BLUE,
               marker="o", s=26, label="Trace bound", zorder=3)
    bx.scatter(range(len(labels)), observed, color=ORANGE, marker="D", s=23,
               label="Hermitian fit", zorder=3)
    bx.set_xticks(range(len(labels)), labels)
    bx.set_xlim(-.45, len(labels) - .55)
    bx.set_ylim(.8, 3.45)
    bx.set_yticks([1, 2, 3])
    bx.set_ylabel("Complement norm / insertion norm")
    bx.grid(axis="y", color="#DCDCDC", linewidth=.55)
    bx.legend(loc="upper left", handletextpad=.2)

    cx.axis("off")
    panel(cx, "c", "Four operations with distinct inputs")
    columns = (.015, .275, .525, .775)
    headers = ("Regulator", "Input", "Operation", "Parameter")
    rows = (
        ("Finite matrix", "Finite angular fields", "Reconstruct and integrate", "Angular bandlimit"),
        ("Gaunt projection", "Continuum products", "Discard high modes", "Angular bandlimit"),
        ("Renormalization group", "Effective couplings", "Run in energy", "Energy scale"),
        ("Cavity level", "Boundary area", "Set deformation", "Dimensionless level"),
    )
    cx.axhline(.68, color=INK, linewidth=.65)
    for x_pos, heading, items in zip(columns, headers, zip(*rows)):
        cx.text(x_pos, .81, heading, weight="bold", transform=cx.transAxes, va="center")
        for y, item in zip((.54, .39, .24, .09), items):
            cx.text(x_pos, y, item, transform=cx.transAxes, va="center", fontsize=7.6)
    for y in (.465, .315, .165):
        cx.axhline(y, color="#E2E2E2", linewidth=.55)
    save(fig, directory, STEMS[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    style()
    shell_figure(out)
    trace_figure(out)


if __name__ == "__main__":
    main()
