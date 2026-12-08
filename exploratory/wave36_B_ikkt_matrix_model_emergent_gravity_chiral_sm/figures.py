"""Publication figures from the exact numbers in results.json."""
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MaxNLocator


BLUE, ORANGE, GREEN, GRAY = "#0072B2", "#D55E00", "#009E73", "#43474D"
FONT = Path("/System/Library/Fonts/Supplemental/Arial.ttf")

GEOMETRY_LABELS = {
    "sphere_adjoint": "Sphere, adjoint",
    "torus_2_adjoint": "Torus N = 2, adjoint",
    "torus_4_adjoint": "Torus N = 4, adjoint",
    "squashed_cp2_adjoint": "Squashed CP², adjoint",
    "squashed_cp2_to_point": "Squashed CP² to point",
    "sphere_product_intersection": "Sphere to product",
    "sphere_product_intersection_rescaled": "Sphere to product, rescaled",
    "orthogonal_spheres": "Orthogonal spheres",
    "orthogonal_spheres_shifted": "Orthogonal spheres, offset",
}


def style():
    if FONT.is_file():
        font_manager.fontManager.addfont(FONT)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({"font.family": ["Arial"], "font.size": 9,
                         "text.color": GRAY, "axes.labelcolor": GRAY,
                         "axes.edgecolor": "#A5ACB4", "axes.linewidth": 0.65,
                         "xtick.color": GRAY, "ytick.color": GRAY,
                         "xtick.major.size": 3, "ytick.major.size": 3,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.axisbelow": True, "grid.color": "#E0E5EB",
                         "grid.linewidth": 0.6, "legend.frameon": False,
                         "pdf.fonttype": 42, "pdf.use14corefonts": False})


def save(fig, output, stem):
    fig.savefig(output / f"{stem}.png", dpi=300, facecolor="white", metadata={"Software": "Matplotlib"})
    fig.savefig(output / f"{stem}.pdf", dpi=300, facecolor="white",
                metadata={"CreationDate": None, "ModDate": None, "Creator": "Matplotlib"})
    plt.close(fig)


def cutoff_plot(result, output):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.85))
    fig.subplots_adjust(left=.10, right=.985, bottom=.22, top=.86, wspace=.37)
    for n, color, marker in ((0, BLUE, "o"), (1, ORANGE, "s"), (2, GREEN, "^")):
        rows = [r for r in result["covariance"]["compressed_doubleton"] if r["charge_n"] == n]
        cap = [r["radial_cutoff"] for r in rows]
        axes[0].plot(cap, [r["defect_operator_norm"] for r in rows], color=color,
                     marker=marker, markersize=4, label=f"n = {n}", linewidth=1.25)
        axes[1].plot(cap, [100 * r["defect_rank"] / r["matrix_dimension"] for r in rows],
                     color=color, marker=marker, markersize=4, linewidth=1.25)
    axes[0].set_ylabel("Commutator defect norm")
    axes[1].set_ylabel("States in defect support (%)")
    axes[1].set_ylim(0, 107)
    for label, ax in zip(("a", "b"), axes, strict=True):
        ax.set_xlabel("Radial cutoff L")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(axis="y")
        ax.text(-.10, 1.08, label, transform=ax.transAxes, fontsize=11)
    axes[0].legend(loc="upper left", ncol=1)
    save(fig, output, "covariance_cutoff")


def chirality_plot(result, output):
    fig, ax = plt.subplots(figsize=(7.1, 3.75))
    fig.subplots_adjust(left=.37, right=.97, top=.86, bottom=.17)
    rows = result["chirality"]
    grid = list(reversed(range(len(rows))))
    ax.barh([y+.16 for y in grid], [r["nullity_plus"] for r in rows], height=.27,
            color=BLUE, label="Positive chirality")
    ax.barh([y-.16 for y in grid], [r["nullity_minus"] for r in rows], height=.27,
            color=ORANGE, label="Negative chirality")
    ax.set_yticks(grid, labels=[GEOMETRY_LABELS[r["geometry"]] for r in rows])
    ax.set_xlim(0, 9)
    ax.set_xlabel("Exact zero-mode count per chirality")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.tick_params(axis="y", length=0, pad=8)
    ax.grid(axis="x")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.01), ncol=2)
    for y, row in zip(grid, rows, strict=True):
        count = row["nullity_plus"]
        ax.text(count + .13, y, str(count), va="center", color=GRAY, fontsize=8)
    save(fig, output, "chiral_zero_modes")


def render(result, output):
    style()
    cutoff_plot(result, output)
    chirality_plot(result, output)
    fonts = {}
    for path in sorted(output.glob("*.pdf")):
        listing = subprocess.check_output(["pdffonts", str(path)], text=True).splitlines()[2:]
        assert listing
        entries = []
        for line in listing:
            words = line.split()
            family = words[0].split("+")[-1]
            assert family.startswith("Arial") and words[-5] == "yes", line
            entries.append({"font": family, "embedded": True})
        fonts[path.name] = entries
    return {"png_dpi": 300, "pdf_fonts": fonts}
