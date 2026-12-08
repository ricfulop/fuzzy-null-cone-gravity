"""Plot the cyclic transfer eigenvalues and the two wall spectral tests."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"


def render(folder, transfer_rows, wall):
    font = Path(font_manager.findfont("Arial", fallback_to_default=False))
    assert font_manager.FontProperties(fname=font).get_name() == "Arial"
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 10, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": False, "figure.dpi": 120,
    })
    fig, ax = plt.subplots(figsize=(5.9, 2.85), layout="constrained")
    row = next(row for row in transfer_rows if row["n"] == 32)
    for key, name, color, marker in [
        ("hard_first_row_exact", "Hard admissibility", ORANGE, "v"),
        ("repaired_first_row_exact", "Same-support Gram weight", BLUE, "o"),
    ]:
        coeffs = np.fft.rfft(row[key]).real / sum(row[key])
        ax.plot(np.arange(coeffs.size), coeffs, marker=marker, markersize=4,
                lw=1, color=color, label=name)
    ax.axhline(0, color="0.35", linewidth=0.75)
    ax.set(xlabel="Fourier mode", ylabel="Eigenvalue / trivial eigenvalue", xticks=range(0,17,2))
    ax.legend(frameon=False)
    save(fig, folder, "gauge_transfer")
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 3.0), layout="constrained")
    rows = wall["boundary_hybridization_ed"]
    t = [r["t"] for r in rows]
    a.plot(t, [r["lowest_16_bandwidth_ed"] for r in rows],
           marker="o", color=ORANGE, label="Lowest 16 bandwidth")
    a.plot(t, [r["gap_above_lowest_16_ed"] for r in rows],
           marker="s", color=BLUE, label="Gap above band")
    a.set(xlabel="Boundary hybridization t", ylabel="Energy / interaction strength")
    a.legend(frameon=False, fontsize=8)
    a.text(.96,.62,"a", transform=a.transAxes, fontweight="bold")
    chain = wall["quadratic_chain_ed"]
    b.semilogy([r["width"] for r in chain], [r["min_singular_value_ed"] for r in chain],
               color=GREEN, marker="o", label="Smallest")
    b.semilogy([r["width"] for r in chain], [r["bulk_singular_value_ed"] for r in chain],
               color=BLUE, marker="s", label="Next")
    b.set(xlabel="Wall separation (sites)", ylabel="Singular value / intersite hopping",
          xticks=[r["width"] for r in chain])
    b.legend(frameon=False, fontsize=8)
    b.text(.96,.62,"b", transform=b.transAxes, fontweight="bold")
    save(fig, folder, "wall_spectra")


def save(fig, folder, name):
    fig.savefig(folder / (name + ".png"), dpi=300)
    fig.savefig(folder / (name + ".pdf"), dpi=300,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
