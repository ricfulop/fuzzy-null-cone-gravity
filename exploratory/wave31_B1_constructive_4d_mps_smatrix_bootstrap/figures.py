"""Render the exact scorecard's support intervals and continuum diagonal floors."""

from fractions import Fraction
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt

ARTIFACT = Path(__file__).resolve().parents[2] / "artifacts/wave31-B1-constructive-4d-mps-smatrix-bootstrap-2026-12-06"
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"


def style():
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if arial.exists():
        fm.fontManager.addfont(arial)
    fm.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})


def save(fig, name):
    fig.savefig(ARTIFACT / f"{name}.png", dpi=300)
    fig.savefig(ARTIFACT / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def scalar_plot(data):
    fig, ax = plt.subplots(figsize=(7.1, 3.5), layout="constrained")
    rows = [r for r in data["rows"] if r["degree"] == 16 and r["energy_cells"] == 32]
    indices = list(range(len(rows)))
    lower = [float(Fraction(r["lower"])) for r in rows]
    upper = [float(Fraction(r["upper"])) for r in rows]
    middle = [(lo+hi)/2 for lo, hi in zip(lower, upper)]
    ax.errorbar(indices, middle, yerr=[(hi-lo)/2 for lo, hi in zip(lower, upper)],
                color=BLUE, marker="o", linewidth=1.25, capsize=3, label="Certified support interval")
    targets = {d["mu_over_Q"]: float(d["M_equal_reduced_Planck_born_matching_target"])
               for d in data["pole_cutoff_sensitivity"]}
    ax.axhline(targets["1/100"], color=ORANGE, linestyle="--", label="Born target, IR ratio 0.01")
    ax.axhline(targets["1/1000000"], color=GREEN, linestyle=":", label="Born target, IR ratio 0.000001")
    ax.set(xticks=indices, xticklabels=[r["spin_cap"] for r in rows], ylim=(0, 82),
           xlabel="Even orbital-spin cutoff", ylabel="Dimensionless smeared B2")
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    save(fig, "scalar-support")


def positivity_plot(data):
    fig, ax = plt.subplots(figsize=(7.1, 3.5), layout="constrained")
    rows = data["continuum_diagonal_certificates"]
    for channel, label, color, dash in (
        ("scalar", "Scalar / equal-helicity graviton (even spins)", "#333333", "-"),
        ("hh_opposite", "Opposite-helicity graviton", BLUE, ":"),
        ("hgamma_minus1", "Graviton–photon, helicity difference −1", GREEN, "--"),
        ("hgamma_plus3", "Graviton–photon, helicity difference +3", PURPLE, "-."),
    ):
        points = [(r["J"], float(r["channels"][channel]["floor"])) for r in rows if channel in r["channels"]]
        x, y = zip(*points)
        ax.semilogy(x, y, color=color, linestyle=dash, linewidth=1.1, label=label)
    ax.set(xlabel="Orbital angular momentum J", ylabel="Certified diagonal lower bound",
           xlim=(0, 200), ylim=(1e-8, 10))
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    save(fig, "mps-continuum")


if __name__ == "__main__":
    style()
    score = json.loads((ARTIFACT / "scorecard.json").read_text())
    scalar_plot(score["scalar_relaxation"])
    positivity_plot(score["moments_and_positivity"])
