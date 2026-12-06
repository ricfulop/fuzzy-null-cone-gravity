"""Create the finite-regulator Lorentzian result figure from archived data."""
import os

import matplotlib

matplotlib.use("Agg")

from matplotlib import font_manager
from matplotlib import pyplot as plt
import numpy as np

from reproduce import ROOT, RESULTS, load


def setup():
    candidate = os.environ.get("W26_ARIAL_FILE")
    if candidate:
        font_manager.fontManager.addfont(candidate)
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": False, "xtick.labelsize": 7, "ytick.labelsize": 7,
    })


def render():
    setup()
    rows = load(RESULTS / "lorentzian.json")["rows"]
    width = 7.0
    fig, (snr, connected) = plt.subplots(1, 2, figsize=(width, 2.5), layout="constrained")
    y = np.arange(len(rows))
    labels = [f"SU({r['size']}), cutoff {r['cutoffs']['temporal']:.1f}" for r in rows]
    for arm, color, marker, shift, label in (
        ("fermionic", "#0064a0", "o", -0.13, "Signed fermionic"),
        ("bosonic", "#b65515", "s", 0.13, "Bosonic control"),
    ):
        model = [r[arm] for r in rows]
        snr.plot([r["weight_snr"] for r in model], y + shift, linestyle="none",
                 marker=marker, markersize=4, color=color, label=label)
        connected.errorbar([r["connected_quadrupole"]["real"] for r in model], y + shift,
                           xerr=[r["connected_quadrupole_stderr"]["real"] for r in model],
                           linestyle="none", marker=marker, markersize=4,
                           color=color, capsize=2, linewidth=0.9)
    snr.axvline(3, color="0.5", linewidth=0.8, linestyle="--")
    snr.set_xscale("log")
    connected.axvline(0, color="0.5", linewidth=0.8)
    snr.set_xlabel("Complex weight signal-to-noise")
    connected.set_xlabel("Re connected quadrupole (model units)")
    snr.set_yticks(y, labels=labels)
    connected.set_yticks(y, labels=[""] * len(y))
    snr.invert_yaxis()
    connected.invert_yaxis()
    snr.legend(loc="upper center", bbox_to_anchor=(0.5, 1.22), ncol=2, frameon=False, fontsize=7)
    for ax, letter in [(snr, "a"), (connected, "b")]:
        ax.text(-0.10, 1.03, letter, transform=ax.transAxes, fontweight="bold")
    # Letter annotations share the regular face with the rest of the figure.
    for ax in (snr, connected):
        ax.texts[-1].set_fontweight("normal")
    directory = ROOT / "figures"
    directory.mkdir(exist_ok=True)
    stem = directory / "lorentzian_controls"
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    render()
