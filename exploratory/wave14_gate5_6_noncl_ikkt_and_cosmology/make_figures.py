"""Render Wave 14 scientific figures from recorded JSON results."""

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
COLORS = ("#09637a", "#b9501f", "#454545", "#803e78")


def style():
    root = Path(os.environ.get("WAVE14_ARIAL_DIR", "/System/Library/Fonts/Supplemental"))
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(root/name)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "pdf.use14corefonts": False,
        "axes.spines.right": False, "axes.spines.top": False, "axes.labelsize": 9,
        "axes.titlesize": 8, "axes.linewidth": .7, "legend.fontsize": 7, "legend.frameon": False,
        "xtick.major.width": .7, "ytick.major.width": .7,
    })


def save(fig, name):
    fig.savefig(FIGURES/f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(FIGURES/f"{name}.png", dpi=220)
    plt.close(fig)


def ikkt():
    data = json.loads((HERE/"ikkt_results.json").read_text())
    fig, axs = plt.subplots(1, 2, figsize=(6.75, 2.35), layout="constrained")
    ref = data["su2"]["reference"]["x0sq"]["re"]
    rows = [data["hmc"]["2"][key] for key in ("0.16", "0.3")]
    rows.append(data["su2"]["independent_spectral_rules"]["tilted_17"])
    axs[0].axvline(ref, color="#777777", lw=1, ls="--")
    for i, (row, c) in enumerate(zip(rows, COLORS)):
        axs[0].errorbar(row["re"], i, xerr=row["se_re"], fmt="o", ms=4, capsize=2, color=c)
    axs[0].set(yticks=range(3), yticklabels=["HMC ρ=0.16", "HMC ρ=0.30", "Spectral rule"],
               xlabel="SU(2) real temporal extent (model units)", ylim=(-.5, 2.55))
    axs[0].xaxis.set_major_locator(MaxNLocator(5))
    arms = [data["su3_spectral"][key] for key in ("10", "12")]
    arms.extend(data["hmc"]["3"][key] for key in ("0.16", "0.3"))
    labels = ["Angular 1,024", "Angular 4,096", "HMC ρ=0.16", "HMC ρ=0.30"]
    axs[1].axvline(16., color="#777777", lw=1, ls="--")
    for i, (row, c) in enumerate(zip(arms, COLORS)):
        axs[1].scatter(row["phase_adjusted_raw_ess"], i, s=17, color=c)
    axs[1].set(xscale="log", xlim=(1, 300), ylim=(-.5, 3.6), yticks=range(4),
               yticklabels=labels, xlabel="SU(3) phase-adjusted weight ESS (draws)")
    axs[1].set_xticks([1, 10, 100])
    axs[1].xaxis.set_major_formatter(ScalarFormatter())
    axs[0].text(.025, .925, "a", transform=axs[0].transAxes, fontweight="bold")
    axs[1].text(.025, .925, "b", transform=axs[1].transAxes, fontweight="bold")
    save(fig, "ikkt_contour_checks")


def thawing():
    data = json.loads((HERE/"cosmology_results.json").read_text())["groups"]
    labels = ["DES-SN5YR", "Pantheon+"]
    fig, axs = plt.subplots(1, 2, figsize=(6.75, 2.45), layout="constrained", sharey=True)
    z = np.linspace(0, 2, 201)
    a = 1/(1+z)
    for i, (ax, name) in enumerate(zip(axs, labels)):
        ax.axhline(-1., color="#606060", linestyle=":", linewidth=1)
        for release, color, line in (("DR2", COLORS[0], "-"), ("DR1", COLORS[1], "--")):
            fit = data[f"{release} {name}"]["thawing"]
            bf = fit["best_fit"]
            eq = 2.469e-5*(1+.2271073*3.044)/((bf["H0"]/100)**2*bf["Omega_m"])
            profile = (1+eq)*a**4/(a+eq)
            amplitudes = fit["posterior_percentiles_2_5_16_50_84_97_5"]["A"]
            lower, med, upper = [-1+amp*profile for amp in amplitudes[1:4]]
            ax.fill_between(z, lower, upper, color=color, alpha=.14, linewidth=0)
            ax.plot(z, med, color=color, linestyle=line, label=f"DESI {release}", linewidth=1.4)
        ax.set(xlabel="Redshift z", ylim=(-1.025, -.77), xlim=(0., 2.), xticks=np.linspace(0., 2., 5))
        ax.text(.98, .91, name, transform=ax.transAxes, ha="right", fontweight="bold")
        ax.text(.035, .91, "ab"[i], transform=ax.transAxes, fontweight="bold")
    axs[0].set_ylabel("Equation of state w (dimensionless)")
    axs[1].legend(loc="upper right", bbox_to_anchor=(1., .82))
    save(fig, "thawing_posterior")


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    style()
    ikkt()
    thawing()
