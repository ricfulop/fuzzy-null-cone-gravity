"""Publication figures for the frozen reducer audit."""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np

from probe_a import HERE, RESULTS, read, write

OUT = HERE/"figures"
BLUE, ORANGE, GRAY = "#245777", "#A44626", "#5A6369"


def style():
    font = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if font.is_file():
        font_manager.fontManager.addfont(font)
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 9, "axes.spines.top": False,
        "axes.spines.right": False, "axes.linewidth": 0.7, "pdf.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 300, "axes.unicode_minus": False, "figure.constrained_layout.use": True,
    })


def save(fig, name):
    fig.savefig(OUT/f"{name}.png", dpi=300)
    fig.savefig(OUT/f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def coupled_grid(sweep):
    groups = ((sweep["grids"]["3"], BLUE, "o", "Mass-split grid"),
              (sweep["degenerate"], ORANGE, "s", "Degenerate control"))
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.1), sharex=True)
    for ax, field, divisor, limit, label, letter in (
        (axes[0], "M_U", 1e16, 1.11, "Unification scale (10^16 GeV)", "a"),
        (axes[1], "min_lambda_H", 1, 0, "Minimum Higgs quartic", "b"),
    ):
        for rows, color, marker, title in groups:
            offsets = sorted({r["offsets"][1] for r in rows})
            values = [[r[field]/divisor for r in rows if r["offsets"][1]==x] for x in offsets]
            median = np.array([np.median(v) for v in values])
            low = median-np.array([min(v) for v in values])
            high = np.array([max(v) for v in values])-median
            x = [v + (0.13 if color==ORANGE else -0.13) for v in offsets]
            ax.errorbar(x,median,yerr=(low,high),fmt=marker,ms=3.7,color=color,
                        elinewidth=0.85,capsize=2,label=title,zorder=3)
        ax.axhline(limit, lw=0.9, ls="--", c=GRAY, label="Lower gate")
        ax.set(xlabel="Strong-coupling offset (standard deviations)", ylabel=label,
               xticks=range(-3,4), xlim=(-3.4,3.4))
        ax.text(0.01, 1.02, letter, transform=ax.transAxes, fontweight="bold")
    axes[0].legend(frameon=False, loc="upper left")
    save(fig, "spark_coupled_grid")


def spurion_generation(data):
    points = sorted((float(mu),row) for mu,row in data["spurion_probes"].items())
    x = np.log10([mu for mu,_ in points])
    fig, axes = plt.subplots(1, 2, figsize=(7.3, 2.9), sharex=True)
    for ax, field, scale, color, label, letter in (
        (axes[0], "lH3B", 1e-5, BLUE, "Odd quartic magnitude (10^-5)", "a"),
        (axes[1], "mHB_GeV2", 1e14, ORANGE, "Mass-mixing magnitude (10^14 GeV²)", "b"),
    ):
        ax.plot(x, [row[field]/scale for _,row in points], lw=0.9, ls="--",
                marker="o", ms=4, c=color)
        ax.set(xlabel="log10(energy scale / GeV)", ylabel=label, xticks=(9,12,15,18))
        ax.text(0.01, 1.02, letter, transform=ax.transAxes, fontweight="bold")
    save(fig, "spurion_generation")


def draw():
    style()
    OUT.mkdir(exist_ok=True)
    kinetics = read(RESULTS/"kinetics.json")
    spark = read(RESULTS/"spark_gauge_screening.json")
    inputs = read(RESULTS/"reheating.json")
    modes = ["R5_contact", "RIS_crossed_CP_normalized", "RIS_crossed_FD_susceptibility", "RIS_and_crossed"]
    labels = ["R5 contact fit", "Crossed channels (MB)", "Crossed channels (FD susceptibility)", "Double-counting control"]
    fig, axs = plt.subplots(1, 2, figsize=(7.5, 2.75), gridspec_kw={"width_ratios": [1.65, 1]})
    phase = [kinetics[k]["sin_delta_fit"] for k in modes]
    neff = [kinetics[k]["three_gen"]["Delta_N_eff_FD"] for k in modes]
    for ax, lim, values, xlabel, letter in (
        (axs[0], 1, phase, "Phase sine required by baryon asymmetry", "a"),
        (axs[1], 0.17, neff, "3-gen FD contribution", "b"),
    ):
        ax.axvline(lim, ls="--", c=GRAY, linewidth=0.9)
        ax.scatter(values, range(4), color=[GRAY, BLUE, BLUE, ORANGE], marker="D", zorder=2, s=22)
        ax.set(yticks=range(4), yticklabels=labels if letter == "a" else [], xlabel=xlabel, ylim=(3.65, -0.65))
        ax.tick_params(axis="y", length=0)
        ax.set_xlim(0.51, 1.27) if letter == "a" else ax.set_xlim(0.126, 0.177)
        ax.text(0.01, 1.02, letter, transform=ax.transAxes, fontweight="bold")
    save(fig, "collision_kernels")

    names = ["coupled_oscillating_condensate", "incoherent_fragmented"]
    channels = ["G_LD_coherent", "G_LD_broken", "G_pre", "G_bulk", "G_12", "G_22"]
    readable = ["Coherent Landau damping", "Broken-phase Landau damping", "Preheating",
                "Bulk dissipation", "On-shell decay", "Pair scattering"]
    fig, ax = plt.subplots(figsize=(6.4, 3.05))
    fractions = {}
    for i, name in enumerate(names):
        rates = inputs["regimes"][name]["channels_GeV"]
        total = sum(rates.values())
        fraction = [100*rates.get(ch, 0)/total for ch in channels]
        fractions[name] = fraction
        ax.barh(np.arange(6)+(0.16 if i else -0.16), fraction, height=0.28,
                label=["Coherent", "Immediate fragmentation"][i], color=[BLUE, ORANGE][i])
    ax.set(yticks=range(6), yticklabels=readable, xlabel="Share of total dissipation at equality (%)",
           xlim=(0, 104), ylim=(5.6, -0.6))
    ax.legend(loc="lower right", frameon=False)
    save(fig, "reheating_channels")

    by_label = spark["data"]["grids"]
    fig, ax = plt.subplots(figsize=(6.3, 3.25))
    for label, color, marker, title in (("3", BLUE, "o", "Mass-split grid"), ("1_control", ORANGE, "s", "Degenerate control")):
        points = {(row["offsets"][1], row["M_U_GeV"]/1e16) for row in by_label[label]}
        order = sorted(points)
        ax.scatter(*zip(*order, strict=True), c=color, marker=marker, s=17, alpha=0.85,
                   label=title)
    ax.axhline(1.11, lw=0.9, ls="--", c=GRAY, label="Proton proxy floor")
    ax.set(xlabel="Strong-coupling input offset (standard deviations)",
           ylabel="Gauge crossing scale (10^16 GeV)", xticks=range(-3, 4), ylim=(0.45, 2.4))
    ax.legend(frameon=False, loc="upper left")
    save(fig, "spark_gauge_screening")
    data = {"kinetic_models": modes, "phase_fit": phase, "three_gen_FD": neff,
            "channels": channels, "rate_shares_percent": fractions, "spark_rows": by_label}
    spurions = read(RESULTS/"spurion_flow.json")
    spurion_generation(spurions)
    data["spurion_probes"] = spurions["spurion_probes"]
    sweep_path = RESULTS/"spark_coupled.json"
    if sweep_path.is_file():
        sweep = read(sweep_path)
        coupled_grid(sweep)
        keep = ("offsets","M_U","min_lambda_H","max_yukawa_squared","min_unit_sphere_V4_lower_bound")
        data["spark_coupled_rows"] = {
            name:[{k:r[k] for k in keep} for r in rows]
            for name,rows in {**sweep["grids"],"degenerate":sweep["degenerate"]}.items()
        }
    write(OUT/"figure_data.json", data)


if __name__ == "__main__":
    draw()
