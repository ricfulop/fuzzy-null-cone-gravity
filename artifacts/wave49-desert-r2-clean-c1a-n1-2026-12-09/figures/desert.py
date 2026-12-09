"""Draw the archived Wave 49 Spark output. Run with Python and matplotlib."""
import json
from pathlib import Path

from matplotlib import colormaps, colors, pyplot as plt, ticker
import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
data = json.loads((LANE / "results" / "evidence.json").read_text())
design = json.loads((LANE / "design_gate.json").read_text())["inputs"]
colors_fa = ("#0072B2", "#A14513")
labels = ("2.22 × 10¹¹ GeV", "1.00 × 10¹² GeV")
fa_values = design["axion_scales_GeV"]

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "grid.linewidth": 0.35, "grid.color": "#D5DADF",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.7,
    "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "wave49-desert-r2", "axes.unicode_minus": True,
})
fig, axes = plt.subplots(2, 2, figsize=(178 / 25.4, 160 / 25.4), layout="constrained")
scale, decay, corridor, eft = axes.ravel()

for letter, ax in zip("abcd", axes.ravel()):
    ax.text(-0.155, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)
    ax.set_axisbelow(True)

offsets = design["offset_axis"]
scale.axhline(design["fixed_proton_floor_GeV"] / 1e16, color="#58636C", ls="--", lw=0.9, label="Fixed proton floor")
for index, (fa, color, label) in enumerate(zip(fa_values, colors_fa, labels)):
    points = [r for r in data["box"] if r["fa"] == fa]
    boxes = [[r["mu"] / 1e16 for r in points if r["alpha"] == shift] for shift in offsets]
    x = np.array(offsets) + (index - 0.5) * 0.26
    lo, mid, hi = [np.array([fn(box) for box in boxes]) for fn in (min, np.median, max)]
    scale.errorbar(x, mid, yerr=[mid - lo, hi - mid], fmt="o" if index == 0 else "s", ms=3.0,
                   capsize=2, color=color, lw=0.8, label=label)
scale.set(xlabel="Strong-coupling input offset (σ)", ylabel="Unification scale (10^16 GeV)")
scale.set_xticks(offsets)
scale.grid(axis="y")
scale.legend(loc="upper left", frameon=False)

smallest_fa = fa_values[0]
for top, color, ls in ((0, colors_fa[0], "-"), (2, colors_fa[1], "--")):
    rows = sorted((r for r in data["decay"] if r["fa"] == smallest_fa and r["top"] == top),
                  key=lambda r: r["y"])
    x = [r["y"] for r in rows]
    decay.plot(x, [r["stability_components"]["Higgs"] for r in rows], marker="o" if top == 0 else "s",
               ms=2, color=color, ls=ls, lw=0.85, label=f"Top mass {top:+d}σ")
    lim = min(r["y"] for r in rows if r["lifetime_s"] < design["bbn_max_s"])
    decay.axvline(lim, color=color, ls=":", lw=0.8)
decay.axhline(0, color="#58636C", lw=0.8)
decay.set(xscale="log", xlabel="Vectorlike decay Yukawa", ylabel="Minimum Higgs quartic")
decay.xaxis.set_major_locator(ticker.FixedLocator([1e-16, 1e-12, 1e-8, 1e-4, 1]))
decay.grid(axis="y")
decay.legend(loc="lower left", frameon=False)

rows = data["corridor"]
xn = sorted({r["y_nu1"] for r in rows})
yu = sorted({r["y_u1"] for r in rows})
phases = np.full((len(yu), len(xn)), np.nan)
for row in rows:
    cp = row["phase_for_target"]
    if cp is not None and design["cp_bounds"][0] <= cp <= design["cp_bounds"][1] and row["delta_neff"] <= design["delta_neff_max"]:
        phases[row["j"], row["i"]] = cp
cmap = colormaps["cividis"].copy()
cmap.set_bad(color="#E5E7E9")
image = corridor.pcolormesh(xn, yu, np.ma.masked_invalid(phases), shading="nearest",
                            cmap=cmap, norm=colors.LogNorm(vmin=0.01, vmax=1))
corridor.scatter([0.005], [0.040], marker="x", c="white", lw=1.0, s=21)
corridor.set(xscale="log", yscale="log", xlabel="Dirac neutrino Yukawa", ylabel="Up-quark Yukawa")
corridor.set_xticks([0.001, 0.003, 0.01, 0.03], ["0.001", "0.003", "0.01", "0.03"])
corridor.set_yticks([0.01, 0.03, 0.1], ["0.01", "0.03", "0.1"])
for axis in (corridor.xaxis, corridor.yaxis):
    axis.set_minor_formatter(ticker.NullFormatter())
bar = fig.colorbar(image, ax=corridor, fraction=0.080, pad=0.04, ticks=[0.01, 0.1, 1])
bar.set_ticklabels(["0.01", "0.1", "1"])
bar.ax.minorticks_off()
bar.set_label("Phase sine at baryon target")

names = ["S", "VL", "PQ", "Phi1", "Phi2", "Lambda_SMG", "M_U"]
for index, (fa, color) in enumerate(zip(fa_values, colors_fa)):
    lo = [min(r["dimensionless_margin"] for r in data["eft"] if r["fa"] == fa and r["rung"] == rung) for rung in names]
    eft.plot(np.arange(len(names)) + (index - 0.5) * 0.17, lo, marker="o" if index == 0 else "s",
             color=color, ls="none", ms=3)
eft.set_xticks(range(len(names)), ["S", "VL", "PQ", "Φ1", "Φ2", "SMG", "MU"])
eft.set(yscale="log", xlabel="Matching rung", ylabel="Minimum coupled margin")
eft.grid(axis="y")

fig.savefig(HERE / "desert.pdf", metadata={"CreationDate": None, "ModDate": None})
svg_path = HERE / "desert.svg"
fig.savefig(svg_path, metadata={"Date": None})
svg_path.write_text("\n".join(line.rstrip() for line in svg_path.read_text().splitlines()) + "\n")
fig.savefig(HERE / "desert.png", dpi=300)
