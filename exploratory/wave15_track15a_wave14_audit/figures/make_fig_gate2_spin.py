"""Figure 1 of the Track 15A report: Gate 2's certificate fails once the spin sum is completed.

Reads ../gate2/gate2_probe_results.json and ../gate2/gate2_spin_budget_4x.csv and
re-evaluates the published separator's pairing on three masses with the
independent kernels.  Arial only; no mathtext.  Writes fig1_gate2_spin_completion.{pdf,png}.
"""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import ticker  # noqa: E402

HERE = Path(__file__).resolve().parent
G2 = HERE.parent / "gate2"
sys.path.insert(0, str(G2))
import g2_kernels as K  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "mathtext.default": "regular", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
res = json.loads((G2 / "gate2_probe_results.json").read_text())
y4 = np.array([float(F(v)) for v in res["published_y_refine4"]])
budget = np.loadtxt(G2 / "gate2_spin_budget_4x.csv", delimiter=",", skiprows=1)
margin = res["published_separator_complete_spin_sum"]["refine4"]["deficit_minus_budget_needed"]


def plain_log(v, _):
    if v <= 0:
        return ""
    e = int(np.round(np.log10(v)))
    return "1" if e == 0 else f"1e{e}"


fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
# (a) pairing of the published separator with same-helicity rays at fixed mass
p, w = K.p_quadrature()
phi = K.smearing_matrix(p, w)
J = np.arange(0, 301)
colors = ["#1f4e79", "#c55a11", "#548235"]
for x, col in zip((1.0, 1.2, 2.0), colors):
    a = K.same_helicity_rows(np.array([x]), 300, phi, p)[:, 0, :] @ y4
    even = J % 2 == 0
    axes[0].plot(J[even], a[even] * 1e3, color=col, lw=1.0, label=f"x = {x:g}")
axes[0].axhline(0, color="0.3", lw=0.5)
for jm, ls in ((81, "--"), (96, ":")):
    axes[0].axvline(jm, color="0.45", lw=0.7, ls=ls)
axes[0].text(100, 3.45, "published max J\n81 (1x, 4x) / 96 (8x)", fontsize=6.5, color="0.35", va="top")
axes[0].set_xlabel("spin J (even, same helicity)")
axes[0].set_ylabel("separator pairing a(x, J) x 1000")
axes[0].set_title("a  published separator vs spin", loc="left", fontsize=8, fontweight="bold")
axes[0].legend(frameon=False, fontsize=6.5, loc="lower left")

# (b) cumulative adverse cap budget vs spin cutoff on the 4x mass grid
axes[1].semilogy(budget[:, 0], np.maximum(budget[:, 2], 1e-6), color="#1f4e79", lw=1.1)
axes[1].axhline(margin, color="#c00000", lw=0.8, ls="--")
axes[1].text(5, margin * 1.6, "deficit to beat (0.0449)", color="#c00000", fontsize=6.5)
for jm, ls in ((81, "--"), (96, ":")):
    axes[1].axvline(jm, color="0.45", lw=0.7, ls=ls)
axes[1].yaxis.set_major_locator(ticker.LogLocator(base=10, numticks=8))
axes[1].yaxis.set_major_formatter(ticker.FuncFormatter(plain_log))
axes[1].yaxis.set_minor_formatter(ticker.NullFormatter())
axes[1].set_xlim(0, 400)
axes[1].set_xlabel("spin cutoff (all J included)")
axes[1].set_ylabel("adverse unitarity-cap budget")
axes[1].set_title("b  4x masses, complete spin sum", loc="left", fontsize=8, fontweight="bold")

# (c) joint 38-row phase-I residual vs spin cutoff at 1x
jp = res["joint_phase1_vs_spin_cutoff"]
xs, ys = [], []
for key, v in jp.items():
    if key.startswith("1x_"):
        xs.append(v["max_spin"]); ys.append(max(v["phase1"], 1e-9))
order = np.argsort(xs)
xs, ys = np.array(xs)[order], np.array(ys)[order]
axes[2].semilogy(xs, ys, "o-", color="#1f4e79", ms=3.5, lw=1.0)
ex = res["exact_feasible_points"]["1x_all_J_le_150_gate2_rule"]
if ex.get("ok"):
    axes[2].semilogy([150], [max(ex["phase1"]["phase1"], 1e-9)], marker="*", color="#548235", ms=10, ls="none",
                     label="exact rational feasible point")
axes[2].axvline(81, color="0.45", lw=0.7, ls="--")
axes[2].yaxis.set_major_locator(ticker.LogLocator(base=10, numticks=8))
axes[2].yaxis.set_major_formatter(ticker.FuncFormatter(plain_log))
axes[2].yaxis.set_minor_formatter(ticker.NullFormatter())
axes[2].set_xlabel("maximum spin in the 1x system")
axes[2].set_ylabel("joint phase-I residual (row-scaled)")
axes[2].set_title("c  full 38-row capped system", loc="left", fontsize=8, fontweight="bold")
axes[2].legend(frameon=False, fontsize=6.5, loc="center left", bbox_to_anchor=(0.0, 0.45))
for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(w_pad=1.2)
for ext in ("pdf", "png"):
    fig.savefig(HERE / f"fig1_gate2_spin_completion.{ext}", dpi=300)
print("written")
