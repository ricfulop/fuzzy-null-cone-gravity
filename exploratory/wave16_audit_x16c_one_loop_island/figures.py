"""Audit X16C figure: spin extension of 16C's outside separators, bracket anatomy, Bessel-tail share.

Arial only, no mathtext, 300-dpi PNG plus PDF. Reads results/*.json only.
"""
from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator  # noqa: E402

import x16c_exact as X  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "mathtext.default": "regular"})
INK, MUTED, GRID = "#1f2328", "#6e7781", "#d0d7de"
COLORS = ["#0969da", "#cf222e", "#1a7f37", "#8250df"]


def load(name):
    return json.loads((X.HERE / "results" / name).read_text())


def plain_log(ax, ticks, axis="y"):
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    if axis == "y":
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(fmt)
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_formatter(NullFormatter())
    else:
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(fmt)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())


def main():
    ext = load("probe1_spin_extension.json")["support"]
    rep = load("probe2_replay.json")["brackets"]
    tail = load("probe1_notail.json")["tail_usage"]
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.8), gridspec_kw=dict(wspace=0.68))

    ax = axes[0]
    labels = {"0": "ray (0,4,0,0)", "6": "ray (0,0,4,0)", "12": "ray (0,-4,0,0)", "18": "ray (0,0,-4,0)"}
    js = [600] + [r["J_max"] for r in ext["extension"]]
    for c, key in zip(COLORS, ("0", "6", "12", "18")):
        vals = [1.0] + [r["rays"][key]["t_star_over_16c_outside"] for r in ext["extension"]]
        ax.plot(js, vals, "-o", color=c, ms=2.6, lw=1.1, label=labels[key])
    ax.axhline(1.0, color=MUTED, lw=0.8, ls="--")
    ax.axvspan(1500, 2450, color=GRID, alpha=0.5, lw=0)
    ax.text(1540, 1.15, "p-quadrature\nunder-resolved", fontsize=6.5, color=MUTED, va="bottom")
    ax.scatter([1200], [1.0], marker="*", s=70, color=INK, zorder=5)
    ax.annotate("exact witness at the 16C\noutside point, all J up to 1200", xy=(1200, 1.0), xytext=(640, 3.3), fontsize=7,
                color=INK, arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
    ax.set_xlabel("spin cutoff J_max (all spins kept)")
    ax.set_ylabel("separator crossing / 16C outside endpoint")
    ax.set_title("a  16C outside separators vs spins", loc="left", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")
    ax.set_xlim(560, 2450)

    ax = axes[1]
    rays = rep["all_rays_screen"]
    idx = list(range(len(rays)))
    ax.scatter(idx, [r["inside"] / r["screen_crossing"] for r in rays], s=10, color=COLORS[2], label="inside endpoint (0.980)")
    ax.scatter(idx, [r["screened_outside"] / r["screen_crossing"] for r in rays], s=10, marker="s", color=COLORS[0],
               label="screened outside (1.000)")
    ax.scatter(idx, [r["moment_outside"] / r["screen_crossing"] for r in rays], s=10, marker="^", color=COLORS[1],
               label="moment outside (J to 600)")
    ax.set_yscale("log")
    plain_log(ax, [0.5, 1, 10, 100, 1000])
    ax.set_ylim(0.5, 2000)
    ax.set_xlabel("boundary ray index")
    ax.set_ylabel("radius / wave-screen crossing")
    ax.set_title("b  what 16C's 2.02% brackets bracket", loc="left", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=6.2, loc="lower left", bbox_to_anchor=(0.0, 0.1))

    ax = axes[2]
    names = list(tail)
    short = [n.split("/")[-1].replace(".json", "").replace("scan_", "") for n in names]
    vals = [tail[n]["tail_share_B2_max"] for n in names]
    ax.barh(range(len(vals)), vals, color=COLORS[3], height=0.7)
    ax.set_yticks(range(len(vals)))
    ax.set_yticklabels(short, fontsize=5.6)
    ax.invert_yaxis()
    ax.axvline(1.0, color=MUTED, lw=0.8, ls="--")
    ax.set_xlabel("Bessel-tail share of largest B2 row")
    ax.set_title("c  uncapped surrogate in 16C witnesses", loc="left", fontsize=9, color=INK)
    for a in axes:
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=7)
    out = X.HERE / "figures" / "x16c_audit"
    fig.savefig(str(out) + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(str(out) + ".pdf", bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
