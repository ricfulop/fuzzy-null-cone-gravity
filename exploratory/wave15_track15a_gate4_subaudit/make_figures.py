"""Figure for the Track 15A Gate 4 sub-audit (reads only this folder's result JSONs).

(a) Visible Higgs-doublet pairs and colour-triplet pairs from H^1(wedge^2 V*) for the (3,4)
    branch at each Wilson-line choice k, under the paper's +2 ntilde twist and the
    determinant-consistent -2 ntilde twist (cohomology_results.json).
(b) Phase-1 distance / |b| of each right-hand side to main's Attack 1 cone on three grids
    (sdp_results.json); exact Farkas certificates exist only for the g0 = 50 control.
Arial only, Type 42 fonts, no mathtext, plain-text log tick labels.
Usage: python3 make_figures.py
"""
import json
from math import log10
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
    "text.usetex": False, "axes.spines.top": False, "axes.spines.right": False,
})


def plain_log(v, _pos):
    return f"1e{int(round(log10(v)))}" if v > 0 else ""


def main():
    coh = json.loads((HERE / "cohomology_results.json").read_text())["branch_34"]
    sdp = json.loads((HERE / "sdp_results.json").read_text())["grids"]
    OUT.mkdir(exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw={"width_ratios": [1.35, 1.0]})

    ks = list(range(1, 12))
    plus, minus = coh["per_k_paper_rule"], coh["per_k_consistent_rule"]
    w = 0.2
    cols = {"pd": "#1f4e79", "pt": "#8fb3d9", "md": "#b35806", "mt": "#f1a340"}
    ax1.bar([k - 1.5 * w for k in ks], [plus[str(k)][0] for k in ks], w, color=cols["pd"], label="+2 twist: doublet pairs")
    ax1.bar([k - 0.5 * w for k in ks], [plus[str(k)][1] for k in ks], w, color=cols["pt"], label="+2 twist: triplet pairs")
    ax1.bar([k + 0.5 * w for k in ks], [minus[str(k)][0] for k in ks], w, color=cols["md"], label="-2 twist: doublet pairs")
    ax1.bar([k + 1.5 * w for k in ks], [minus[str(k)][1] for k in ks], w, color=cols["mt"], label="-2 twist: triplet pairs",
            hatch="////", edgecolor="white", linewidth=0)
    ax1.axvspan(3.55, 4.45, color="0.9", zorder=0)
    ax1.text(4.0, 1.28, "Gate 4 choice k = 4", ha="center", va="bottom", fontsize=6.5)
    ax1.set_xticks(ks)
    ax1.set_yticks([0, 1])
    ax1.set_ylim(0, 1.45)
    ax1.set_xlabel("Wilson-line choice k (Z12 character)")
    ax1.set_ylabel("vectorlike pairs from H1(wedge2 V*)")
    ax1.legend(loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(1.0, 1.16))
    ax1.text(-0.12, 1.08, "a", transform=ax1.transAxes, fontsize=10, fontweight="bold")

    grids = ["R6_gate4grid", "R8_gate4fine", "R8_default"]
    labels = ["R6 (Gate 4 grid)", "R8 (Gate 4 fine)", "R8 (main default)"]
    series = [("het_gate4", "heterotic, Gate 4 RHS (no dilaton)", "o", "#1f4e79"),
              ("het_with_dilaton", "heterotic + massless dilaton (main)", "s", "#b35806"),
              ("typeII", "type II tree", "^", "#5e3c99"),
              ("g0_50", "g0 = 50 control (exact Farkas: outside)", "D", "#444444")]
    for j, (key, lab, mk, c) in enumerate(series):
        xs = [i + (j - 1.5) * 0.12 for i in range(3)]
        ys = [sdp[g]["variants"][key]["phase1_relative"] for g in grids]
        ax2.plot(xs, ys, mk, color=c, ms=4.5, label=lab, linestyle="none")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-10, 1e0)
    ax2.yaxis.set_major_locator(FixedLocator([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0]))
    ax2.yaxis.set_minor_locator(NullLocator())
    ax2.yaxis.set_major_formatter(FuncFormatter(plain_log))
    ax2.set_xticks(range(3))
    ax2.set_xticklabels(labels)
    ax2.set_xlim(-0.5, 2.5)
    ax2.set_ylabel("phase-1 distance / |b| (dimensionless)")
    ax2.text(1.0, 2.5e-7, "tree points: no exact certificate either way", ha="center", fontsize=6.5)
    ax2.legend(loc="lower left", frameon=False, bbox_to_anchor=(0.0, 0.40))
    ax2.text(-0.16, 1.08, "b", transform=ax2.transAxes, fontsize=10, fontweight="bold")

    fig.tight_layout()
    for ext, kw in (("pdf", {}), ("png", {"dpi": 160})):
        fig.savefig(OUT / f"gate4_subaudit.{ext}", **kw)
    print("wrote", OUT / "gate4_subaudit.pdf", OUT / "gate4_subaudit.png")


if __name__ == "__main__":
    main()
