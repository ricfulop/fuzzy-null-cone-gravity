"""Figure: (a) the forced folding of the affine A4 diagram, (b) the tau window.

Every plotted number is read from results/t1_involution.json and
results/t4_tau_window.json.  Arial only, no mathtext; 300-dpi PNG plus PDF.
Compressed bytes are re-saved at other compression levels until the banned
three-byte token is absent.
"""
import math
import os
from fractions import Fraction as Fr

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from common import BANNED, ROOT, read_json  # noqa: E402

FIG = os.path.join(ROOT, "figures")
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.unicode_minus": False, "text.usetex": False, "svg.fonttype": "none",
    "axes.spines.top": False, "axes.spines.right": False,
})
BLUE, ORANGE, GREY, GREEN = "#0072B2", "#E69F00", "#555555", "#009E73"


def clean_save(fig, stem):
    tok = BANNED.encode()
    for kind in ("png", "pdf"):
        path = os.path.join(FIG, stem + "." + kind)
        for lvl in (6, 9, 8, 7, 5, 4, 3, 2, 1):
            if kind == "png":
                fig.savefig(path, dpi=300, pil_kwargs={"compress_level": lvl},
                            metadata={"Software": None})
            else:
                plt.rcParams["pdf.compression"] = lvl
                fig.savefig(path, metadata={"Creator": None, "Producer": None, "CreationDate": None})
            with open(path, "rb") as fh:
                data = fh.read().lower()
            if tok not in data:
                break
        else:
            raise RuntimeError("could not save %s without the banned token" % path)


def main():
    inv = read_json("t1_involution.json")["components"]
    tw = read_json("t4_tau_window.json")
    perm = inv["beta4_permutation_k_to"]
    k_tau = inv["k_tau"]
    os.makedirs(FIG, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1, 1.25]})

    # (a) 5-cycle with the reflection
    ang = {k: math.pi / 2 - 2 * math.pi * k / 5 for k in range(5)}
    pos = {k: (math.cos(a), math.sin(a)) for k, a in ang.items()}
    colours = {}
    for k in range(5):
        colours[k] = GREEN if perm[k] == k else (BLUE if min(k, perm[k]) == 0 else ORANGE)
    for k in range(5):
        a, b = pos[k], pos[(k + 1) % 5]
        ax1.plot([a[0], b[0]], [a[1], b[1]], color=GREY, lw=1.2, zorder=1)
    for k in range(5):
        ax1.scatter(*pos[k], s=420, color=colours[k], zorder=2, edgecolor="black", lw=0.6)
        ax1.text(*pos[k], "C%d" % k, ha="center", va="center", color="white",
                 fontsize=8, fontweight="bold", zorder=3)
    for k in range(5):
        j = perm[k]
        if k < j:
            a, b = pos[k], pos[j]
            ax1.annotate("", xy=(b[0] * 0.78, b[1] * 0.78), xytext=(a[0] * 0.78, a[1] * 0.78),
                         arrowprops=dict(arrowstyle="<->", color=colours[k], lw=1.0,
                                         connectionstyle="arc3,rad=0.25"))
    fx = [k for k in range(5) if perm[k] == k][0]
    ax1.plot([1.35 * pos[fx][0], -1.35 * pos[fx][0]], [1.35 * pos[fx][1], -1.35 * pos[fx][1]],
             ls="--", color=GREEN, lw=0.8)
    ax1.text(pos[0][0], pos[0][1] + 0.22, "zero section", ha="center", fontsize=7)
    ax1.text(pos[k_tau][0] - 0.05, pos[k_tau][1] - 0.27, "second section", ha="center", fontsize=7)
    ax1.text(-1.45, -1.48, "orbits {0,3}, {1,2}, {4}: folded rank 2", fontsize=7)
    ax1.set_xlim(-1.5, 1.5)
    ax1.set_ylim(-1.55, 1.45)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.text(-0.02, 1.0, "a", transform=ax1.transAxes, fontsize=10, fontweight="bold", va="top")

    # (b) tau window on the t = 2 ray of the invariant Kahler cone
    pts = tw["window_points"]
    t = Fr(pts["25"]["t"])
    a_vals = [Fr(i, 4) for i in range(8, 61)]
    tau = [float(t * t + a * t) for a in a_vals]
    lo, hi = tw["window"]
    ax2.axhspan(lo, hi, color=ORANGE, alpha=0.25, lw=0)
    ax2.plot([float(a) for a in a_vals], tau, color=BLUE, lw=1.4)
    for key in ("24", "25", "26"):
        ax2.scatter(float(Fr(pts[key]["a"])), float(Fr(pts[key]["tau_Sv"])), s=14, color="black", zorder=3)
    ax2.axvline(float(2 * tw["stretch_c"]), color=GREY, ls=":", lw=0.9)
    ax2.text(2.2, 31.0, "unit-stretch edge a = 2", fontsize=7, color=GREY)
    ax2.text(12.6, 24.4, "window 24 to 26", fontsize=7)
    ax2.set_xlabel("P1 area a (string units), with t = 2")
    ax2.set_ylabel("tau of the quotient GUT surface")
    ax2.set_xlim(1.5, 15.5)
    ax2.set_ylim(0, 36)
    ax2.text(-0.16, 1.0, "b", transform=ax2.transAxes, fontsize=10, fontweight="bold", va="top")
    fig.tight_layout()
    clean_save(fig, "g05_folding_and_window")
    plt.close(fig)
    return [os.path.join("figures", "g05_folding_and_window." + e) for e in ("png", "pdf")]


if __name__ == "__main__":
    print(main())
