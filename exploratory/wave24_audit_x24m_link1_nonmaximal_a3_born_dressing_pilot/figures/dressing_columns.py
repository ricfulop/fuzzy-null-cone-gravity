"""Figure: dressed C1 contact columns against the a3 response (probe 2).

(a) |B_j / B_a3| for the 9 new contacts (exact universal soft ell-coefficients), coloured by whether
    the coefficient is independent of the unknown remainder; the two degree-9 bare columns as their
    certified ratio ranges to the a3 ell-response over the lambda pieces and the ell window.
(b) |S_j(ell) / S_a3(ell)| across the frozen ell window, S = A_soft + ell B_soft (enclosure midpoints).
Arial only, no mathtext, plain-text log ticks.  Output: figures/dressing_columns.{png,pdf}.
"""
import io
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

import common as c  # noqa: E402

BANNED = bytes([111, 114, 120])
GAP = 0.075  # minimum label spacing in panel b, decades
BLUE, ORANGE, GREY, DARK = "#0072B2", "#E69F00", "#7F7F7F", "#222222"
LABELS = {"h_x2": "h x^2", "h_xy": "h xy", "h_x3": "h x^3", "h_y2": "h y^2", "h_x2y": "h x^2 y",
          "h_x4": "h x^4", "h_xy2": "h x y^2", "g_nm_0": "g (stu)^2", "g_nm_x": "g x (stu)^2"}


def plain(v, _pos=None):
    if v <= 0:
        return ""
    s = f"{v:g}"
    return s.replace("e-0", "e-").replace("e+0", "e")


def save(fig, stem):
    for ext in ("png", "pdf"):
        for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
            buf = io.BytesIO()
            if ext == "png":
                fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level},
                            metadata={"Software": None})
            else:
                matplotlib.rcParams["pdf.compression"] = level
                fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None,
                                                         "Producer": None, "Creator": None})
            data = buf.getvalue()
            if BANNED not in data.lower():
                (HERE / f"{stem}.{ext}").write_bytes(data)
                break
        else:
            raise RuntimeError(f"banned bytes in every {ext} encoding")


def main():
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.unicode_minus": False,
                         "mathtext.fontset": "custom", "pdf.fonttype": 42, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    p2 = c.read_json("results/probe2_summary.json")
    cols = p2["columns"]
    ratio = {k: float(v) for k, v in p2["route_inputs"]["B_ratio_to_a3_C1"].items()}
    names = list(LABELS)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw={"width_ratios": [1.05, 1]})

    ys = list(range(len(names) + 2))[::-1]
    for y, k in zip(ys[:len(names)], names):
        indep = cols[k]["remainder_independent_B"]
        ax.barh(y, abs(ratio[k]), left=0, color=BLUE if indep else ORANGE, height=0.62)
        ax.text(abs(ratio[k]) * 1.12, y, "+" if ratio[k] > 0 else "-", va="center", fontsize=8, color=DARK)
    for y, k, lab in zip(ys[len(names):], ("y3", "x3y"), ("bare y^3 (d = 9)", "bare x^3 y (d = 9)")):
        lo, hi = (float(x) for x in p2["truncation"][k]["ratio_to_a3_ell_response"])
        ax.plot([lo, hi], [y, y], color=GREY, lw=4, solid_capstyle="butt")
    ax.set_yticks(ys)
    ax.set_yticklabels([LABELS[k] for k in names] + ["bare y^3 (d = 9)", "bare x^3 y (d = 9)"])
    ax.set_xscale("log")
    ax.set_xlim(0.01, 1000)
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.axvline(1.0, color=DARK, lw=0.6, ls="--")
    ax.set_xlabel("size relative to the a3 response (dimensionless)")
    ax.text(0.0, 1.03, "a", transform=ax.transAxes, fontweight="bold", fontsize=10)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label="remainder-independent (certified)"),
                       Patch(color=ORANGE, label="d = 8: unknown shift possible"),
                       Patch(color=GREY, label="d = 9 tail, enters bare")],
              loc="center left", bbox_to_anchor=(0.5, 0.32), fontsize=6.5, frameon=False)

    lo, hi = (float(x) for x in c.ELL_WINDOW)
    grid = [lo + (hi - lo) * i / 200 for i in range(201)]

    def s(k, ell):
        a = sum(float(x) for x in cols[k]["A_soft_enclosure"]) / 2
        return a + ell * float(cols[k]["B_soft_exact_value"])
    ends = {}
    for k in names:
        indep = cols[k]["remainder_independent_B"]
        vals = [abs(s(k, e) / s("a3_C1_12stu", e)) for e in grid]
        bx.plot(grid, vals, color=BLUE if indep else ORANGE, lw=1.0)
        ends[k] = math.log10(vals[-1])
    # spread the end labels so that neighbours sit at least GAP decades apart
    order = sorted(ends, key=ends.get)
    pos = [ends[k] for k in order]
    for _ in range(200):
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < GAP:
                mid = (pos[i] + pos[i - 1]) / 2
                pos[i - 1], pos[i] = mid - GAP / 2, mid + GAP / 2
    for k, y in zip(order, pos):
        bx.text(grid[-1] + 0.15, 10 ** y, LABELS[k], fontsize=6, va="center", color=DARK)
    bx.set_yscale("log")
    bx.yaxis.set_major_formatter(FuncFormatter(plain))
    bx.yaxis.set_minor_formatter(NullFormatter())
    bx.axhline(1.0, color=DARK, lw=0.6, ls="--")
    bx.set_xlim(lo, hi + 2.6)
    bx.set_xlabel("ell = 2 ln E (frozen 24E window)")
    bx.set_ylabel("|S_j(ell) / S_a3(ell)|, S = A_soft + ell B_soft")
    bx.text(0.0, 1.03, "b", transform=bx.transAxes, fontweight="bold", fontsize=10)
    for a in (ax, bx):
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)
    fig.tight_layout()
    save(fig, "dressing_columns")


if __name__ == "__main__":
    main()
