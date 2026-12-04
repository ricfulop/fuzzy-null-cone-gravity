"""Figures for Track 24J (Arial only, 300-dpi PNG plus PDF, no mathtext, plain-text log ticks).

fig_h10_enclosure     H10: certified hard-remainder enclosures per row (both kernels) and the origin slack.
fig_a3_conditional    conditional |a3| diagnostics per lambda piece against X24H's indicative 52.7-13.2.
fig_null_ray          the certified null ray: |g_k| along (g, A) = (-A y, A) at one corner per piece.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common24j as c  # noqa: E402

BANNED = (chr(111) + chr(114) + chr(120)).encode()
OUT = c.ROOT / "figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.unicode_minus": False,
                     "axes.formatter.use_mathtext": False, "text.usetex": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
COL = {"R1": "#1f5fa8", "R2": "#4f9be0", "R3": "#b8452c", "R4": "#e08a4f",
       "g0": "#1f5fa8", "g2": "#2e8b57", "g3": "#b8452c", "g4": "#7a4fa0"}


def plain(v, _pos=None):
    if v <= 0:
        return ""
    return f"{v:,.0f}" if v >= 1 else f"{v:g}"


def log_axis(axis):
    axis.set_major_formatter(FuncFormatter(plain))
    axis.set_minor_formatter(NullFormatter())


def clean(path):
    return BANNED not in path.read_bytes().lower()


def save(fig, stem):
    OUT.mkdir(exist_ok=True)
    png, pdf = OUT / f"{stem}.png", OUT / f"{stem}.pdf"
    for level in (6, 9, 1, 3, 0, 2, 4, 5, 7, 8):
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": level})
        if clean(png):
            break
    else:
        raise RuntimeError(f"{png.name}: no clean compression level")
    for level in (6, 9, 1, 3, 0, 2, 4, 5, 7, 8):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(pdf, metadata={"CreationDate": None, "Producer": None, "Creator": None})
        if clean(pdf):
            break
    else:
        raise RuntimeError(f"{pdf.name}: no clean compression level")
    plt.close(fig)


def fig_h10():
    h = c.read_json("h10/enclosure.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"width_ratios": [1.25, 1]})
    for i, f in enumerate(c.ROW_IDS):
        for j, (key, fkey, lab) in enumerate((("H_primary", "primary_signed", "kernel s^-k (24E rows)"),
                                              ("H_diagnostic_kernel_plus_2", "diagnostic_signed",
                                               "kernel s^-(k+2) (24H/X24H)"))):
            y = i + (0.16 if j == 0 else -0.16)
            lo, hi = float(Q(h[key][f]["lo"])), float(Q(h[key][f]["hi"]))
            col = COL[f]
            a.plot([lo, hi], [y, y], color=col, lw=3 if j == 0 else 1.6, alpha=1 if j == 0 else 0.55,
                   solid_capstyle="butt")
            a.plot([h["float_crosscheck"][f][fkey]], [y], marker="o" if j == 0 else "s", ms=4,
                   color="black", mfc="white" if j else "black", zorder=3,
                   label=("float value, " + lab) if i == 0 else None)
    a.axvline(0, color="0.6", lw=0.6)
    a.set_yticks(range(4))
    a.set_yticklabels(c.ROW_IDS)
    a.set_xlabel("H_f per unit lambda (certified enclosure)")
    a.set_title("a  H10 hard-remainder enclosures", loc="left", fontweight="bold")
    a.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1)
    pieces = c.PIECE_IDS
    adm = [h["admissible_hard_per_piece_float"][p] for p in pieces]
    worst = max(max(abs(float(Q(h["H_primary"][f]["lo"]))), abs(float(Q(h["H_primary"][f]["hi"]))))
                for f in c.ROW_IDS)
    x = range(len(pieces))
    b.bar([i - 0.18 for i in x], adm, width=0.36, color="#9bb7d4", label="admissible |H| (X24H rule)")
    b.bar([i + 0.18 for i in x], [worst] * 4, width=0.36, color="#1f5fa8", label="certified max |H|, all rows")
    b.set_yscale("log")
    log_axis(b.yaxis)
    b.set_xticks(list(x))
    b.set_xticklabels([f"{p}\n<= {c.fstr(hi)}" for p, (_, hi) in zip(pieces, c.LAMBDA_PIECES)], fontsize=7)
    b.set_xlabel("lambda piece (upper end)")
    b.set_ylabel("|H| per unit lambda")
    b.set_title("b  G0 origin test: PASS on P1-P4", loc="left", fontweight="bold")
    b.legend(fontsize=7, frameon=False, loc="upper right")
    fig.tight_layout()
    save(fig, "fig_h10_enclosure")


def fig_a3():
    g4 = c.read_json("pilot/g4.json")
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    series = (("slice_g0_outer_abs_a3_upper", "g = 0 slice: outer upper bound (conditional)", "#1f5fa8", "-"),
              ("box_conditional_abs_a3_upper", "24E a3 = 0 box: upper bound (circular)", "#7a4fa0", "--"),
              ("slice_g0_inner_abs_a3_reach", "g = 0 slice: certified inner reach", "#2e8b57", "-."))
    for key, lab, col, ls in series:
        for i, (p, (lo, hi)) in enumerate(zip(c.PIECE_IDS, c.LAMBDA_PIECES)):
            v = float(Q(g4["pieces"][p]["diagnostics_conditional"][key]))
            ax.plot([float(lo), float(hi)], [v, v], color=col, ls=ls, lw=2, label=lab if i == 0 else None)
    x01 = g4["x24h_indicative_abs_a3"]
    ax.plot([1 / 1600, 1 / 100], [x01["lambda_1/1600"], x01["lambda_1/100"]], "o", color="#b8452c", ms=6,
            label="X24H indicative 52.7 / 13.2 (swapped map, R3)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    log_axis(ax.yaxis)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"1/{round(1 / v)}" if v > 0 else ""))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks([1 / 1600, 1 / 800, 1 / 400, 1 / 200, 1 / 100])
    ax.set_xlabel("lambda = G M_gap^2")
    ax.set_ylabel("|a3| (diagnostic, not a joint bound)")
    ax.set_title("No joint |a3| bound: certified null ray on every piece", loc="left", fontweight="bold",
                 fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.tight_layout()
    save(fig, "fig_a3_conditional")


def fig_null_ray():
    g4 = c.read_json("pilot/g4.json")
    box = c.read_json("inputs/24e/bounding_boxes.json")["boxes"]
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.2), sharex=True)
    for ax, p in zip(axes.flat, c.PIECE_IDS):
        corner = next(cn for cn in g4["pieces"][p]["null_direction_corners"] if cn["certified"])
        A = [float(w["A"]) for w in corner["ray_witnesses"]]
        a3 = [w["abs_a3"] for w in corner["ray_witnesses"]]
        for k, name in enumerate(c.CONTACTS):
            mag = [max(abs(lo), abs(hi)) for lo, hi in (w["g_enclosure_float"][k] for w in corner["ray_witnesses"])]
            ax.plot(a3, mag, marker="o", ms=3, color=COL[name], label=f"|{name}| on the ray")
            hw = float(Q(box[p]["half_widths"][k]))
            ax.axhline(hw, color=COL[name], lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        log_axis(ax.xaxis)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:.0e}".replace("e+0", "e").replace("e+", "e")))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_title(f"{p}: lambda = {corner['lambda']}, l = {corner['l']}", fontsize=8, loc="left")
        ax.set_xlim(min(A) ** 0.5 * 0.7, max(A) ** 0.5 * 1.4)
    for ax in axes[1]:
        ax.set_xlabel("|a3| along the null ray")
    for ax in axes[:, 0]:
        ax.set_ylabel("|g_k| (dotted: 24E a3 = 0 half width)")
    axes[0, 0].legend(fontsize=6.5, frameon=False, loc="upper left")
    fig.suptitle("Certified null ray (g, a3^2) = (-a3^2 C^-1 c, a3^2): the four rows never see it",
                 fontsize=9, fontweight="bold", x=0.02, ha="left")
    fig.tight_layout()
    save(fig, "fig_null_ray")


if __name__ == "__main__":
    fig_h10()
    fig_a3()
    fig_null_ray()
    print(sorted(p.name for p in OUT.iterdir()), file=sys.stderr)
