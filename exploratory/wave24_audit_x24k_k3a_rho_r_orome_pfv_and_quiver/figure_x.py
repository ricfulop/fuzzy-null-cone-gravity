"""One audit figure (Arial only, 300-dpi PNG plus PDF, no mathtext).

Left: neutral rank at orome rays 82, 86, 87 under the four condenser supplies,
against the required h11 - r. Right: the image-pair FI cap against the Picard
rank r for P2, F0 and dP1..dP8.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
BANNED = bytes([111, 114, 120])
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]   # validated categorical slots 1-4, fixed order
TEXT, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
SUPPLIES = [("per_target", "per target", "o"), ("per_target_cf_deleted", "per target, D_cf deleted", "s"),
            ("all_three", "all three marks out", "^"), ("all_three_cf_deleted", "all three, D_cf deleted", "D")]


def style():
    plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "text.usetex": False, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlesize": 10,
                         "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False})


def save(fig, stem):
    out = {}
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        pdf = HERE / "figures" / f"{stem}.pdf"
        fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None, "Producer": None})
        if BANNED not in pdf.read_bytes().lower():
            out["pdf_compression"] = level
            break
    else:
        raise RuntimeError("no clean PDF compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        png = HERE / "figures" / f"{stem}.png"
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": level}, metadata={"Software": None})
        if BANNED not in png.read_bytes().lower():
            out["png_compress_level"] = level
            break
    else:
        raise RuntimeError("no clean PNG compression level")
    return out


def main():
    style()
    st = json.loads((HERE / "outputs/stencil_ranks.json").read_text())
    q = json.loads((HERE / "outputs/quiver_lemma.json").read_text())
    tg = st["stencil"]["orome_AdS"]["targets"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.05, 1]})
    marks = ["82", "86", "87"]
    for k, (key, label, marker) in enumerate(SUPPLIES):
        xs = [i + (k - 1.5) * 0.14 for i in range(len(marks))]
        ys = [tg[m]["ranks"][key]["neutral_rank"] for m in marks]
        ax.plot(xs, ys, linestyle="none", marker=marker, markersize=6.5, color=SERIES[k], label=label,
                markeredgecolor="white", markeredgewidth=1.0, zorder=3)
    for i, m in enumerate(marks):
        req = tg[m]["required_neutral"]
        ax.plot([i - 0.32, i + 0.32], [req, req], color=TEXT, linewidth=2, zorder=2,
                label="required: h11 - r" if i == 0 else None)
        ax.annotate(str(req), (i + 0.34, req), va="center", fontsize=8, color=TEXT)
    ax.set_xticks(range(3), [f"ray {m}\n{tg[m]['surface']}, r = {tg[m]['picard_rank_r']}" for m in marks])
    ax.set_xlim(-0.5, 2.6)
    ax.set_ylim(84.9, 91.2)
    ax.set_ylabel("neutral rank of retained condensers")
    ax.set_title("A. Orome stencil, both chambers", loc="left")
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="lower left", fontsize=7, frameon=False, ncol=2, columnspacing=1.0, handletextpad=0.4)
    surf = q["surfaces"]
    names = [s["surface"] for s in surf]
    x = range(len(names))
    bx.plot(x, [s["picard_rank_r"] for s in surf], color=SERIES[1], marker="s", linewidth=2, markersize=6,
            label="needed: r = Picard rank", markeredgecolor="white", markeredgewidth=1.0)
    bx.plot(x, [s["image_pair_cap"] for s in surf], color=SERIES[0], marker="o", linewidth=2, markersize=6,
            label="cap: unitary image pairs", markeredgecolor="white", markeredgewidth=1.0)
    ok = [i for i, s in enumerate(surf) if s["cap_meets_r"]]
    bx.axvspan(min(ok) - 0.4, max(ok) + 0.4, color="#eef5fd", zorder=0)
    bx.annotate("cap meets r", (max(ok) / 2, 8.3), ha="center", fontsize=8, color=TEXT)
    for m in ("dP2", "dP3"):
        i = names.index(m)
        bx.annotate(f"{surf[i]['image_pair_cap']} < {surf[i]['picard_rank_r']}", (i, surf[i]["image_pair_cap"] - 0.85),
                    ha="center", fontsize=7.5, color=TEXT)
    bx.set_xticks(list(x), names, rotation=0, fontsize=8)
    bx.set_ylim(0, 9.5)
    bx.set_ylabel("independent FI directions")
    bx.set_title("B. Orientifold FI cap at S", loc="left")
    bx.yaxis.grid(True, color=GRID, linewidth=0.8)
    bx.set_axisbelow(True)
    bx.legend(loc="lower right", fontsize=7, frameon=False)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    info = save(fig, "stencil_and_fi_cap")
    plt.close(fig)
    return info


if __name__ == "__main__":
    print(main())
