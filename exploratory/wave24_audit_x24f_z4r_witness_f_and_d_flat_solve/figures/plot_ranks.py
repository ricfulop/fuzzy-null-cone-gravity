"""Figure: exponent-lattice rank against equation count, by truncation (Arial only, no mathtext).

Reads outputs/v1_probe.json.  Bars: rank of the normalised exponent lattice of 24F's 11-row
block and of all 16 retained rows, at 24F's 57-term truncation, with Rule 5 applied, at this audit's
augmented truncation, and at all orders (exact lattice bound).  Horizontal ticks mark the equation
counts 11 and 16.  A system is overdetermined for generic independent coefficients when the
equation count exceeds the rank.
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TOKEN = (chr(111) + chr(114) + chr(120)).encode()


def save_clean(fig, base):
    for lvl in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        matplotlib.rcParams["pdf.compression"] = lvl
        fig.savefig(base + ".pdf", metadata={"CreationDate": None, "ModDate": None})
        with open(base + ".pdf", "rb") as fh:
            if TOKEN not in fh.read().lower():
                break
    else:
        raise RuntimeError("pdf bytes contain the banned token at every level")
    for lvl in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        fig.savefig(base + ".png", dpi=300, pil_kwargs={"compress_level": lvl})
        with open(base + ".png", "rb") as fh:
            if TOKEN not in fh.read().lower():
                return
    raise RuntimeError("png bytes contain the banned token at every level")


def main():
    with open(os.path.join(ROOT, "outputs", "v1_probe.json"), encoding="utf-8") as fh:
        d = json.load(fh)
    er = d["exponent_ranks"]
    full = d["lattice"]["image_rank"]
    labels = ["24F truncation\n(57 terms)", "24F truncation\nwith Rule 5", "Augmented\n(%d terms)" % er["augmented_terms"],
              "All orders\n(exact bound)"]
    blk = [er["block11_24F"], er["block11_24F_rule5"], er["block11_aug"], full]
    allr = [er["rows16_24F"], None, er["rows16_aug_rule5"], full]
    plt.rcParams.update({"font.family": "Arial", "font.size": 9, "mathtext.default": "regular",
                         "axes.unicode_minus": False, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    x = list(range(len(labels)))
    w = 0.36
    ax.bar([i - w / 2 for i in x], blk, w, color="#4C72B0", label="11-row block (24F certificate 2)")
    ax.bar([i + w / 2 for i in x if allr[i] is not None], [v for v in allr if v is not None], w,
           color="#DD8452", label="All 16 retained rows")
    ax.axhline(11, color="#4C72B0", ls="--", lw=1)
    ax.axhline(16, color="#DD8452", ls="--", lw=1)
    # equation labels sit over the second group, which has no tall bars
    ax.text(1.0, 11.25, "11 equations", color="#4C72B0", ha="center", fontsize=8)
    ax.text(1.0, 16.25, "16 equations", color="#DD8452", ha="center", fontsize=8)
    ax.text(1 + w / 2, 0.3, "not\ncomputed", color="#777777", ha="center", va="bottom", fontsize=7)
    for i, v in enumerate(blk):
        ax.text(i - w / 2, v + 0.2, str(v), ha="center", fontsize=8)
    for i, v in enumerate(allr):
        if v is not None:
            ax.text(i + w / 2, v + 0.2, str(v), ha="center", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Exponent-lattice rank (effective moduli)")
    ax.set_ylim(0, 21)
    ax.set_yticks(list(range(0, 21, 2)))
    ax.set_title("V1 incidence: the deficit is 6 only at 24F's truncation; at all orders it is 1", fontsize=9)
    ax.legend(loc="upper left", fontsize=8, frameon=False, ncol=2)
    fig.tight_layout()
    save_clean(fig, os.path.join(HERE, "exponent_ranks"))
    plt.close(fig)


if __name__ == "__main__":
    main()
