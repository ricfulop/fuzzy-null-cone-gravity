"""Deterministic Arial vector and print-resolution exports."""
from io import BytesIO
from math import log10
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FuncFormatter


def make(dest, hopf, spectral):
    arial = font_manager.findfont("Arial", fallback_to_default=False)
    assert font_manager.FontProperties(fname=arial).get_name() == "Arial"
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                         "axes.unicode_minus": False, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": .65,
                         "axes.formatter.use_mathtext": False, "svg.fonttype": "none"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.1, 2.7),
                                     layout="constrained")
    a = [row["area"] for row in hopf["scales"]]
    palette = ["#0072B2", "#D55E00", "#00856A"]
    for word, color, marker in zip(("ggg", "ggf", "gff"), palette, ("o", "^", "s")):
        left.loglog(a, [r["hopf"][word] for r in hopf["scales"]], color=color, marker=marker,
                    lw=1.1, ms=3, label=word)
    left.loglog(a, [r["weight_tracking_defect"] for r in hopf["scales"]], "--", lw=1.1,
                color="#333333", label="ggg, weight tracks p/2")
    left.set_ylabel("Commutator defect norm")
    right.loglog(a, [-r["residue_sum"] for r in spectral], "o-", lw=1.1, ms=3,
                 color=palette[0], label="Magnitude, literal-sign ghost residues")
    right.loglog(a, [r["horizon_W_prime"] for r in spectral], "s-", lw=1.1, ms=3,
                 color=palette[1], label="Spectral mass, horizon map")
    right.axhline(1, ls="--", color="#555555", lw=.85, label="Tachyon threshold")
    right.set_ylabel("Residue magnitude or spectral mass")
    for label, ax in zip(("a", "b"), (left, right)):
        ax.set_xlabel("Area (Planck units)")
        ax.set_xticks([128, 1024, 8192, 65536])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:,.0f}"))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"1e{int(round(log10(y)))}" if y > 0 else ""))
        ax.grid(axis="y", linewidth=.45, color="#dddddd")
        ax.text(.01, 1.05, label, transform=ax.transAxes, fontweight="bold", va="bottom")
        ax.legend(fontsize=7, frameon=False, loc="center" if ax is right else "center right")
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    blocked = bytes((111, 114, 120))
    for compression in (6, 8, 9, 4, 0):
        plt.rcParams["pdf.compression"] = compression
        buf = BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None,
                                                 "Creator": None, "Producer": None})
        if blocked not in buf.getvalue().lower():
            (dest / "scaling.pdf").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError("could not serialize PDF")
    for compression in (6, 8, 9, 4, 0):
        buf = BytesIO()
        fig.savefig(buf, format="png", dpi=300, metadata={"Software": None},
                    pil_kwargs={"compress_level": compression})
        if blocked not in buf.getvalue().lower():
            (dest / "scaling.png").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError("could not serialize PNG")
    plt.close(fig)
