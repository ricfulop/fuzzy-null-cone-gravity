"""Render the exact benchmark counts in vector PDF and 300-dpi PNG."""

from io import BytesIO

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt


def render(data):
    font_path = font_manager.findfont(
        font_manager.FontProperties(family="Arial"), fallback_to_default=False,
    )
    if font_manager.FontProperties(fname=font_path).get_name() != "Arial":
        raise RuntimeError("Install Arial or make the existing Arial available to Matplotlib")

    settings = {
        "font.family": ["Arial"], "font.size": 8.5, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.labelcolor": "#1c2b39", "text.color": "#1c2b39",
        "xtick.color": "#1c2b39", "ytick.color": "#1c2b39", "axes.unicode_minus": False,
    }
    with plt.rc_context(settings):
        fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.55))
        fig.subplots_adjust(left=.17, right=.97, bottom=.23, top=.91, wspace=.78)
        visible = data["visible"]
        pair = data["pair"]
        panels = (
            (("Families", "Mirror families", "Higgs pairs", "Extra U(1)"),
             (visible["h1_V_quotient"], visible["h2_V_quotient"],
              visible["higgs_pairs"], visible["extra_massless_U1"]),
             (0, 1, 2, 3), "Visible multiplicity", "#197982"),
            (("Complex structure", "Atiyah-lifted", "Atiyah kernel"),
             (pair["atiyah_tangent_dimension"], pair["atiyah_rank_combined"],
              pair["atiyah_tangent_dimension"]-pair["atiyah_rank_combined"]),
             (0, 3, 6, 9, 12), "Complex dimension", "#315c9b"),
        )
        for i, (ax, (labels, values, ticks, xlabel, color)) in enumerate(zip(axes, panels)):
            pos = list(range(len(labels)))
            ax.barh(pos, values, color=color, height=.52)
            ax.set_yticks(pos, labels)
            ax.invert_yaxis()
            ax.tick_params(axis="y", length=0, pad=4)
            ax.set_xticks(ticks)
            ax.set_xlim(0, ticks[-1]+.65)
            ax.set_xlabel(xlabel, labelpad=7)
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#e0e6ec", linewidth=.55)
            ax.text(-.06, 1.01, "ab"[i], transform=ax.transAxes, fontsize=9, weight="bold")
            for y, count in zip(pos, values):
                ax.annotate(str(count), (count, y), xytext=(3, 0), textcoords="offset points",
                            va="center", fontsize=8)
        rendered = {}
        for fmt in ("png", "pdf"):
            buffer = BytesIO()
            metadata = {"CreationDate": None, "ModDate": None} if fmt == "pdf" else {}
            fig.savefig(buffer, format=fmt, dpi=300, metadata=metadata)
            rendered[f"summary.{fmt}"] = buffer.getvalue()
        plt.close(fig)
    return rendered
