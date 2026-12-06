"""Deterministic Arial-only PDF and 300 dpi PNG."""
import io

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, ticker


def figures(gem):
    font_manager.findfont(font_manager.FontProperties(family="Arial"),
                          fallback_to_default=False)
    config = {"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
              "axes.spines.top": False, "axes.spines.right": False,
              "axes.unicode_minus": False, "axes.labelcolor": "#20252b",
              "xtick.color": "#20252b", "ytick.color": "#20252b",
              "legend.frameon": False}
    with plt.rc_context(config):
        fig, (energy, width) = plt.subplots(1, 2, figsize=(7.6, 3.15))
        fig.subplots_adjust(left=.105, right=.97, bottom=.18, top=.89, wspace=.38)
        for order, color, shape, dx in ((3, "#1d5c88", "o", -.10), (4, "#ae421e", "s", .10)):
            xs, fs, rs = [], [], []
            for row in gem["by_dimension"]:
                lowest = row[f"order{order}"]["lowest_window"]
                if lowest:
                    xs.append(row["d"]+dx)
                    fs.append(float(lowest[1]["f"]))
                    rs.append(lowest[1]["plateau"]["radius"])
            energy.scatter(xs, fs, c=color, marker=shape, label=f"Order {order}", zorder=3)
            width.scatter(xs, rs, c=color, marker=shape, zorder=3)
        width.axhline(.05, c="#5e646b", linestyle="--", linewidth=.8, label="Frozen width threshold")
        width.yaxis.set_major_locator(ticker.MultipleLocator(.01))
        energy.set_ylabel("Free-energy density")
        width.set_ylabel("Log-covariance plateau radius")
        for letter, ax in zip(("a", "b"), (energy, width)):
            ax.text(-.23, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold")
            ax.set_xticks(range(2, 8), [f"SO({d})" for d in range(2, 8)])
            ax.set_xlim(1.55, 7.45)
            ax.grid(axis="y", color="#e0e2e4", linewidth=.6, zorder=0)
            ax.legend(loc="lower right" if ax is energy else "upper right", fontsize=8)
        margin = max(.055, width.get_ylim()[1])
        width.set_ylim(0, margin)
        outputs = {}
        for extension in ("png", "pdf"):
            buffer = io.BytesIO()
            metadata = {"CreationDate": None, "ModDate": None,
                        "Creator": "Wave 26 Track 2C"} if extension == "pdf" else {"Software": "Wave 26 Track 2C"}
            fig.savefig(buffer, format=extension, dpi=300, metadata=metadata)
            outputs[f"summary.{extension}"] = buffer.getvalue()
        plt.close(fig)
    return outputs
