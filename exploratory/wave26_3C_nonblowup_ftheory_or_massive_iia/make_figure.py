"""Summary figure for the exact obstruction calculations."""

from collections import Counter
from fractions import Fraction
import os
from pathlib import Path


def make_figure(results, destination):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager
    from matplotlib import pyplot as plt

    default_font = "/System/Library/Fonts/Supplemental/Arial.ttf"
    if (path := Path(os.environ.get("ARIAL_FONT", default_font))).is_file():
        font_manager.fontManager.addfont(path)
    if font_manager.FontProperties(fname=font_manager.findfont(
        "Arial", fallback_to_default=False
    )).get_name() != "Arial":
        raise RuntimeError("Arial required")
    plt.rcParams.update({
        "font.family": "Arial", "pdf.fonttype": 42, "pdf.use14corefonts": False,
        "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelcolor": "#233241", "text.color": "#233241", "axes.formatter.use_mathtext": False,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.75, 2.65),
                                     gridspec_kw={"width_ratios": [1, 1.05]})
    fig.subplots_adjust(left=.12, right=.96, bottom=.24, top=.84, wspace=.83)
    samples = results["type_iia"]["bianchi"]
    x = [float(Fraction(row["m_over_tilde_m"])) for row in samples]
    y = [float(Fraction(row["gs_j3_over_ReOmega_tilde_m_squared"])) for row in samples]
    left.plot(x, y, "o-", color="#0072B2", linewidth=1.25, markersize=4)
    left.axhline(-10, color="0.45", linewidth=.6, linestyle="dashed")
    left.set(xlabel="Mass ratio m / m-tilde",
             ylabel="Normalized source coefficient", xticks=[0, .5, 1, 1.5, 2])
    counts = Counter(
        "Hypercharge kernel" if row["checks"]["three_generation_sm"]["grade"] == "FAIL"
        else "Non-flat locus" if "Picard-one" in row["scope"]
        else "Missing c0 section"
        for row in results["evidence"]["rows"] if row["lane"] == "B"
    )
    labels = ["Non-flat locus", "Hypercharge kernel", "Missing c0 section"]
    bars = right.barh(labels, [counts[label] for label in labels],
                     color=["#0072B2", "#D55E00", "#536878"], height=.58)
    right.bar_label(bars, padding=3, fontsize=8)
    right.invert_yaxis()
    right.set(xlabel="Audited base/flux-top cases", xlim=(0, 9), xticks=(0, 2, 4, 6, 8))
    for ax, label in ((left, "a"), (right, "b")):
        ax.text(-.07, 1.08, label, transform=ax.transAxes, fontsize=10)
        ax.tick_params(width=.65, length=3)
    fig.savefig(destination / "summary.png", dpi=300, metadata={"Software": "Matplotlib"})
    fig.savefig(destination / "summary.pdf", metadata={
        "CreationDate": None, "ModDate": None, "Creator": "Wave 26 Track 3C"
    })
    plt.close(fig)
