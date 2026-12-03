"""Render the spectrum's lower-end crossings and the joint-fit sensitivity."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator


HERE = Path(__file__).resolve().parent
FONT_DIR = Path("/System/Library/Fonts/Supplemental")
for name in ("Arial.ttf", "Arial Bold.ttf"):
    font_manager.fontManager.addfont(str(FONT_DIR/name))


def main():
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "text.usetex": False,
                         "axes.formatter.use_mathtext": False, "axes.unicode_minus": False,
                         "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "figure.facecolor": "white", "savefig.facecolor": "white"})
    spectrum = json.loads((HERE/"math_results.json").read_text())["spectrum"]
    cases = json.loads((HERE/"pantheon_results.json").read_text())["cases"]
    fig, (tail, beta) = plt.subplots(1, 2, figsize=(7.2, 3.0),
                                    gridspec_kw={"width_ratios": [1., 1.04]}, layout="constrained")
    xs, ys = zip(*[(x, y) for x, y in spectrum["plot_points"] if x >= 50])
    tail.loglog(xs, ys, color="#006D9C", lw=1.7)
    for threshold, dash, label in (("1.0396", "--", "1.0396 floor"),
                                    ("1.039596", ":", "1.039596 floor")):
        degree = spectrum["first_below"][threshold]
        difference = float(threshold)-float(spectrum["limit"])
        tail.axhline(difference, ls=dash, color="#78501F", lw=1.15, label=label)
        tail.plot(degree, difference, "o", ms=4, mfc="white", mec="#78501F")
        tail.annotate(f"l = {degree}", (degree, difference), xytext=(7, 3),
                      textcoords="offset points", fontsize=8)
    tail.xaxis.set_major_locator(FixedLocator([100, 1000, 10000, 100000]))
    tail.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
    tail.yaxis.set_major_locator(FixedLocator([1e-10, 1e-8, 1e-6, 1e-4]))
    tail.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.0e}"))
    tail.xaxis.set_minor_locator(NullLocator())
    tail.yaxis.set_minor_locator(NullLocator())
    tail.set(xlabel="Angular mode l", ylabel="ν(l) above its exact limit")
    tail.legend(loc="lower left", frameon=False, fontsize=8, handlelength=2)

    order = [("full", "Full covariance"),
             ("diagonal", "Diagonal covariance"),
             ("gaussian_m_minus19p25_sd0p05", "Illustrative Gaussian M prior"),
             ("fixed_m_minus19p25", "Illustrative fixed M"),
             ("free_sigma8", "Free σ8 amplitude")]
    yy = list(range(len(order)))[::-1]
    beta.axvline(.10, ls="--", lw=1.15, color="#78501F", label="Track 4 threshold")
    for (name, _), y in zip(order, yy):
        beta.plot(cases[name]["profile_95"], y, "o", ms=5, color="#006D9C")
    beta.set(yticks=yy, yticklabels=[label for _, label in order], ylim=(-.8, 4.8),
             xlim=(0, .151), xticks=[0, .05, .10, .15], xlabel="One-sided 95% profile upper bound on β")
    beta.legend(loc="lower right", bbox_to_anchor=(1., 1.0), frameon=False, fontsize=8)
    beta.tick_params(axis="y", length=0)
    for ax, letter in ((tail, "a"), (beta, "b")):
        ax.text(-.035, 1.025, letter, transform=ax.transAxes, weight="bold", fontsize=10)
    fig.savefig(HERE/"gate1_crossings.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE/"gate1_crossings.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
