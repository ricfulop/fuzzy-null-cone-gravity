"""Arial-only figures based on regenerated diagnostics."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt, ticker

ROOT = Path(__file__).resolve().parent


def plot(data):
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    bold = arial.with_name("Arial Bold.ttf")
    for font in (arial, bold):
        font_manager.fontManager.addfont(str(font))
    plt.rcParams.update({"font.family": "Arial", "font.size": 8,
                         "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.65), layout="constrained")
    a, b = axes
    for ax, label in zip(axes, ("a", "b")):
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(ticker.FixedLocator([1e10, 1e11, 1e12]))
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda value, _: f"{value:.0e}".replace("+", "")))
        ax.set_xlabel("Common SUSY mass (GeV)")
        ax.text(-0.08, 1.02, label, weight="bold", transform=ax.transAxes)
    rows = data["gauge"]["common_visible_only"]
    points = [row["MS_GeV"] for row in rows]
    a.plot(points, [row["required_delta_relative_SU2"][0] for row in rows], "o-",
           color="#0072B2", label="Hypercharge minus weak")
    a.plot(points, [row["required_delta_relative_SU2"][2] for row in rows], "s--",
           color="#D55E00", label="Color minus weak")
    a.axhline(0, color="0.7", linewidth=0.7)
    a.set_ylabel("Required inverse-coupling difference")
    a.legend(loc="center left", frameon=False, fontsize=7)
    prow = data["proton"]["rows"]
    b.set_yscale("log")
    b.yaxis.set_major_locator(ticker.FixedLocator([1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7]))
    b.yaxis.set_major_formatter(ticker.FuncFormatter(lambda value, _: f"{value:.0e}".replace("-0", "-")))
    b.plot(points, [row["allowed_single_product"]["e_pi"] for row in prow], "o-",
           color="#0072B2", label="Positron + pion")
    b.plot(points, [row["allowed_single_product"]["nu_K"] for row in prow], "s--",
           color="#D55E00", label="Antineutrino + kaon")
    b.set_ylabel("Maximum RPV coupling product")
    b.legend(loc="lower right", frameon=False, fontsize=7)
    directory = ROOT / "figures"
    directory.mkdir(exist_ok=True)
    fig.savefig(directory / "m02_diagnostics.png", dpi=300)
    fig.savefig(directory / "m02_diagnostics.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
