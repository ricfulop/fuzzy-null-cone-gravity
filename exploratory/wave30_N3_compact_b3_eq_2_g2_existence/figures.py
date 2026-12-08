"""Render the audited ABKKS diagnostic without synthetic data or font fallback."""

from datetime import datetime, timezone
from pathlib import Path
import os

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter

WIDTH = 6.9
FONT_LOCATIONS = (
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/arial.ttf",
)


def arial_path():
    configured = os.environ.get("N3_ARIAL_TTF")
    locations = [configured] if configured else FONT_LOCATIONS
    for location in locations:
        if Path(location).is_file():
            font = font_manager.FontProperties(fname=location)
            if font.get_name() == "Arial":
                return location
    raise RuntimeError("Arial regular is required. Set N3_ARIAL_TTF to its TTF file.")


def draw(result, out):
    arial = arial_path()
    font_manager.fontManager.addfont(arial)
    font = font_manager.FontProperties(fname=arial, size=8)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "axes.unicode_minus": False, "savefig.dpi": 300,
    })
    fig, (energy_ax, meson_ax) = plt.subplots(1, 2, figsize=(WIDTH, 2.6))
    fig.subplots_adjust(left=0.11, right=0.975, top=0.92, bottom=0.225, wspace=0.35)
    rows = result["racetrack_controls"]
    x = [float(r["quartic"]) for r in rows if r["Q"] == 15 and r["shape"] == "democratic"]
    for p, q, color, marker in [(12, 15, "#1f577d", "o"), (27, 30, "#a65c1c", "s")]:
        branch = [r for r in rows if r["Q"] == q and r["shape"] == "non_diagonal"]
        # Offset coincident samples along the plotting axis only.
        offset = -0.0006 if q == 15 else 0.0006
        x_draw = [v+offset for v in x]
        energy_ax.scatter(x_draw, [float(r["V_over_m32_squared"]) for r in branch],
                          marker=marker, s=26, color=color, label=f"P = {p}, Q = {q}", zorder=3)
        meson_ax.scatter(x_draw, [float(r["meson_convention_sqrt_rho"]) for r in branch],
                         marker=marker, s=26, color=color, zorder=3)
    energy_ax.axhline(0, color="0.55", lw=0.65)
    meson_ax.axhline(0.3, color="0.45", ls="--", lw=0.75, label="0.3 control threshold")
    energy_ax.set_ylim(-0.188, 0.018)
    meson_ax.set_ylim(0.18, 1.07)
    energy_ax.set_ylabel("Vacuum energy / gravitino mass squared", fontproperties=font)
    meson_ax.set_ylabel("Meson VEV (Planck units)", fontproperties=font)
    energy_ax.legend(loc="lower left", prop=font, frameon=False)
    meson_ax.legend(loc="lower left", prop=font, frameon=False)
    for ax in (energy_ax, meson_ax):
        ax.set_xlim(-0.004, 0.055)
        ax.xaxis.set_major_locator(FixedLocator(x))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_xlabel("Quartic Kähler coefficient", fontproperties=font)
        for label in (*ax.get_xticklabels(), *ax.get_yticklabels()):
            label.set_fontproperties(font)
    for suffix in ("png", "pdf"):
        metadata = {"Software": "Wave 30 N3"}
        if suffix == "pdf":
            fixed_date = datetime(2026, 12, 6, tzinfo=timezone.utc)
            metadata = {"Creator": "Wave 30 N3", "CreationDate": fixed_date, "ModDate": fixed_date}
        fig.savefig(out / f"racetrack_sensitivity.{suffix}", dpi=300, metadata=metadata)
    plt.close(fig)
