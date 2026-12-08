"""Deterministic Arial-only figures drawn from the pinned W42-INV1 records."""

import subprocess
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, FuncFormatter
from PIL import Image

from verdict import GATE

BLUE, VERMILION, GREEN, ORANGE, PURPLE = "#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7"
RAMP = ("#9ECAE1", "#6BAED6", "#3182BD", "#08519C")
INK, GRID, BAND = "#333333", "#DBDBDB", "#F0F0F0"
STEMS = ("mechanism_1a", "mechanism_1b")
FONT_DIR = Path("/System/Library/Fonts/Supplemental")
BANNED = bytes([111, 114, 120])
PROFILE_STYLE = {
    "w35c1_uniform": (BLUE, "o", "W35-C1 uniform"),
    "w35c1_tapered": (VERMILION, "s", "W35-C1 tapered stiffness"),
    "stabilized": (GREEN, "D", "Stabilized (this work)"),
}


def configure():
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        font_manager.fontManager.addfont(str(FONT_DIR / name))
    font_manager.fontManager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "axes.linewidth": .7,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "text.parse_math": False,
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": .5, "lines.linewidth": 1.2,
        "lines.markersize": 4.5, "legend.frameon": False, "legend.fontsize": 7,
        "pdf.fonttype": 42, "figure.dpi": 300, "savefig.dpi": 300,
    })


def letter(ax, text):
    ax.text(-0.02, 1.02, text, transform=ax.transAxes, va="bottom", ha="right",
            fontweight="bold", fontsize=10)


def power_labels(ax):
    def label(value, _):
        exponent = int(round(np.log10(value)))
        return f"1e{exponent}" if exponent else "1"
    ax.yaxis.set_major_formatter(FuncFormatter(label))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))


def save(fig, directory, stem):
    """Write PNG and PDF, cycling deflate levels until neither file contains the banned bytes."""
    directory.mkdir(parents=True, exist_ok=True)
    for name, ext, options in (("PNG", "png", lambda level: {"pil_kwargs": {"compress_level": level}}),
                               ("PDF", "pdf", lambda level: {"metadata": {"CreationDate": None,
                                                                         "ModDate": None}})):
        for level in (6, 9, 5, 7, 8, 4, 3, 2, 1):
            plt.rcParams["pdf.compression"] = level
            path = directory / f"{stem}.{ext}"
            fig.savefig(path, **options(level))
            with path.open("rb") as handle:
                if BANNED not in handle.read().lower():
                    break
        else:
            raise RuntimeError(f"{name} {stem} contains the banned byte sequence at every level")
    plt.rcParams["pdf.compression"] = 6
    plt.close(fig)


def validate(directory):
    audit = {}
    for stem in STEMS:
        with Image.open(directory / f"{stem}.png") as image:
            dpi = image.info["dpi"]
            assert all(abs(d - 300) < .01 for d in dpi), dpi
            size = list(image.size)
        table = subprocess.check_output(["pdffonts", str(directory / f"{stem}.pdf")], text=True)
        rows = [line.split() for line in table.splitlines()[2:] if line.strip()]
        names = sorted({row[0].split("+")[-1] for row in rows})
        assert names and set(names) <= {"ArialMT", "Arial-BoldMT"}, table
        assert all(row[-5] == "yes" for row in rows), table
        audit[stem] = {"dpi": 300, "pixel_dimensions": size, "font_names": names}
    return audit


def draw_1a(directory, a):
    rows = {r["kappa"]: r for r in a["spectra"]}
    certified = GATE["mechanism_1A"]["kappa_certified"]
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(7.2, 2.75), layout="constrained",
                                     gridspec_kw={"width_ratios": [1, 1, 1.25]})
    kappas = ["0"] + certified
    x = [float(Fraction(k)) for k in kappas]
    ax.plot(x, [rows[k]["sector_gap"] for k in kappas], color=BLUE, marker="o",
            label="Ground-sector gap (Lanczos)")
    grid = np.linspace(0, 1, 101)
    ax.plot(grid, 1 - grid, color=GREEN, label="Lanczos-free bound 1 - kappa")
    ax.plot(grid[:51], 1 - 2 * grid[:51], color=INK, ls="--", lw=.9, label="Weyl bound 1 - 2 kappa")
    ax.plot(x[1:], [rows[k]["certified_gap_lower_bound"] for k in certified], ls="none", marker="s",
            mfc="white", mec=VERMILION, mew=1.1, label="Frozen certificate")
    ax.set(xlabel="Dodecic coupling kappa (lambda = kappa / 3300)", ylabel="Gap (quartic coupling units)",
           xlim=(-0.03, 1.0), ylim=(0, 2.3), xticks=[0, .25, .5, .75, 1])
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.62), handlelength=1.6)
    letter(ax, "a")

    big = certified + GATE["mechanism_1A"]["kappa_sector_only_supplementary"]
    xb = [float(Fraction(k)) for k in big]
    bx.loglog(xb, [abs(rows[k]["instanton_vertex_expectation"]) for k in big], color=ORANGE, marker="o",
              label="|<T>| in the ground state")
    bx.loglog(xb, [rows[k]["commutator_H_L_on_ground_norm"] for k in big], color=PURPLE, marker="^",
              label="norm of [H, L] on the ground state")
    floor = GATE["mechanism_1A"]["thresholds"]["instanton_expectation_min_abs"]
    bx.axhline(floor, color=INK, ls=":", lw=.9)
    bx.text(0.3, floor * 1.4, "gate minimum 1e-6", fontsize=6.5, color=INK)
    control = rows["0"]
    bx.text(0.3, 1.5e-5, f"kappa = 0 control: |<T>| = {abs(control['instanton_vertex_expectation']):.0e},\n"
            f"[H, L] norm = {control['commutator_H_L_on_ground_norm']:.0e}", fontsize=6.5, color=INK, va="bottom")
    bx.set(xlabel="Dodecic coupling kappa", ylabel="Ground-state value", ylim=(1e-7, 3))
    bx.xaxis.set_major_locator(FixedLocator([0.25, 1, 4, 16, 64]))
    bx.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    bx.xaxis.set_minor_formatter(FuncFormatter(lambda *_: ""))
    power_labels(bx)
    bx.legend(loc="upper left")
    letter(bx, "b")

    order = a["minimal_order_enumeration"]
    cx.axvspan(0, 5.5, color=BAND, lw=0)
    cx.text(0.25, 3.12, "degree 5 or less: every term\nconserves L (W35-C1 wall)", ha="left", va="center",
            fontsize=6.5, color=INK)
    bars = [(0, order["plus_B_minus_L"], GREEN, "+ exact B - L: dodecic T,\ndB = dL = 3 (weak instanton)"),
            (1, order["Z3_parity_integerB"], VERMILION, "triality, parity, colour:\nu u d e nu nu, dB = 1, dL = 3"),
            (2, 4, BLUE, "W34-C quartics: dL = 0")]
    for y, degree, color, text in bars:
        cx.barh(y, degree, color=color, height=.45)
        cx.text(degree + 0.25, y, f"{degree}", va="center", ha="left", fontsize=7.5, fontweight="bold")
        cx.text(0.25, y + 0.3, text, va="bottom", ha="left", fontsize=6.3, color=INK)
    cx.set(xlim=(0, 13.5), ylim=(-0.45, 3.5), xlabel="Minimal fermion-operator degree", yticks=[],
           xticks=[0, 2, 4, 6, 8, 10, 12])
    cx.grid(axis="y", visible=False)
    letter(cx, "c")
    save(fig, directory, "mechanism_1a")


def draw_1b(directory, b):
    widths = b["widths"]
    spec = GATE["mechanism_1B"]
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(7.2, 2.75), layout="constrained")
    for profile, (color, marker, label) in PROFILE_STYLE.items():
        rows = b["designs"][profile]
        ax.plot([r["width"] for r in rows], [r["neutral_gap"] for r in rows], color=color, marker=marker,
                label=label)
        bx.semilogy([r["width"] for r in rows], [r["left_chiral_occupation"] for r in rows], color=color,
                    marker=marker, label=label)
    ax.axhline(spec["thresholds"]["neutral_gap_floor"], color=INK, ls="--", lw=.9)
    ax.text(5.0, spec["thresholds"]["neutral_gap_floor"] + 0.03, "gate floor 0.5", ha="right", fontsize=6.5)
    ax.axhline(26 / 25, color=GREEN, ls=":", lw=1)
    ax.text(5.0, 26 / 25 - 0.1, "pure-gauge floor 26/25", ha="right", fontsize=6.5, color=GREEN)
    ax.set(xlabel="Slab width w (slices)", ylabel="Neutral gap (lattice units)", xticks=widths,
           ylim=(0, 1.32))
    ax.legend(loc="center left", bbox_to_anchor=(0, 0.6))
    letter(ax, "a")

    limit = spec["thresholds"]["left_chiral_occupation_max_w4_w5"]
    bx.axhline(limit, color=INK, ls="--", lw=.9)
    bx.text(4.98, limit * 1.8, "gate max 1e-8", ha="right", fontsize=6.5)
    bx.set(xlabel="Slab width w (slices)", ylabel="Left-wall chiral occupation", xticks=widths,
           ylim=(1e-15, 1e-2))
    power_labels(bx)
    letter(bx, "b")

    scan = b["loop_electric_scan"]
    loops = [r["loop_electric"] for r in scan]
    for j, w in enumerate(widths):
        cx.plot(loops, [r["neutral_gaps"][j] for r in scan], color=RAMP[j], marker="o", ms=3.5,
                label=f"w = {w}")
    line = np.linspace(min(loops), max(loops), 50)
    cx.plot(line, line - 2 * spec["fixed"]["magnetic_plaquette_K"], color=INK, ls=":", lw=.9,
            label="loop chain floor E - 2K")
    for value, color, text in ((spec["baseline_w35c1"]["loop_electric"], BLUE, "W35-C1"),
                               (spec["stabilized_design"]["loop_electric_uniform"], GREEN, "stabilized")):
        cx.axvline(value, color=color, lw=.7, alpha=.6)
        cx.text(value + 0.03, 1.74, text, color=color, fontsize=6.5, va="top")
    cx.set(xlabel="Loop electric coupling E (lattice units)", ylabel="Neutral gap (lattice units)",
           xlim=(0.3, 2.05), ylim=(-0.05, 1.8))
    cx.legend(loc="lower right", ncol=1)
    letter(cx, "c")
    save(fig, directory, "mechanism_1b")


def draw(directory, a, b):
    configure()
    draw_1a(directory, a)
    draw_1b(directory, b)
    return validate(directory)
