"""Figures for the exact spin-index coefficients and Lorentzian residues."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")

from matplotlib import font_manager, pyplot as plt
import sympy as s

from audit import a, b, c, q, y, r4, t


BLUE = "#0072B2"
VERMILION = "#D55E00"
GRAY = "#666666"


def style():
    arial = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    if arial.is_file():
        font_manager.fontManager.addfont(arial)
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 10, "pdf.fonttype": 42,
        "axes.spines.right": False, "axes.spines.top": False,
        "axes.labelsize": 10, "figure.facecolor": "white",
        "axes.axisbelow": True, "xtick.major.size": 3.0,
    })


def save(fig, ax, destination):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels = ax.get_xticklabels()+ax.get_yticklabels()+list(ax.texts)+list(ax.get_legend().get_texts() if ax.get_legend() else [])+[
        ax.xaxis.label, ax.yaxis.label,
    ]
    boxes = [label.get_window_extent(renderer) for label in labels if label.get_text()]
    assert all(fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1) for box in boxes)
    assert all(not i.overlaps(j) for k, i in enumerate(boxes) for j in boxes[k+1:])
    fig.savefig(destination.with_suffix(".png"), dpi=300, metadata={"Software": "Matplotlib"})
    fig.savefig(destination.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def coefficients(results, out):
    sm = results["SM_6D_spin_index"]
    default = sm["same_positive_chirality"]["I8_vector_tangent_traces"]
    control = sm["opposite_chirality_control_with_three_negative_sterile_neutrinos"][
        "I8_vector_tangent_traces"]
    labels = ["Hypercharge × color cubic", "Hypercharge² × color quadratic", "Hypercharge² × weak quadratic", "Hypercharge to fourth power", "Tangent quadratic × hypercharge²", "Tangent quartic"]
    terms = [y*c, y**2*a, y**2*b, y**4, q*y**2, r4]
    series = (("Common positive chirality", default, BLUE, -0.17),
              ("Opposite chirality + sterile neutrinos", control, VERMILION, 0.17))
    fig, ax = plt.subplots(figsize=(7.5, 3.5))
    fig.subplots_adjust(left=0.36, right=0.92, top=0.79, bottom=0.18)
    for label, expr, color, offset in series:
        vals = [s.Poly(expr, a, b, c, y, q, r4).coeff_monomial(term) for term in terms]
        loc = [i+offset for i in range(len(terms))]
        ax.scatter([float(n) for n in vals], loc, label=label, color=color,
                   marker="o" if color == BLUE else "D", zorder=3, s=32)
    ax.axvline(0, color=GRAY, lw=0.8)
    ax.grid(axis="x", alpha=0.21)
    ax.set_yticks(range(len(terms)), labels)
    ax.invert_yaxis()
    ax.set_xlim(-0.46, 0.51)
    ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4])
    ax.set_xlabel("Coefficient in the normalized 6D spin index (dimensionless)")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.01, 1.045), ncol=2,
              frameon=False, fontsize=9, columnspacing=1.0, handletextpad=0.2)
    save(fig, ax, out/"sm_spin_index")


def spectral(results, out):
    poles = results["poles"]
    values = [int(poles[k].subs(t, 1)) for k in ("residue_at_zero", "residue_at_mass_squared")]
    fig, ax = plt.subplots(figsize=(6.8, 3.1))
    fig.subplots_adjust(left=0.14, right=0.95, top=0.92, bottom=0.21)
    for position, residue, color in zip((0, 1), values, (VERMILION, BLUE)):
        ax.vlines(position, 0, residue, color=color, lw=2.0)
        ax.scatter(position, residue, color=color, zorder=3, s=38)
        ax.annotate(f"{residue:+d}", (position, residue), xytext=(12, 0),
                    textcoords="offset points", ha="left", va="center")
    ax.axhline(0, color=GRAY, lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_yticks([-1, 0, 1])
    ax.set_xlim(-0.3, 1.4)
    ax.set_ylim(-1.25, 1.25)
    ax.set_xlabel("Pole location divided by mass squared")
    ax.set_ylabel("Residue × mass squared")
    save(fig, ax, out/"lorentzian_residues")


def generate(results, out):
    style()
    coefficients(results, out)
    spectral(results, out)
