"""Figures for Track 16A (Arial only, 300-dpi PNG + PDF, no mathtext).

fig1_genus10_h0: exact h0 of every toric line bundle of interest on the three genus-10
  matter curves (identical on all three), with the mod-p upper bounds and the explicit-section
  lower bounds; target h0 = 3 for the degree-12 classes.
fig2_flux_tadpole: D3 number N_D3 = chi/24 - lambda^2 G.G/2 against the family number 3 lambda
  for fluxes lambda G4, marking the lambda for which lambda G4 + c2/2 lies in the toric lattice L_Z.
All numbers are read from data/*.json and p39_geometry_handoff.json.
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
ARIAL = "/System/Library/Fonts/Supplemental/Arial.ttf"
ARIAL_BOLD = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"


def style():
    for p in (ARIAL, ARIAL_BOLD):
        font_manager.fontManager.addfont(p)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
        "ytick.labelsize": 7, "legend.fontsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "text.usetex": False,
        "axes.unicode_minus": False, "mathtext.default": "regular",
    })


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig1():
    spec = json.loads((HERE / "p39_spectrum_handoff.json").read_text())
    curves = ["(3,2)_1/6", "(3b,1)_-2/3", "(1,1)_1"]
    order = [("2D6", "4f+2t", 12), ("2D11", "4f+t", 12), ("D6+D11", "4f", 12), ("3D1", "3f", 9),
             ("D6", "2f+t", 6), ("D6-2D1", "t", 0), ("O", "O", 0)]
    fig, ax = plt.subplots(figsize=(3.5, 2.4))
    colors = ["#1b6ca8", "#d1495b", "#3a7d44"]
    markers = ["o", "s", "^"]
    for k, c in enumerate(curves):
        tab = spec["matter_curves"][c]["toric_line_bundles"]
        xs, ys = [], []
        for i, (nm, _, _) in enumerate(order):
            row = tab[nm]
            assert row["two_sided"], (c, nm)
            xs.append(i + (k - 1) * 0.18)
            ys.append(row["h0_QQ"])
        ax.scatter(xs, ys, s=18, marker=markers[k], color=colors[k], label=c.replace("_", " Y="), zorder=3)
    ax.hlines(3, -0.4, 2.4, colors="black", linestyles="--", linewidth=0.8, zorder=2)
    ax.text(2.45, 3.0, "target h0 = 3", va="center", fontsize=6.5)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{lab}\ndeg {d}" for _, lab, d in order])
    ax.set_ylabel("h0 on the genus-10 curve (exact)")
    ax.set_ylim(-0.3, 7)
    ax.set_xlabel("toric line bundle on C (f = D1|C, t = D6|C - 2f, 3t = 0)")
    ax.legend(frameon=False, loc="upper right", title="matter curve", title_fontsize=7)
    save(fig, "fig1_genus10_h0")


def fig2():
    geo = json.loads((HERE / "p39_geometry_handoff.json").read_text())
    chi24 = Fr(geo["fourfold"]["chi_over_24"])
    halfG2 = Fr(geo["flux"]["checks"]["half_G4_squared"])
    certified = {Fr(x) for x in geo["flux"]["integrality"]["shifted_integral_lambdas_in_range"]}
    fig, ax = plt.subplots(figsize=(3.5, 2.4))
    lams = [Fr(k, 1) for k in range(1, 6)]
    for lam in lams:
        nd3 = chi24 - lam * lam * halfG2
        fam = 3 * lam
        cert = lam in certified
        ok = nd3 >= 0 and nd3.denominator == 1
        ax.scatter([float(fam)], [float(nd3)], s=26, marker="o" if cert else "D",
                   facecolors="#1b6ca8" if cert else "white", edgecolors="#1b6ca8" if cert else "#d1495b",
                   linewidths=1.0, zorder=3)
        lab = f"N_D3 = {nd3}" if nd3.denominator == 1 else f"N_D3 = {nd3}"
        ax.annotate(lab, (float(fam), float(nd3)), textcoords="offset points", xytext=(5, 3), fontsize=6.5)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xlabel("chiral families 3 lambda (flux lambda G4)")
    ax.set_ylabel("D3-brane number N_D3")
    ax.set_xticks([3, 6, 9, 12, 15])
    ax.scatter([], [], marker="o", facecolors="#1b6ca8", edgecolors="#1b6ca8", label="lambda G4 + c2/2 in toric lattice L_Z")
    ax.scatter([], [], marker="D", facecolors="white", edgecolors="#d1495b", label="not in L_Z (integrality open or fails)")
    ax.legend(frameon=False, loc="lower left")
    save(fig, "fig2_flux_tadpole")


if __name__ == "__main__":
    style()
    fig1()
    fig2()
    print(sorted(p.name for p in FIG.iterdir()))
