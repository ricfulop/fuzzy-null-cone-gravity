"""Arial-only figures for Audit X15B (no mathtext). Writes figures/*.pdf, *.png (300 dpi), *.svg."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
                     "axes.unicode_minus": False, "text.usetex": False, "mathtext.default": "regular"})
FEAS, INF, UNK = "#9fd3c7", "#f4a582", "#dddddd"
Q0S = (1e-4, 1.5e-4, 2e-4, 3e-4, 4e-4, 8e-4)
ES = (0.005, 0.01, 0.02)


def load(name):
    return json.loads((HERE / "results" / name).read_text())


def cells(rows, factor):
    out = {}
    for r in rows:
        if r.get("refinement") == factor and r.get("mode") == "cut_matched":
            d = r.get("farkas_deficit")
            out[(r["E"], r["q0"])] = (r["verdict"], d)
    return out


def save(fig, stem):
    OUT.mkdir(exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig_maps():
    panels = [("Gate 2 spin rule (J <= 48, anchors 60-81)", cells(load("probe4_map.json"), 4)),
              ("Complete spins J <= 600, uncut", cells(load("probe4_cmapU4.json"), 4)),
              ("Complete spins, diamond b_D = 100", cells(load("probe4_cmapD4.json"), 4))]
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.6), sharey=True)
    for ax, (title, cell) in zip(axes, panels):
        for i, E in enumerate(ES):
            for j, q0 in enumerate(Q0S):
                verdict, d = cell.get((E, q0), ("MISSING", None))
                color = FEAS if verdict.startswith("FEASIBLE") else INF if verdict.startswith("INFEASIBLE") else UNK
                ax.add_patch(Rectangle((j, i), 0.96, 0.92, color=color))
                label = "witness" if color == FEAS else (f"{d:.3g}" if d is not None else "n/a")
                ax.text(j + 0.48, i + 0.56, label, ha="center", va="center", fontsize=8)
                ax.text(j + 0.48, i + 0.24, f"q0/E^2={q0 / E ** 2:.2g}", ha="center", va="center", fontsize=5.5,
                        color="#444444")
        ax.set_xlim(0, len(Q0S))
        ax.set_ylim(0, len(ES))
        ax.set_xticks([j + 0.48 for j in range(len(Q0S))])
        ax.set_xticklabels([f"{q * 1e4:g}" for q in Q0S])
        ax.set_xlabel("reference transfer q0 (units of 1e-4 M^2)")
        ax.set_title(title, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_yticks([i + 0.46 for i in range(len(ES))])
    axes[0].set_yticklabels([f"{E:g}" for E in ES])
    axes[0].set_ylabel("IR resolution E/M (p_min = 0.01)")
    fig.text(0.5, -0.06, "R = 8, 4x masses, cut-matched interference. Green: exact rational witness. "
             "Orange: exact Farkas deficit (positive = excluded).", ha="center", fontsize=8.5)
    save(fig, "irmap_complete_spin")


def fig_spin():
    spin = [r for r in load("probe5_spin.json") if r["R"] == 8 and r["q0"] == 1e-4]
    bc = load("probe5_bcrit.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.6))
    for mode, mk in (("cut_matched", "o"), ("none", "s")):
        rows = sorted((r for r in spin if r["mode"] == mode), key=lambda r: r["jmax"])
        xs = [r["jmax"] for r in rows]
        ys = [r["farkas_deficit"] if r["farkas_deficit"] is not None else 0.0 for r in rows]
        a.plot(xs, ys, marker=mk, lw=1.2, label="cut-matched" if mode == "cut_matched" else "bare")
    a.axvline(120, color="#555555", ls="--", lw=0.8)
    a.text(170, 0.03, "first zero of P_J(1 - 2 q0/x)\nat x = M^2: J = 120 (dashed)", fontsize=7.5)
    a.set_xscale("log")
    a.set_xticks([96, 124, 150, 192, 300, 600])
    a.set_xticklabels(["96", "124", "150", "192", "300", "600"])
    a.minorticks_off()
    a.set_xlabel("spin cutoff Jmax (every J kept)")
    a.set_ylabel("exact Farkas deficit (0 = witness found)")
    a.set_title("Uncut, q0 = 1e-4, E = 0.01, 8x masses", fontsize=10)
    a.legend(frameon=False, fontsize=8)
    for (q0, E), mk in (((1e-4, 0.01), "o"), ((2e-4, 0.02), "s"), ((4e-4, 0.02), "^")):
        rows = sorted((r for r in bc if r["q0"] == q0 and r["E"] == E), key=lambda r: r["b_D"])
        xs = [r["b_D_over_bessel_zero"] for r in rows]
        ys = [r["exact_deficit"] if r["exact_deficit"] is not None else 0.0 for r in rows]
        b.plot(xs, ys, marker=mk, lw=1.2, label=f"q0 = {q0:g}, E = {E:g}")
    b.axvline(1.0, color="#555555", ls="--", lw=0.8)
    b.set_xlabel("diamond cutoff b_D / (2.405 / sqrt(q0))")
    b.set_ylabel("exact Farkas deficit (0 = no separator)")
    b.set_title("Diamond-projected complete spins, 4x masses", fontsize=10)
    b.legend(frameon=False, fontsize=8)
    for ax in (a, b):
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    save(fig, "spin_and_diamond_cutoff")


if __name__ == "__main__":
    fig_maps()
    fig_spin()
