#!/usr/bin/env python3
"""Wave 14 Gate 3 figures (Arial only, 300-dpi PNG + SVG + PDF), drawn from the module JSONs."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict, List

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import gate3_common as gc  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

BLUE, ORANGE, GREEN, RED, PURPLE, GREY, TEAL = ("#1f5fa8", "#d9822b", "#2e8b57", "#c0392b", "#7b4fa0", "#7f7f7f", "#138d90")
FLOOR = 1e-16


def sci(v: float, _pos: Any = None) -> str:
    if v <= 0:
        return "0"
    e = int(round(math.log10(v)))
    return "1" if e == 0 else ("10" if e == 1 else f"1e{e}")


def log_axis(ax: Any, which: str = "y") -> None:
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_formatter(FuncFormatter(sci))
    axis.set_minor_formatter(NullFormatter())


def fig_projector_rigidity(m2: Dict[str, Any]) -> Dict[str, Any]:
    opt = m2["A_optical_rigidity"]
    ward = m2["B_ward_rigidity"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.9), gridspec_kw={"width_ratios": [1.35, 1.0]})
    ax = axes[0]
    fams = [("sharp partial-wave projector", "sharp J <= L", BLUE),
            ("causal-diamond projector", "diamond b <= b_D", TEAL),
            ("integrable-window projector (classical weights)", "window J <= k/2", GREEN),
            ("U_q(sl_2)_k weights", "U_q weights", RED),
            ("U_q weights inside the integrable window", "U_q inside window", ORANGE),
            ("heat kernel (positive, not idempotent)", "heat kernel", PURPLE),
            ("Fejer (positive, not idempotent)", "Fejer", GREY)]
    rng = np.random.default_rng(3)
    for i, (fam, label, col) in enumerate(fams):
        ys = [max(r["rel_defect"], FLOOR) for r in opt["rows"] if r["family"] == fam]
        xs = i + rng.uniform(-0.18, 0.18, len(ys))
        ax.scatter(xs, ys, s=22, color=col, edgecolor="white", linewidth=0.5, zorder=3)
    ys = [max(r["rel_defect"], FLOOR) for r in opt["kmatrix_rows"]]
    ax.scatter(len(fams) + rng.uniform(-0.18, 0.18, len(ys)), ys, s=22, color="black", zorder=3)
    labels = [f[1] for f in fams] + ["K-matrix heat kernel"]
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=32, ha="right")
    ax.set_yscale("log")
    ax.set_ylim(3e-17, 0.3)
    ax.yaxis.set_major_locator(FixedLocator([1e-16, 1e-12, 1e-8, 1e-4, 1e-1]))
    log_axis(ax)
    ax.axhline(1e-12, color=GREY, ls="--", lw=0.9)
    ax.text(len(labels) - 0.6, 1.8e-12, "1e-12 gate", ha="right", va="bottom", fontsize=7.4, color=GREY)
    ax.axvspan(-0.5, 2.5, color=GREEN, alpha=0.06, lw=0)
    ax.text(1.0, 0.08, "projectors", ha="center", fontsize=8, color=GREEN, fontweight="bold")
    ax.set_ylabel("optical defect |Im M(0) - sigma/64 pi| / Im M(0)")
    ax.set_title("a  Optical identity: only projectors (and K-matrix) survive", loc="left")
    ax.grid(axis="y")
    ax = axes[1]
    rows = ward["rows"]
    short = {"band projector L = 2 (Track 1)": "band L = 2", "band projector L = 3": "band L = 3",
             "integrable-window projector k = 4 (l <= 2)": "window k = 4",
             "U_q(sl_2)_4 weights [2l+1]_q/(2l+1)": "U_q, k = 4", "heat kernel exp(-l(l+1)/20)": "heat kernel",
             "Fejer max(0, 1 - l/3)": "Fejer"}
    vals = [abs(r["defect_float"]) for r in rows]
    cols = [GREEN if r["is_projector"] else RED for r in rows]
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [max(v, 0.0) for v in vals], color=cols, height=0.62)
    for yi, r, v in zip(y, rows, vals):
        txt = "0 (exact)" if r["is_projector"] else f"{v:.2e}"
        ax.text(max(v, 0.0) + 5e-5, yi, txt, va="center", fontsize=7.6)
    ax.set_yticks(y)
    ax.set_yticklabels([short.get(r["regulator"], r["regulator"]) for r in rows])
    ax.set_xlim(0, 0.0046)
    ax.set_xlabel("|W3_R + Q-flux_R - W3_continuum| (exact)")
    ax.set_title("b  Ward identity on S^2: defect = sum R(1-R)(...)", loc="left")
    ax.grid(axis="x")
    fig.suptitle("Projector rigidity: both identities need R = R^dag = R^2", x=0.01, ha="left")
    fig.tight_layout()
    paths = gc.save_fig_triplet(fig, "gate3_fig1_projector_rigidity")
    plt.close(fig)
    return paths


def fig_r8_scan(m2: Dict[str, Any]) -> Dict[str, Any]:
    c = m2["C_R8_positivity_system"]
    d = c["diamond_projector_scan"]
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9), gridspec_kw={"width_ratios": [1.25, 1.0, 0.95]})
    ax = axes[0]
    bD = np.array([r["b_D"] for r in d])
    dp = np.array([max(r["pole_rel_distance"], 1e-10) for r in d])
    di = np.array([r["inverted_pole_rel_distance"] for r in d])
    ax.plot(bD, dp, "o-", color=BLUE, ms=4.2, label="physical pole")
    ax.plot(bD, di, "s--", color=RED, ms=3.6, label="inverted pole")
    lo, hi = c["b_D_star_bracket"]
    ax.axvspan(bD.min() * 0.8, lo, color=GREY, alpha=0.10, lw=0)
    ax.axvspan(lo, hi, color=ORANGE, alpha=0.25, lw=0)
    ax.text(hi * 1.08, 3e-3, f"b_D* in ({lo:g}, {hi:g}]", fontsize=7.8, color=ORANGE, fontweight="bold")
    ax.axhline(1e-6, color=GREY, ls=":", lw=0.9)
    ax.text(2.1, 1.5e-6, "feasible below 1e-6", fontsize=7.2, color=GREY)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50, 100, 200, 500]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(FixedLocator([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1]))
    log_axis(ax)
    ax.set_ylim(3e-11, 3)
    ax.set_xlabel("diamond size b_D = max 2J/m  (units of 1/M)")
    ax.set_ylabel("phase-1 distance to the R = 8 cone")
    ax.set_title("a  Causal-diamond projector on main's R = 8 system", loc="left")
    ax.legend(loc="center right", frameon=False)
    ax.grid(True, which="major")
    ax = axes[1]
    feas = [r for r in d if "a3_max_schur" in r]
    ax.plot([r["b_D"] for r in feas], [r["a3_max_schur"] ** 2 for r in feas], "o-", color=TEAL, ms=4.2,
            label="diamond projector")
    base = c["baseline"]["a3_max_schur_sq"]
    ax.axhline(base, color=BLUE, lw=1.1, label=f"no regulator (this solver) {base:.3f}")
    ref = c["attack1_reference"]
    ax.axhspan(ref["a3sq_max_std_R8_extremal_corner"], ref["a3sq_max_std_R8_table_1_2"], color=GREY, alpha=0.25, lw=0,
               label="Attack 1 recorded 8.964 to 8.976")
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator([50, 100, 200, 500]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("b_D (units of 1/M)")
    ax.set_ylabel("max a3^2 (Schur relaxation)")
    ax.text(0.03, 0.96, "spread ~0.3% = solver tolerance (Clarabel AlmostSolved)", transform=ax.transAxes,
            fontsize=7.2, color=GREY, va="top")
    ax.set_title("b  The a3 bound returns to the unregulated one", loc="left")
    ax.legend(loc="lower right", frameon=False)
    ax.grid(True)
    ax.set_ylim(8.88, 9.02)
    ax = axes[2]
    labels, pole, inv, cols = [], [], [], []
    for r in c["uq_sign_weights"]:
        labels.append(f"U_q k={r['k']}")
        pole.append(max(r["pole_rel_distance"], 1e-12))
        inv.append(max(r["inverted_pole_rel_distance"], 1e-12))
    for r in c["fixed_J_projector_no_tail"]:
        labels.append(f"J <= {r['L']}")
        pole.append(r["pole_rel_distance"])
        inv.append(r["inverted_pole_rel_distance"])
    y = np.arange(len(labels))[::-1]
    ax.scatter(pole, y, color=BLUE, s=24, label="physical pole", zorder=3)
    ax.scatter(inv, y, color=RED, marker="s", s=18, label="inverted pole", zorder=3)
    ax.axvline(1e-6, color=GREY, ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_xlim(3e-13, 3)
    ax.xaxis.set_major_locator(FixedLocator([1e-12, 1e-9, 1e-6, 1e-3, 1]))
    log_axis(ax, "x")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("phase-1 distance")
    ax.set_title("c  U_q ghost weights lose the sign;\n    fixed-J cuts admit neither", loc="left")
    ax.legend(loc="lower left", frameon=False, fontsize=7)
    ax.grid(axis="x")
    fig.suptitle("Blocker A: a positive Lorentz-invariant projector keeps R = 8 positivity once b_D >= 45/M",
                 x=0.01, ha="left")
    fig.tight_layout()
    paths = gc.save_fig_triplet(fig, "gate3_fig2_R8_diamond_scan")
    plt.close(fig)
    return paths


def fig_corner_gate6(m1: Dict[str, Any], m3: Dict[str, Any]) -> Dict[str, Any]:
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.8))
    ax = axes[0]
    F = m1["F_derived_gamma_analogue"]
    L = [r["L"] for r in F["rows"]]
    ax.plot(L, [r["Gamma_L"] for r in F["rows"]], "o-", color=BLUE, ms=3.6, label="Gamma_L = 4 C_L/S_L")
    ax.axhline(F["Gamma_inf"], color=BLUE, ls="--", lw=0.9)
    ax.text(L[-1], F["Gamma_inf"] + 0.25, f"Gamma_inf = {F['Gamma_inf']:.3f}", ha="right", fontsize=7.8, color=BLUE)
    ax.set_xlabel("band L")
    ax.set_ylabel("Gamma (calibrated, scale-free)")
    ax.set_title("a  Connected corner capacity", loc="left")
    ax.grid(True)
    ax2 = ax.twinx()
    E = m1["E_heisenberg_robertson"]["monopole_pair_band_rows"]
    ax2.plot([r["L"] for r in E], [r["ratio"] for r in E], "s-", color=ORANGE, ms=3.2, label="Robertson ratio (q^2, D)")
    ax2.axhline(1.0, color=ORANGE, ls=":", lw=0.9)
    ax2.set_ylabel("Robertson ratio (>= 1 required)", color=ORANGE)
    ax2.spines["right"].set_visible(True)
    ax2.set_xscale("log")
    ax.set_xscale("log")
    for a in (ax, ax2):
        a.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50, 100, 200]))
        a.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f"{v:g}"))
        a.xaxis.set_minor_formatter(NullFormatter())
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center right", frameon=False)
    ax = axes[1]
    C = m1["C_extended_phase_space_bracket"]["rows"]
    ax.plot([r["L"] for r in C], [r["dipole_commutator_relative"] for r in C], "o-", color=PURPLE, ms=3.6,
            label="||[X_+1, X_-1]|| / ||X||^2")
    ax.plot([r["L"] for r in C], [max(r["dipole_commutator_off_edge_max_abs"], 1e-17) for r in C], "x", color=GREY,
            label="off-edge part")
    ax.plot([r["L"] for r in C], [max(r["rotation_closure_max_abs"], 1e-17) for r in C], "^", color=GREEN, ms=3.6,
            label="rotation closure residual")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(FixedLocator([1e-16, 1e-12, 1e-8, 1e-4, 1]))
    log_axis(ax)
    ax.set_ylim(3e-18, 3)
    ax.set_xlabel("band L")
    ax.set_ylabel("magnitude")
    ax.set_title("b  O(kappa^2) bracket: l = 1 commutator lives on the edge", loc="left")
    ax.legend(loc="center right", frameon=False, fontsize=7)
    ax.grid(True)
    ax = axes[2]
    rows = m3["D_reducibility_and_relaxation"]["fixed_rate_relaxation"]["rows"]
    palette = [BLUE, TEAL, GREEN, ORANGE, RED, PURPLE]
    for r, col in zip(rows, palette):
        z = np.array(r["z_sample"])
        w = np.array(r["w_sample"])
        keep = z <= 3.0
        ax.plot(z[keep], w[keep], "-", color=col, lw=1.4,
                label=f"eps = {r['epsilon']:g}, Gamma_r/H_inf = {r['Gamma_r_over_H_inf']:g}")
    ax.axhline(-1.0, color="black", lw=1.0)
    ax.axhspan(-1.08, -1.0, color=RED, alpha=0.12, lw=0)
    ax.text(2.95, -1.05, "phantom: excluded by the monotone trace", ha="right", va="center", fontsize=7.4, color=RED)
    ax.set_ylim(-1.08, -0.74)
    ax.set_xlim(0, 3)
    ax.set_xlabel("redshift z")
    ax.set_ylabel("w(z)")
    ax.set_title("c  Gate 6 handoff: illustrative relaxation ansatz", loc="left")
    ax.legend(loc="upper right", frameon=False, fontsize=6.6)
    ax.grid(True)
    fig.suptitle("Nonlinear corner statistics (Module 1) and the diamond-backreaction rule for Gate 6 (Module 3)",
                 x=0.01, ha="left")
    fig.tight_layout()
    paths = gc.save_fig_triplet(fig, "gate3_fig3_corner_and_gate6")
    plt.close(fig)
    return paths


def make_all() -> Dict[str, Any]:
    gc.apply_arial_style()
    m1 = gc.load_json_strict(PKG_DIR / "module1_results.json")
    m2 = gc.load_json_strict(PKG_DIR / "module2_results.json")
    m3 = gc.load_json_strict(PKG_DIR / "module3_results.json")
    out = {"fig1": fig_projector_rigidity(m2), "fig2": fig_r8_scan(m2), "fig3": fig_corner_gate6(m1, m3)}
    gc.save_json_strict(PKG_DIR / "figures_manifest.json", out)
    return out


if __name__ == "__main__":
    res = make_all()
    for k, v in res.items():
        print(k, v)
