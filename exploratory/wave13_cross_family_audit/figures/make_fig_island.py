#!/usr/bin/env python3
"""Figure: Wave 12 module2d 'inside the island' test vs the true R = 8 island cross-section.

Panels (a) std and (b) no_j0: the R = 8 SM+GR island at the Wave 10 benchmark (lambda = G_N M_gap^2 = 9.37e-4,
mu = M_Z) sliced at the string-point a3 = 1.2e-6; filled = original module2c grid (44 heavy-mass bins),
line = upper edge on the 4x heavy-mass grid; dashed rectangle = the per-coordinate bounding box module2d uses as its
membership test; markers = the four loop-shifted string points and the VS tree point.
Panel (c): slice maximum g2_max at the 4d_optical_hh/FW-B g0 under heavy-mass grid refinement (from
audit_probe_results.json, p2s_grid_convergence), with the string g2 as a reference line.

Text is Arial only (TrueType, Type 42 embedding), no mathtext. Run from this folder:
    python3 make_fig_island.py [--recompute] [--data-only]
Island slice data are cached in fig_island_data.json (strict JSON).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
sys.path.insert(0, str(AUDIT))
import audit_probes as ap  # noqa: E402

DATA = HERE / "fig_island_data.json"
OUT = HERE / "fig1_island_box_test_vs_cross_section"
WIDE = 6.75
BLUE, ORANGE, RED, GREY, DARK = "#0072B2", "#E69F00", "#D55E00", "#7F7F7F", "#00466E"


def compute_slices() -> dict:
    pc = ap.pc
    lam = pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    g0_grid = sorted(set(np.round(np.concatenate([np.geomspace(0.012, 0.5, 6), np.linspace(0.5, 12.0, 24)]), 6).tolist()
                         + [round(p[1], 6) for p in ap.STRING_POINTS]))
    out = {"lambda": lam, "a3": ap.A3_STRING, "g0_grid": g0_grid, "grids": {}}
    for glbl, dens in (("x1", 1), ("x4", 4)):
        sd = ap.m2c._build_ir_smeared_system(R=8) if dens == 1 else ap.build_dense_system(8, dens)
        v, _, _, _ = ap.m2d._build_ir_rhs_and_floors(sd, "SM_plus_GR", pc.M_GAP_BENCHMARK_GEV, pc.M_Z_GEV, lam)
        res = {}
        for corner in ("std", "no_j0"):
            lo_hi = {"g2_min": [], "g2_max": [], "status": []}
            for g0 in g0_grid:
                pair = []
                for sense, key in ((-1, "g2_min"), (+1, "g2_max")):
                    val, st = None, None
                    for variant in (0, 1, 2):
                        r = ap.eft_problem(sd, v, lam, corner, {"g0": g0, "a3": ap.A3_STRING}, ("g2", sense), variant=variant)
                        st = r["status"]
                        if "value" in r:
                            val = r["value"]
                            break
                    lo_hi[key].append(val)
                    pair.append(st)
                lo_hi["status"].append(pair)
            res[corner] = lo_hi
            print(f"{glbl} {corner} done", flush=True)
        out["grids"][glbl] = res
    return out


def style() -> None:
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.default": "regular",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 7.5,
        "axes.labelsize": 7.5,
        "legend.fontsize": 6.5,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "lines.linewidth": 1.1,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def main() -> None:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--recompute", action="store_true")
    ap_.add_argument("--data-only", action="store_true", help="compute and cache the island slices, do not plot")
    args = ap_.parse_args()
    if args.recompute or not DATA.exists():
        t0 = time.time()
        data = compute_slices()
        data["seconds"] = round(time.time() - t0, 1)
        DATA.write_text(json.dumps(ap._jsonable(data), indent=1, allow_nan=False) + "\n", encoding="utf-8")
    if args.data_only:
        return
    data = json.loads(DATA.read_text(encoding="utf-8"))
    m2d = json.loads((ap.P2_DIR / "module2d_results.json").read_text(encoding="utf-8"))["loop_shifted_string_compatibility"]
    conv = json.loads((AUDIT / "audit_probe_results.json").read_text(encoding="utf-8"))["p2s_grid_convergence"]

    style()
    fig, axes = plt.subplots(1, 3, figsize=(WIDE, 2.45), layout="constrained",
                             gridspec_kw={"width_ratios": [1.0, 1.0, 0.82]})
    g0 = np.array(data["g0_grid"])
    vs_g0, vs_g2 = ap.pc.VS_TREE_G0, ap.pc.VS_TREE_G2
    for ax, corner, box_key, letter in ((axes[0], "std", "bounds_R8_std", "a"), (axes[1], "no_j0", "bounds_R8_noj0", "b")):
        lo = np.array([np.nan if v is None else v for v in data["grids"]["x1"][corner]["g2_min"]], dtype=float)
        hi = np.array([np.nan if v is None else v for v in data["grids"]["x1"][corner]["g2_max"]], dtype=float)
        hi4 = np.array([np.nan if v is None else v for v in data["grids"]["x4"][corner]["g2_max"]], dtype=float)
        lo4 = np.array([np.nan if v is None else v for v in data["grids"]["x4"][corner]["g2_min"]], dtype=float)
        ok = np.isfinite(lo) & np.isfinite(hi) & (lo <= hi)  # g2_min > g2_max means an empty slice (beyond the island tip)
        ax.fill_between(g0[ok], lo[ok], hi[ok], color=BLUE, alpha=0.22, lw=0, label="Island slice at string a3 (original grid)")
        ax.plot(g0[ok], hi[ok], color=BLUE, lw=0.8)
        ok4 = np.isfinite(hi4) & np.isfinite(lo4) & (lo4 <= hi4)
        ax.plot(g0[ok4], hi4[ok4], color=DARK, lw=1.0, ls=(0, (4, 1.5)), label="Upper edge, 4x mass grid")
        b = m2d[box_key]
        ax.add_patch(matplotlib.patches.Rectangle((b["g0_min"], b["g2_min"]), b["g0_max"] - b["g0_min"], b["g2_max"] - b["g2_min"],
                                                  fill=False, ec=GREY, lw=1.0, ls=(0, (2.5, 2)), label="module2d bounding-box test"))
        xs = [p[1] for p in ap.STRING_POINTS]
        ys = [p[2] for p in ap.STRING_POINTS]
        ax.scatter(xs, ys, s=16, marker="D", color=ORANGE, edgecolor="black", linewidth=0.4, zorder=5, label="Loop-shifted string points")
        ax.scatter([vs_g0], [vs_g2], s=26, marker="*", color="black", zorder=5, label="VS tree point")
        if corner == "no_j0":
            bc = [(0.05, 3.70), (10.5, 0.01)]
            ax.scatter([c[0] for c in bc], [c[1] for c in bc], s=22, marker="x", color=RED, linewidth=1.0, zorder=6,
                       label="Infeasible points inside box", clip_on=False)
        if corner == "std":
            ax.text(0.35, 4.3, "Box extends beyond the view,\nto g0 = 31.7 and g2 = 14.2", fontsize=6, color=GREY, ha="left", va="top")
        ax.set_xlim(0, 12)
        ax.set_ylim(0, 4.5)
        ax.set_xlabel("g0 (M_gap = 1)")
        ax.text(0.0, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=8.5, va="bottom", ha="left")
        ax.text(0.06, 1.02, "std corner, R = 8" if corner == "std" else "no_j0 corner, R = 8", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=7)
    axes[0].set_ylabel("g2 (M_gap = 1)")
    axes[1].tick_params(labelleft=False)

    # (c) refinement of the slice maximum at the 4d_optical_hh/FW-B g0
    ax = axes[2]
    pt = ap.STRING_POINTS[0]
    seq = ["x1", "x2", "x4", "x8", "x16"]
    nbins = []
    for lbl in seq:
        n = {"x1": 44, "x2": 88, "x4": 176, "x8": 352, "x16": 704}[lbl]
        nbins.append(n)
    for corner, col, mk in (("std", BLUE, "o"), ("no_j0", DARK, "s")):
        key = f"{pt[0]}:{corner}:slice_g2_max"
        vals = [conv["levels"][l][key]["value"] for l in seq]
        ax.plot(nbins, vals, color=col, marker=mk, ms=3.2, lw=1.0, label=f"Slice g2_max, {corner}")
        est = conv["extrapolation"][key]["continuum_estimate"]
        ax.axhline(est, color=col, lw=0.7, ls=(0, (1, 1.5)))
        ax.text(46, est + 0.008, f"extrapolated limit {est:.2f}", color=col, fontsize=6, ha="left", va="bottom")
    ax.axhline(pt[2], color=ORANGE, lw=1.2, label="String point g2")
    ax.set_xscale("log", base=2)
    ax.set_xticks(nbins)
    ax.set_xticklabels([str(n) for n in nbins])
    ax.minorticks_off()
    ax.set_xlabel("Heavy-mass bins in spectral grid")
    ax.set_ylabel("g2_max at g0 = 3.573")
    ax.set_ylim(1.4, 2.3)
    ax.text(0.0, 1.02, "c", transform=ax.transAxes, fontweight="bold", fontsize=8.5, va="bottom", ha="left")
    ax.text(0.09, 1.02, "string g0 of 4d_optical_hh/FW-B", transform=ax.transAxes, ha="left", va="bottom", fontsize=7)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.95), frameon=False, handlelength=1.6)

    h, l = axes[1].get_legend_handles_labels()
    h0, l0 = axes[0].get_legend_handles_labels()
    order = {}
    for hh, ll in list(zip(h0, l0)) + list(zip(h, l)):
        order.setdefault(ll, hh)
    fig.legend(list(order.values()), list(order.keys()), loc="outside lower center", ncol=3, frameon=False, handlelength=1.8,
               columnspacing=1.2)
    fig.savefig(OUT.with_suffix(".pdf"))
    fig.savefig(OUT.with_suffix(".svg"))
    print("wrote", OUT.with_suffix(".pdf").name, OUT.with_suffix(".svg").name)


if __name__ == "__main__":
    main()
