#!/usr/bin/env python3
"""Wave 14 Gate 1 figures (Arial only, no mathtext, 300 dpi PNG + PDF + SVG).

fig1_lattice_v2:            Reverse-Physics Lattice v2 node/edge graph.
fig2_audit_and_obstructions: audit severity counts and the four obstruction modules.

Inputs: lattice_v2/lattice_v2_results.json and audit_summary.json.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
RES = HERE / "lattice_v2" / "lattice_v2_results.json"
SUMMARY = HERE / "audit_summary.json"

plt.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.formatter.use_mathtext": False,
    "text.usetex": False,
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#666666",
    "axes.linewidth": 0.8,
    "xtick.color": "#666666",
    "ytick.color": "#666666",
    "axes.labelcolor": "#191919",
    "text.color": "#191919",
    "savefig.dpi": 300,
})

# Reference palette (dataviz skill): categorical slots in fixed order, status palette for severity.
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = (
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
TEXT, TEXT2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
SEV_COLOR = {"CRITICAL": "#dc3c3d", "MAJOR": "#f18a59", "MINOR": "#fbb315", "VERIFIED_PASS": "#0aac23"}
SEV_LABEL = {"CRITICAL": "Critical", "MAJOR": "Major", "MINOR": "Minor", "VERIFIED_PASS": "Verified pass"}
EDGE_STYLE = {
    "iff": dict(color=BLUE, ls="-", arrow="<|-|>", label="iff (equivalence)"),
    "implies": dict(color=AQUA, ls="-", arrow="-|>", label="implies"),
    "independent": dict(color=ORANGE, ls=(0, (4, 2.5)), arrow="-", label="independent (countermodel)"),
    "excludes": dict(color=YELLOW, ls=(0, (1, 1.6)), arrow="-|>", label="certificate excludes"),
}


def sci_plain(v, _pos=None):
    if v <= 0:
        return ""
    e = int(round(math.log10(v)))
    if abs(v - 10.0**e) > 1e-9 * 10.0**e:
        return ""
    return "1" if e == 0 else f"1e{e}"


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG / f"{name}.{ext}", facecolor=SURF, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 1: lattice graph
# ---------------------------------------------------------------------------

PANELS = {
    "M1": ("M1  Model C versus phantom crossing", "FLRW background; CPL parametrization",
           {"MC": (0.25, 0.86), "WCDM": (0.25, 0.56), "NOCROSS": (0.25, 0.26), "ENDPTS": (0.75, 0.86),
            "CPLCROSS": (0.75, 0.56), "GHOSTFREE": (0.75, 0.26), "NEVERPH": (0.75, 0.0)}),
    "M2": ("M2  Photon LIV bounds versus exact zero", "photon dim-5 dispersion EFT; graviton a3 sector",
           {"ALLEPS": (0.155, 0.86), "SYM": (0.5, 0.86), "BIREF0": (0.845, 0.86), "XI0": (0.5, 0.56),
            "LIVB": (0.25, 0.20), "A3": (0.78, 0.20)}),
    "M3": ("M3  TT corner pullback versus Ward closure", "continuum linearized TT; band-L truncation",
           {"PULL": (0.25, 0.86), "FULLV0": (0.25, 0.56), "MONO0": (0.25, 0.26), "MIXED": (0.75, 0.56),
            "WARD": (0.75, 0.26), "W30": (0.25, 0.0), "Q0": (0.75, 0.0)}),
    "M4": ("M4  Island membership versus box (P2S-C1)", "Wave 12 R = 8 partial-wave SDP",
           {"SLICE": (0.2, 0.86), "FARKAS": (0.8, 0.86), "ISL": (0.5, 0.56), "BOX": (0.5, 0.26),
            "AXIS4": (0.5, 0.0)}),
}
SHORT = {
    "MC": "Model C coupled system, Q = beta H rho_DE",
    "WCDM": "Constant-w wCDM, w_shift = w0 + beta/3",
    "NOCROSS": "No crossing of w = -1",
    "ENDPTS": "Signs of 1 + w0 and 1 + w0 + wa differ",
    "CPLCROSS": "CPL crossing (DESY5, Pantheon+, All-5)",
    "GHOSTFREE": "Ghost-free prior: w0 >= -1, beta >= 0",
    "NEVERPH": "Never phantom: 1 + w_shift >= 0",
    "ALLEPS": "|xi| <= eps for every eps > 0",
    "SYM": "Exact P/CPT symmetry xi -> -xi",
    "BIREF0": "Birefringence zero at all energies",
    "XI0": "Exact xi = 0",
    "LIVB": "Finite bounds |xi| <= eps (GRB 221009A, IXPE)",
    "A3": "Graviton cubic coefficient a3",
    "PULL": "Linearized TT corner pullback",
    "FULLV0": "Full-sphere area variance = 0",
    "MONO0": "Monopole empty, C_0 = 0",
    "MIXED": "Every l >= 2 mode mixed, nu_l in (1.03960, 1.13706]",
    "WARD": "W3 + Q-flux = 0 (every truncation)",
    "W30": "W3 = 0",
    "Q0": "Q-flux = 0",
    "SLICE": "Slice-maximum certificate",
    "FARKAS": "Lifted Farkas certificate",
    "ISL": "Convex island membership",
    "BOX": "Per-coordinate bounding box",
    "AXIS4": "Support test on 4 axis directions",
}
EDGE_TEXT = {"iff": "iff", "implies": "implies", "independent": "independent", "excludes": "excludes"}
BW, BH = 0.32, 0.18


def wrap(label, width=21):
    words, lines, cur = label.split(), [], ""
    for w in words:
        if len(cur) + len(w) + (1 if cur else 0) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}" if cur else w
    lines.append(cur)
    return "\n".join(lines)


def clip(c, d):
    """Point where the ray from box center c in direction d leaves the box."""
    dx, dy = d
    tx = (BW / 2) / abs(dx) if abs(dx) > 1e-12 else math.inf
    ty = (BH / 2) / abs(dy) if abs(dy) > 1e-12 else math.inf
    t = min(tx, ty)
    return (c[0] + t * dx, c[1] + t * dy)


def fig1(res):
    edges = res["lattice"]["edges"]
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 7.2))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.08, hspace=0.30, wspace=0.08)
    for ax, (mod, (title, scope, pos)) in zip(axs.flat, PANELS.items()):
        ax.set_xlim(-0.03, 1.03)
        ax.set_ylim(-0.12, 1.0)
        ax.axis("off")
        ax.text(0.0, 1.10, title, transform=ax.transAxes, fontsize=8.6, fontweight="bold", va="bottom")
        ax.text(0.0, 1.035, scope, transform=ax.transAxes, fontsize=7.0, color=TEXT2, va="bottom")
        for nid, (x, y) in pos.items():
            ax.add_patch(FancyBboxPatch((x - BW / 2, y - BH / 2), BW, BH,
                                        boxstyle="round,pad=0.0,rounding_size=0.025",
                                        fc="#f5f5f5", ec="#9c9c9c", lw=0.7, zorder=2))
            ax.text(x, y, wrap(SHORT[nid]), ha="center", va="center", fontsize=6.6, zorder=3,
                    linespacing=1.12)
        seen = {}
        for e in edges:
            if e["src"] not in pos or e["dst"] not in pos:
                continue
            key = frozenset((e["src"], e["dst"]))
            k = seen.get(key, 0)
            seen[key] = k + 1
            st = EDGE_STYLE[e["type"]]
            c0, c1 = pos[e["src"]], pos[e["dst"]]
            d = (c1[0] - c0[0], c1[1] - c0[1])
            nrm = math.hypot(*d)
            d = (d[0] / nrm, d[1] / nrm)
            n_par = sum(1 for f in edges if frozenset((f["src"], f["dst"])) == key)
            off = 0.0 if n_par == 1 else (-0.05 if k == 0 else 0.05)
            a_, b_ = sorted(key)
            cd = (pos[b_][0] - pos[a_][0], pos[b_][1] - pos[a_][1])
            cn = math.hypot(*cd)
            perp = (-cd[1] / cn * off, cd[0] / cn * off)
            p0 = clip((c0[0] + perp[0], c0[1] + perp[1]), d)
            p1 = clip((c1[0] + perp[0], c1[1] + perp[1]), (-d[0], -d[1]))
            ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=st["arrow"], mutation_scale=8, color=st["color"],
                                         lw=1.4, ls=st["ls"], zorder=1.5, shrinkA=1, shrinkB=1))
            mx, my = (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2
            if abs(d[1]) < 0.2:
                ax.text(mx, my + 0.035, EDGE_TEXT[e["type"]], ha="center", va="bottom", fontsize=6.0,
                        color=TEXT, zorder=4)
            elif n_par == 2:
                right = perp[0] > 0
                ax.text(mx + (0.015 if right else -0.015), my, EDGE_TEXT[e["type"]],
                        ha="left" if right else "right", va="center", fontsize=6.0, color=TEXT, zorder=4)
            else:
                ax.text(mx, my, EDGE_TEXT[e["type"]], ha="center", va="center", fontsize=6.0, color=TEXT,
                        zorder=4, bbox=dict(boxstyle="round,pad=0.12", fc=SURF, ec="none"))
    handles = [plt.Line2D([0], [0], color=v["color"], ls=v["ls"], lw=1.4, label=v["label"])
               for v in EDGE_STYLE.values()]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=4, frameon=False,
               handlelength=2.6, columnspacing=1.4)
    fig.text(0.5, 0.004, "Open, not machine-checked: Track 2 exact-loop arc (119 of 132 solves PrimalInfeasible; "
             "solver statuses, no certificates). Lattice v1 (d0e2d6f) is not imported.",
             ha="center", va="bottom", fontsize=6.4, color=TEXT2)
    counts = res["lattice"]["edge_type_counts"]
    n_thm = res["lean_static"]["n_theorems"]
    fig.suptitle(f"Reverse-Physics Lattice v2: {len(res['lattice']['nodes'])} propositions and "
                 f"{sum(counts.values())} edges, each edge a pure-Init Lean 4.36 theorem\n"
                 f"({counts['iff']} iff, {counts['implies']} implies, {counts['independent']} independence "
                 f"countermodels, {counts['excludes']} exclusion certificates; {n_thm} theorems, standard axioms only)",
                 fontsize=8.8, y=0.985)
    save(fig, "fig1_lattice_v2")


# ---------------------------------------------------------------------------
# Figure 2: audit severity + obstruction panels
# ---------------------------------------------------------------------------

def panel_label(ax, s):
    ax.text(-0.13, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def fig2(res, summary):
    fig = plt.figure(figsize=(7.4, 8.4))
    gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.34, left=0.1, right=0.98, top=0.95, bottom=0.06)

    # (a) severity counts per audited area
    ax = fig.add_subplot(gs[0, :])
    areas = summary["areas"]
    names = [a["short"] for a in areas]
    sev = ["CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS"]
    left = np.zeros(len(areas))
    y = np.arange(len(areas))[::-1]
    for s in sev:
        vals = np.array([a["counts"][s] for a in areas], dtype=float)
        ax.barh(y, vals, left=left, color=SEV_COLOR[s], height=0.62, edgecolor=SURF, linewidth=1.0,
                label=SEV_LABEL[s])
        for yi, l0, v in zip(y, left, vals):
            if v >= 1:
                ax.text(l0 + v / 2, yi, f"{int(v)}", ha="center", va="center", fontsize=7, color=TEXT)
        left += vals
    for yi, tot in zip(y, left):
        ax.text(tot + 0.4, yi, f"{int(tot)}", ha="left", va="center", fontsize=7, color=TEXT2)
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.set_xlabel("Number of findings")
    ax.set_xlim(0, max(left) * 1.12 + 1)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
    t = summary["totals"]
    ax.set_title(f"Cross-family audit: {t['CRITICAL']} critical, {t['MAJOR']} major, {t['MINOR']} minor, "
                 f"{t['VERIFIED_PASS']} verified pass", pad=18)
    panel_label(ax, "a")

    # (b) Model C vs CPL
    ax = fig.add_subplot(gs[1, 0])
    z = np.linspace(0, 2.5, 300)
    a = 1 / (1 + z)
    cols = [BLUE, ORANGE, AQUA]
    for (lab, fit), c in zip(res["model_c"]["cpl_recorded_fits"].items(), cols):
        w = fit["w0_median"] + fit["wa_median"] * (1 - a)
        ax.plot(z, w, color=c, lw=1.6, label=f"CPL fit, {lab.replace('PantheonPlus', 'Pantheon+')}")
        ax.plot([fit["z_cross"]], [-1], "o", ms=4.5, color=c, mec=SURF, mew=0.8)
    for b in res["model_c"]["ode_vs_wcdm_benchmarks"]:
        ax.plot(z, np.full_like(z, b["w_shift"]), color=VIOLET, lw=1.0, alpha=0.85)
    ax.plot([], [], color=VIOLET, lw=1.0, label="Model C benchmarks (constant)")
    ax.axhline(-1, color=TEXT2, lw=0.8, ls=(0, (3, 2)))
    ax.text(2.48, -1.02, "w = -1", ha="right", va="top", fontsize=7, color=TEXT2)
    ax.set_xlabel("Redshift z")
    ax.set_ylabel("Effective dark-energy w(z)")
    ax.set_ylim(-1.45, -0.6)
    ax.legend(loc="lower left", frameon=False, fontsize=6.6)
    ax.set_title("M1: Model C is constant-w; data fits cross -1")
    panel_label(ax, "b")

    # (c) nu_l, shown as the excess over its limit so the rounded floor is visible
    ax = fig.add_subplot(gs[1, 1])
    ls = np.unique(np.round(np.logspace(np.log10(2), 3.3, 160)).astype(int))
    nu = np.sqrt([((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) ** 2 /
                  (math.pi**2 * 6 * (l - 1) * l**2 * (l + 1) ** 2 * (l + 2))
                  for l in ls.tolist()])  # Python ints: the numerator overflows int64 near l = 1000
    nu_inf = res["corner"]["nu_inf"]
    nu_2 = res["corner"]["nu_2"]
    lfirst = res["corner"]["first_l_with_nu_below_1p0396"]
    floor_gap = 1.0396 - nu_inf
    ax.plot(ls, nu - nu_inf, color=BLUE, lw=1.6)
    ax.axhline(floor_gap, color=ORANGE, lw=1.0, ls=(0, (1, 1.4)))
    ax.text(2.2, floor_gap * 1.5, "rounded floor 1.0396 of the brief", fontsize=6.8, color=TEXT,
            va="bottom")
    nu_l1 = res["corner"]["nu_values"][str(lfirst)]
    ax.plot([lfirst], [nu_l1 - nu_inf], marker="o", ms=5, color=ORANGE, mec=SURF, mew=0.8, ls="none")
    ax.annotate(f"crossed at l = {lfirst}", xy=(lfirst, nu_l1 - nu_inf), xytext=(60, 4.5e-7),
                fontsize=6.8, color=TEXT, arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.7))
    ax.plot([2], [nu_2 - nu_inf], marker="o", ms=5, color=BLUE, mec=SURF, mew=0.8, ls="none")
    ax.text(2.6, nu_2 - nu_inf, f"nu_2 = {nu_2:.6f}", fontsize=6.8, color=TEXT, va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(sci_plain))
        axis.set_minor_formatter(FuncFormatter(lambda v, p: ""))
    ax.set_ylim(5e-8, 0.4)
    ax.set_xlabel("Corner multipole l")
    ax.set_ylabel(f"nu_l minus its limit {nu_inf:.6f}")
    ax.set_title("M3: nu_l falls toward 1.039596, never reaches it")
    panel_label(ax, "c")

    # (d) cap variance
    ax = fig.add_subplot(gs[2, 0])
    u = np.linspace(0, 2, 400)
    v = u * (2 - u) * (3 * (u - 1) ** 2 + 1)
    ax.plot(u, v, color=BLUE, lw=1.6, label="pulled-back cap variance")
    ax.plot([2.0], [1.6], marker="*", ms=9, color=ORANGE, mec=SURF, mew=0.6, ls="none",
            label="imposed monopole (Wave 10), illustrative")
    ax.plot([0, 2], [0, 0], "o", ms=4.5, color=BLUE, mec=SURF, mew=0.8)
    ax.annotate("full sphere: exactly 0\n(monopole empty)", (2, 0), (1.18, 0.35), fontsize=6.8,
                arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.7))
    ax.set_xlabel("Cap size u = 1 - cos(alpha)")
    ax.set_ylabel("Var(dA_cap) / ((pi/3) G R^2)")
    ax.set_xlim(-0.05, 2.12)
    ax.legend(loc="upper left", frameon=False, fontsize=6.6)
    ax.set_title("M3: variance zero iff cap empty or full sphere")
    panel_label(ax, "d")

    # (e) island vs box: only the g2 ceiling of the box is plotted (its g0 extent is not used)
    ax = fig.add_subplot(gs[2, 1])
    isl = res["island"]["audit13"]
    g0s, g2s = isl["point_g0_g2"]
    ceil = isl["claimed_1d_ceiling_R8_noj0_g2"]
    ax.axhline(ceil, color=TEXT2, lw=0.9, ls=(0, (3, 2)))
    ax.text(4.68, ceil + 0.07, f"per-coordinate g2 ceiling {ceil:.4f}: box passes", ha="right",
            va="bottom", fontsize=6.8, color=TEXT2)
    ax.vlines(g0s - 0.025, 0, isl["slice_g2_max_no_j0"], color=AQUA, lw=2.4,
              label="island slice at the benchmark g0, no_j0")
    ax.vlines(g0s + 0.025, 0, isl["slice_g2_max_std"], color=BLUE, lw=2.4,
              label="island slice at the benchmark g0, std")
    ax.plot([g0s], [g2s], marker="X", ms=8, color="#dc3c3d", mec=SURF, mew=0.7, ls="none",
            label="module2b benchmark: inside box, outside island")
    ax.set_xlim(3.0, 4.7)
    ax.set_ylim(0, 4.4)
    ax.set_xlabel("g0 (both slices at the benchmark g0; bars offset)")
    ax.set_ylabel("g2")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.84), frameon=False, fontsize=6.4)
    ax.set_title("M4: box passes, slice certificate excludes")
    ax.text(g0s + 0.07, g2s, f"benchmark g2 = {g2s:.4f}\n{100 * (g2s / isl['slice_g2_max_no_j0'] - 1):.1f} %"
            " above the no_j0 slice maximum", fontsize=6.6, va="center")
    panel_label(ax, "e")
    save(fig, "fig2_audit_and_obstructions")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["fig1", "fig2"])
    args = ap.parse_args()
    res = json.loads(RES.read_text(encoding="utf-8"))
    if args.only in (None, "fig1"):
        fig1(res)
    if args.only in (None, "fig2"):
        fig2(res, json.loads(SUMMARY.read_text(encoding="utf-8")))


if __name__ == "__main__":
    main()
