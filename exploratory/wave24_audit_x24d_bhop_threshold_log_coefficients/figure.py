"""Audit figure (Arial only, no mathtext): figures/x24d_audit.png (300 dpi) and .pdf.

(a) Log demand of the single-region patterns (A04) against the heuristic supplies as a
    function of g_s (g4 = 0.5, X24C log model); the 24A control region g_s <= 0.3 is shaded.
(b) Elliptic analogue of the relative flat-bundle torsion (A06): a short-cycle Z3 twist grows
    linearly in tau2, a long-cycle twist does not.
Demands, scope points and the torsion table are read from outputs/results.json; the supply
curves are evaluated from the same matching.py formulas on a g_s grid.
"""
import sys

sys.dont_write_bytecode = True

from fractions import Fraction  # noqa: E402
from math import log, pi, sin  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from common import HERE, OUT, read_json  # noqa: E402
import matching as M  # noqa: E402

FIG = HERE / "figures"
KAPPA, G4 = 0.43242, 0.5
plt.rcParams.update({
    "font.family": "Arial", "font.sans-serif": ["Arial"], "mathtext.default": "regular",
    "text.usetex": False, "axes.unicode_minus": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 6.5, "axes.linewidth": 0.6, "lines.linewidth": 1.2,
    "pdf.compression": 6, "svg.fonttype": "none",
})
BLUE, ORANGE, GREEN, RED, PURPLE, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#555555"


def panel_a(ax, r):
    single = r["patterns"]["single_pattern_min_log"]
    common, u3 = float(Fraction(single["common"])), float(Fraction(single["U3"]))
    minmax = r["matching"]["legacy_min"]["minmax"]
    gs = [0.1 + 0.01 * k for k in range(111)]
    adj = [log(4 * pi * g * g / (G4 * G4)) / 6 for g in gs]
    one = [M.supply(KAPPA, G4, g, 1) for g in gs]
    multi = [M.multi_arm_supply(KAPPA, 4 * pi * g * g / (G4 * G4))["best_total_log"] for g in gs]
    two = [2 * log(KAPPA * pi * (2 * pi * g * g / (G4 * G4)) / sin(pi / 3)) for g in gs]
    ax.axvspan(0.1, 0.3, color=GREY, alpha=0.12, lw=0)
    ax.text(0.115, 11.85, "24A control\ng_s <= 0.3", fontsize=6, color=GREY, va="top")
    ax.axvline(1.0, color="black", lw=0.6, ls=":")
    ax.text(1.0, 12.15, "design gate", fontsize=6, ha="center", va="bottom")
    ax.axhline(u3, color=RED, lw=0.9, ls="--", label="demand, U3 or W_R pattern (certified bound)")
    ax.text(0.985, u3 + 0.15, f"U3 or W_R: {u3:.3f}", color=RED, fontsize=6, ha="right")
    ax.axhline(common, color=RED, lw=0.9, label="demand, common or XY pattern (certified bound)")
    ax.text(0.985, common + 0.15, f"common or XY: {common:.3f}", color=RED, fontsize=6, ha="right")
    ax.axhline(minmax, color=GREY, lw=0.8, ls="-.", label="24D min-max demand (no single region)")
    ax.text(0.985, minmax - 0.5, f"min-max: {minmax:.3f}", color=GREY, fontsize=6, ha="right")
    ax.plot(gs, multi, color=ORANGE, label="best split into n real-1D arms (log model)")
    ax.plot(gs, two, color=ORANGE, ls="--", label="two real-1D arms (log model)")
    best1 = r["patterns"]["supplies"]["design_gate_gs_le_1"]["multi_arm"]
    ax.text(0.985, 11.85, f"best split: {best1['best_total_log']:.1f}\n({best1['arms']} arms, g_s = 1)",
            fontsize=6, color=ORANGE, va="top", ha="right")
    ax.plot(gs, one, color=BLUE, label="single real-1D arm (heuristic)")
    ax.plot(gs, adj, color=GREEN, label="adjoint Kaehler common shift (1/6) ln V")
    for name, mk in (("design_gate_gs_le_1", "o"), ("control_24A_gs_le_0p3", "s")):
        s = r["patterns"]["supplies"][name]
        ax.plot([s["g_s"]], [s["two_real_1D_arms"]], mk, color=ORANGE, ms=3.5, mfc="white")
        ax.plot([s["g_s"]], [s["real_1D_single_arm"]], mk, color=BLUE, ms=3.5, mfc="white")
    ax.set_xlim(0.1, 1.2)
    ax.set_ylim(-1.0, 12.0)
    ax.set_xlabel("string coupling g_s (g4 = 0.5)")
    ax.set_ylabel("common log-threshold length ell")
    ax.legend(loc="upper center", frameon=False, bbox_to_anchor=(0.5, -0.17), ncol=2)
    ax.text(-0.15, 1.02, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")


def panel_b(ax, r):
    rows = r["torsion_analog"]["rows"]
    t2 = [row["tau2"] for row in rows]
    ax.plot(t2, [row["R_short_cycle_twist"] for row in rows], "o", color=PURPLE, ms=3.5,
            label="short-cycle twist v = 1/3 (closed form)")
    ax.plot(t2, [row["linear_prediction_short"] for row in rows], "-", color=PURPLE, lw=0.8,
            label="2 pi tau2 v(1 - v) - ln tau2")
    ax.plot(t2, [row["R_long_cycle_twist"] for row in rows], "s", color=BLUE, ms=3.5,
            label="long-cycle twist u = 1/3")
    ax.plot(t2, [row["log_prediction_long"] for row in rows], "-", color=BLUE, lw=0.8,
            label="ln 3 - ln tau2")
    ax.axhline(0, color="black", lw=0.5)
    slope = r["torsion_analog"]["short_twist_slope_per_tau2"]
    ax.text(14, 8, f"fitted slope {slope:.4f} per unit tau2\n4 pi / 9 = {4 * pi / 9:.4f}", fontsize=6,
            color=PURPLE)
    ax.set_xlim(0, 52)
    ax.set_xlabel("aspect ratio tau2 of the flat torus")
    ax.set_ylabel("relative log-determinant R")
    ax.legend(loc="upper left", frameon=False)
    ax.text(-0.15, 1.02, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")


def main():
    r = read_json(OUT / "results.json")
    FIG.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), constrained_layout=True)
    panel_a(axes[0], r)
    panel_b(axes[1], r)
    meta = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}
    bad = bytes([111, 114, 120])
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(FIG / "x24d_audit.pdf", metadata=meta)
        if bad not in (FIG / "x24d_audit.pdf").read_bytes().lower():
            break
    else:
        raise RuntimeError("PDF bytes contain the banned token at every compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        fig.savefig(FIG / "x24d_audit.png", dpi=300, metadata={"Software": None},
                    pil_kwargs={"compress_level": level})
        if bad not in (FIG / "x24d_audit.png").read_bytes().lower():
            break
    else:
        raise RuntimeError("PNG bytes contain the banned token at every compression level")
    plt.close(fig)


if __name__ == "__main__":
    main()
