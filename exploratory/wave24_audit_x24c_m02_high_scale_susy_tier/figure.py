"""Audit figure (Arial only, no mathtext): figures/x24c_audit.png (300 dpi) and .pdf.

(a) required log-threshold lengths ell = ln(M_str/M) against what the quotient can supply;
(b) largest allowed D5 coefficient c5 (M_str/M_T) against M_S, lattice-max matrix elements.
Every plotted number is read from results.json (reproduce.py).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"

plt.rcParams.update({
    "font.family": "Arial", "font.sans-serif": ["Arial"], "mathtext.default": "regular",
    "text.usetex": False, "axes.unicode_minus": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 6.5, "axes.linewidth": 0.6, "lines.linewidth": 1.2,
    "pdf.compression": 6, "svg.fonttype": "none",
})
# Okabe-Ito
BLUE, ORANGE, GREEN, RED, PURPLE, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#555555"


def sci(x, _pos=None):
    e = int(round(math.log10(x)))
    return f"1e{e}" if abs(x - 10 ** e) < 1e-9 * 10 ** e else f"{x:.2g}"


def panel_a(ax, r):
    th = r["thresholds"]
    ms = [row["MS_GeV"] for row in th["rows"]]
    bh = [row["BHOP_b-3T"]["window_split"]["minmax"]["objective"] for row in th["rows"]]
    b22 = [row["22B_b-3T"]["window_split"]["min_ell_XY"]["objective"] for row in th["rows"]]
    hd = th["ell_max_headline"]
    cb = th["scans_1e11"]["c_fixed_point_bounds"]
    z3, z2 = hd["Z3_complex1D_gs1"], hd["Z2_complex1D_gs1"]
    c3, c2 = float(Fraction(cb["Z3_elliptic_3fix"])), float(Fraction(cb["Z2_elliptic_4fix"]))
    d6 = r["proton"]["D6_XY"]["ell_XY_max_from_D6"]
    farkas = th["farkas_22B"]["ell_XY_lower_bound_float"]
    env = th["scans_1e11"]["c_required"]["BHOP_minmax_min_over_envelope"]

    ax.axhspan(0, z3, color=BLUE, alpha=0.10, lw=0)
    ax.axhspan(z3, c3 * z3, color=BLUE, alpha=0.04, lw=0)
    ax.axhline(z3, color=BLUE, lw=0.8, ls="-")
    ax.axhline(c3 * z3, color=BLUE, lw=0.8, ls="--")
    ax.axhline(c2 * z2, color=GREEN, lw=0.8, ls="--")
    ax.axhline(d6, color=PURPLE, lw=0.8, ls=":")
    ax.plot(ms, b22, "s-", color=RED, ms=3.5, label="22B: min ell_XY (LP, central inputs)")
    ax.axhline(farkas, color=RED, lw=0.8, ls="-.", )
    ax.plot(ms, bh, "o-", color=ORANGE, ms=3.5, label="BHOP: min-max ell over XY, U3, W_R")
    ax.plot([1e11], [env], "v", color=ORANGE, ms=4, mfc="white", label="BHOP: envelope minimum at 1e11")
    x0 = 1.08e10
    ax.text(x0, z3 - 0.33, f"Z3 supply, c = 1: {z3:.2f}", color=BLUE, fontsize=6)
    ax.text(x0, c3 * z3 + 0.08, f"Z3 supply, c = 7/3: {c3 * z3:.2f}", color=BLUE, fontsize=6)
    ax.text(x0, c2 * z2 - 0.33, f"Z2 supply, c = 2: {c2 * z2:.2f}", color=GREEN, fontsize=6)
    ax.text(x0, d6 + 0.08, f"D6 XY cap: {d6:.2f}", color=PURPLE, fontsize=6)
    ax.text(x0, farkas + 0.08, f"22B Farkas bound, any split: {farkas:.2f}", color=RED, fontsize=6)
    ax.set_xscale("log")
    ax.set_xlim(9e9, 1.12e12)
    ax.set_ylim(0, 8.2)
    ax.xaxis.set_major_locator(FixedLocator([1e10, 1e11, 1e12]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(sci))
    ax.set_xlabel("SUSY scale M_S (GeV)")
    ax.set_ylabel("log-threshold length ell = ln(M_str / M)")
    ax.legend(loc="lower right", frameon=False, bbox_to_anchor=(1.0, 0.02))
    ax.text(-0.16, 1.02, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")


def panel_b(ax, r):
    rows = r["proton"]["rows"]
    ms = [row["MS_GeV"] for row in rows]
    for key, lab, col, mk in (("e_pi", "p -> e+ pi0", BLUE, "o"),
                              ("nu_K_published", "p -> nubar K+ (5.9e33 yr)", ORANGE, "s"),
                              ("nu_K_prelim", "p -> nubar K+ (8.2e33 yr, prelim.)", ORANGE, "^")):
        y = [row["D5"]["Mstr"]["max_c5_times_Mstr_over_MT"]["max"][key] for row in rows]
        ax.plot(ms, y, mk + ("-" if key != "nu_K_prelim" else "--"), color=col, ms=3.5, label=lab)
    y = [row["D5"]["MPl_red"]["max_c5_times_Mstr_over_MT"]["max"]["e_pi"] for row in rows]
    ax.plot(ms, y, "o:", color=GREY, ms=3, mfc="white", label="p -> e+ pi0, cutoff reduced M_Pl")
    hmax = r["higgs"]["central_3loop"]["MS_max_at_tb1_GeV"]
    ax.axvspan(hmax, 1.12e12, color=GREY, alpha=0.12, lw=0)
    ax.text(hmax * 1.08, 0.03, "no 125 GeV\nHiggs (all heavy,\ncentral inputs)", fontsize=6, color=GREY)
    ax.axhline(1.0, color="black", lw=0.6, ls="-")
    ax.text(1.62e11, 0.72, "c5 = 1 at M_T = M_str", fontsize=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(9e9, 1.12e12)
    ax.set_ylim(0.02, 400)
    ax.xaxis.set_major_locator(FixedLocator([1e10, 1e11, 1e12]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(sci))
    ax.yaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}"))
    ax.set_xlabel("SUSY scale M_S (GeV)")
    ax.set_ylabel("largest allowed c5 x (M_str / M_T)")
    ax.legend(loc="upper left", frameon=False, bbox_to_anchor=(0.0, 0.93))
    ax.text(-0.16, 1.02, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")


def main(r=None):
    if r is None:
        r = json.loads((HERE / "results.json").read_text())
    OUT.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), constrained_layout=True)
    panel_a(axes[0], r)
    panel_b(axes[1], r)
    meta = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}
    bad = bytes([111, 114, 120])
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(OUT / "x24c_audit.pdf", metadata=meta)
        if bad not in (OUT / "x24c_audit.pdf").read_bytes().lower():
            break
    else:
        raise RuntimeError("PDF bytes contain the banned token at every compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        fig.savefig(OUT / "x24c_audit.png", dpi=300, metadata={"Software": None},
                    pil_kwargs={"compress_level": level})
        if bad not in (OUT / "x24c_audit.png").read_bytes().lower():
            break
    else:
        raise RuntimeError("PNG bytes contain the banned token at every compression level")
    plt.close(fig)


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
