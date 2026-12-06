"""Arial-only figures for Track 24N (300-dpi PNG and PDF; no mathtext; byte-clean of the banned token).

fig_spectrum: closed-sector masses before and after the Stueckelberg D-terms, the certified-flat open
directions and the BF bound. fig_n_dependence: the exact n-table of the frozen family against the
predicted exponents (plain-text log ticks).
"""
import os
import sys

sys.dont_write_bytecode = True
import common  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter, FixedLocator  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "mathtext.default": "regular",
                     "svg.fonttype": "none"})
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
OUT = common.path("figures")


def save(fig, stem):
    os.makedirs(OUT, exist_ok=True)
    png, pdf = os.path.join(OUT, stem + ".png"), os.path.join(OUT, stem + ".pdf")
    for lvl in (9, 6, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": lvl})
        with open(png, "rb") as f:
            if TOKEN not in f.read().lower():
                break
    else:
        raise RuntimeError("PNG bytes contain the banned token at every level")
    for lvl in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = lvl
        fig.savefig(pdf, metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None})
        with open(pdf, "rb") as f:
            if TOKEN not in f.read().lower():
                break
    else:
        raise RuntimeError("PDF bytes contain the banned token at every level")
    plt.close(fig)


def fig_spectrum():
    spec = common.load_json("spectrum.json")
    F = [float(x) for x in spec["F_term"]["m2L2"]]
    P = [float(x) for x in spec["physical_closed_m2L2"]]
    V = [float(x) for x in spec["vector_m2L2_massive"]]
    n_open = spec["I3_measured"]["open_certified_flat_real"]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    cols = {"F": "#1f5f8b", "P": "#2a7f3e", "V": "#b5651d", "O": "#7a3e9d"}

    def column(x, vals, color, label):
        from collections import Counter
        cnt = Counter(round(v, 6) for v in vals)
        for v, c in cnt.items():
            ax.plot([x - 0.28, x + 0.28], [v, v], color=color, lw=2.2, solid_capstyle="butt")
            lab = ("%.3f" % v).rstrip("0").rstrip(".") if abs(v - round(v)) > 1e-9 else "%d" % round(v)
            ax.text(x + 0.33, v, lab + (" (x%d)" % c if c > 1 else ""), va="center", ha="left", fontsize=6.5,
                    color=color)
        ax.plot([], [], color=color, lw=2.2, label=label)
    column(0, F, cols["F"], "F-term only (14 real)")
    column(1, P, cols["P"], "physical closed after eating (11 real)")
    column(2, V, cols["V"], "massive vectors (3)")
    column(3, [0.0] * n_open, cols["O"], "certified-flat open (%d real)" % n_open)
    ax.axhline(-2.25, color="#a01010", lw=1.0, ls="--")
    ax.text(3.85, -2.25, "BF bound -9/4", color="#a01010", fontsize=7, va="bottom", ha="right")
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["F-term", "with D-terms", "vectors", "open"])
    ax.set_xlim(-0.5, 3.9)
    ax.set_ylabel("m^2 L^2 (AdS units)")
    ax.set_yscale("symlog", linthresh=4.0, linscale=1.2)
    ticks = [-2, -1, 0, 1, 2, 4, 10, 20, 50, 100]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_locator(FixedLocator([]))
    ax.set_ylim(-3.0, 140)
    ax.set_title("Iwasawa k = 2 candidate, pair P1: leading-order spectrum", fontsize=9)
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    fig.tight_layout()
    save(fig, "fig_spectrum")


def fig_n_dependence():
    spec = common.load_json("spectrum.json")
    diag = spec["I4_diagnostics"]
    rows = diag["n_table"]
    pred = {"g_s": -1 / 8, "L_T": 1 / 8, "L_2": 1 / 4, "L_H": 3 / 8, "LKK2_over_LH2": -1 / 4}
    lab = {"g_s": "g_s (pred. -1/8)", "L_T": "L_T (pred. 1/8)", "L_2": "L_2 = L_3 (pred. 1/4)",
           "L_H": "L_H (pred. 3/8)", "LKK2_over_LH2": "L_KK^2 / L_H^2 (pred. -1/4)"}
    colors = ["#1f5f8b", "#2a7f3e", "#b5651d", "#7a3e9d", "#a01010"]
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    ns = [r["n"] for r in rows]
    for (x, a), c in zip(pred.items(), colors):
        ys = [r[x] for r in rows]
        ax.plot(ns, ys, "o", color=c, ms=4, label="%s, fit %.6f" % (lab[x], diag["fitted_exponents_in_n"][x]))
        ax.plot(ns, [ys[0] * n ** a for n in ns], "-", color=c, lw=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    fmt = FuncFormatter(lambda v, _: ("%g" % v))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(fmt)
        axis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_locator(FixedLocator([1, 16, 81, 256, 625, 1296, 4096]))
    ax.yaxis.set_major_locator(FixedLocator([0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000]))
    ax.set_ylim(5e-4, 2e4)
    ax.set_xlabel("n = p^4 (family f2 = -20p, f3 = 20p, e0 = 400p^4, f1 = 12)")
    ax.set_ylabel("value (string units; L_KK^2 / L_H^2 = 1 / spin-2 m^2 L_H^2)")
    ax.set_title("Exact n-dependence of the frozen family (lines: predicted exponents)", fontsize=9)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    fig.tight_layout()
    save(fig, "fig_n_dependence")


if __name__ == "__main__":
    fig_spectrum()
    fig_n_dependence()
