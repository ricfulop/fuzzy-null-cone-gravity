"""Arial-only figures (PDF + SVG, TrueType embedded, no mathtext) from the JSON results."""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator

HERE = Path(__file__).resolve().parent
ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
BLUE, OCHRE, GREEN, GREY = "#0072B2", "#A64B00", "#007F63", "#6E6E6E"


def setup():
    fm.fontManager.addfont(str(ARIAL))
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "path",
                         "svg.hashsalt": "wave15-track15d", "axes.spines.top": False, "axes.spines.right": False,
                         "text.usetex": False, "axes.formatter.use_mathtext": False})


def save(fig, name):
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / f"{name}.pdf", metadata={"CreationDate": None}, bbox_inches="tight")
    fig.savefig(out / f"{name}.svg", metadata={"Date": None}, bbox_inches="tight")
    plt.close(fig)


def fig_tadpole():
    scan = json.loads((HERE / "candidate_scan.json").read_text())["rows"]
    kmw = json.loads((HERE / "kmw_reference.json").read_text())
    fig, ax = plt.subplots(figsize=(3.4, 2.8))
    xs, ys, cs = [], [], []
    for r in scan:
        if "min_selfdual_dterm_tadpole" not in r:
            continue
        xs.append(float(Fr(r["chi_over_24"])))
        ys.append(float(Fr(r["min_selfdual_dterm_tadpole"])))
        cs.append(GREEN if r["lvs_ready_Du"] else BLUE)
    ax.scatter(xs, ys, s=12, c=cs, zorder=3)
    ax.scatter([22.5], [7.5], s=30, marker="D", c=OCHRE, zorder=4)
    ax.scatter([22.5], [37.5], s=30, marker="D", facecolors="none", edgecolors=OCHRE, zorder=4)
    lim = 4000
    ax.plot([1, lim], [1, lim], color=GREY, lw=0.8)
    ax.plot([1, lim], [1 - 30, lim - 30], color=GREY, lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(10, 200)
    ax.set_ylim(3, 5000)
    plain = FuncFormatter(lambda v, _: f"{v:g}")
    ax.xaxis.set_major_locator(FixedLocator([10, 20, 50, 100, 200]))
    ax.yaxis.set_major_locator(FixedLocator([3, 10, 30, 100, 300, 1000, 3000]))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(plain)
        axis.set_minor_locator(NullLocator())
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("chi(Y4) / 24")
    ax.set_ylabel("minimal flux tadpole (self-dual, D-term)")
    ax.text(12, 13, "tadpole = chi/24", color=GREY, rotation=0)
    ax.text(26, 5.2, "KMW, no hypercharge", color=OCHRE)
    ax.text(26, 34, "KMW + hypercharge (m=5)", color=OCHRE)
    ax.text(11, 2400, "blue: P1-bundle bases", color=BLUE, fontsize=7)
    ax.text(11, 1600, "green: LVS-ready small cycle", color=GREEN, fontsize=7)
    ax.set_title("Explicit bases: no 3-generation flux fits the D3 tadpole", fontsize=8)
    save(fig, "tadpole_scan")


def fig_running():
    d = json.loads((HERE / "unification_proton.json").read_text())
    tab = d["running_table"]
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    lm = [r["log10_mu"] for r in tab]
    for i, (lab, col) in enumerate((("alpha1 inverse", BLUE), ("alpha2 inverse", GREEN), ("alpha3 inverse", OCHRE))):
        ax.plot(lm, [r["alpha_inv"][i] for r in tab], color=col, lw=1.2, label=lab)
    th = d["hypercharge_flux_threshold"]
    ms = th["log10_M_star_tree_relation"]
    a = th["alpha_inv_at_M_star"]
    gs = 0.3
    ax.annotate("", xy=(ms, a[2] + 8 / (25 * gs)), xytext=(ms, a[2]), arrowprops=dict(arrowstyle="->", color=OCHRE))
    ax.annotate("", xy=(ms + 0.15, a[1] + 18 / (25 * gs)), xytext=(ms + 0.15, a[1]), arrowprops=dict(arrowstyle="->", color=GREEN))
    ax.text(8.5, 56, "flux shifts at M* (m=1, g_s=0.3):", fontsize=7)
    ax.text(8.5, 52, "alpha2 inv +2.4, alpha3 inv +1.1;", fontsize=7)
    ax.text(8.5, 48, "data need alpha2 inv - alpha3 inv = -0.14", fontsize=7)
    ax.set_xlabel("log10(mu / GeV)")
    ax.set_ylabel("inverse coupling")
    ax.set_title("Two-loop MSSM running and hypercharge-flux split", fontsize=8)
    ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(0.0, 0.62))
    save(fig, "gauge_running")


def fig_cone():
    d = json.loads((HERE / "cone_membership.json").read_text())
    fig, ax = plt.subplots(figsize=(3.4, 1.9))
    for k, r in enumerate(d["results"]):
        R = r["settings"]["R"]
        y = k
        win = r["a3_window_at_g0_2zeta3"]
        ax.plot([win["lower"], win["upper"]], [y, y], color=GREEN, lw=6, solid_capstyle="butt")
        for a, m in r["a3_dual_margin_probes"].items():
            a = float(a)
            if m > 0:
                ax.plot([a], [y], marker="x", color=OCHRE, ms=6, mew=1.5)
            else:
                ax.plot([a], [y], marker="o", color=BLUE, ms=4)
        ax.text(1.55, y + 0.18, f"|a3| < {win['upper']:.2f}", fontsize=7)
    ax.set_yticks([0, 1])
    ax.set_yticklabels([f"R = {r['settings']['R']}" for r in d["results"]])
    ax.set_ylim(-0.6, 1.6)
    ax.set_xlim(-3.4, 3.4)
    ax.set_xlabel("a3 (Attack 1 units) at g0 = 2 zeta(3)")
    ax.set_title("Cone window for a3: green allowed, x = certified excluded", fontsize=8)
    save(fig, "a3_cone_window")


def main():
    setup()
    fig_tadpole()
    fig_running()
    fig_cone()


if __name__ == "__main__":
    main()
