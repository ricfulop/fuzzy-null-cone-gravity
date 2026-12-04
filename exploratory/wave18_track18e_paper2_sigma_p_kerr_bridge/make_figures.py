"""Figures for Track 18E (Arial only, no mathtext, 300-dpi PNG + PDF).

Every plotted number is read from data/*.json or the copied 16E grids in inputs/.
fig1_reproduction        Paper II Proposition 2 numbers vs budget B, both routes and published markers
fig2_dissipative_density -Im Sigma_P(nu + i eps) on the port grid; coarse-grained density above B
fig3_convergence         eps -> 0 slope; B_ext growth of the reactive part; N convergence
fig4_go_nogo             support edge vs mapped port bands; Q_c vs probe-retention floor; spin scan
fig5_gain_screen         |R_bh| = |L| of the derived lossless wall on the superradiant band
"""

from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedFormatter, FixedLocator, FuncFormatter, LogLocator, NullFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442"]

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 6.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.formatter.use_mathtext": False,
    "text.usetex": False,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "figure.dpi": 100,
})


def sci(x, _pos=None):
    if x <= 0:
        return "0"
    e = int(round(__import__("math").log10(x)))
    if abs(x - 10.0 ** e) / 10.0 ** e < 1e-6:
        return "1e" + str(e) if e not in (0, 1, -1) else {0: "1", 1: "10", -1: "0.1"}[e]
    return ""


def log_axis(ax, which="y"):
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_locator(LogLocator(base=10.0, numticks=12))
    axis.set_major_formatter(FuncFormatter(sci))
    axis.set_minor_formatter(NullFormatter())


def fixed_log_ticks(ax, ticks, which="y"):
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FixedFormatter([("%g" % t) for t in ticks]))
    axis.set_minor_formatter(NullFormatter())


def letter(ax, s):
    ax.text(-0.16, 1.04, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def save(fig, name):
    png = os.path.join(FIG, name + ".png")
    pdf = os.path.join(FIG, name + ".pdf")
    # Compressed streams can contain the banned byte token by chance; cycle the zlib level
    # (PNG and PDF separately) until the saved bytes are clean, and fail loudly otherwise.
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(png, dpi=300, metadata={"Software": None}, pil_kwargs={"compress_level": level})
        if TOKEN not in open(png, "rb").read().lower():
            break
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(pdf, metadata={"Creator": None, "Producer": None, "CreationDate": None})
        if TOKEN not in open(pdf, "rb").read().lower():
            break
    plt.rcParams["pdf.compression"] = 6
    plt.close(fig)
    for path in (png, pdf):
        if TOKEN in open(path, "rb").read().lower():
            raise RuntimeError("banned byte token in " + path)


def load(name):
    with open(os.path.join(HERE, "data", name)) as fh:
        return json.load(fh)


def fig1(rep):
    rows = rep["independent_route"]["rows"]
    rows2 = rep["paper2_copy_route"]["rows"]
    B = [r["B"] for r in rows]
    fig, ax = plt.subplots(figsize=(3.4, 2.5), constrained_layout=True)
    series = [("sigma_norm", "||Sigma_P(E0)||", OKABE[4], "o"),
              ("missed_energy_shift", "|E_exact - E_PHP|", OKABE[5], "s"),
              ("bound", "bound ||PHQ||^2 / d", OKABE[3], "^")]
    for key, lab, col, mk in series:
        ax.plot(B, [r[key] for r in rows], color=col, marker=mk, ms=3.5, lw=1.2, label=lab + " (independent)")
        ax.plot([r["B"] for r in rows2], [r[key] for r in rows2], color=col, ls="none", marker="x", ms=5,
                label=lab + " (Paper II code)")
    pub = rep["published"]["rows"]
    for Bs, vals in pub.items():
        for key, _, col, _ in series:
            if key in vals:
                ax.plot(float(Bs), vals[key], marker="s", mfc="none", mec="0.35", ms=7, ls="none")
    ax.plot([], [], marker="s", mfc="none", mec="0.35", ms=7, ls="none", label="published (tex line 189)")
    ax.set_yscale("log")
    fixed_log_ticks(ax, [0.03, 0.05, 0.1, 0.2, 0.5])
    ax.set_xlabel("budget B (cost units)")
    ax.set_ylabel("value (cost units)")
    ax.legend(frameon=False, ncol=1, loc="lower left")
    save(fig, "fig1_reproduction")


def fig2(dd):
    pc = dd["paper_rule"]["port_curves_B6"]
    nu = pc["nu"]
    ab = dd["full_rule_above_budget_B6_Bext120"]
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.6), constrained_layout=True)
    ax = axs[0]
    for i, e in enumerate(("0.01", "0.0001", "1e-06")):
        ax.plot(nu, pc["negIm_eps_" + e], color=OKABE[i + 4 if i < 3 else 0], lw=1.0, label="eps = " + e)
    ax.axvline(6.5, color="0.3", ls="--", lw=0.8)
    ax.text(6.42, 3e-12, "support edge 6.5", rotation=90, ha="right", va="bottom", fontsize=6.5, color="0.3")
    ax.axvspan(-0.74, 0.0, color=OKABE[1], alpha=0.25, lw=0)
    ax.text(0.15, 3e-11, "2,2 gain band\n(areal-radius map)", ha="left", fontsize=6)
    ax.set_yscale("log")
    log_axis(ax)
    ax.set_ylim(1e-12, 1e4)
    ax.set_xlabel("frequency nu (cost units)")
    ax.set_ylabel("-Im Sigma_P(nu + i eps)")
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "a")
    ax = axs[1]
    for i, w in enumerate(("0.5", "0.1")):
        ax.plot(ab["nu"], ab["box_" + w], color=OKABE[[4, 5][i]], lw=0.8 if w == "0.1" else 1.2,
                label="box kernel, w = " + w)
    ax.axvline(6.0, color="0.3", ls=":", lw=0.8)
    ax.text(6.6, 3.0, "B = 6", fontsize=6.5, color="0.3")
    ax.set_xlabel("frequency nu (cost units)")
    ax.set_ylabel("coarse-grained density (g = 0.08)")
    ax.set_xlim(0, 60)
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "b")
    save(fig, "fig2_dissipative_density")


def fig3(dd):
    eps = dd["eps_grid"]
    fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.4), constrained_layout=True)
    ax = axs[0]
    for i, r in enumerate([r for r in dd["paper_rule"]["by_B"] if r["B"] in (6.0, 14.0, 24.0)]):
        ax.plot(eps, r["port_max_negIm_below_edge_by_eps"], marker="o", ms=2.5, lw=1.0, color=OKABE[4 + i],
                label="paper rule, B = " + str(int(r["B"])))
    r160 = dd["full_rule_Bext"][-1]["by_B"][0]
    ax.plot(eps, r160["port_max_negIm_below_edge_by_eps"], marker="s", ms=2.5, lw=1.0, color=OKABE[0],
            label="full rule, B_ext = 160, B = 6")
    ax.set_xscale("log")
    ax.set_yscale("log")
    log_axis(ax)
    fixed_log_ticks(ax, [1e-10, 1e-8, 1e-6, 1e-4, 1e-2], "x")
    ax.set_xlabel("epsilon (cost units)")
    ax.set_ylabel("max over nu < edge of -Im Sigma_P")
    ax.legend(frameon=False, loc="lower right", fontsize=5.5)
    letter(ax, "a")
    ax = axs[1]
    bx = [r["B_ext"] for r in dd["full_rule_Bext"]]
    ex = dd["full_rule_Bext_exponents_B6"]
    ax.plot(bx, [abs(r["by_B"][0]["re_sigma_E0"]) for r in dd["full_rule_Bext"]], marker="o", ms=3,
            color=OKABE[5], label="|Re Sigma_P(E0)|, slope %.2f" % ex["re_sigma_E0"])
    ax.plot(bx, [r["by_B"][0]["sum_Q_V2"] for r in dd["full_rule_Bext"]], marker="^", ms=3,
            color=OKABE[3], label="||PHQ||^2, slope %.2f" % ex["sum_Q_V2"])
    ax.plot(bx, [r["by_B"][0]["S2_E0"] for r in dd["full_rule_Bext"]], marker="s", ms=3,
            color=OKABE[4], label="S2(E0) (eps-slope of -Im Sigma), slope %.2f" % ex["S2_E0"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 3e3)
    log_axis(ax)
    fixed_log_ticks(ax, [30, 50, 100], "x")
    ax.set_xlabel("extended cutoff B_ext (cost units)")
    ax.set_ylabel("value at B = 6, g = 0.08")
    ax.legend(frameon=False, loc="lower right", fontsize=5.0, title="log-log slopes fitted for B_ext >= 60",
              title_fontsize=5.0)
    letter(ax, "b")
    ax = axs[2]
    nr = [r for r in dd["full_rule_N"] if r["N"] != 256]
    ax.plot([r["N"] for r in nr], [r["rel_diff_vs_N256"] for r in nr], marker="o", ms=3, color=OKABE[4])
    ax.set_xscale("log")
    ax.set_yscale("log")
    log_axis(ax)
    fixed_log_ticks(ax, [32, 64, 128], "x")
    fixed_log_ticks(ax, [0.002, 0.005, 0.01, 0.02, 0.05])
    ax.set_xlabel("fuzzy-sphere rank N")
    ax.set_ylabel("rel. change of Re Sigma_P(E0) vs N = 256")
    letter(ax, "c")
    save(fig, "fig3_convergence")


def fig4(dd, kp, gn):
    import math
    fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.5), constrained_layout=True)
    ax = axs[0]
    pr = dd["paper_rule"]["by_B"]
    ax.plot([r["B"] for r in pr], [r["support_edge"] for r in pr], color=OKABE[0], marker="o", ms=3,
            label="support edge min spec(QHQ)")
    ax.plot([3, 24], [3, 24], color="0.6", ls=":", lw=0.8, label="nu = B")
    e = kp["events"]["GW150914"]["channels"]["2,2"]["windows"]
    cols = {"r_plus": OKABE[1], "areal_radius": OKABE[2], "modular": OKABE[5]}
    for mname, col in cols.items():
        ax.axhline(e["echo_window"][mname]["nu_max"], color=col, lw=1.0, ls="--",
                   label="echo window, " + mname.replace("_", " "))
        ax.axhline(e["gain_band"][mname]["nu_max"], color=col, lw=1.0, ls="-")
    ax.plot([], [], color="0.4", lw=1.0, ls="-", label="solid: 2,2 gain band, same maps")
    ax.set_xlabel("budget B = s Q_* (cost units)")
    ax.set_ylabel("frequency (cost units)")
    ax.set_ylim(0, 38)
    ax.legend(frameon=False, fontsize=5.0, loc="upper left")
    letter(ax, "a")
    ax = axs[1]
    labels, vals, floors = [], [], []
    for ev, evd in kp["events"].items():
        for ch, c in evd["channels"].items():
            q = max(w[m]["Q_c_carrier"] for w in c["windows"].values() for m in ("r_plus", "areal_radius", "modular"))
            qs = max(w["blueshift_stress"]["Q_c_carrier"] for w in c["windows"].values())
            labels.append(("GW15" if ev == "GW150914" else "GW19") + " " + ch)
            vals.append((math.log10(q), math.log10(qs)))
            floors.append(math.log10(evd["Q_probe_retention"]))
    y = list(range(len(labels)))
    ax.scatter([v[0] for v in vals], y, color=OKABE[4], s=12, label="Q_c, geometric maps")
    ax.scatter([v[1] for v in vals], y, color=OKABE[5], marker="D", s=12, label="Q_c, blueshift stress map")
    ax.scatter(floors, y, color="0.5", marker="|", s=40, label="probe retention 3/s")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_xlabel("log10 of budget scale Q_*")
    ax.set_xlim(-84, -36)
    ax.legend(frameon=False, fontsize=5.0, loc="center right")
    letter(ax, "b")
    ax = axs[2]
    sp = kp["spin_scan"]
    a = [r["a"] for r in sp]
    for mname, col in cols.items():
        ax.plot(a, [r["GW150914"]["nu_max_echo_by_map"][mname] for r in sp], color=col, lw=1.0, ls="--")
        ax.plot(a, [r["GW150914"]["nu_max_gain_by_map"][mname] for r in sp], color=col, lw=1.0)
    ax.axvspan(kp["critical_spin_bracket"][0], kp["critical_spin_bracket"][1], color="0.5", alpha=0.6, lw=0)
    ax.axhline(3.0, color=OKABE[0], lw=0.8, ls=":")
    ax.text(0.12, 3.3, "probe cost E0 = 3", fontsize=5.5)
    ax.set_xlabel("remnant spin a")
    ax.set_ylabel("max port frequency (cost units)")
    ax.set_yscale("log")
    log_axis(ax)
    ax.text(0.02, 0.97, "solid: 2,2 gain band; dashed: echo window\ngrey band: critical spin (0.748, 0.7495)",
            transform=ax.transAxes, va="top", fontsize=5.5)
    letter(ax, "c")
    save(fig, "fig4_go_nogo")


def fig5(kp):
    import math
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.4), constrained_layout=True)
    for ax, ev, path, let in ((axs[0], "GW150914", "bh_grid_a0p69_7ae8031.json", "a"),
                              (axs[1], "GW190519_153544", "bh_grid_a0p79_7ae8031.json", "b")):
        d = json.load(open(os.path.join(HERE, "inputs", path)))
        mo = kp["events"][ev]["channels"]["2,2"]["m_Omega_H"]
        rows = [r for r in d["rows"] if 0.0 < r["omega"] < 1.03 * mo]
        w = [r["omega"] for r in rows]
        ax.plot(w, [math.hypot(*r["R_bh"]) - 1.0 for r in rows], color=OKABE[5], lw=1.2,
                label="derived lossless wall: |L| - 1 = |R_bh| - 1")
        ax.axhline(0.0, color="0.3", lw=0.8, ls="--", label="gain screen |L| = 1")
        ax.axvline(mo, color="0.5", lw=0.8, ls=":")
        b = kp["events"][ev]["channels"]["2,2"]["barrier_gain_17E"]
        ax.text(mo, 1.45 * (b - 1.0), "m Omega_H ", fontsize=6, color="0.4", va="top", ha="right")
        ax.text(0.03, 0.22, "sup |L| = %.7f > 1: screen FAILS\nclassical port Z = 1: L = 0" % b,
                transform=ax.transAxes, va="top", fontsize=6)
        ax.set_xlabel("M omega (2,2 channel)")
        ax.set_ylabel("|L| - 1")
        ax.legend(frameon=False, loc="upper left", fontsize=5.5)
        ax.set_ylim(-0.6 * (b - 1.0), 1.6 * (b - 1.0))
        letter(ax, let)
    save(fig, "fig5_gain_screen")


def main():
    os.makedirs(FIG, exist_ok=True)
    rep, dd, kp, gn = load("paper2_reproduction.json"), load("dissipative_density.json"), load("kerr_port.json"), load("go_nogo.json")
    fig1(rep)
    fig2(dd)
    fig3(dd)
    fig4(dd, kp, gn)
    fig5(kp)


if __name__ == "__main__":
    main()
