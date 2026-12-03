"""Figures for Track 16D (300-dpi PNG + PDF, Arial only, no mathtext, plain-text log ticks).

Every plotted number is read from results/*.json.
  fig1_p1_sign      a: log|Pf| above the uniform floor (2 Omega)^(2F), 1200 configs per group;
                    b: fraction of configs with Re Pf < 0, physical mass vs imaginary-mass control.
  fig2_p3_bracket   a: certified SU(2) brackets relative to the P2 value, by level convention;
                    b: certified relative width vs Omega^2 (L = 8, n_extra = 1).
  fig3_p4_scaling   a: certified brackets and Monte Carlo means for SU(2), SU(3), SU(4);
                    b: CPU seconds per HMC gradient vs F = N^2 - 1, measured and extrapolated.
"""
from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
OKABE = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#000000"]

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5, "pdf.fonttype": 42,
    "ps.fonttype": 42, "axes.unicode_minus": False, "text.usetex": False, "mathtext.default": "regular",
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
})


def load(name):
    with open(os.path.join(HERE, "results", name)) as fh:
        return json.load(fh)


def plain(v, _pos=None):
    if v == 0:
        return "0"
    if 1e-3 <= abs(v) < 1e4:
        s = f"{v:.6g}"
        return s
    e = int(math.floor(math.log10(abs(v)) + 1e-12))
    m = v / 10 ** e
    return f"1e{e}" if abs(m - 1) < 1e-9 else f"{m:g}e{e}"


def logaxis(ax, which):
    (ax.set_xscale if which == "x" else ax.set_yscale)("log")
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_locator(LogLocator(base=10))
    axis.set_major_formatter(FuncFormatter(plain))
    axis.set_minor_formatter(NullFormatter())


def letter(ax, s):
    ax.text(-0.16, 1.04, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig1():
    d = load("p1_sign.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for g, col in zip(d["groups"], OKABE):
        pc = g["per_config"]
        a.scatter(pc["scale"], pc["log_pf_over_floor"], s=2.0, color=col, alpha=0.6, linewidths=0,
                  label=f"SU({g['N']}), {g['n_configs']} configs, phase spread {g['phase_spread_rad']:.1e} rad")
    logaxis(a, "x")
    logaxis(a, "y")
    a.set_xlabel("configuration scale (standard deviation of x)")
    a.set_ylabel("log|Pf| - 2F log(2 Omega)  (natural log)")
    a.set_ylim(top=3000)
    a.legend(frameon=False, loc="upper left", markerscale=4)
    letter(a, "a")
    edges = [0.05 * (400 ** (k / 8)) for k in range(9)]
    mids = [math.sqrt(edges[k] * edges[k + 1]) for k in range(8)]

    def frac_neg(pc):
        out = []
        for k in range(8):
            sel = [s < 0 for sc, s in zip(pc["scale"], pc["sign_re_pf"]) if edges[k] <= sc < edges[k + 1]]
            out.append(sum(sel) / len(sel) if sel else float("nan"))
        return out
    for g, col, mk, ms in zip(d["groups"], OKABE, ("o", "s", "^"), (6, 4, 2.5)):
        b.plot(mids, frac_neg(g["per_config"]), "-" + mk, ms=ms, lw=1, color=col,
               label=f"SU({g['N']}), real mass Omega = 1 (0 of {g['n_configs']})")
    for g, col in zip(d["controls"], (OKABE[3], OKABE[4])):
        b.plot(mids, frac_neg(g["per_config"]), "--s", ms=3, color=col,
               label=f"SU({g['N']}) control, Omega -> i Omega")
    logaxis(b, "x")
    b.set_xlabel("configuration scale (standard deviation of x)")
    b.set_ylabel("fraction of configurations with Re Pf < 0")
    b.set_ylim(-0.03, 1.6)
    b.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    b.legend(frameon=False, loc="upper left")
    letter(b, "b")
    fig.tight_layout()
    save(fig, "fig1_p1_sign")


def fig2():
    d = load("p3_bootstrap.json")
    ex = d["headline"]["exact_reference"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    rows = [r for r in d["levels"] if r.get("certified_valid")]
    rows.sort(key=lambda r: (r["L"], r["n_extra"]))
    xs = list(range(len(rows)))
    for x, r in zip(xs, rows):
        lo = 100 * (r["cert_lower"] - ex) / ex
        hi = 100 * (r["cert_upper"] - ex) / ex
        head = r["L"] == 8 and r["n_extra"] == 1
        col = OKABE[3] if head else OKABE[0]
        a.plot([x, x], [lo, hi], color=col, lw=4 if head else 2.5, solid_capstyle="butt")
        a.text(x + 0.12, hi, f"{100 * r['cert_width_rel_to_exact']:.2f}%", fontsize=6.5, va="center")
    a.axhline(0, color="black", lw=0.8)
    a.axhspan(-0.5, 0.5, color="0.85", zorder=0, lw=0)
    a.set_xticks(xs)
    a.set_xticklabels([f"L={r['L']}\nn_extra={r['n_extra']}" for r in rows])
    a.set_xlim(-0.5, len(rows) - 0.2)
    a.set_ylabel("certified bracket, (bound - P2) / P2  (%)")
    letter(a, "a")
    om = sorted([(Fraction_to_float(r["omega2"]), r) for r in d["omega_sensitivity"] + [d["headline"]]],
                key=lambda t: t[0])
    b.plot([t[0] for t in om], [100 * t[1]["cert_width_rel_to_exact"] for t in om], "-o", ms=3.5, color=OKABE[0],
           label="certified width, L = 8, n_extra = 1")
    b.axhline(1.0, color=OKABE[3], lw=1, ls="--", label="P3 target 1%")
    b.axvline(1.0, color="0.6", lw=0.8, ls=":")
    logaxis(b, "x")
    logaxis(b, "y")
    b.set_xticks([0.25, 0.5, 1, 2, 4])
    b.xaxis.set_major_formatter(FuncFormatter(plain))
    b.set_xlabel("Omega^2  (Omega^2 = 1 fixed before any bootstrap run)")
    b.set_ylabel("relative width of certified bracket (%)")
    b.legend(frameon=False, loc="upper right")
    letter(b, "b")
    fig.tight_layout()
    save(fig, "fig2_p3_bracket")


def Fraction_to_float(s):
    n, dd = s.split("/")
    return int(n) / int(dd)


def fig3():
    p3 = load("p3_bootstrap.json")
    p4 = load("p4_bracket.json")
    sc = load("scaling_forecast.json")
    mcs = {N: load(f"mc_su{N}.json")["observables"]["TrX1sq_over_N"] for N in (2, 3, 4)}
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    h = p3["headline"]
    a.plot([2, 2], [h["cert_lower"], h["cert_upper"]], color=OKABE[3], lw=5, solid_capstyle="butt",
           label="certified bracket")
    bs = p4["best_certified_su3"]
    a.plot([3, 3], [bs["lower"], bs["upper"]], color=OKABE[3], lw=5, solid_capstyle="butt")
    for N, o in mcs.items():
        a.errorbar([N + 0.15], [o["mean"]], yerr=[o["std_error"]], fmt="o", ms=3.5, color=OKABE[0],
                   label="HMC mean (ESS-based error)" if N == 2 else None)
    m3 = mcs[3]["mean"]
    a.fill_between([2.75, 3.35], [0.975 * m3] * 2, [1.025 * m3] * 2, color=OKABE[2], alpha=0.35, lw=0,
                   label="5%-wide window at the SU(3) mean")
    a.plot([1.75, 2.3], [h["exact_reference"]] * 2, color="black", lw=0.8, label="SU(2) exact (P2)")
    a.text(1.75, h["exact_reference"] + 0.06, f"SU(2) bracket width {100 * h['cert_width_rel_to_exact']:.2f}%",
           fontsize=6.5)
    a.set_xticks([2, 3, 4])
    a.set_xticklabels(["SU(2)\nclosure L=8", "SU(3)\ninvariant D=12", "SU(4)\n(no bracket)"])
    a.set_xlim(1.6, 4.5)
    a.set_ylim(0.0, 2.0)
    a.set_ylabel("<Tr X_1^2 / N>  at Omega = 1")
    a.text(3.08, 1.25, f"SU(3) bracket width\n{100 * bs['rel_width_vs_mc']:.0f}% of the MC mean", fontsize=6.5)
    a.legend(frameon=False, loc="upper left")
    letter(a, "a")
    meas = sc["measured"]
    b.plot([m["F"] for m in meas], [m["per_gradient_seconds"] for m in meas], "o", ms=4, color=OKABE[0],
           label="measured (HMC, 2 threads)")
    F4 = meas[-1]["F"]
    t4 = meas[-1]["per_gradient_seconds"]
    Fs = [F4 * (4095 / F4) ** (k / 40) for k in range(41)]
    b.plot(Fs, [t4 * (F / F4) ** sc["local_exponent_su3_su4"] for F in Fs], "-", color=OKABE[1],
           label=f"extrapolation, exponent {sc['local_exponent_su3_su4']:.2f}")
    b.plot(Fs, [t4 * (F / F4) ** 3 for F in Fs], "--", color=OKABE[3], label="extrapolation, exponent 3")
    for r in sc["forecast"]:
        y3 = r["dense_exponent_3"]["per_gradient_seconds"]
        yl = r["local_exponent"]["per_gradient_seconds"]
        b.plot([r["F"], r["F"]], [yl, y3], "s", ms=3, color=OKABE[3])
        b.annotate(f"N={r['N']}", (r["F"], y3), fontsize=6.5, xytext=(-22, 4), textcoords="offset points")
    logaxis(b, "x")
    logaxis(b, "y")
    b.set_xlabel("F = N^2 - 1")
    b.set_ylabel("CPU seconds per gradient evaluation")
    b.legend(frameon=False, loc="upper left")
    letter(b, "b")
    fig.tight_layout()
    save(fig, "fig3_p4_scaling")


def main():
    fig1()
    fig2()
    fig3()


if __name__ == "__main__":
    main()
