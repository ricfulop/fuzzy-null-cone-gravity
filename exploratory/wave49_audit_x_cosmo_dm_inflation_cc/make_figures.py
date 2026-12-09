"""Publication figures for the W49-XCOSMO audit lane.

Every plotted number is read from this lane's JSON files:
  results/spark/p1b_corridor_inflation.json, results/spark/p1b_dense_scan.json,
  results/spark/p2c_axion_relic.json, results/analysis.json,
and W48's printed reference values and the frozen tolerances are read from
design_gate.json (`w48_printed_claims_pinned`, `tolerances`, `amend_triggers`).
No module from earlier waves is imported; only stdlib, numpy and matplotlib.

Usage (from any directory):
  python3 -B make_figures.py           write figures/<name>.pdf and figures/<name>.png
  python3 -B make_figures.py --check   regenerate in memory; exit 1 unless every
                                       committed figure file is byte-identical
"""
from __future__ import annotations

import argparse
import io
import json
import math
import re
import sys
import zlib
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager as fm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SPARK = RES / "spark"
FIGDIR = HERE / "figures"

# Banned three-byte token, built at run time and never written literally.
BANNED = bytes([111, 114, 120])
# Absolute host-path prefixes, joined at run time so this file never contains them literally.
HOST_MARKERS = [b"/" + "/".join(parts).encode("ascii") + b"/"
                for parts in (("Users",), ("home",), ("private",), ("tmp",), ("var", "folders"))]

WIDTH_IN = 7.25
DPI = 300

# Okabe-Ito palette (colourblind safe).
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "verm": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#999999",
}
ARCH_COLOR = {"N1": OI["blue"], "N2": OI["verm"]}
CONV_LS = {"hf": "-", "ms": "--", "sr": ":"}
CONV_MARK = {"hf": "o", "ms": "s", "sr": "^"}
CONV_NAME = {"hf": "Hubble-flow (hf)", "ms": "Mukhanov-Sasaki (ms)", "sr": "potential slow roll (sr)"}


# --------------------------------------------------------------------------- fonts
def setup_fonts() -> None:
    regular = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
    bold = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")
    if not (regular.exists() and bold.exists()):
        # fallback search (slow on macOS: it queries the system font list)
        found = {Path(p).name.lower(): Path(p) for p in fm.findSystemFonts()}
        if not regular.exists():
            regular = found.get("arial.ttf")
        if not bold.exists():
            bold = found.get("arial bold.ttf") or found.get("arialbd.ttf")
    if regular is None or not Path(regular).exists():
        raise RuntimeError("Arial TTF not found")
    fm.fontManager.addfont(str(regular))
    if bold is not None and Path(bold).exists():
        fm.fontManager.addfont(str(bold))
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
        "axes.formatter.use_mathtext": False,
        "text.usetex": False,
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "lines.linewidth": 1.1,
        "legend.frameon": False,
        "svg.hashsalt": "w49",
        "path.simplify": False,
    })


# --------------------------------------------------------------------------- tick text
def _plain(v: float) -> str:
    if v <= 0:
        return ""
    e = math.floor(math.log10(v) + 1e-9)
    m = v / 10 ** e
    if 1e-2 <= v < 1e3:
        s = f"{v:.6g}"
        return s
    if abs(m - round(m)) < 1e-6:
        mi = int(round(m))
        return f"1e{e}" if mi == 1 else f"{mi}e{e}"
    return f"{m:.3g}e{e}"


PLAIN = FuncFormatter(lambda v, _p: _plain(v))


def log_axis(ax, which: str, minor_labels: list | None = None) -> None:
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_locator(LogLocator(base=10.0, numticks=30))
    axis.set_major_formatter(PLAIN)
    axis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=30))
    if minor_labels:
        sel = list(minor_labels)
        axis.set_minor_formatter(FuncFormatter(
            lambda v, _p: _plain(v) if any(abs(v / s - 1) < 1e-6 for s in sel) else ""))
    else:
        axis.set_minor_formatter(NullFormatter())


def panel_letter(ax, letter: str, x: float = -0.12, y: float = 1.02) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            ha="left", va="bottom")


# --------------------------------------------------------------------------- data
def load(p: Path):
    with p.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def gate():
    return load(HERE / "design_gate.json")


def frozen_number(text: str, pattern: str) -> float:
    m = re.search(pattern, text)
    if not m:
        raise RuntimeError(f"pattern not found in frozen text: {pattern}")
    return float(m.group(1))


# --------------------------------------------------------------------------- fig 1
def fig1(g, notes):
    pinned = g["w48_printed_claims_pinned"]
    tol = g["tolerances"]
    ceil_w48 = float(pinned["corridor_ceiling_lambda_S"])
    ceil_rel = float(tol["corridor_ceiling_rel"])
    a1_text = g["amend_triggers"]["A1_corridor_running_claim_not_reproduced"]
    bench = frozen_number(a1_text, r"benchmark lambda_S\(M_S\) = ([0-9.eE+-]+)")

    cor = load(SPARK / "p1b_corridor_inflation.json")
    series = {}
    missing = []
    for r in cor["records"]:
        arch = r["arch"].split("_")[-1]
        for cv in ("hf", "ms", "sr"):
            b = r.get(cv)
            ok = isinstance(b, dict)
            if ok:
                rs, rm = b.get("ratio_Lambda_uni_to_Lambda_sp"), b.get("ratio_Lambda_uni_to_M_U")
                tune = b.get("tune") if isinstance(b.get("tune"), dict) else {}
                valley = b.get("valley") if isinstance(b.get("valley"), dict) else {}
                ok = (isinstance(rs, (int, float)) and isinstance(rm, (int, float))
                      and math.isfinite(rs) and math.isfinite(rm)
                      and tune.get("converged", True) is not False and valley.get("ok", True) is not False)
            if not ok:
                missing.append((arch, cv, r["lambda_S_MS"]))
                continue
            series.setdefault((arch, cv), []).append((float(r["lambda_S_MS"]), min(rs, rm)))
    notes["fig1_missing_or_invalid_blocks"] = len(missing)
    notes["fig1_points_per_series"] = {f"{a}/{c}": len(v) for (a, c), v in sorted(series.items())}

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(WIDTH_IN, 3.3), layout="constrained")

    # ---- panel a
    ax.axvspan(ceil_w48 * (1 - ceil_rel), ceil_w48 * (1 + ceil_rel), color="#DDDDDD", lw=0, zorder=0)
    ax.axhline(1.0, color="black", lw=0.6, zorder=1)
    ax.axvline(bench, color=OI["grey"], lw=0.6, ls=(0, (1, 1.5)), zorder=1)
    for (arch, cv), pts in sorted(series.items()):
        pts.sort()
        x, y = np.array(pts).T
        ax.plot(x, y, color=ARCH_COLOR[arch], ls=CONV_LS[cv], lw=1.0, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-9, 1e-3)
    ax.set_ylim(2e-2, 1e2)
    log_axis(ax, "x")
    log_axis(ax, "y")
    ax.set_xlabel("singlet quartic λ_S(M_S)")
    ax.set_ylabel("Λ_uni / max(Λ_sp, M_U)")
    ax.text(bench * 0.85, 90, "benchmark", rotation=90, ha="right", va="top", fontsize=6, color="#555555")
    ax.text(ceil_w48 * 1.25, 2.6e-2, "W48 ceiling ±10%", rotation=90, ha="left", va="bottom", fontsize=6,
            color="#555555")

    handles = [Line2D([], [], color=ARCH_COLOR["N1"], lw=1.2, label="C1a_N1"),
               Line2D([], [], color=ARCH_COLOR["N2"], lw=1.2, label="C1a_N2")]
    handles += [Line2D([], [], color="black", ls=CONV_LS[c], lw=1.0, label=CONV_NAME[c]) for c in ("hf", "ms", "sr")]
    ax.legend(handles=handles, loc="lower left", handlelength=2.4, borderaxespad=0.4)

    # inset: crossing region with the W49 lambda_S_crit markers
    ins = ax.inset_axes([0.56, 0.58, 0.42, 0.40])
    lo, hi = 1.52e-6, 1.68e-6
    ins.axvspan(ceil_w48 * (1 - ceil_rel), ceil_w48 * (1 + ceil_rel), color="#DDDDDD", lw=0, zorder=0)
    ins.axvline(ceil_w48, color="black", lw=0.5, ls=(0, (3, 2)), zorder=1)
    ins.axhline(1.0, color="black", lw=0.5, zorder=1)
    for (arch, cv), pts in sorted(series.items()):
        x, y = np.array(sorted(pts)).T
        ins.plot(x, y, color=ARCH_COLOR[arch], ls=CONV_LS[cv], lw=0.8, zorder=2)
    crit = []
    for c in cor["ceiling"]:
        arch, cv, lc = c["arch"], c["convention"], float(c["lambda_S_crit"])
        crit.append((arch, cv, lc))
        ins.plot([lc], [1.0], marker=CONV_MARK[cv], ms=4.2, mfc=ARCH_COLOR[arch], mec="black", mew=0.4,
                 ls="none", zorder=4)
    notes["fig1_crit_markers"] = len(crit)
    ins.set_xscale("log")
    ins.set_yscale("log")
    ins.set_xlim(lo, hi)
    ins.set_ylim(0.95, 1.035)
    ins.xaxis.set_major_locator(FixedLocator([1.55e-6, 1.6e-6, 1.65e-6]))
    ins.xaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v * 1e6:.2f}e-6"))
    ins.xaxis.set_minor_locator(FixedLocator([]))
    ins.yaxis.set_major_locator(FixedLocator([0.96, 1.0, 1.03]))
    ins.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:.2f}"))
    ins.yaxis.set_minor_locator(FixedLocator([]))
    ins.tick_params(labelsize=5.5, length=2, pad=1.5)
    ins.set_xlabel("λ_S(M_S)", fontsize=5.5, labelpad=1)
    ins.text(0.03, 0.04, f"markers: W49 λ_S,crit\ncircle hf, square ms,\ntriangle sr\ndashed: W48 {_plain(ceil_w48)}",
             transform=ins.transAxes, fontsize=5.2, va="bottom", ha="left",
             bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
    panel_letter(ax, "a")

    # ---- panel b
    dense = load(SPARK / "p1b_dense_scan.json")
    cats = {"fail": [], "planck": [], "both": []}
    n_invalid = 0
    for rec in dense["records"]:
        if rec.get("grid") != "band" or rec.get("arch") != "N1":
            continue
        cols = rec["columns"]
        ix = {c: i for i, c in enumerate(cols)}
        lam = float(rec["lambda_S_MS"])
        for row in rec["rows"]:
            if row[ix["N_star"]] != 55:
                continue
            if row[ix["valid"]] is not True:
                n_invalid += 1
                continue
            xi = float(row[ix["xi_S"]])
            if not row[ix["planck_ms"]]:
                cats["fail"].append((lam, xi))
            elif row[ix["species_ms"]]:
                cats["both"].append((lam, xi))
            else:
                cats["planck"].append((lam, xi))
    notes["fig1b_counts_N1_band_N55"] = {k: len(v) for k, v in cats.items()}
    notes["fig1b_invalid_N1_band_N55"] = n_invalid

    style = {
        "fail": dict(marker=".", s=4, c="#B0B0B0", lw=0, label="fails Planck", zorder=2),
        "planck": dict(marker="s", s=7, c=OI["orange"], edgecolors="black", linewidths=0.25,
                       label="passes Planck only", zorder=3),
        "both": dict(marker="o", s=8, c=OI["blue"], edgecolors="black", linewidths=0.25,
                     label="passes Planck and species", zorder=4),
    }
    for k in ("fail", "planck", "both"):
        if cats[k]:
            x, y = np.array(cats[k]).T
            st = dict(style[k])
            st["label"] = f"{st['label']}: {len(cats[k])}"
            bx.scatter(x, y, **st)
    bx.axvline(ceil_w48, color="black", lw=0.7, ls=(0, (3, 2)), zorder=1)
    bx.axvline(bench, color=OI["grey"], lw=0.6, ls=(0, (1, 1.5)), zorder=1)
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlim(5e-10, 2e-3)
    bx.set_ylim(0.8, 3e3)
    log_axis(bx, "x")
    log_axis(bx, "y")
    bx.set_xlabel("singlet quartic λ_S(M_S)")
    bx.set_ylabel("nonminimal coupling ξ_S")
    bx.text(ceil_w48 * 1.2, 1.0, "W48 ceiling", rotation=90, ha="left", va="bottom", fontsize=6, color="#333333")
    bx.text(bench * 0.85, 1.0, "benchmark", rotation=90, ha="right", va="bottom", fontsize=6, color="#555555")
    bx.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.4, title="C1a_N1, N_* = 55 (ms)", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0,
              title_fontsize=6.5, alignment="left")
    panel_letter(bx, "b")
    return fig


# --------------------------------------------------------------------------- fig 2
def fig2(g, notes):
    pinned = g["w48_printed_claims_pinned"]
    tol = g["tolerances"]
    # W48 printed axion values: both are pinned in design_gate.json
    # w48_printed_claims_pinned (fa_post_inflation_xi1_GeV, the unrounded 2.22e11 GeV;
    # max_H_inf_pre_inflation_pure_axion_GeV, 2.15e7 GeV), so the frozen A8 text is not needed.
    fa_w48 = float(pinned["fa_post_inflation_xi1_GeV"])
    hinf_w48 = float(pinned["max_H_inf_pre_inflation_pure_axion_GeV"])
    fa_rel = float(tol["axion_fa_rel"])
    h_fac = float(tol["axion_hinf_factor"])
    a13_text = g["amend_triggers"]["A13_vl_decay_window_not_reproduced"]
    m = re.search(r"outside \[([0-9.]+), ([0-9.]+)\]", a13_text)
    if not m:
        raise RuntimeError("A13 bracket not found in frozen text")
    br_lo, br_hi = float(m.group(1)), float(m.group(2))

    an = load(RES / "analysis.json")
    a8 = an["amend_detail"]["A8_axion_relic_not_reproduced"]["spark"]
    a13 = an["amend_detail"]["A13_vl_decay_window_not_reproduced"]["per_arch"]
    p2c = load(SPARK / "p2c_axion_relic.json")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(WIDTH_IN, 3.0), layout="constrained",
                                 gridspec_kw={"width_ratios": [1.0, 1.0]})

    # ---- panel a
    xi, xii = 0.0, 1.0
    w = 0.32
    ax.fill_between([xi - w, xi + w], 1 - fa_rel, 1 + fa_rel, color="#DDDDDD", lw=0, zorder=0)
    ax.fill_between([xii - w, xii + w], 1 / h_fac, h_fac, color="#DDDDDD", lw=0, zorder=0)
    ax.axhline(1.0, color="black", lw=0.6, zorder=1)
    # per-model secondary markers (4 chi x g models)
    models = sorted(p2c["models"].keys())
    sec_i, sec_w48rule, sec_ii = [], [], []
    for k, mk in enumerate(models):
        roots = p2c["models"][mk]["roots"]
        r_ex = float(roots["exact_0_pi|xi=1"]["f_a_star_GeV"]) / fa_w48
        r_tr = float(roots["w48_truncated_trapezoid|xi=1"]["f_a_star_GeV"]) / fa_w48
        r_h = float(p2c["pre_inflationary"][mk]["max_H_inf_continuous_GeV"]) / hinf_w48
        sec_i.append(r_ex)
        sec_w48rule.append(r_tr)
        sec_ii.append(r_h)
        ax.plot([xi + 0.1], [r_ex], marker="o", ms=3.0, mfc="none", mec=OI["blue"], mew=0.6, ls="none", zorder=3)
        ax.plot([xi + 0.22], [r_tr], marker="D", ms=3.0, mfc="none", mec=OI["green"], mew=0.6, ls="none", zorder=3)
        ax.plot([xii + 0.17], [r_h], marker="^", ms=3.2, mfc="none", mec=OI["verm"], mew=0.6, ls="none", zorder=3)
    notes["fig2a_models"] = models
    r_i = float(a8["i_fa_star_exact_avg_GeV"]) / fa_w48
    r_ii_grid = float(a8["ii_max_H_inf_grid_GeV"]) / hinf_w48
    r_ii_cont = float(a8["ii_continuous_max_H_inf_GeV"]) / hinf_w48
    notes["fig2a_ratios"] = {"i": r_i, "ii_grid": r_ii_grid, "ii_cont": r_ii_cont,
                             "i_models_exact": sec_i, "i_models_w48rule": sec_w48rule, "ii_models_cont": sec_ii}
    ax.plot([xi - 0.08], [r_i], marker="o", ms=6, mfc=OI["blue"], mec="black", mew=0.5, ls="none", zorder=5)
    ax.plot([xii - 0.14], [r_ii_grid], marker="s", ms=5.5, mfc=OI["verm"], mec="black", mew=0.5, ls="none", zorder=5)
    ax.plot([xii + 0.02], [r_ii_cont], marker="^", ms=6, mfc=OI["verm"], mec="black", mew=0.5, ls="none", zorder=5)
    ax.annotate(f"{r_i:.3f}", (xi - 0.08, r_i), xytext=(-7, 0), textcoords="offset points", fontsize=6,
                va="center", ha="right")
    ax.annotate(f"grid {r_ii_grid:.2f}", (xii - 0.14, r_ii_grid), xytext=(0, -7), textcoords="offset points",
                fontsize=6, va="top", ha="center")
    ax.annotate(f"continuous {r_ii_cont:.2f}", (xii + 0.02, r_ii_cont), xytext=(0, 7), textcoords="offset points",
                fontsize=6, va="bottom", ha="center")
    ax.set_yscale("log")
    ax.set_ylim(0.4, 5.0)
    log_axis(ax, "y", minor_labels=[0.5, 2, 3, 5])
    ax.set_xlim(-0.6, 1.75)
    ax.set_xticks([xi, xii])
    ax.set_xticklabels(["(i) post-inflationary f_a\nat Ω_a h² = 0.12",
                        "(ii) pre-inflationary\nmax H_inf (β_iso < 0.038)"])
    ax.set_ylabel("W49 value / W48 printed value")
    hand = [
        Line2D([], [], marker="o", ms=5, mfc=OI["blue"], mec="black", mew=0.5, ls="none",
               label="(i) exact θ_i average, A8 reading"),
        Line2D([], [], marker="o", ms=3, mfc="none", mec=OI["blue"], mew=0.6, ls="none",
               label="(i) exact average, 4 χ × g* models (overlap)"),
        Line2D([], [], marker="D", ms=3, mfc="white", mec=OI["green"], mew=0.6, ls="none",
               label="(i) W48 truncated rule, 4 models (overlap)"),
        Line2D([], [], marker="s", ms=4.5, mfc=OI["verm"], mec="black", mew=0.5, ls="none",
               label="(ii) max on probe f_a grid"),
        Line2D([], [], marker="^", ms=5, mfc=OI["verm"], mec="black", mew=0.5, ls="none",
               label="(ii) continuous max, A8 reading"),
        Line2D([], [], marker="^", ms=3, mfc="white", mec=OI["verm"], mew=0.6, ls="none",
               label="(ii) continuous max, 4 models (overlap)"),
        Patch(facecolor="#DDDDDD", edgecolor="none", label="frozen tolerance band"),
    ]
    ax.legend(handles=hand, loc="upper left", fontsize=5.6, handletextpad=0.3, borderaxespad=0.3,
              labelspacing=0.3)
    panel_letter(ax, "a", x=-0.14)

    # ---- panel b
    bx.axhspan(br_lo, br_hi, color="#DDDDDD", lw=0, zorder=0)
    bx.text(1.62, (br_lo + br_hi) / 2, "W48 printed\nbracket", fontsize=6, ha="right", va="center", color="#333333")
    struct = [("rotation_QD", OI["blue"], "o", "exact Q and D rotation (primary)"),
              ("rotation_D_only", OI["orange"], "s", "D-only rotation")]
    vals = {}
    for ia, arch in enumerate(("N1", "N2")):
        rec = a13[arch]
        for js, (sk, col, mk, _lab) in enumerate(struct):
            x0 = ia + (-0.14 if js == 0 else 0.14)
            y2 = float(rec["at_p2sigma_mt"][sk]["y_max"])
            yc = float(rec["y_max_central_mt"][sk])
            vals[f"{arch}/{sk}"] = {"p2sigma": y2, "central": yc}
            bx.plot([x0 - 0.05], [y2], marker=mk, ms=5.5, mfc=col, mec="black", mew=0.5, ls="none", zorder=4)
            bx.plot([x0 + 0.05], [yc], marker=mk, ms=5.5, mfc="white", mec=col, mew=1.0, ls="none", zorder=4)
            bx.annotate(f"{y2:.3f}", (x0 - 0.05, y2), xytext=(-5, 0), textcoords="offset points",
                        fontsize=5.6, ha="right", va="center")
    notes["fig2b_ymax"] = vals
    bx.set_xlim(-0.55, 1.65)
    bx.set_ylim(0.2, 0.6)
    bx.set_xticks([0, 1])
    bx.set_xticklabels(["C1a_N1", "C1a_N2"])
    bx.set_ylabel("decay Yukawa ceiling y_max")
    hb = [Line2D([], [], marker=mk, ms=5, mfc=col, mec="black", mew=0.5, ls="none", label=lab)
          for (_s, col, mk, lab) in struct]
    hb += [Line2D([], [], marker="o", ms=5, mfc="black", mec="black", ls="none", label="filled: m_t at +2σ"),
           Line2D([], [], marker="o", ms=5, mfc="white", mec="black", mew=1.0, ls="none", label="hollow: central m_t")]
    bx.legend(handles=hb, loc="upper left", ncol=2, fontsize=6, handletextpad=0.3, borderaxespad=0.3,
              labelspacing=0.3, columnspacing=1.0)
    panel_letter(bx, "b", x=-0.14)
    return fig


# --------------------------------------------------------------------------- fig 3
FLOOR = 1e-6


def fig3(g, notes):
    tol = g["tolerances"]
    pinned = g["w48_printed_claims_pinned"]
    ad = load(RES / "analysis.json")["amend_detail"]
    rows = []  # (group, label, [(value, kind)])

    def r(dev, t):
        return float(dev) / float(t)

    a1 = ad["A1_corridor_running_claim_not_reproduced"]["per_arch"]
    lam_mu = pinned["lambda_S_mu_inf"]
    ceil = pinned["corridor_ceiling_lambda_S"]
    for arch in ("N1", "N2"):
        rows.append(("A1", f"(i) λ_S(μ*) vs {_plain(lam_mu)}, {arch}",
                     [(r(a1[arch][c]["i_rel_dev_vs_5p34e-7"], tol["lambda_S_running_rel"]), c) for c in ("hf", "ms", "sr")]))
    for arch in ("N1", "N2"):
        rows.append(("A1", f"(ii) λ_S,crit vs {_plain(ceil)}, {arch}",
                     [(r(a1[arch][c]["ii_rel_dev_vs_1p55e-6"], tol["corridor_ceiling_rel"]), c) for c in ("hf", "ms", "sr")]))
    a2 = ad["A2_inflation_observables_not_reproduced"]["per_arch"]
    obs = [("A_s_rel", "ms_As_rel", "A_s"), ("n_s_abs", "ms_ns_abs", "n_s"), ("r_rel", "ms_r_rel", "r")]
    for arch in ("N1", "N2"):
        for key, tk, nm in obs:
            rows.append(("A2", f"MS {nm} vs printed MS, {arch}",
                         [(r(a2[arch]["dev_ms_vs_printed_ms"][key], tol[tk]), "hf")]))
    for arch in ("N1", "N2"):
        for key, tk, nm in obs:
            rows.append(("A2", f"HF1 {nm} vs printed sr, {arch}",
                         [(r(a2[arch]["dev_hf1_vs_printed_sr"][key], tol[tk]), "hf"),
                          (r(a2[arch]["dev_potential_sr_vs_printed_sr"][key], tol[tk]), "sr")]))
    a3rows = load(RES / "spark" / "p1d_w261r2.json")["a3_iii_rows"]
    for arch, name in (("N1", "C1a_N1"), ("N2", "C1a_N2")):
        for rung in ("M_U", "SMG"):
            devs = [x["rel_diff_vs_printed"] for x in a3rows if x["tag"].split("|")[:2] == [name, rung]]
            assert len(devs) == 2, (arch, rung, len(devs))  # two UV baselines, equal to 1e-8
            rows.append(("A3", f"(iii) min coupled margin, {rung} rung, {arch}",
                         [(r(max(devs), tol["c3_rel"]), "hf")]))
    a7 = ad["A7_fa_backreaction_or_pq_completeness"]
    rows.append(("A7", "(i) PQ-scale relative spread", [(r(a7["i_relative_spread"], tol["fa_consistency_rel"]), "hf")]))
    for arch in ("N1", "N2"):
        rows.append(("A7", f"(iii) central M_U shift, {arch}",
                     [(r(a7["iii_per_arch"][arch]["central_M_U_rel_shift"], tol["fa_MU_rel"]), "hf")]))
    a8 = ad["A8_axion_relic_not_reproduced"]["spark"]
    rows.append(("A8", "(i) f_a at Ω_a h² = 0.12", [(r(a8["i_rel_dev_from_w48"], tol["axion_fa_rel"]), "hf")]))
    rows.append(("A8", "(ii) max H_inf, log factor",
                 [(math.log(float(a8["ii_factor_vs_w48"])) / math.log(float(tol["axion_hinf_factor"])), "hf")]))
    a12 = ad["A12_supertrace_or_cc_recount_mismatch"]
    rows.append(("A12", "(ii) max tuning-digit shift", [(r(a12["max_abs_digit_shift_vs_printed"], tol["cc_digits_abs"]), "hf")]))
    a13 = ad["A13_vl_decay_window_not_reproduced"]["per_arch"]
    for arch in ("N1", "N2"):
        rows.append(("A13", f"safe window (decades), {arch}",
                     [(r(a13[arch]["at_p2sigma_mt"]["rotation_QD"]["safe_window_abs_dev"], tol["safe_window_decades_abs"]), "hf"),
                      (r(a13[arch]["at_p2sigma_mt"]["rotation_D_only"]["safe_window_abs_dev"], tol["safe_window_decades_abs"]), "donly")]))
    for arch in ("N1", "N2"):
        for q in ("Q", "D"):
            rows.append(("A13", f"BBN floor {q}, {arch}",
                         [(r(a13[arch]["bbn_floor_rel_dev"][q], tol["bbn_floor_rel"]), "hf")]))

    kinds = {
        "hf": dict(marker="o", color=OI["blue"], ms=5.6, z=6),
        "ms": dict(marker="s", color=OI["verm"], ms=4.0, z=4),
        "sr": dict(marker="^", color=OI["green"], ms=4.4, z=5),
        "donly": dict(marker="D", color=OI["orange"], ms=3.8, z=4),
    }
    n = len(rows)
    fig, ax = plt.subplots(figsize=(WIDTH_IN, 5.6), layout="constrained")
    ax.axvspan(1.0, 1e3, color="#EEEEEE", lw=0, zorder=0)
    ax.axvline(1.0, color="black", lw=0.8, zorder=1)
    clipped, fired, plotted = [], [], 0
    record = []
    prev = None
    for i, (grp, lab, pts) in enumerate(rows):
        y = n - 1 - i
        if prev is not None and grp != prev:
            ax.axhline(y + 0.5, color="#BBBBBB", lw=0.4, zorder=1)
        prev = grp
        ax.axhline(y, color="#F2F2F2", lw=0.4, zorder=0.5)
        for v, kd in pts:
            vv = max(v, FLOOR)
            if v < FLOOR:
                clipped.append(f"{grp} {lab} [{kd}]")
            st = kinds[kd]
            fill = st["color"] if v > 1.0 else "white"
            if v > 1.0:
                fired.append(f"{grp} {lab} [{kd}]")
            ax.plot([vv], [y], marker=st["marker"], ms=st["ms"], mfc=fill, mec=st["color"], mew=1.0,
                    ls="none", zorder=st["z"])
            plotted += 1
            record.append({"group": grp, "row": lab, "kind": kd, "ratio": v})
    notes["fig3_rows"] = n
    notes["fig3_markers"] = plotted
    notes["fig3_clipped"] = clipped
    notes["fig3_fired"] = fired
    notes["fig3_values"] = record
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{grp}  {lab}" for grp, lab, _ in rows][::-1], fontsize=6.3)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xscale("log")
    ax.set_xlim(5e-7, 2e2)
    log_axis(ax, "x")
    ax.tick_params(axis="y", length=0, pad=3)
    ax.set_xlabel("measured deviation / frozen tolerance")
    ax.text(1.15, -0.45, "fires", fontsize=6.5, ha="left", va="center")
    ax.text(0.87, -0.45, "within tolerance", fontsize=6.5, ha="right", va="center")
    hand = [
        Line2D([], [], marker="o", ms=4.5, mfc=OI["blue"], mec=OI["blue"], ls="none", label="primary reading (A1: hf)"),
        Line2D([], [], marker="s", ms=4.0, mfc="white", mec=OI["verm"], mew=1.0, ls="none", label="A1 alternative: ms"),
        Line2D([], [], marker="^", ms=4.4, mfc="white", mec=OI["green"], mew=1.0, ls="none",
               label="alternative: potential slow roll"),
        Line2D([], [], marker="D", ms=3.6, mfc="white", mec=OI["orange"], mew=1.0, ls="none",
               label="A13 alternative: D-only rotation"),
        Line2D([], [], marker="o", ms=4.5, mfc="black", mec="black", ls="none", label="filled: ratio > 1"),
        Line2D([], [], marker="o", ms=4.5, mfc="white", mec="black", mew=1.0, ls="none", label="hollow: ratio ≤ 1"),
    ]
    ax.legend(handles=hand, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=3, fontsize=6.2,
              handletextpad=0.3, columnspacing=1.2, borderaxespad=0.0)
    ax.text(5.5e-7, -0.55, f"values below {_plain(FLOOR)} drawn at {_plain(FLOOR)}", fontsize=5.8, ha="left", va="bottom",
            color="#444444")
    return fig


# --------------------------------------------------------------------------- saving
def _pdf_streams(data: bytes):
    out = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        try:
            out.append(zlib.decompress(m.group(1)))
        except Exception:  # noqa: BLE001
            pass
    return out


def _clean(data: bytes, is_pdf: bool) -> bool:
    blobs = [data] + (_pdf_streams(data) if is_pdf else [])
    for b in blobs:
        low = b.lower()
        if BANNED in low:
            return False
        if any(h in b for h in HOST_MARKERS):
            return False
    return True


def render(fig) -> dict:
    """Render PDF and PNG bytes to memory, cycling compression until clean."""
    out = {}
    pdf = None
    for level in (9, 8, 7, 6, 5, 4, 3, 2, 1, 0):
        with plt.rc_context({"pdf.compression": level}):
            buf = io.BytesIO()
            fig.savefig(buf, format="pdf", dpi=DPI,
                        metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None})
        b = buf.getvalue()
        if _clean(b, True):
            pdf = b
            break
    if pdf is None:
        raise RuntimeError("no PDF compression level gives clean bytes")
    out["pdf"] = pdf
    png = None
    for level in (9, 8, 7, 6, 5, 4, 3, 2, 1):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=DPI, metadata={"Software": None},
                    pil_kwargs={"compress_level": level})
        b = buf.getvalue()
        if _clean(b, False):
            png = b
            break
    if png is None:
        raise RuntimeError("no PNG compression level gives clean bytes")
    out["png"] = png
    return out


FIGURES = [("fig1_corridor_inflation", fig1), ("fig2_dm_vl", fig2), ("fig3_trigger_margins", fig3)]


def build_all():
    setup_fonts()
    g = gate()
    notes = {}
    blobs = {}
    for name, fn in FIGURES:
        fig = fn(g, notes)
        rendered = render(fig)
        plt.close(fig)
        for ext, b in rendered.items():
            blobs[f"{name}.{ext}"] = b
    return blobs, notes


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--notes", action="store_true", help="print the plotted numbers as JSON")
    a = ap.parse_args(argv)
    blobs, notes = build_all()
    if a.notes:
        print(json.dumps(notes, indent=1, sort_keys=True))
    if a.check:
        bad = []
        for fn, b in sorted(blobs.items()):
            p = FIGDIR / fn
            if not p.exists() or p.read_bytes() != b:
                bad.append(fn)
        if bad:
            print("MISMATCH: " + ", ".join(bad))
            return 1
        print(f"OK: {len(blobs)} figure files byte-identical")
        return 0
    FIGDIR.mkdir(exist_ok=True)
    for fn, b in sorted(blobs.items()):
        (FIGDIR / fn).write_bytes(b)
    print(f"wrote {len(blobs)} files to figures/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
