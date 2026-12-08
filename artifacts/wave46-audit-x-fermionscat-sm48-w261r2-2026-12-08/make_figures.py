"""Figures of the W46-XFERMIONSCAT audit (Arial only, PDF and 300 dpi PNG), drawn from the committed records.

  fig1_reducer_flip       a: the W45 frozen reducer (verdict.py at 6578ac8c) on the audit input sets;
                          b: the rn_wgc_5x5 margin shift that its "matched > strict" clause needs
                          (results/w45_verdict_replay.json, results/p3_taylor_gate_audit.json)
  fig2_p1_dense_onset     a: the dense-alpha linear violation of mech_c (gg parity block, 2J = 4);
                          b: the lowest 2J with a resolved nonlinear violation against alpha (results/p1_rebuild.json)
  fig3_p2_ceiling         a: the SM48 J = 2 ceiling against the alpha horizon; b: the J = 2, 4, 6 ceilings
                          (results/p2_species_audit.json)
  fig4_p3_accuracy        a: W45 Taylor-coupling deviations from the 70-digit reference against W45's claimed bound;
                          b: the weight-moment deviations behind them (results/p3_taylor_gate_audit.json)

Usage: python -B make_figures.py [--out-dir DIR]   (default: figures/, with results/figures_audit.json)
Every value is read from the records; all are deterministic computations (no seeds). Text uses no mathtext;
log axes use a plain-text formatter; PDF dates are removed; the compression level is chosen so that no file
contains the banned three-byte token in any letter case. The audit record lists fonts, pixel size, dpi and
any text overlap (the script fails on an overlap or on text outside the canvas).
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import re
import sys
import zlib
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402
from PIL import Image  # noqa: E402

LANE = Path(__file__).resolve().parent
RES = LANE / "results"
GATE = json.loads((LANE / "design_gate.json").read_text(encoding="utf-8"))
BANNED = bytes([111, 114, 120])
DPI = 300
WIDTH_IN = 7.2  # full text width of a two-column page (183 mm)

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial"], "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.it": "Arial", "mathtext.bf": "Arial", "axes.unicode_minus": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8.0, "axes.labelsize": 8.0, "legend.fontsize": 7.0,
    "xtick.labelsize": 7.0, "ytick.labelsize": 7.0, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "text.usetex": False,
})
INK, GRID = "#1f2328", "#d0d7de"
C_B, C_C, C_GREY, C_ACC = "#1b6ca8", "#c4501b", "#6e7781", "#7a1f9a"
C_PASS, C_FAIL = "#4d5562", "#c4501b"  # greyscale-distinct verdict cells (text labels carry the meaning)


def load(name: str) -> Any:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def plain_log(ax) -> None:
    def fmt(v: float, _pos: int) -> str:
        if v <= 0:
            return ""
        e = round(math.log10(v))
        return f"1e{e}" if abs(v / 10.0 ** e - 1) < 1e-9 else ""
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
    ax.yaxis.set_minor_formatter(NullFormatter())


def panel_tag(ax, tag: str, x: float = -0.12) -> None:
    ax.text(x, 1.03, tag, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", color=INK)


def masked(ax, x: float, y: float, s: str, **kw: Any) -> None:
    ax.text(x, y, s, bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6}, **kw)


# ---------------------------------------------------------------------------
def fig1(rep: dict[str, Any], p3: dict[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    rows = [
        ("F1", "frozen_sets", "no", "no", "kept", "F1  committed model"),
        ("F2", "frozen_sets", "yes", "yes", "kept", "F2  frozen repair rule"),
        ("F3", "frozen_sets", "no", "no", "kept", "F3  P2 also at J = 4, 6"),
        ("S_c_hh_repair_only", "sensitivity_sets", "no", "yes", "kept", "S1  c_hh repair only"),
        ("S_gamma_psi_repair_only", "sensitivity_sets", "yes", "no", "kept", "S2  gamma-psi repair only"),
        ("S_F2_without_strict_improvement_clause", "sensitivity_sets", "yes", "yes", "dropped",
         "S3  F2 without the clause"),
    ]
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH_IN, 2.9), gridspec_kw={"width_ratios": [1.75, 1.0]})
    xs = (2.75, 3.6, 4.55, 5.75)
    a.set_xlim(0, 6.4)
    a.set_ylim(len(rows), -1.15)
    a.axis("off")
    for x, c in zip(xs, ("gamma-psi\nrepair", "c_hh\nrepair", "matched > strict\nclause", "W45 reducer\nverdict")):
        a.text(x, -0.6, c, ha="center", va="center", fontsize=6.8, color=INK)
    a.text(0.02, -0.6, "audit input set", ha="left", va="center", fontsize=6.8, color=INK)
    verdicts = {}
    for i, (key, fam, gp, ch, cl, lab) in enumerate(rows):
        v = rep[fam][key]["verdict"]
        verdicts[key] = v
        a.text(0.02, i + 0.5, lab, ha="left", va="center", fontsize=7.2, color=INK)
        for x, txt in zip(xs[:3], (gp, ch, cl)):
            a.text(x, i + 0.5, txt, ha="center", va="center", fontsize=7.2, color=INK)
        ok = v != "REFUTED"
        a.add_patch(plt.Rectangle((xs[3] - 0.6, i + 0.14), 1.2, 0.72, color=C_PASS if ok else C_FAIL))
        a.text(xs[3], i + 0.5, "ADMISSIBLE" if ok else "REFUTED", ha="center", va="center", fontsize=6.4,
               color="white", fontweight="bold")
        a.plot([0, 6.4], [i + 1, i + 1], color=GRID, lw=0.6)
    panel_tag(a, "a", x=-0.02)

    key5, rung = "W26_1R_witness_rn_wgc_5x5", "Lambda_SMG"
    deltas: dict[str, dict[str, float]] = {}
    ticks, ticklab = [], []
    for g, (mech, col) in enumerate((("mech_b_sm48_pole_free", C_B), ("mech_c_sm48_hybrid", C_C))):
        live = p3["live"][mech]["audit_inputs"]
        strict = live[f"{rung}|strict|dimensionless_M"]["coupled_multichannel_margins"][key5]
        d = {mode: live[f"{rung}|{mode}|dimensionless_M"]["coupled_multichannel_margins"][key5] - strict
             for mode in ("matched", "repaired")}
        deltas[mech] = {"strict_margin": strict, **{f"delta_{k}": v for k, v in d.items()}}
        for k, mode in enumerate(("matched", "repaired")):
            x = g * 1.3 + 0.5 * k
            if d[mode] != 0:
                b.bar(x, d[mode], width=0.4, color=col, lw=0)
            else:
                b.plot([x - 0.2, x + 0.2], [0, 0], color=col, lw=3.0, solid_capstyle="butt")
            b.text(x, max(d[mode], 0) + 0.004, f"{d[mode]:.4f}", ha="center", va="bottom", fontsize=6.6, color=INK)
            ticks.append(x)
            ticklab.append("W45\nmatched" if mode == "matched" else "repaired\n(c_hh = 0)")
    b.axhline(0, color=INK, lw=0.8)
    b.set_xticks(ticks, ticklab, fontsize=6.6)
    b.set_xlim(-0.4, 2.2)
    b.set_ylim(-0.012, 0.165)
    b.set_ylabel("5x5 margin minus strict margin (dimensionless)")
    b.legend(handles=[Patch(color=C_B, label="mech_b"), Patch(color=C_C, label="mech_c")], frameon=False,
             loc="upper left", ncols=2)
    b.grid(axis="y", color=GRID, lw=0.5)
    panel_tag(b, "b", x=-0.3)
    fig.tight_layout(w_pad=2.0)
    meta = {"panels": {"a": "W45 reducer verdicts on F1, F2, F3 and three sensitivity sets",
                       "b": "rn_wgc_5x5 margin of matched and repaired c_hh minus the strict margin"},
            "case": f"live W26-1R2 gate (AMD-01, read-only), rung {rung}, dimensionless_M units, both mechanisms; "
                    "deterministic, no seeds",
            "resolution": "gate margins as recorded (10 significant digits); identical at every sub-Planckian rung",
            "slope_rule": "none (bars are differences of two gate margins)",
            "values": {"verdicts": verdicts, "margin_shifts": deltas}}
    return fig, meta


# ---------------------------------------------------------------------------
def fig2(p1: dict[str, Any], p2: dict[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH_IN, 2.9))
    win = p1["child_replay"]["mech_c_sm48_hybrid"]["dense_linear_violation_window"]["rows"]
    al = [r["alpha"] for r in win]
    a.axhline(0, color=INK, lw=0.8)
    a.plot(al, [r["audit_lin"] * 1e12 for r in win], "o-", color=C_C, ms=3.6, lw=1.0, label="audit rebuild")
    a.plot(al, [r["w45_lin"] * 1e12 for r in win], "x", color=INK, ms=5.0, mew=0.9, label="W45 code (child replay)")
    p1_grid = [float(x) for x in GATE["w45_declared_domain"]["p1_alphas"]]
    grid_pts = [x for x in p1_grid if 0.98 <= x <= 1.17]
    for g in grid_pts:
        a.axvline(g, color=C_GREY, lw=0.8, ls="--")
        masked(a, g - 0.003, 3.0, f"W45 grid alpha = {g}", rotation=90, fontsize=6.4, color=C_GREY, ha="right",
               va="bottom")
    masked(a, 1.165, -15.5, "mech_c, gg parity block, 2J = 4", fontsize=6.6, color=INK, ha="right", va="center")
    a.set_xlim(0.98, 1.17)
    a.set_xlabel("alpha (dimensionless)")
    a.set_ylabel("linear unitarity quantity (units of 1e-12)")
    a.legend(frameon=False, loc="upper left")
    a.grid(color=GRID, lw=0.5)
    panel_tag(a, "a")

    onset_meta = {}
    for mech, lab, col, mk in (("mech_b_sm48_pole_free", "mech_b", C_B, "s"), ("mech_c_sm48_hybrid", "mech_c", C_C, "o")):
        pts: dict[float, int] = {}
        for row in p1["scan"]["per_mech"][mech]["lane"]["onset"]:
            key = round(row["alpha"], 9)
            pts[key] = min(pts.get(key, 10**9), min(row["onset_twoJ"].values()))
        xs = sorted(pts)
        onset_meta[mech] = [[x, pts[x]] for x in xs]
        b.plot(xs, [pts[x] for x in xs], mk, color=col, ms=4.2, mfc="none" if mk == "s" else col, mew=1.0, label=lab)
    b.axhspan(0, 60, color=C_GREY, alpha=0.16, lw=0)
    b.axhspan(60, 80, color=C_GREY, alpha=0.07, lw=0)
    b.text(103, 57, "W45 spins J <= 30 (fermions 2J <= 59)", fontsize=6.4, color=INK, ha="right", va="top")
    b.text(103, 77, "W45 hh_pp diagnostics to J = 40", fontsize=6.4, color=INK, ha="right", va="top")
    for g in p1_grid:
        b.plot([g, g], [136.0, 141.0], color=INK, lw=0.8)
    b.text(103, 134.5, "ticks above: W45 alpha grid (15 points; 13 at alpha <= 20.5)", fontsize=6.4, color=INK,
           ha="right", va="top")
    b.annotate("alpha = 1.004, 2J = 4", xy=(1.004, 4), xytext=(8, 22), fontsize=6.4, color=C_C,
               arrowprops={"arrowstyle": "-", "color": C_C, "lw": 0.7})
    b.axhline(120, color=C_GREY, lw=0.8, ls=":")
    b.text(2.0, 118.0, "top of the audit spin range (J = 60)", fontsize=6.4, color=C_GREY, ha="left", va="top")
    b.set_xlim(0, 105)
    b.set_ylim(0, 142)
    b.set_xlabel("alpha (dimensionless)")
    b.set_ylabel("lowest 2J with a resolved violation")
    b.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.27))
    b.grid(color=GRID, lw=0.5)
    panel_tag(b, "b")
    fig.tight_layout(w_pad=2.0)
    meta = {"panels": {"a": "dense-alpha linear violation window (mech_c, gg parity block, 2J = 4)",
                       "b": "lowest 2J with a resolved nonlinear violation against alpha, both mechanisms, lane model"},
            "case": "W45 amplitude rebuilt by the audit (mpmath); panel a also shows the W45 code values from the "
                    "child replay; deterministic, no seeds",
            "resolution": f"{p1['scan']['n_alphas']} alphas in [1e-8, 100.5] ({p1['scan']['alphas_dense_not_w45']} "
                          "not on the 15-point W45 P1 grid), 2J <= 120; resolution rule of p1_rebuild "
                          "(q(N) against q(2N))",
            "slope_rule": "none (panel a joins points in alpha order; panel b shows points only)",
            "values": {"window_rows": len(win), "onset_points": onset_meta}}
    return fig, meta


# ---------------------------------------------------------------------------
def fig3(p2: dict[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH_IN, 2.9), gridspec_kw={"width_ratios": [1.35, 1.0]})
    ext = p2["extensions"]
    rows = [(r["alpha_max"], r["SM48_ceiling_GeV"]) for r in ext["horizon_full_scan"]["rows"]]
    rows.append((ext["horizon_full"]["alpha_max_100_5"]["binding_alpha"],
                 ext["horizon_full"]["alpha_max_100_5"]["lambda_GeV"]))
    rows = sorted(set(rows))
    committed = p2["ceilings_J2_w45def"]["SM48"]["w45_committed_over_M_P"] * p2["M_P_GeV"]
    cross = ext["horizon_full_scan"]["alpha_max_where_ceiling_reaches_1e17_GeV"]
    a.plot([r[0] for r in rows], [r[1] for r in rows], "o", color=C_C, ms=4.2, label="audit: SM48 J = 2 ceiling")
    a.axhline(committed, color=INK, lw=0.9, ls="--", label=f"W45 committed {committed:.4e} GeV".replace("e+", "e"))
    a.axhline(1e17, color=C_GREY, lw=0.9, ls=":", label="1e17 GeV rung")
    a.axvline(cross, color=C_ACC, lw=0.8)
    masked(a, cross + 1.5, 1.5e17, f"reaches 1e17 GeV at\nalpha_max = {cross:.2f}", fontsize=6.4, color=C_ACC)
    a.set_yscale("log")
    a.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
    a.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:.0e}".replace("e+", "e")))
    a.yaxis.set_minor_formatter(NullFormatter())
    a.set_ylim(3e16, 8e17)
    a.set_xlim(15, 105)
    a.set_xlabel("alpha_max of the alpha grid (dimensionless)")
    a.set_ylabel("SM48 J = 2 ceiling (GeV)")
    a.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=1.0, loc="lower left")
    a.grid(color=GRID, lw=0.5, which="major")
    panel_tag(a, "a")

    sc = ext["spin_ceilings"]
    j2 = p2["ceilings_J2_w45def"]
    series = {"SM48": [j2["SM48"]["lambda_GeV"], sc["4"]["SM48"]["lambda_GeV"], sc["6"]["SM48"]["lambda_GeV"]],
              "N_f = 48": [j2["Nf48"]["lambda_GeV"], sc["4"]["Nf48"]["lambda_GeV"], sc["6"]["Nf48"]["lambda_GeV"]]}
    for (lab, vals), col, mk in zip(series.items(), (C_C, C_B), ("o", "s")):
        b.plot([2, 4, 6], [v / 1e17 for v in vals], mk + "-", color=col, ms=4.2, lw=0.9, label=lab)
        for J, v in zip((2, 4, 6), vals):
            b.text(J + 0.17, v / 1e17, f"{v / 1e17:.3f}", fontsize=6.4, va="center", color=col)
    b.set_xticks([2, 4, 6])
    b.set_xlim(1.4, 7.3)
    b.set_xlabel("J of the coupled block")
    b.set_ylabel("ceiling (1e17 GeV)")
    b.legend(frameon=False, loc="lower right")
    b.grid(color=GRID, lw=0.5)
    panel_tag(b, "b")
    fig.tight_layout(w_pad=2.0)
    meta = {"panels": {"a": "SM48 J = 2 ceiling against alpha_max", "b": "J = 2, 4, 6 ceilings, SM48 and N_f = 48"},
            "case": "W45 J = 2 ceiling definition rebuilt by the audit (lane model; W45 primary alphas, plus alpha_max "
                    "in panel a); deterministic, no seeds",
            "resolution": "each ceiling is a certified root (root_certified in the record); points only, "
                          "no interpolation between alpha_max values",
            "slope_rule": "none",
            "values": {"horizon_rows": [list(r) for r in rows], "alpha_max_crossing_1e17": cross,
                       "committed_GeV": committed, "spin_ceilings_GeV": series}}
    return fig, meta


# ---------------------------------------------------------------------------
def fig4(p3: dict[str, Any]) -> tuple[plt.Figure, dict[str, Any]]:
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH_IN, 3.1), gridspec_kw={"width_ratios": [1.45, 1.0]})
    mechs = (("mech_b_sm48_pole_free", "mech_b", C_B, "s"), ("mech_c_sm48_hybrid", "mech_c", C_C, "o"))
    quantities = sorted({q for m, *_ in mechs for q, r in p3["extraction"][m]["rows"].items()
                         if not r["is_zero"] and r["w45_rel_dev_vs_reference"] > 0})
    vals: dict[str, dict[str, float]] = {}
    for k, (m, lab, col, mk) in enumerate(mechs):
        ex = p3["extraction"][m]
        vals[m] = {q: ex["rows"][q]["w45_rel_dev_vs_reference"] for q in quantities
                   if q in ex["rows"] and not ex["rows"][q]["is_zero"] and ex["rows"][q]["w45_rel_dev_vs_reference"] > 0}
        off = (k - 0.5) * 0.28
        a.plot([quantities.index(q) + off for q in vals[m]], list(vals[m].values()), mk, color=col, ms=4.4,
               mfc="none" if mk == "s" else col, mew=1.0, label=lab)
        claim = ex["w45_claimed_max_cauchy_rel_err"]
        a.axhline(claim, color=col, lw=0.8, ls="--")
        masked(a, len(quantities) - 0.5, claim * (3e2 if k == 0 else 3e-3), f"{lab}: W45 claimed bound {claim:.2e}",
               fontsize=6.4, color=col, ha="right", va="bottom" if k == 0 else "top")
    a.axhline(1e-19, color=INK, lw=0.8, ls=":")
    masked(a, len(quantities) - 0.45, 2.5e-19, "20-digit print floor 1e-19", fontsize=6.4, color=INK, ha="right", va="bottom")
    a.set_yscale("log")
    a.set_ylim(1e-75, 1e-10)
    a.yaxis.set_major_locator(LogLocator(base=10, numticks=14))
    plain_log(a)
    a.set_xticks(range(len(quantities)), quantities, rotation=90, fontsize=6.8)
    a.set_xlim(-0.6, len(quantities) - 0.4)
    a.set_ylabel("relative deviation, W45 vs reference")
    a.legend(frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.6))
    a.grid(axis="y", color=GRID, lw=0.5)
    panel_tag(a, "a")

    mom = {}
    for k, (m, lab, col, mk) in enumerate(mechs):
        rel = p3["extraction"][m]["weight_moments"]["w45_rule_vs_adaptive_rel"]
        ks = [x for x in ("2", "3", "5", "6") if x in rel]
        mom[m] = {x: rel[x] for x in ks}
        b.plot([int(x) + (k - 0.5) * 0.2 for x in ks], [max(rel[x], 1e-80) for x in ks], mk, color=col, ms=4.4,
               mfc="none" if mk == "s" else col, mew=1.0)
    b.set_yscale("log")
    b.set_ylim(1e-75, 1e-10)
    b.yaxis.set_major_locator(LogLocator(base=10, numticks=14))
    plain_log(b)
    b.set_xticks([2, 3, 5, 6])
    b.set_xlabel("weight moment order k")
    b.set_ylabel("W45 moment vs adaptive moment, relative")
    b.grid(axis="y", color=GRID, lw=0.5)
    panel_tag(b, "b")
    fig.tight_layout(w_pad=2.0)
    meta = {"panels": {"a": "relative deviation of each nonzero W45 Taylor coupling from the audit reference",
                       "b": "relative deviation of the W45 weight moments from adaptive 70-digit moments"},
            "case": "both mechanisms at the W45 extraction point; exact zeros omitted; deterministic, no seeds",
            "resolution": f"reference at {p3['dps']} digits, Cauchy contours of {p3['contour_nodes']} nodes at radii "
                          f"{p3['contour_radii']}",
            "slope_rule": "none",
            "values": {"rel_dev": vals, "weight_moment_rel_dev": mom}}
    return fig, meta


# ---------------------------------------------------------------------------
def fonts_used(fig: plt.Figure) -> list[str]:
    names = set()
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text():
            path = font_manager.findfont(t.get_fontproperties(), fallback_to_default=False)
            names.add(font_manager.get_font(path).family_name)
    return sorted(names)


def layout_findings(fig: plt.Figure) -> dict[str, Any]:
    """Pairwise overlaps of visible text boxes and text outside the canvas (pixel boxes at the PNG dpi)."""
    fig.set_dpi(DPI)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    # Tick labels whose tick lies outside the view interval exist as Text objects but are never drawn.
    undrawn: set[int] = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                loc = tick.get_loc()
                if loc is None or not (lo - 1e-9 * abs(hi - lo) <= loc <= hi + 1e-9 * abs(hi - lo)):
                    undrawn.update({id(tick.label1), id(tick.label2)})
    boxes = []
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in undrawn:
            continue
        if t.get_visible() and t.get_text().strip() and t.get_alpha() != 0:
            bb = t.get_window_extent(r)
            if bb.width > 0 and bb.height > 0:
                boxes.append((t.get_text().replace("\n", " ")[:40], bb))
    W, H = fig.canvas.get_width_height()
    off = [s for s, bb in boxes if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1]
    sizes = sorted({round(t.get_fontsize(), 2) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip()})
    overlaps = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            w = min(a.x1, b.x1) - max(a.x0, b.x0)
            h = min(a.y1, b.y1) - max(a.y0, b.y0)
            if w > 1.0 and h > 1.0:
                overlaps.append([boxes[i][0], boxes[j][0]])
    return {"text_overlaps": overlaps, "text_off_canvas": off, "font_sizes_pt": sizes, "axes_titles": sum(
        1 for ax in fig.axes if ax.get_title())}


def clean(data: bytes) -> bool:
    return BANNED not in data.lower()


def pdf_fonts(data: bytes) -> list[str]:
    return sorted({m.decode("ascii") for m in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+_-]+)", data)})


def pdf_streams_clean(data: bytes) -> bool:
    for m in re.finditer(rb"stream\r?\n", data):
        end = data.find(b"endstream", m.end())
        try:
            dec = zlib.decompress(data[m.end():end])
        except zlib.error:
            continue
        if not clean(dec):
            return False
    return True


def save(fig: plt.Figure, out: Path, stem: str) -> dict[str, Any]:
    rec: dict[str, Any] = {"fonts_resolved": fonts_used(fig), **layout_findings(fig)}
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        plt.rcParams["pdf.compression"] = level
        buf = io.BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
        pdf = buf.getvalue()
        if clean(pdf) and pdf_streams_clean(pdf):
            break
    else:
        raise RuntimeError(f"{stem}.pdf: no compression level avoids the banned token")
    for level in (9, 8, 7, 6, 5, 4, 3, 2, 1):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=DPI, pil_kwargs={"compress_level": level})
        png = buf.getvalue()
        if clean(png):
            break
    else:
        raise RuntimeError(f"{stem}.png: no compression level avoids the banned token")
    (out / f"{stem}.pdf").write_bytes(pdf)
    (out / f"{stem}.png").write_bytes(png)
    im = Image.open(io.BytesIO(png))
    dpi = im.info.get("dpi", (0, 0))
    rec.update({
        "pdf": f"figures/{stem}.pdf", "png": f"figures/{stem}.png",
        "pdf_sha256": hashlib.sha256(pdf).hexdigest(), "png_sha256": hashlib.sha256(png).hexdigest(),
        "pdf_fonts": pdf_fonts(pdf), "pdf_compression_level": plt.rcParams["pdf.compression"],
        "png_pixels": list(im.size), "png_dpi": [round(float(d), 4) for d in dpi],
        "width_in": round(fig.get_figwidth(), 3), "height_in": round(fig.get_figheight(), 3),
        "banned_token_free": clean(pdf) and clean(png) and pdf_streams_clean(pdf),
    })
    plt.close(fig)
    return rec


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    out = Path(args[args.index("--out-dir") + 1]) if "--out-dir" in args else LANE / "figures"
    audit_path = out / "figures_audit.json" if "--out-dir" in args else RES / "figures_audit.json"
    out.mkdir(parents=True, exist_ok=True)
    p1, p2, p3 = load("p1_rebuild.json"), load("p2_species_audit.json"), load("p3_taylor_gate_audit.json")
    rep = load("w45_verdict_replay.json")
    figs = {"fig1_reducer_flip": fig1(rep, p3), "fig2_p1_dense_onset": fig2(p1, p2), "fig3_p2_ceiling": fig3(p2),
            "fig4_p3_accuracy": fig4(p3)}
    record: dict[str, Any] = {"schema_version": "w46_xfermionscat_figures_v1",
                              "audited_final_commit": rep["audited_final_commit"], "figures": {}}
    for stem, (fig, meta) in figs.items():
        record["figures"][stem] = {**meta, **save(fig, out, stem)}
    figs_rec = record["figures"].values()
    record["arial_only"] = bool(all(r["fonts_resolved"] == ["Arial"] for r in figs_rec)
                                and all(r["pdf_fonts"] and all("Arial" in f for f in r["pdf_fonts"]) for r in figs_rec))
    record["all_png_300_dpi"] = all(abs(d - DPI) < 0.01 for r in figs_rec for d in r["png_dpi"])
    record["all_banned_token_free"] = all(r["banned_token_free"] for r in figs_rec)
    record["layout_clean"] = all(not r["text_overlaps"] and not r["text_off_canvas"] and r["axes_titles"] == 0
                                 and min(r["font_sizes_pt"]) >= 5.0 for r in figs_rec)
    audit_path.write_text(json.dumps(record, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(f"figures={len(figs)} arial_only={record['arial_only']} png_300dpi={record['all_png_300_dpi']} "
          f"token_free={record['all_banned_token_free']} layout_clean={record['layout_clean']}")
    for stem, r in record["figures"].items():
        if r["text_overlaps"] or r["text_off_canvas"]:
            print(f"  {stem}: overlaps={r['text_overlaps']} off_canvas={r['text_off_canvas']}")
    ok = record["arial_only"] and record["all_png_300_dpi"] and record["all_banned_token_free"] and record["layout_clean"]
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
