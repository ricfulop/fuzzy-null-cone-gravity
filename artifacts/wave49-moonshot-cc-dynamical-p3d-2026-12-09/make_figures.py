#!/usr/bin/env python3
"""Arial-only PDF + 300 dpi PNG figures for W49-MOONSHOT-CC-DYNAMICAL-P3D.

    python3 -B make_figures.py --results-dir DIR --out-dir DIR     writes DIR/figures/fig*.{pdf,png}

render_all(results_dir) returns {relative path: bytes}; reproduce.py byte-compares it with the committed figures.
Every number drawn is read from the four results files (strict JSON, no NaN or Infinity) or recomputed by the frozen
reducer verdict.py (imported unchanged), and every threshold is read from design_gate.json.  The Spark ledger is not
needed.  Figures are built at final printed width (7.25 in), carry no titles (panel letters a-d; captions live in the
report), use the Okabe-Ito palette, and are deterministic: fixed sizes, no timestamps, no random state, PDF and PNG
metadata stripped.
"""
from __future__ import annotations

import argparse
import importlib.util
import io
import math
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mticker  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG_W = 7.25

# Okabe-Ito
BLACK = "#000000"
ORANGE = "#E69F00"
SKY = "#56B4E9"
GREEN = "#009E73"
YELLOW = "#F0E442"
BLUE = "#0072B2"
VERMIL = "#D55E00"
PURPLE = "#CC79A7"
GREY = "#6E6E6E"
LIGHT = "#E6E6E6"

PASS_C = "#9CCFE8"   # light sky blue cell
FAIL_C = "#F2B48F"   # light vermillion cell
INFO_C = "#E6E6E6"
LABEL_C = {"BREAKTHROUGH": GREEN, "PARTIAL": ORANGE, "OBSTRUCTED": VERMIL, "INVALID": GREY}

PDF_META = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}
PNG_META = {"Software": None}


# ---------------------------------------------------------------------------------------------------------------
# reducer, inputs, fonts
# ---------------------------------------------------------------------------------------------------------------
def _load_reducer():
    spec = importlib.util.spec_from_file_location("w49_verdict_for_figures", HERE / "verdict.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_inputs(results_dir: Path):
    """Strict-load the four results files, the gate (reducer loader) and the reducer metrics/labels."""
    v = _load_reducer()
    gate = v.load_gate()
    res = {}
    for mech in v.MECHS:
        name = Path(gate["results_files"][mech]).name
        path = Path(results_dir) / name
        res[mech] = v.strict_load(path)
    metrics, labels, errors = {}, {}, {}
    calls = (("w1", lambda: v.w1_metrics(res["w1"], gate, v.REPO), lambda m: v.w1_label(m, gate)),
             ("w2", lambda: v.w2_metrics(res["w2"], gate), v.w2_label),
             ("w3", lambda: v.w3_metrics(res["w3"], gate, v.REPO), lambda m: v.w3_label(m, gate)))
    for mech, fm_, fl in calls:
        try:
            metrics[mech] = fm_()
            labels[mech] = fl(metrics[mech])
        except v.FAIL_CLOSED as exc:
            errors[mech] = f"{type(exc).__name__}: {exc}"
    try:
        if "w1" not in metrics:
            raise v.IntegrityError("W1 metrics unavailable (W4 needs them)")
        metrics["w4"] = v.w4_metrics(res["w4"], gate, metrics["w1"], v.REPO)
        labels["w4"] = v.w4_label(metrics["w4"], gate)
    except v.FAIL_CLOSED as exc:
        errors["w4"] = f"{type(exc).__name__}: {exc}"
    return v, gate, res, metrics, labels, errors


def _font_file(env: str, mac_name: str, linux_names: tuple, want_bold: bool):
    mac = Path("/System/Library/Fonts/Supplemental") / mac_name
    font = os.environ.get(env) or (str(mac) if mac.is_file() else None)
    if font is None:
        font = next((p for p in sorted(fm.findSystemFonts()) if Path(p).name.lower() in linux_names), None)
    if font is None:
        return None
    prop = fm.FontProperties(fname=font)
    if prop.get_name() != "Arial":
        return None
    weight = fm.ttfFontProperty(fm.get_font(font)).weight
    is_bold = weight == "bold" or (isinstance(weight, int) and weight >= 600)
    return font if is_bold == want_bold else None


def _configure_arial() -> dict:
    """Register Arial (regular, and bold for panel letters if present) and return the rc dictionary."""
    regular = _font_file("W49_ARIAL", "Arial.ttf", ("arial.ttf",), want_bold=False)
    if regular is None:
        raise RuntimeError("Arial regular TTF font is required for Arial-only PDF output")
    fm.fontManager.addfont(regular)
    bold = _font_file("W49_ARIAL_BOLD", "Arial Bold.ttf", ("arialbd.ttf", "arial bold.ttf", "arial_bold.ttf"),
                      want_bold=True)
    if bold is not None:
        fm.fontManager.addfont(bold)
    assert fm.FontProperties(fname=regular).get_name() == "Arial"
    return {
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial",
        "mathtext.bf": "Arial",
        "font.size": 7.5,
        "axes.labelsize": 7.5,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.45,
        "ytick.minor.width": 0.45,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "lines.linewidth": 1.1,
        "lines.markersize": 3.6,
        "axes.unicode_minus": False,
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "legend.borderaxespad": 0.3,
        "savefig.dpi": 300,
        "path.simplify": False,
        "_bold_available": bold is not None,
    }


def _panel_tag(ax, tag: str, bold: bool, x: float = -0.13, y: float = 1.035) -> None:
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=9.5, fontweight="bold" if bold else "normal",
            va="bottom", ha="left")


_HYGIENE: dict = {}


def _hygiene():
    """The lane's own hygiene module, loaded once, so saved bytes face the exact scan the lane applies."""
    if "mod" not in _HYGIENE:
        path = HERE / "hygiene.py"
        mod = None
        if path.exists():
            spec = importlib.util.spec_from_file_location("w49_hygiene_for_figures", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
        _HYGIENE["mod"] = mod
    return _HYGIENE["mod"]


def _byte_findings(data: bytes, ext: str) -> list:
    """Hygiene findings for one saved file: raw bytes, and for a PDF every decoded stream."""
    hy = _hygiene()
    if hy is None:
        return ["banned_token"] if bytes([111, 114, 120]) in data.lower() else []
    out = list(hy._content_findings("bytes", data))
    if hy.REFUTED_PREFIX in data.lower():
        out.append("refuted_commit_prefix")
    if ext == "pdf":
        streams, stream_findings = hy.pdf_streams(data)
        out += stream_findings
        for j, body in enumerate(streams):
            out += hy._content_findings(f"pdf_stream_{j}", body)
    return out


# Compressed bytes can spell a banned byte sequence by chance (about 0.2 expected hits in a 500 KB PNG under
# the case-insensitive scan). Each format is re-encoded at the next zlib level in this fixed order until the
# bytes are clean, so the output stays deterministic; level 6 is the matplotlib default.
ZLIB_LEVELS = (6, 9, 8, 7, 5, 4, 3, 2, 1)


def _save(fig) -> dict:
    out = {}
    for ext in ("pdf", "png"):
        findings = []
        for level in ZLIB_LEVELS:
            buf = io.BytesIO()
            if ext == "pdf":
                with plt.rc_context({"pdf.compression": level}):
                    fig.savefig(buf, format="pdf", metadata=PDF_META)
            else:
                fig.savefig(buf, format="png", dpi=300, metadata=PNG_META, pil_kwargs={"compress_level": level})
            findings = _byte_findings(buf.getvalue(), ext)
            if not findings:
                out[ext] = buf.getvalue()
                break
        else:
            plt.close(fig)
            raise RuntimeError(f"{ext}: hygiene findings at every zlib level: {findings}")
    plt.close(fig)
    return out


def _lg(x: float, ref: float = 1.0) -> float:
    x = abs(x)
    return -math.inf if x == 0.0 else math.log10(x / ref)


def _sci(x: float, digits: int = 2) -> str:
    """Mathtext scientific notation, Arial glyphs only."""
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10 ** e
    if round(abs(m), digits - 1) >= 10:
        m, e = m / 10, e + 1
    if -2 <= e <= 3:
        return f"{x:.{max(digits - 1 - e, 0)}f}" if e < digits else f"{x:.0f}"
    return rf"${m:.{digits - 1}f}\times10^{{{e}}}$"


def _decade_axis(axis, lo_exp: int, hi_exp: int, step: int) -> None:
    axis.set_major_locator(mticker.FixedLocator([10.0 ** k for k in range(lo_exp, hi_exp + 1, step)]))
    axis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(math.log10(x)))}}}$"))
    axis.set_minor_locator(mticker.NullLocator())


def _nice(name: str) -> str:
    table = {"QCD_chiral_transition": "QCD chiral", "EW_breaking_SM": "EW breaking",
             "Singlet_portal_S": "Singlet portal S", "VL_2Q_plus_2D": "VL 2Q + 2D",
             "Axion_PQ_and_Phi1": "Axion PQ + Φ1", "Dirac_mediator_Phi2": "Dirac mediator Φ2",
             "kdS_lattice_LCDM": r"$k_{\rm dS}$ lattice (ΛCDM)", "linear_crunch_field": "linear crunch field"}
    return table.get(name, name.replace("_", " "))


def _axes(fig, left: float, bottom: float, width: float, height: float):
    """Axes placed in inches from the lower-left corner of the figure."""
    fw, fh = fig.get_size_inches()
    return fig.add_axes([left / fw, bottom / fh, width / fw, height / fh])


def _log2_axis(ax, areas: list, odd: bool) -> None:
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(mticker.FixedLocator([a for a in areas if int(round(math.log2(a))) % 2 == (1 if odd else 0)]))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$2^{{{int(round(math.log2(x)))}}}$"))
    ax.xaxis.set_minor_locator(mticker.FixedLocator(areas))
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())


def _log10_yaxis(ax) -> None:
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(mticker.LogLocator(base=10, numticks=30))
    ax.yaxis.set_major_formatter(mticker.LogFormatterMathtext())
    ax.yaxis.set_minor_locator(mticker.NullLocator())


# ---------------------------------------------------------------------------------------------------------------
# Figure 1: W1 unimodular / WTDiff
# ---------------------------------------------------------------------------------------------------------------
def render_fig1_w1(res1: dict, gate: dict, m1, l1, rc: dict) -> dict:
    """a: rung jumps vs rho_L; b: reducer leak vs T_rh; c: WTDiff statistics vs thresholds; d: Weyl zero mode."""
    g1 = gate["w1"]
    rho_l = gate["constants"]["rho_Lambda_obs_GeV4"]
    bold = rc["_bold_available"]
    fig = plt.figure(figsize=(FIG_W, 5.95))

    # (a) per-rung vacuum-energy jumps against rho_Lambda
    ax = _axes(fig, 1.32, 3.50, 2.43, 2.15)
    rungs = res1["rungs"]
    post = set(m1["per_T"][-1]["post"]) if m1 else set(res1["leak_by_T_rh"][-1]["post"])
    comps = [("delta_rho_tree_GeV4", "tree", "o", BLUE), ("delta_rho_1loop_CW_GeV4", "1-loop CW", "s", VERMIL),
             ("delta_rho_2loop_GeV4", "2-loop", "^", GREEN),
             ("delta_rho_1loop_RG_to_MU_GeV4", "1-loop RG to $M_U$ (not in $L$)", "D", GREY)]
    offs = np.linspace(-0.24, 0.24, len(comps))
    for i, r in enumerate(rungs):
        for (key, _lab, mk, col), dy in zip(comps, offs):
            val = float(r[key])
            if val == 0.0:
                continue
            ax.plot([_lg(val, rho_l)], [i + dy], ls="none", marker=mk, ms=3.8, mec=col, mew=0.9,
                    mfc=col if val > 0 else "white", zorder=3)
    leak_last = m1["per_T"][-1]["leak_log10"] if m1 else res1["leak_by_T_rh"][-1]["leak_log10_over_rhoL"]
    overshoot = float(res1["gr_overshoot_MP_log10"])
    ax.axvline(0.0, color=BLACK, lw=0.8, zorder=1)
    ax.axvline(leak_last, color=PURPLE, lw=1.0, ls="--", zorder=1)
    ax.axvline(overshoot, color=GREY, lw=1.0, ls=":", zorder=1)
    ax.text(2.0, -0.42, r"$\rho_\Lambda$", fontsize=6.8, ha="left", va="center")
    ax.text(leak_last + 1.8, 0.35, r"$L(T_{\rm rh,max})$ = " + f"{leak_last:.1f}", fontsize=6.3, color=PURPLE,
            rotation=90, ha="left", va="center")
    ax.text(overshoot + 1.8, 1.6, "GR $M_P^4$ overshoot = " + f"{overshoot:.1f}", fontsize=6.3, color=GREY,
            rotation=90, ha="left", va="center")
    ax.set_yticks(range(len(rungs)))
    labels = []
    for r in rungs:
        tag = "" if r["ssb"] else " (no SSB)"
        if r["ssb"] and r["name"] not in post:
            tag = " (pre-inflation)"
        labels.append(_nice(r["name"]) + tag)
    ax.set_yticklabels(labels, fontsize=6.9)
    for tl, r in zip(ax.get_yticklabels(), rungs):
        tl.set_color(BLACK if r["name"] in post else GREY)
    ax.set_ylim(-0.7, len(rungs) - 0.3)
    ax.set_xlim(-8, overshoot + 12)
    ax.set_xlabel(r"$\log_{10}(|\Delta\rho|/\rho_\Lambda)$ per rung")
    handles = [Line2D([], [], ls="none", marker=mk, mec=col, mfc=col, ms=3.8, label=lab) for _k, lab, mk, col in comps]
    handles.append(Line2D([], [], ls="none", marker="o", mec=BLACK, mfc="white", ms=3.8, label="open: negative"))
    ax.legend(handles=handles, loc="upper left", fontsize=6.1, handletextpad=0.2, borderaxespad=0.25,
              labelspacing=0.3)
    _panel_tag(ax, "a", bold, x=-0.53, y=1.0)

    # (b) leak and radiative pieces vs T_rh (reducer per_T)
    ax = _axes(fig, 4.55, 3.50, 2.55, 2.15)
    if m1:
        t = [p["T_rh_GeV"] for p in m1["per_T"]]
        leak = [p["leak_log10"] for p in m1["per_T"]]
        rad = [p["radiative_log10"] for p in m1["per_T"]]
        anom = m1["anomaly_today_log10"]
    else:
        t = [p["T_rh_GeV"] for p in res1["leak_by_T_rh"]]
        leak = [p["leak_log10_over_rhoL"] for p in res1["leak_by_T_rh"]]
        rad = [_lg(p["radiative_2loop_GeV4"], rho_l) for p in res1["leak_by_T_rh"]]
        anom = _lg(res1["anomaly"]["T_anom_today_GeV4"], 4 * rho_l)
    th = g1["thresholds"]
    ax.plot(t, leak, color=PURPLE, marker="o", ms=1.6, lw=1.0, label=r"$L$ = |tree + CW + 2-loop|")
    ax.plot(t, rad, color=GREEN, marker="^", ms=1.6, lw=1.0, label="2-loop part only")
    ax.axhline(anom, color=BLUE, lw=1.0, ls="-.", label=r"trace anomaly today, $/4\rho_\Lambda$")
    ax.axhline(th["breakthrough_leak_log10_max"], color=BLACK, lw=0.8)
    part_line = overshoot - th["partial_decades_decoupled_min"]
    ax.axhline(part_line, color=GREY, lw=0.9, ls=":")
    hds = float(res1["H_inf_GeV"]) / (2 * math.pi)
    ax.axvline(hds, color=GREY, lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(min(t) / 3, max(t) * 3)
    ax.set_ylim(min(anom, -10) - 18, overshoot + 30)
    xl = ax.get_xlim()
    ax.text(xl[0] * 1.8, th["breakthrough_leak_log10_max"] + 3, "BREAKTHROUGH needs ≤ 0", fontsize=6.1,
            va="bottom")
    ax.text(xl[0] * 1.8, part_line + 3, f"PARTIAL needs ≤ overshoot − {th['partial_decades_decoupled_min']:g}",
            fontsize=6.1, color=GREY, va="bottom")
    ax.text(hds / 1.5, -60, r"$H_{\rm inf}/2\pi$", fontsize=6.3, color=GREY, rotation=90, ha="right", va="center")
    _decade_axis(ax.xaxis, int(math.floor(math.log10(min(t)))), int(math.ceil(math.log10(max(t)))), 4)
    ax.set_xlabel(r"Reheating temperature $T_{\rm rh}$ (GeV)")
    ax.set_ylabel(r"$\log_{10}(X/\rho_\Lambda)$")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.13), fontsize=6.0, handlelength=2.2, borderaxespad=0.3)
    _panel_tag(ax, "b", bold, x=-0.22, y=1.0)

    # (c) WTDiff source-source statistics vs their frozen thresholds
    ax = _axes(fig, 1.62, 0.52, 2.13, 2.30)
    wt = res1["wtdiff"]
    gw = g1["wtdiff"]
    floor = 1e-18
    rows = [("WTDiff vs GR (max)", wt["max_rel_dev_wtdiff_vs_gr"], ("≤", gw["max_rel_dev_pass"]), True),
            ("GR control (max)", wt["gr_control_max_rel_dev"], ("≤", gw["max_rel_dev_pass"]), True),
            ("wrong coefficient, traceless\nsource (min; frozen statistic)", wt["wrong_coefficient_min_rel_dev"],
             ("≥", gw["wrong_coefficient_min_rel_dev"]), True)]
    extra = [("wrong coefficient,\ntraceless source (max)", "wrong_coefficient_traceless_max_rel_dev"),
             ("wrong coefficient,\nfull coupling (min)", "wrong_coefficient_full_coupling_min_rel_dev"),
             ("wrong coefficient,\nfull coupling (median)", "wrong_coefficient_full_coupling_median_rel_dev")]
    for lab, key in extra:
        if key in wt:
            rows.append((lab, wt[key], None, False))
    ys = np.arange(len(rows))[::-1]
    for y, (lab, val, thr, judged) in zip(ys, rows):
        col = GREY
        if thr is not None:
            ok = val <= thr[1] if thr[0] == "≤" else val >= thr[1]
            col = BLUE if ok else VERMIL
        if val > 0:
            ax.barh(y, math.log10(val) - math.log10(floor), left=math.log10(floor), height=0.56, color=col,
                    alpha=1.0 if judged else 0.6, zorder=2)
        else:
            ax.annotate("", xy=(math.log10(floor) + 0.2, y), xytext=(math.log10(floor) + 3.2, y),
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=7), zorder=3)
            ax.text(math.log10(floor) + 3.5, y, "= 0 exactly", fontsize=6.3, color=col, va="center", ha="left")
        if thr is not None:
            ax.plot([math.log10(thr[1])] * 2, [y - 0.36, y + 0.36], color=BLACK, lw=1.3, zorder=4)
            ax.text(math.log10(thr[1]) + 0.4, y, f"{thr[0]} " + _sci(thr[1], 1), fontsize=6.0, va="center",
                    ha="left")
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.2, linespacing=0.95)
    for tl, r in zip(ax.get_yticklabels(), rows):
        tl.set_color(BLACK if r[3] else GREY)
    ax.set_xlim(math.log10(floor), 4.0)
    ax.xaxis.set_major_locator(mticker.FixedLocator(list(range(-18, 4, 4))))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(x))}}}$"))
    ax.set_xlabel(f"Rel. deviation of amplitude from GR ({wt['n_samples']} momenta)")
    ax.set_ylim(-0.6, len(rows) - 0.4)
    _panel_tag(ax, "c", bold, x=-0.746, y=1.0)

    # (d) Weyl zero mode of each kinetic family
    ax = _axes(fig, 5.05, 0.52, 2.05, 2.30)
    zr = wt.get("weyl_zero_mode_residual")
    zc = wt.get("zero_mode_count", {})
    if isinstance(zr, dict) and zr:
        fams = [f for f in ("GR_FP", "WTDiff_n4", "beta_gamma_breaking_control", "wrong_coefficient_control") if f in zr]
        fams += sorted(f for f in zr if f not in fams)
        nice = {"GR_FP": "GR (Fierz-Pauli)", "WTDiff_n4": "WTDiff",
                "beta_gamma_breaking_control": "β-γ breaking control", "wrong_coefficient_control": "wrong coefficient"}
        cols = {"GR_FP": GREY, "WTDiff_n4": BLUE, "beta_gamma_breaking_control": PURPLE,
                "wrong_coefficient_control": VERMIL}
        zfloor = 1e-18
        yy = np.arange(len(fams))[::-1]
        for y, f in zip(yy, fams):
            mx = max(float(zr[f]["max"]), zfloor)
            ax.barh(y, math.log10(mx) - math.log10(zfloor), left=math.log10(zfloor), height=0.52,
                    color=cols.get(f, GREY), zorder=2)
            cnt = zc.get(f, {})
            fam = gate["w1"]["wtdiff"].get(f) or res1["wtdiff"].get("families", {}).get(f)
            txt = "(β, γ, δ) = (" + ", ".join(f"{c:g}" for c in fam) + ")" if fam else ""
            if cnt:
                txt += f";  zero modes: {cnt['min']}" + ("" if cnt["min"] == cnt["max"] else f"-{cnt['max']}")
            ax.text(math.log10(zfloor) + 0.3, y + 0.34, txt, fontsize=5.8, va="bottom", ha="left", color=BLACK)
        ax.set_yticks(yy)
        ax.set_yticklabels([nice.get(f, f) for f in fams], fontsize=6.5)
        ax.set_xlim(math.log10(zfloor), 1.0)
        ax.set_ylim(-0.5, len(fams) - 0.1)
        ax.xaxis.set_major_locator(mticker.FixedLocator(list(range(-18, 1, 6))))
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$10^{{{int(round(x))}}}$"))
        ax.xaxis.set_minor_locator(mticker.FixedLocator(list(range(-18, 1, 3))))
        ax.set_xlabel("Weyl-mode residual of kinetic matrix (max)")
    else:
        ax.set_axis_off()
        ax.text(0.5, 0.5, "Weyl zero-mode diagnostics not reported", ha="center", va="center", transform=ax.transAxes)
    _panel_tag(ax, "d", bold, x=-0.517, y=1.0)
    return _save(fig)


# ---------------------------------------------------------------------------------------------------------------
# Figure 2: W2 CKN regulator
# ---------------------------------------------------------------------------------------------------------------
SHAPE_STYLE = {"Q": (BLUE, "o"), "GAUSS": (VERMIL, "s"), "HARD": (GREEN, "^"), "GAMMA1": (PURPLE, "D"),
               "GAMMA2": (ORANGE, "v")}


def _shape_style(shape: str):
    return SHAPE_STYLE.get(shape, (GREY, "o"))


def render_fig2_w2(res2: dict, gate: dict, v, m2, l2, rc: dict) -> dict:
    """a: rho(kappa) of the gamma_min omega profiles; b: obstruction bounds vs natural k_c; c: T5; d: n_pass."""
    g2 = gate["w2"]
    bold = rc["_bold_available"]
    rho_l = gate["constants"]["rho_Lambda_obs_GeV4"]
    cos = v.cosmology(gate)
    p_h = 8.0 * math.pi ** 2 * cos["MP"] ** 2 / cos["H0"] ** 2
    nat_lo, nat_hi = g2["naturalness_kappa_range"]
    gammas = list(g2["gamma_grid"])
    shapes = list(g2["shapes"])
    fig = plt.figure(figsize=(FIG_W, 6.0))

    # (a) log10 |rho|/rho_L vs log10 kappa, gamma = gamma_grid[0], omega argument
    ax = _axes(fig, 0.56, 3.55, 2.80, 2.15)
    g0 = gammas[0]
    profs = [p for p in res2["profiles"] if p["class"] == "UNIV" and p["argument"] == "omega"
             and v.rel_close(float(p["gamma"]), g0, 1e-12)]
    ax.axvspan(math.log10(nat_lo), math.log10(nat_hi), color=LIGHT, zorder=0, lw=0)
    ax.axhspan(-g2["rho_match_max_dex"], g2["rho_match_max_dex"], color="#CFE6F3", zorder=0, lw=0)
    ax.axhline(0.0, color=BLACK, lw=0.6, zorder=1)
    for p in sorted(profs, key=lambda q: (shapes.index(q["shape"]) if q["shape"] in shapes else 99, q["dof"])):
        col, mk = _shape_style(p["shape"])
        ls = "-" if p["dof"] == "free" else "--"
        rows = sorted(p["rows"], key=lambda r: r["kappa"])
        x = [math.log10(r["kappa"]) for r in rows]
        y = [_lg(r["rho_GeV4"], rho_l) for r in rows]
        sg = [r["rho_GeV4"] > 0 for r in rows]
        seg_x, seg_y = [x[0]], [y[0]]
        for i in range(1, len(rows)):
            if sg[i] == sg[i - 1]:
                seg_x.append(x[i])
                seg_y.append(y[i])
            else:
                ax.plot(seg_x, seg_y, color=col, ls=ls, lw=0.9, zorder=2)
                seg_x, seg_y = [x[i]], [y[i]]
        ax.plot(seg_x, seg_y, color=col, ls=ls, lw=0.9, zorder=2)
        for xi, yi, si, r in zip(x, y, sg, rows):
            if r["root"]:
                ax.plot([xi], [yi], marker="*", ms=7.0, mec=BLACK, mew=0.5, mfc=col if si else "white", zorder=4)
            else:
                ax.plot([xi], [yi], marker=mk, ms=2.8, mec=col, mew=0.7, mfc=col if si else "white", zorder=3)
    ax.set_xlim(math.log10(nat_lo) - 0.3, math.log10(nat_hi) + 0.3)
    ax.set_xlabel(r"$\log_{10}\kappa$,  $k_c = \kappa\,p_H^{\gamma} H_0$,  $\gamma$ = " + f"{g0:g}")
    ax.set_ylabel(r"$\log_{10}(|\rho|/\rho_\Lambda)$, $\omega$ argument")
    yl = ax.get_ylim()
    ax.set_ylim(yl[0] - 0.3, yl[1] + 4.2)
    h = [Line2D([], [], color=_shape_style(s)[0], marker=_shape_style(s)[1], ms=3.0, lw=0.9, label=s) for s in shapes]
    h += [Line2D([], [], color=BLACK, lw=0.9, ls="-", label="free dof"),
          Line2D([], [], color=BLACK, lw=0.9, ls="--", label="confined dof"),
          Line2D([], [], ls="none", marker="o", mec=BLACK, mfc="white", ms=3.0, label=r"open: $\rho<0$"),
          Line2D([], [], ls="none", marker="*", mec=BLACK, mfc=GREY, ms=6.0, label=r"root $|\rho|=\rho_\Lambda$")]
    ax.legend(handles=h, loc="upper left", ncol=3, fontsize=5.8, columnspacing=0.7, handletextpad=0.3,
              handlelength=1.6, borderaxespad=0.2, labelspacing=0.3)
    ax.text(0.985, 0.03, "grey: natural κ\nblue: ρ-matched (±1 dex)", transform=ax.transAxes, fontsize=5.7,
            ha="right", va="bottom", color=GREY, linespacing=0.95)
    _panel_tag(ax, "a", bold, x=-0.17, y=1.0)

    # (b) obstruction bounds k_c,min for T1-T3 per class|shape vs the natural k_c windows
    ax = _axes(fig, 4.45, 3.55, 2.65, 1.98)
    ob = res2.get("obstruction_bounds", {})
    tests = (("k_c_min_T1_GeV", "T1 g-2", BLUE, "o"), ("k_c_min_T2_GeV", "T2 Casimir", VERMIL, "s"),
             ("k_c_min_T3_GeV", "T3 MICROSCOPE", GREEN, "^"))
    keys = [f"{c}|{s}" for c in ("UNIV", "GRAV") for s in shapes if f"{c}|{s}" in ob]
    nat_band = {gam: (math.log10(nat_lo * p_h ** gam * cos["H0"]), math.log10(nat_hi * p_h ** gam * cos["H0"]))
                for gam in gammas}
    finite = [math.log10(float(b[t[0]])) for b in ob.values() for t in tests if b.get(t[0]) not in (None, 0, 0.0)]
    xlo = math.floor(min(finite + [nat_band[gammas[0]][0]]) - 1.5)
    xhi = math.ceil(max(finite + [nat_band[gammas[-1]][1]]) + 1.0)
    band_cols = [SKY, YELLOW, PURPLE]
    for gi, gam in enumerate(gammas):
        lo, hi = nat_band[gam]
        ax.axvspan(lo, hi, color=band_cols[gi % 3], alpha=0.35, lw=0, zorder=0)
        ax.text((lo + hi) / 2, len(keys) - 0.42, f"natural\nγ = {gam:.3g}", fontsize=5.7, ha="center", va="bottom",
                linespacing=0.9)
    yy = np.arange(len(keys))[::-1]
    for y, key in zip(yy, keys):
        b = ob[key]
        for j, (tk, _tl, col, mk) in enumerate(tests):
            dy = (1 - j) * 0.24
            val = b.get(tk)
            if val is None:
                ax.text(xhi - 0.3, y + dy, "never passes", fontsize=5.4, color=col, ha="right", va="center")
                continue
            start = xlo if float(val) == 0.0 else math.log10(float(val))
            ax.plot([start, xhi], [y + dy, y + dy], color=col, lw=1.2, solid_capstyle="butt", zorder=2)
            if float(val) > 0.0:
                ax.plot([start], [y + dy], marker=mk, ms=3.2, color=col, zorder=3)
    ax.set_yticks(yy)
    ax.set_yticklabels([k.replace("|", " ") for k in keys], fontsize=6.3)
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(-0.55, len(keys) + 0.55)
    ax.xaxis.set_major_locator(mticker.MultipleLocator(5))
    ax.xaxis.set_minor_locator(mticker.MultipleLocator(1))
    ax.set_xlabel(r"$\log_{10}(k_c/{\rm GeV})$; line: $k_c$ range where the test passes")
    h = [Line2D([], [], color=c, marker=m, ms=3.2, lw=1.2, label=l) for _k, l, c, m in tests]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3, fontsize=6.1, borderaxespad=0.1,
              columnspacing=1.0)
    _panel_tag(ax, "b", bold, x=-0.34, y=1.0)

    # (c) T5 delta chi2 at root rows by argument and gamma
    ax = _axes(fig, 0.56, 0.72, 2.80, 2.12)
    dmax = gate["desi_planck_likelihood"]["delta_chi2_pass_max"]
    args = list(g2["arguments"])
    groups = [(a, gam) for a in args for gam in gammas]
    seen, pts, nulls = set(), [], []
    natural_groups = set()
    for p in res2["profiles"]:
        if p["class"] not in ("UNIV", "GRAV"):
            continue
        gi = next((i for i, x in enumerate(gammas) if v.rel_close(float(p["gamma"]), x, 1e-12)), None)
        for r in p["rows"]:
            if not r["root"]:
                continue
            if nat_lo * (1 - 1e-12) <= r["kappa"] <= nat_hi * (1 + 1e-12):
                natural_groups.add((p["argument"], gammas[gi]))
            t5 = r["T5"]
            key = (p["shape"], p["argument"], gi, p["dof"],
                   None if t5 is None else (round(t5["delta_chi2"], 6), round(t5["q0"], 6)))
            if key in seen:
                continue
            seen.add(key)
            (nulls if t5 is None else pts).append((p["shape"], p["argument"], gammas[gi], p["dof"], t5))
    allv = [t5["delta_chi2"] for *_r, t5 in pts]
    ytop = 10 ** math.ceil(math.log10(max(allv + [dmax])) + 0.6)
    ybot = 10 ** math.floor(math.log10(min(allv + [dmax])) - 0.3)
    ynull = ytop / 2.4
    nsh = len(shapes)
    for gi_, (a, gam) in enumerate(groups):
        if (a, gam) in natural_groups:
            ax.axvspan(gi_ - 0.47, gi_ + 0.47, color=LIGHT, lw=0, zorder=0)
    for shape, a, gam, dof, t5 in pts + nulls:
        gx = groups.index((a, gam))
        si = shapes.index(shape) if shape in shapes else 0
        x = gx - 0.40 + 0.8 * (si * 2 + (0 if dof == "free" else 1) + 0.5) / (2 * nsh)
        col, mk = _shape_style(shape)
        if t5 is None:
            ax.plot([x], [ynull], marker="x", ms=3.4, color=col, mew=0.9, zorder=3)
        else:
            ax.plot([x], [t5["delta_chi2"]], marker=mk, ms=3.4, mec=col, mew=0.8,
                    mfc=col if t5["q0"] < 0 else "white", zorder=3)
    ax.axhline(dmax, color=BLACK, lw=0.8, ls="--")
    ax.text(-0.42, dmax * 1.18, f"pass: Δχ² ≤ {dmax:g} and $q_0$ < 0", fontsize=6.0, ha="left", va="bottom")
    ax.set_yscale("log")
    ax.set_ylim(ybot, ytop)
    ax.set_xlim(-0.5, len(groups) - 0.5)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"γ = {gam:.3g}" for _a, gam in groups], fontsize=6.2)
    for ai, a in enumerate(args):
        ax.annotate(f"argument {'ω' if a == 'omega' else a}", xy=((ai + 0.5) * len(gammas) - 0.5, 0),
                    xycoords=("data", "axes fraction"), xytext=(0, -19), textcoords="offset points", ha="center",
                    va="top", fontsize=6.7)
        if ai:
            ax.axvline(ai * len(gammas) - 0.5, color=GREY, lw=0.6)
    ax.set_ylabel("T5 Δχ² vs CPL (DESI DR2 + Planck)")
    h = [Line2D([], [], ls="none", marker="o", mec=BLACK, mfc=BLACK, ms=3.4, label="$q_0$ < 0"),
         Line2D([], [], ls="none", marker="o", mec=BLACK, mfc="white", ms=3.4, label="$q_0$ ≥ 0"),
         Line2D([], [], ls="none", marker="x", color=BLACK, mew=0.9, ms=3.4, label="T5 null (fails)"),
         Patch(facecolor=LIGHT, edgecolor="none", label="root at natural κ")]
    ax.legend(handles=h, loc="upper left", ncol=2, fontsize=5.8, columnspacing=0.8, handletextpad=0.3,
              borderaxespad=0.2, labelspacing=0.3)
    _panel_tag(ax, "c", bold, x=-0.17, y=1.0)

    # (d) reducer: number of tests passed by natural, rho-matched dynamical rows
    ax = _axes(fig, 4.45, 0.72, 2.65, 2.12)
    if m2:
        good = [r for r in m2["rows"] if r["class"] in ("UNIV", "GRAV") and r["natural"] and r["matched"]]
        xs = np.arange(6)
        width = 0.38
        top = 1
        for k, (cls, col) in enumerate((("UNIV", BLUE), ("GRAV", VERMIL))):
            rows = [r for r in good if r["class"] == cls]
            cnt = [sum(1 for r in rows if r["n_pass"] == n) for n in range(6)]
            top = max([top] + cnt)
            passed = sorted({t for r in rows for t, ok in r["passes"].items() if ok})
            bars = ax.bar(xs + (k - 0.5) * width, cnt, width=width * 0.95, color=col, zorder=2,
                          label=f"{cls}: {len(rows)} rows; passes {', '.join(passed) if passed else 'none'}")
            for b, c in zip(bars, cnt):
                if c:
                    ax.text(b.get_x() + b.get_width() / 2, c + top * 0.015, str(c), ha="center", va="bottom",
                            fontsize=6.0)
        ax.axvspan(3.5, 4.5, color="#FBE3B3", lw=0, zorder=0)
        ax.axvspan(4.5, 5.5, color="#BFE5D6", lw=0, zorder=0)
        ax.set_ylim(0, top * 1.45)
        ax.text(4.0, top * 0.62, "PARTIAL: ≥ 4", ha="center", va="center", fontsize=6.1, rotation=90)
        ax.text(5.0, top * 0.62, "BREAKTHROUGH: 5, ρ > 0", ha="center", va="center", fontsize=6.1, rotation=90)
        ax.set_xticks(xs)
        ax.set_xlim(-0.6, 5.6)
        ax.set_xlabel("Tests passed of T1-T5 (reducer)")
        ax.set_ylabel(r"Natural, $\rho$-matched rows")
        ax.legend(loc="upper left", fontsize=5.9, borderaxespad=0.2)
    else:
        ax.set_axis_off()
        ax.text(0.5, 0.5, "reducer fail-closed for W2", ha="center", va="center", transform=ax.transAxes)
    _panel_tag(ax, "d", bold, x=-0.340, y=1.0)
    return _save(fig)


# ---------------------------------------------------------------------------------------------------------------
# Figure 3: W3 ramped Principal3D and dynamical back-reaction
# ---------------------------------------------------------------------------------------------------------------
def _w3_series(res3: dict, product: str) -> dict:
    out = {}
    for r in res3["exchange"]:
        if r["product"] != product:
            continue
        out.setdefault((int(r["shells"]), int(r["delta"])), []).append((int(r["area"]), float(r["eps_full"])))
    return {k: sorted(val) for k, val in out.items()}


def _fit_slope(v, pts: list, lo: int, hi: int):
    sel = [(a, e) for a, e in pts if lo <= a <= hi and e > 0]
    if len(sel) < 3:
        return None
    return v.ols_slope([math.log(a) for a, _e in sel], [math.log(e) for _a, e in sel])


def render_fig3_w3(res3: dict, gate: dict, v, m3, l3, rc: dict) -> dict:
    """a, b: exchange eps_full vs A (gf, gg) with OLS slopes; c: |alpha - 1|; d: dynamical IR defect."""
    g3 = gate["w3"]
    bold = rc["_bold_available"]
    ramp, ex, ac, dy = g3["ramp"], g3["exchange"], g3["alpha_cg"], g3["dynamical"]
    fit_lo = 2 ** min(dy["slope_fit_areas_log2"])
    fit_hi = 2 ** max(g3["areas_log2"])
    fig = plt.figure(figsize=(FIG_W, 6.0))
    hard_cols = {n: c for n, c in zip(sorted(ramp["hard_shells"]), ["#BDBDBD", "#8C8C8C", "#4D4D4D", BLACK])}
    d_cols = {d: c for d, c in zip(sorted(ramp["deltas"]), [BLUE, GREEN, ORANGE, PURPLE])}
    areas_all = [2 ** k for k in g3["areas_log2"]]
    pa = [2 ** k for k in ex["pass_areas_log2"]]
    zoom = [a for a in areas_all if a >= min(pa) / 2]

    for idx, product in enumerate(("gf", "gg")):
        ax = _axes(fig, 0.62 + idx * 3.62, 3.42, 2.86, 2.36)
        ser = _w3_series(res3, product)
        order = sorted(ser.items(), key=lambda kv: (kv[0][1] != 0, kv[0][0], kv[0][1]))
        handles = []
        styles = {}
        for (n, d), pts in order:
            s = _fit_slope(v, pts, fit_lo, fit_hi)
            stxt = "" if s is None else f", {s:.2f}"
            if d == 0:
                st = dict(color=hard_cols.get(n, GREY), ls="-", marker="o")
                lab = f"hard N = {n}{stxt}"
            else:
                st = dict(color=d_cols.get(d, GREY), ls=("-" if n == min(ramp["ramp_shells"]) else "--"), marker="s")
                lab = f"N = {n}, Δ = {d}{stxt}"
            styles[(n, d)] = st
            ln, = ax.plot([p[0] for p in pts], [p[1] for p in pts], lw=0.9, ms=1.6, label=lab, **st)
            handles.append(ln)
        ax.axhline(ex["pass_max"], color=VERMIL, lw=0.9, ls=":")
        ax.axvspan(min(pa) / 1.25, max(pa) * 1.25, color=LIGHT, lw=0, zorder=0)
        _log2_axis(ax, areas_all, odd=True)
        _log10_yaxis(ax)
        ax.set_xlim(areas_all[0] / 1.4, areas_all[-1] * 1.4)
        ax.set_ylim(ex["pass_max"] / 1e4, ax.get_ylim()[1])
        ax.set_xlabel("Horizon area $A$ (Planck units)")
        ax.set_ylabel(r"$\varepsilon_{\rm full} = \|R^\dagger R - 1\|_2$, " + ("g × f" if product == "gf" else "g × g"))
        ax.legend(handles=handles, loc="upper right", ncol=2, fontsize=5.6, columnspacing=0.7, handlelength=1.6,
                  handletextpad=0.3, borderaxespad=0.15, labelspacing=0.25,
                  title=f"OLS slope of ln ε on ln A over $2^{{{int(math.log2(fit_lo))}}}$-"
                        f"$2^{{{int(math.log2(fit_hi))}}}$", title_fontsize=5.8)
        # inset: the pass areas at higher resolution
        ins = ax.inset_axes([0.15, 0.08, 0.32, 0.33])
        zmin, zmax = math.inf, 0.0
        for (n, d), pts in order:
            zp = [(a, e) for a, e in pts if a in zoom]
            if zp:
                ins.plot([p[0] for p in zp], [p[1] for p in zp], lw=0.8, ms=1.8, **styles[(n, d)])
                zmin, zmax = min(zmin, min(e for _a, e in zp)), max(zmax, max(e for _a, e in zp))
        ins.axhline(ex["pass_max"], color=VERMIL, lw=0.8, ls=":")
        ins.set_xscale("log", base=2)
        ins.set_yscale("log")
        ins.set_xlim(min(zoom) / 1.15, max(zoom) * 1.15)
        ins.set_ylim(min(zmin, ex["pass_max"]) / 1.6, max(zmax, ex["pass_max"]) * 1.6)
        ins.xaxis.set_major_locator(mticker.FixedLocator(zoom))
        ins.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"$2^{{{int(round(math.log2(x)))}}}$"))
        ins.xaxis.set_minor_locator(mticker.NullLocator())
        ins.yaxis.set_major_locator(mticker.LogLocator(base=10, numticks=10))
        ins.yaxis.set_major_formatter(mticker.LogFormatterMathtext())
        ins.yaxis.set_minor_locator(mticker.LogLocator(base=10, subs=(2, 5), numticks=10))
        ins.yaxis.set_minor_formatter(mticker.NullFormatter())
        ins.tick_params(labelsize=5.4, length=1.8, pad=1.2)
        for sp in ("top", "right"):
            ins.spines[sp].set_visible(True)
            ins.spines[sp].set_linewidth(0.5)
        ins.text(0.97, 0.95, "zoom: pass areas", transform=ins.transAxes, fontsize=5.4, color=BLACK, va="top",
                 ha="right")
        _panel_tag(ax, "ab"[idx], bold, x=-0.19, y=1.0)

    # (c) |alpha - 1| for the cells the reducer judges
    ax = _axes(fig, 0.62, 0.50, 2.86, 2.30)
    afloor = 1e-4
    cell_ls = {"species": "-", ac["monotone_cell"]: "--"}
    dcs = sorted(ac["delta_cells"])
    dc_cols = {d: c for d, c in zip(dcs, [BLACK, BLUE, GREEN, ORANGE, PURPLE])}
    for cell, ls in cell_ls.items():
        for d in dcs:
            pts = sorted((int(r["area"]), abs(float(r["alpha"]) - 1.0)) for r in res3["alpha"]
                         if r["cell"] == cell and int(r["delta_cell"]) == d)
            if not pts:
                continue
            ax.plot([p[0] for p in pts], [max(p[1], afloor) for p in pts], color=dc_cols[d], ls=ls, lw=0.95,
                    marker="o" if cell == "species" else "s", ms=1.9,
                    mfc=dc_cols[d] if cell == "species" else "white", mew=0.6)
    ax.axhline(ac["band_max_gap"], color=VERMIL, lw=0.9, ls=":")
    ba = [2 ** k for k in ac["band_areas_log2"]]
    ax.axvspan(min(ba) / 1.25, max(ba) * 1.25, color=LIGHT, lw=0, zorder=0)
    ma = [2 ** k for k in ac["monotone_areas_log2"]]
    ax.annotate("", xy=(max(ma), 2.4e-4), xytext=(min(ma), 2.4e-4),
                arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.7, mutation_scale=6))
    ax.text(math.sqrt(min(ma) * max(ma)), 2.9e-4, f"{ac['monotone_cell']} cell: |α − 1| must not increase",
            fontsize=5.9, color=GREY, ha="center", va="bottom")
    a_areas = [2 ** k for k in ac["areas_log2"]]
    _log2_axis(ax, a_areas, odd=False)
    ax.set_yscale("log")
    ax.set_xlim(a_areas[0] / 1.4, a_areas[-1] * 1.4)
    ax.set_ylim(afloor / 1.5, 60)
    _decade_axis(ax.yaxis, -4, 1, 1)
    ax.set_xlabel("Horizon area $A$ (Planck units)")
    ax.set_ylabel(r"$|\alpha(A) - 1|$,  $\alpha = \log_2[S(A)/S(A/2)]$")
    h = [Line2D([], [], color=dc_cols[d], lw=1.0, label=r"$\Delta_{\rm cell}$" + f" = {d}") for d in dcs]
    h += [Line2D([], [], color=BLACK, ls="-", marker="o", ms=2.2, lw=0.95, label="species cell"),
          Line2D([], [], color=BLACK, ls="--", marker="s", ms=2.2, mfc="white", lw=0.95,
                 label=f"{ac['monotone_cell']} cell"),
          Line2D([], [], color=VERMIL, ls=":", lw=0.9, label=f"species band {ac['band_max_gap']:g}"),
          Patch(facecolor=LIGHT, edgecolor="none", label="band areas")]
    ax.legend(handles=h, loc="upper right", ncol=3, fontsize=5.7, columnspacing=0.7, handlelength=1.8,
              borderaxespad=0.15, labelspacing=0.25)
    _panel_tag(ax, "c", bold, x=-0.19, y=1.0)

    # (d) dynamical back-reaction IR defect vs area, reducer slopes
    ax = _axes(fig, 4.24, 0.50, 2.86, 2.30)
    m_cols = {"BR_MIN": BLUE, "BR_STRESS": VERMIL, "BR_DRESS": GREY}
    m_mk = {"BR_MIN": "o", "BR_STRESS": "s", "BR_DRESS": "^"}
    lo_w, hi_w = dy["slope_window"]
    sf = [2 ** k for k in dy["slope_fit_areas_log2"]]
    ax.axvspan(min(sf) / 1.2, max(sf) * 1.2, color=LIGHT, lw=0, zorder=0)
    handles = []
    first_model = next(iter(dy["models"]))
    for model in dy["models"]:
        pts = sorted((int(r["area"]), float(r["ir_defect"]), float(r["cocycle_rel_residual"]), int(r["ghosts"]))
                     for r in res3["dynamical"] if r["model"] == model)
        if not pts:
            continue
        if l3 and model in l3["dynamical"] and l3["dynamical"][model]["slope"] is not None:
            slope = l3["dynamical"][model]["slope"]
        else:
            slope = _fit_slope(v, [(a, e) for a, e, _c, _g in pts], min(sf), max(sf))
        cmin = min(p[2] for p in pts)
        gh = sum(p[3] for p in pts)
        stxt = "n/a" if slope is None else f"{slope:.2f}"
        lab = f"{model}: slope {stxt}, min cocycle {_sci(cmin, 2)}, ghosts {gh}"
        ln, = ax.plot([p[0] for p in pts], [p[1] for p in pts], color=m_cols.get(model, BLACK), lw=1.0,
                      marker=m_mk.get(model, "o"), ms=2.2, label=lab)
        handles.append(ln)
    anchor = [r for r in res3["dynamical"] if int(r["area"]) == min(sf) and r["model"] == first_model]
    if anchor:
        a0, e0 = min(sf), float(anchor[0]["ir_defect"])
        xs = np.array([a0, max(sf)])
        for sl in (lo_w, hi_w):
            ax.plot(xs, e0 * (xs / a0) ** sl, color=GREEN, lw=0.9, ls=":")
        handles.insert(0, Line2D([], [], color=GREEN, lw=0.9, ls=":", label=f"pass window: slope {lo_w:g} to {hi_w:g}"))
    handles.insert(0, Patch(facecolor=LIGHT, edgecolor="none", label="slope-fit areas"))
    _log2_axis(ax, [2 ** k for k in dy["areas_log2"]], odd=True)
    _log10_yaxis(ax)
    d_areas = [2 ** k for k in dy["areas_log2"]]
    ax.set_xlim(d_areas[0] / 1.4, d_areas[-1] * 1.4)
    ax.set_xlabel(r"Horizon area $A$ (Planck units); $\lambda = 4\pi/A$")
    ax.set_ylabel("IR commutator defect (spectral norm)")
    ax.legend(handles=handles, loc="lower left", fontsize=5.6, handlelength=1.6, borderaxespad=0.15)
    _panel_tag(ax, "d", bold, x=-0.19, y=1.0)
    return _save(fig)


# ---------------------------------------------------------------------------------------------------------------
# Figure 4: W4 sequestering, traps, k_dS, DESI
# ---------------------------------------------------------------------------------------------------------------
def render_fig4_w4(res4: dict, gate: dict, m4, l4, rc: dict) -> dict:
    """a: sequestered residual vs N_turn; b: matter-trace non-circularity; c: traps and k_dS; d: DESI fits."""
    g4 = gate["w4"]
    bold = rc["_bold_available"]
    rho_l = gate["constants"]["rho_Lambda_obs_GeV4"]
    grid = [float(x) for x in g4["N_turn_grid"]]
    fig = plt.figure(figsize=(FIG_W, 5.55))

    # (a) sequestered residual vs N_turn, direct labels
    ax = _axes(fig, 0.62, 3.20, 2.20, 2.10)
    if m4:
        seq = [m4["seq_log10"][n] for n in grid]
    else:
        sq = res4["sequestering_by_Nturn"]
        seq = [sq[k]["log10_sum_r_over_rhoL"] for k in sorted(sq, key=float)]
    jcols = [BLUE, VERMIL, GREEN, PURPLE, ORANGE, SKY]
    jmk = ["o", "s", "^", "D", "v", "P"]
    ax.plot(grid, seq, color=BLACK, lw=2.4, alpha=0.35, solid_capstyle="round", zorder=2)
    ends = [(seq[-1], "sum (reducer)", BLACK)]
    for j, jump in enumerate(sorted(res4["jumps"], key=lambda q: float(q["T_c_GeV"]))):
        fmap = {float(k): float(x) for k, x in jump["f_by_Nturn"].items()}
        ys = [_lg(abs(float(jump["delta_V_GeV4"])) * fmap[n], rho_l) for n in grid]
        ax.plot(grid, ys, color=jcols[j % 6], marker=jmk[j % 6], ms=2.8, lw=0.8, ls="--", zorder=3)
        ends.append((ys[-1], _nice(jump["name"]), jcols[j % 6]))
    ax.axhline(0.0, color=BLACK, lw=0.8)
    ax.text(grid[0], 1.2, r"sequestered iff the sum is at most $\rho_\Lambda$ (0) at every $N_{\rm turn}$",
            ha="left", va="bottom", fontsize=5.9)
    # place end labels without overlap (minimum spacing in data units)
    ends.sort(key=lambda e: e[0], reverse=True)
    lo_y, hi_y = min(e[0] for e in ends) - 6, 6
    span = hi_y - lo_y
    gap = 0.075 * span
    placed = []
    for y, _t, _c in ends:
        yy = y if not placed or placed[-1] - y >= gap else placed[-1] - gap
        placed.append(yy)
    for (y, txt, col), yy in zip(ends, placed):
        ax.annotate(txt, xy=(grid[-1], y), xytext=(grid[-1] * 1.25, yy), fontsize=5.7, color=col, va="center",
                    ha="left", annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.4, shrinkA=0, shrinkB=2))
    ax.set_xscale("log")
    ax.set_xticks(grid)
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.set_xlim(grid[0] / 1.3, grid[-1] * 1.18)
    ax.set_ylim(lo_y, hi_y)
    ax.set_xlabel(r"Turnaround $N_{\rm turn}$ (e-folds after today)")
    ax.set_ylabel(r"$\log_{10}(r_i/\rho_\Lambda)$,  $r_i = |\Delta V_i|\,f_i$")
    _panel_tag(ax, "a", bold, x=-0.2545, y=1.0)

    # (b) non-circularity: matter-trace Lambda_eff vs N_turn
    ax = _axes(fig, 4.50, 3.20, 2.60, 2.10)
    if m4:
        mt = [m4["matter_trace_log10"][n] for n in grid]
        nfit = m4["n_fitted"]
    else:
        mtr = res4["matter_trace_residual_by_Nturn"]
        mt = [_lg(float(mtr[k]), rho_l) for k in sorted(mtr, key=float)]
        nfit = res4["traps"]["n_fitted_params_for_rho_Lambda"]
    ax.axhspan(-1.0, 1.0, color="#CFE6F3", lw=0, zorder=0)
    ax.axhline(0.0, color=BLACK, lw=0.6)
    ax.plot(grid, mt, color=BLACK, lw=1.0, zorder=2)
    for n, x in zip(grid, mt):
        c = BLUE if abs(x) <= 1.0 else VERMIL
        ax.plot([n], [x], marker="o", ms=3.8, mec=c, mfc=c, zorder=3)
    ax.text(grid[-1], 1.12, r"band $|\log_{10}| \leq 1$ at every $N_{\rm turn}$: 0 fitted parameters", fontsize=5.9,
            va="bottom", ha="right", color=BLUE)
    ax.text(grid[0], min(mt) - 0.2, f"reducer: {nfit} fitted parameter{'s' if nfit != 1 else ''}"
            + (" (trap fires)" if nfit >= 1 else ""), fontsize=6.3, ha="left", va="center")
    ax.set_xscale("log")
    ax.set_xticks(grid)
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax.xaxis.set_minor_locator(mticker.NullLocator())
    ax.set_xlim(grid[0] / 1.3, grid[-1] * 1.3)
    ax.set_ylim(min(mt) - 0.9, 2.4)
    ax.set_xlabel(r"Turnaround $N_{\rm turn}$ (e-folds after today)")
    ax.set_ylabel(r"$\log_{10}(\Lambda_{\rm eff}/\rho_\Lambda)$, $\Lambda_{\rm eff}$ = matter trace / 4")
    _panel_tag(ax, "b", bold, x=-0.20, y=1.0)

    # (c) trap and k_dS statistics vs their thresholds
    ax = _axes(fig, 1.12, 0.50, 2.10, 2.10)
    tr = res4["traps"]
    grav = m4["graviton_loop_log10"] if m4 else _lg(float(tr["graviton_loop_rho_GeV4"]), rho_l)
    pz = m4["log10_P_zeta_max"] if m4 else math.log10(float(tr["eternal_inflation_P_zeta_max"]))
    kd = m4["kds_max_abs_1_plus_w"] if m4 else float(res4["kds"]["max_abs_1_plus_w"])
    lh = m4["lH_min"] if m4 else float(tr["lH_min"])
    kmin = g4["kds"]["observable_min_abs_1_plus_w"]
    rows = [("graviton loop\n" + r"$\rho_{\rm grav}/\rho_\Lambda$", grav, 0.0, "trap", grav > 0.0),
            ("eternal inflation\n" + r"max $P_\zeta$", pz, 0.0, "trap", pz >= 0.0),
            (r"$k_{\rm dS}$ level step" + "\n" + r"max $|1+w|$", _lg(kd), math.log10(kmin), "obs", kd >= kmin)]
    yy = np.arange(len(rows))[::-1] + 1
    for y, (lab, val, thr, kind, flag) in zip(yy, rows):
        col = (VERMIL if flag else BLUE) if kind == "trap" else GREY
        ax.plot([thr, val], [y, y], color=col, lw=1.5, zorder=2)
        ax.plot([val], [y], marker="o", ms=4.2, color=col, zorder=3)
        ax.plot([thr], [y], marker="|", ms=9, mew=1.5, color=BLACK, zorder=3)
        state = ("fired" if flag else "not fired") if kind == "trap" else ("observable" if flag else "not observable")
        ax.text((val + thr) / 2, y + 0.2, f"{val:.1f} ({state})", fontsize=5.9, ha="center", va="bottom", color=col)
    ax.text(0.5, 0.06, f"retrocausal trap: +2σ $\\lambda_{{H,\\min}}$ = {lh:.4f},\n"
            f"{'fired' if lh <= 0 else 'not fired'} (fires if ≤ 0)", transform=ax.transAxes, fontsize=5.9,
            ha="center", va="bottom", color=VERMIL if lh <= 0 else BLUE, linespacing=1.0)
    ax.set_yticks(yy)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.3, linespacing=0.95)
    lo = min(min(r[1] for r in rows), min(r[2] for r in rows))
    hi = max(max(r[1] for r in rows), max(r[2] for r in rows))
    ax.set_xlim(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo))
    ax.set_ylim(0.0, len(rows) + 0.7)
    ax.set_xlabel(r"log$_{10}$ of statistic (bar: threshold)")
    _panel_tag(ax, "c", bold, x=-0.5048, y=1.0)

    # (d) DESI DR2 + Planck delta chi2 of the W4 variants
    ax = _axes(fig, 4.50, 0.50, 2.60, 2.10)
    dmax = gate["desi_planck_likelihood"]["delta_chi2_pass_max"]
    var = res4["desi"]["variants"]
    names = [n for n in g4["desi_variants"] if n in var]
    dv = {n: (m4["desi"][n] if m4 else {"delta_chi2": var[n]["delta_chi2"], "q0": var[n]["q0"]}) for n in names}
    xs = np.arange(len(names))
    for x, n in zip(xs, names):
        d, q = dv[n]["delta_chi2"], dv[n]["q0"]
        ok = d <= dmax and q < 0
        ax.bar(x, d, width=0.5, color=BLUE if ok else VERMIL, zorder=2)
        txt = f"Δχ² = {d:.2f}\n$q_0$ = {q:.3f}"
        turn = var[n].get("turnaround", {})
        if isinstance(turn, dict) and "N_turn_efolds" in turn:
            txt += f"\n$N_{{\\rm turn}}$ = {turn['N_turn_efolds']:.2f}"
        ax.text(x, d / 2, txt, ha="center", va="center", fontsize=6.0, linespacing=1.05, color="white")
    ax.axhline(dmax, color=BLACK, lw=0.8, ls="--")
    ax.text(len(names) - 0.45, dmax * 1.02, f"pass: Δχ² ≤ {dmax:g}, $q_0$ < 0", fontsize=6.0, ha="right",
            va="bottom")
    ax.set_xticks(xs)
    ax.set_xticklabels([_nice(n) for n in names], fontsize=6.5)
    ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_ylim(0, max([dmax] + [dv[n]["delta_chi2"] for n in names]) * 1.25)
    ax.set_ylabel("Δχ² vs CPL (DESI DR2 BAO + Planck)")
    _panel_tag(ax, "d", bold, x=-0.20, y=1.0)
    return _save(fig)


# ---------------------------------------------------------------------------------------------------------------
# Figure 5: reducer criteria matrix
# ---------------------------------------------------------------------------------------------------------------
def _criteria(gate: dict, m: dict, labels: dict) -> dict:
    """(rule tag, criterion, value text, status) rows read from the reducer's metric and label dictionaries."""
    out = {}
    if "w1" in labels:
        g1, l1, m1 = gate["w1"], labels["w1"], m["w1"]
        th, wt, gw = g1["thresholds"], m1["wtdiff"], g1["wtdiff"]
        bt_val = min(max(t["leak_log10"], t["radiative_log10"]) for t in m1["per_T"])
        bt_ok = any(t["leak_log10"] <= th["breakthrough_leak_log10_max"]
                    and t["radiative_log10"] <= th["breakthrough_radiative_log10_max"] for t in m1["per_T"])
        out["w1"] = [
            ("B", r"some $T_{\rm rh}$: leak and 2-loop ≤ $\rho_\Lambda$", f"{bt_val:.1f} dex", "pass" if bt_ok else "fail"),
            ("B", r"trace anomaly today ≤ $4\rho_\Lambda$", f"{l1['anomaly_today_log10']:.1f} dex",
             "pass" if l1["anomaly_today_log10"] <= th["breakthrough_anomaly_today_log10_max"] else "fail"),
            ("P", f"decades decoupled ≥ {th['partial_decades_decoupled_min']:g}", f"{l1['decades_decoupled']:.1f}",
             "pass" if l1["decades_decoupled"] >= th["partial_decades_decoupled_min"] else "fail"),
            ("B, P", "WTDiff vs GR ≤ " + _sci(gw["max_rel_dev_pass"], 1), _sci(wt["max_rel_dev"]),
             "pass" if wt["max_rel_dev"] <= gw["max_rel_dev_pass"] else "fail"),
            ("B, P", "GR control ≤ " + _sci(gw["max_rel_dev_pass"], 1), _sci(wt["gr_control"]),
             "pass" if wt["gr_control"] <= gw["max_rel_dev_pass"] else "fail"),
            ("B, P", "wrong coefficient ≥ " + _sci(gw["wrong_coefficient_min_rel_dev"], 1),
             _sci(wt["wrong_coefficient"]),
             "pass" if wt["wrong_coefficient"] >= gw["wrong_coefficient_min_rel_dev"] else "fail"),
            ("B, P", "W26-1R2 live points admissible", f"{len(m1['live'])} checks",
             "pass" if l1["w26_live_ok"] else "fail"),
            ("B, P", "negative controls as frozen", f"{len(m1['negative_controls'])} controls",
             "pass" if l1["w26_controls_ok"] else "fail"),
        ]
    if "w2" in labels:
        l2 = labels["w2"]
        good = [r for r in m["w2"]["rows"] if r["class"] in ("UNIV", "GRAV") and r["natural"] and r["matched"]]
        rows = [("", "natural ρ-matched UNIV/GRAV rows", f"{len(good)}", "info"),
                ("B, P", "max tests passed (B: 5, P: ≥ 4)", f"{l2['max_pass_natural_matched']} of 5",
                 "pass" if l2["max_pass_natural_matched"] >= 4 else "fail")]
        names = {"T1": "g-2", "T2": "Casimir", "T3": "MICROSCOPE", "T4": "continuation, W43", "T5": "DESI + Planck"}
        for t in ("T1", "T2", "T3", "T4", "T5"):
            k = sum(1 for r in good if r["passes"][t])
            rows.append(("", f"rows passing {t} ({names[t]})", f"{k} of {len(good)}", "info"))
        rows.append(("", "TRACE_NORM max tests (not counted)", f"{l2['trace_norm_control_max_pass']} of 5", "info"))
        out["w2"] = rows
    if "w3" in labels:
        l3, g3 = labels["w3"], gate["w3"]

        def by_d(dct):
            return ", ".join(f"Δ{k} {'Y' if val else 'N'}" for k, val in sorted(dct.items(), key=lambda kv: int(kv[0])))
        dyn = l3["dynamical"]
        slopes = ", ".join(f"{val['slope']:.2f}" for k, val in dyn.items() if k != "BR_DRESS" and val["slope"] is not None)
        lo, hi = g3["dynamical"]["slope_window"]
        exg = g3["exchange"]
        out["w3"] = [
            ("B", "exchange ε < " + _sci(exg["pass_max"], 1) + " at pass areas", by_d(l3["exchange_pass_by_delta"]),
             "pass" if l3["exchange_pass"] else "fail"),
            ("P", f"exchange ≥ {exg['partial_improvement_factor_min']:g}× below hard edge",
             by_d(l3["exchange_partial_by_delta"]), "pass" if l3["exchange_partial"] else "fail"),
            ("B, P", "single-particle IR herm. ≤ " + _sci(g3["single_particle"]["ir_hermiticity_max"], 1),
             _sci(l3["single_max_ir_hermiticity"]), "pass" if l3["single_ok"] else "fail"),
            ("B", r"$\alpha$ band and monotone", ", ".join(f"Δ{k} {'Y' if a['band'] and a['monotone'] else 'N'}"
                                                          for k, a in l3["alpha_by_delta"].items()),
             "pass" if l3["alpha_pass"] else "fail"),
            ("B, P", f"MIN/STRESS slope in [{lo:g}, {hi:g}]", slopes, "pass" if l3["dyn_pass"] else "fail"),
        ]
    if "w4" in labels:
        l4, tf = labels["w4"], labels["w4"]["traps_fired"]
        dmax = gate["desi_planck_likelihood"]["delta_chi2_pass_max"]
        best = l4["best_desi_delta_chi2_accelerating"]
        out["w4"] = [
            ("B, P", r"jumps sequestered (≤ $\rho_\Lambda$)", f"{l4['max_seq_log10']:.1f} dex",
             "pass" if l4["sequestered"] else "fail"),
            ("B", "graviton-loop trap not fired", f"{l4['graviton_loop_log10']:.1f} dex",
             "fail" if tf["graviton_loop"] else "pass"),
            ("B", "eternal-inflation trap not fired", f"{l4['log10_P_zeta_max']:.1f} dex",
             "fail" if tf["eternal_inflation"] else "pass"),
            ("B", "retrocausal trap not fired", r"$\lambda_H$ = " + f"{m['w4']['lH_min']:.4f}",
             "fail" if tf["retrocausal"] else "pass"),
            ("B", "non-circularity trap not fired", f"{m['w4']['n_fitted']} fitted",
             "fail" if tf["non_circularity"] else "pass"),
            ("B", f"DESI Δχ² ≤ {dmax:g} with $q_0$ < 0", "none" if best is None else f"{best:.2f}",
             "pass" if l4["desi_pass"] else "fail"),
            ("", r"$k_{\rm dS}$ step observable (report only)", _sci(l4["kds_max_abs_1_plus_w"]),
             "yes" if l4["kds_observable"] else "no"),
        ]
    return out


def render_fig5_verdict(gate: dict, metrics: dict, labels: dict, errors: dict, rc: dict) -> dict:
    """a-d: one criteria matrix per mechanism with the reducer label."""
    bold = rc["_bold_available"]
    crit = _criteria(gate, metrics, labels)
    heads = {"w1": "W1  unimodular / WTDiff", "w2": "W2  CKN mode-density regulator",
             "w3": "W3  ramped Principal3D, back-reaction", "w4": r"W4  sequestering, $k_{\rm dS}$"}
    fig = plt.figure(figsize=(FIG_W, 4.75))
    nmax = max([len(r) for r in crit.values()] + [8])
    for i, mech in enumerate(("w1", "w2", "w3", "w4")):
        ax = _axes(fig, 0.12 + (i % 2) * 3.60, 0.08 + (1 - i // 2) * 2.35, 3.48, 2.25)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_axis_off()
        label = labels[mech]["label"] if mech in labels else "INVALID"
        ax.text(0.035, 0.975, heads[mech], fontsize=7.4, ha="left", va="top")
        ax.add_patch(Rectangle((0.73, 0.905), 0.26, 0.085, facecolor=LABEL_C.get(label, GREY), edgecolor="none"))
        ax.text(0.86, 0.9475, label, fontsize=6.7, ha="center", va="center",
                color="white" if label in ("OBSTRUCTED", "INVALID", "BREAKTHROUGH") else BLACK)
        _panel_tag(ax, "abcd"[i], bold, x=-0.015, y=0.93)
        ax.text(0.035, 0.865, "rule", fontsize=5.7, color=GREY, ha="left", va="center")
        ax.text(0.125, 0.865, "criterion (frozen reducer)", fontsize=5.7, color=GREY, ha="left", va="center")
        ax.text(0.78, 0.865, "value", fontsize=5.7, color=GREY, ha="right", va="center")
        if mech in errors or mech not in crit:
            ax.text(0.5, 0.5, "reducer fail-closed:\n" + errors.get(mech, "metrics unavailable"), fontsize=6.2,
                    ha="center", va="center", wrap=True)
            continue
        top, bottom = 0.825, 0.075
        dy = (top - bottom) / nmax
        for j, (tag, txt, val, st) in enumerate(crit[mech]):
            y = top - (j + 0.5) * dy
            if j % 2 == 0:
                ax.add_patch(Rectangle((0.03, y - dy / 2), 0.97, dy, facecolor="#F4F4F4", edgecolor="none", zorder=0))
            ax.text(0.035, y, tag, fontsize=5.8, ha="left", va="center", color=GREY)
            ax.text(0.125, y, txt, fontsize=6.2, ha="left", va="center")
            ax.text(0.78, y, val, fontsize=6.0, ha="right", va="center")
            col = {"pass": PASS_C, "fail": FAIL_C}.get(st, INFO_C)
            word = {"pass": "PASS", "fail": "FAIL", "info": "info", "yes": "yes", "no": "no"}[st]
            ax.add_patch(Rectangle((0.80, y - dy * 0.40), 0.19, dy * 0.80, facecolor=col, edgecolor="none", zorder=1))
            ax.text(0.895, y, word, fontsize=6.0, ha="center", va="center", zorder=2)
    fig.text((0.12 + 0.035 * 3.48) / FIG_W, 0.03, "rule column: B = BREAKTHROUGH, P = PARTIAL, blank = diagnostic",
             fontsize=5.4, color=GREY, ha="left", va="bottom")
    return _save(fig)


# ---------------------------------------------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------------------------------------------
def render_all(results_dir) -> dict:
    v, gate, res, metrics, labels, errors = load_inputs(Path(results_dir))
    rc = _configure_arial()
    rc_mpl = {k: val for k, val in rc.items() if not k.startswith("_")}
    out = {}
    with plt.rc_context(rc_mpl):
        figs = (
            ("fig1_w1_unimodular", lambda: render_fig1_w1(res["w1"], gate, metrics.get("w1"), labels.get("w1"), rc)),
            ("fig2_w2_ckn", lambda: render_fig2_w2(res["w2"], gate, v, metrics.get("w2"), labels.get("w2"), rc)),
            ("fig3_w3_ramp", lambda: render_fig3_w3(res["w3"], gate, v, metrics.get("w3"), labels.get("w3"), rc)),
            ("fig4_w4_sequester", lambda: render_fig4_w4(res["w4"], gate, metrics.get("w4"), labels.get("w4"), rc)),
            ("fig5_verdict", lambda: render_fig5_verdict(gate, metrics, labels, errors, rc)),
        )
        for stem, fn in figs:
            data = fn()
            out[f"figures/{stem}.pdf"] = data["pdf"]
            out[f"figures/{stem}.png"] = data["png"]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results-dir", default=str(HERE / "results"))
    ap.add_argument("--out-dir", default=str(HERE))
    args = ap.parse_args(argv)
    out_dir = Path(args.out_dir)
    for rel, data in render_all(Path(args.results_dir)).items():
        path = out_dir / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        print(f"wrote {rel} ({len(data)} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
