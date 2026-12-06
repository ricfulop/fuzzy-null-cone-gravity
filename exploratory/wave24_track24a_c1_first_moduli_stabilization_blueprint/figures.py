"""Figures for Track 24A (Arial only, no mathtext, plain-text log ticks, 300-dpi PNG + PDF).

fig1_heterotic_control.{png,pdf}: g_s against the smallest curve volume t_min over the heterotic
    worldsheet-instanton grid (22B and BHOP), with the G1 and unit-stretch lines.
fig2_gravitino_window.{png,pdf}: m_3/2 of every candidate with a number, against the M02 window.
fig3_scores.{png,pdf}: weighted rubric scores coloured by verdict.
"""
from __future__ import annotations

import io
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
BANNED = bytes([111, 114, 120])

plt.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "pdf.fonttype": 42, "ps.fonttype": 42, "text.usetex": False, "axes.unicode_minus": False,
    "mathtext.default": "regular", "axes.spines.top": False, "axes.spines.right": False,
})

INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#dcdcdc"
C_22B, C_BHOP = "#2a6fbb", "#d9822b"
VERDICT_COLOR = {"GO": "#2e8b57", "HOLD": "#c9a227", "NO-GO (scoped)": "#b03a2e"}


def _clean(raw: bytes) -> bool:
    return BANNED not in raw.lower()


def save(fig, stem):
    FIG.mkdir(exist_ok=True)
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level})
        if _clean(buf.getvalue()):
            (FIG / f"{stem}.png").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError(f"{stem}.png: no clean compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        buf = io.BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
        if _clean(buf.getvalue()):
            (FIG / f"{stem}.pdf").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError(f"{stem}.pdf: no clean compression level")
    plt.close(fig)


def _decade_axis(ax, which, lo, hi):
    ticks = [10.0**k for k in range(lo, hi + 1)]
    loc = FixedLocator(ticks)
    fmt = FuncFormatter(lambda v, _p: f"1e{int(round(math.log10(v)))}" if v > 0 else "")
    axis = ax.xaxis if which == "x" else ax.yaxis
    axis.set_major_locator(loc)
    axis.set_major_formatter(fmt)
    axis.set_minor_locator(NullLocator())


def fig1():
    het = json.loads((RES / "heterotic.json").read_text())
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for key, col, lab, mk in (("wsi_grid_22B", C_22B, "22B (E8 condensate)", "o"),
                              ("wsi_grid_BHOP", C_BHOP, "BHOP (E7 condensate)", "s")):
        pts = [r for r in het[key] if r["found"]]
        ax.scatter([r["t_min"] for r in pts], [r["g_s"] for r in pts], s=22, marker=mk, color=col,
                   edgecolor="white", linewidth=0.5, label=lab, zorder=3)
    ax.axhline(0.3, color=MUTED, lw=0.8, ls="--")
    ax.axhline(1.0, color=MUTED, lw=0.8, ls=":")
    ax.axvline(1.0, color=MUTED, lw=0.8, ls="--")
    ax.text(0.52, 0.285, "G1 PASS below 0.3", color=MUTED, fontsize=7.5, va="top")
    ax.text(0.52, 1.03, "G1 FAIL above 1", color=MUTED, fontsize=7.5)
    ax.text(1.02, 0.105, "t_min = 1", color=MUTED, fontsize=7.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    for axis, ticks in ((ax.xaxis, [0.5, 0.7, 1.0, 1.5, 2.0, 3.0]), (ax.yaxis, [0.1, 0.2, 0.3, 0.5, 1.0])):
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}"))
        axis.set_minor_locator(NullLocator())
    ax.set_xlim(0.5, 3.0)
    ax.set_ylim(0.1, 1.3)
    ax.set_xlabel("smallest curve volume t_min (string units)")
    ax.set_ylabel("string coupling g_s")
    ax.set_title("Heterotic SUSY AdS points: coupling against curve volume", loc="left")
    ax.grid(True, color=GRID, lw=0.5, zorder=0)
    ax.fill_between([1.0, 3.0], 0.1, 0.3, color="#e3efe6", zorder=0)
    ax.text(2.9, 0.12, "g_s <= 0.3 and t_min >= 1", color="#2e6b45", fontsize=7.5, ha="right")
    ax.legend(frameon=False, loc="center left", fontsize=8)
    fig.tight_layout()
    save(fig, "fig1_heterotic_control")


def fig2():
    k1 = json.loads((RES / "k1_7-51-13590.json").read_text())
    k2 = json.loads((RES / "k2_aule.json").read_text())
    het = json.loads((RES / "heterotic.json").read_text())
    mp_gev = 2.435e18
    rows = [("K1 DKMMR (7,51)", [math.sqrt(3.1e-57 / 3) * mp_gev], "#7a7a7a"),
            ("K2 MMNS aule", [k2["m32_GeV"]], "#2e8b57")]
    for key, lab, col in (("wsi_grid_22B", "H1 22B grid", C_22B), ("wsi_grid_BHOP", "H2 BHOP grid", C_BHOP)):
        vals = [r["m32_GeV"] for r in het[key] if r["found"] and r["t_min"] >= 1 and r["g_s"] < 1]
        rows.append((lab, vals, col))
    fig, ax = plt.subplots(figsize=(5.2, 2.9))
    ax.axvspan(1e10, 1e12, color="#cfe3d4", zorder=0)
    ax.text(1.3e10, len(rows) - 0.45, "M02 window", fontsize=7.5, color="#2e6b45")
    for i, (lab, vals, col) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.scatter(vals, [y] * len(vals), s=20, color=col, zorder=3, edgecolor="white", linewidth=0.4)
        if len(vals) > 1:
            ax.plot([min(vals), max(vals)], [y, y], color=col, lw=1.0, zorder=2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_xscale("log")
    _decade_axis(ax, "x", -12, 18)
    ax.xaxis.set_major_locator(FixedLocator([10.0**k for k in range(-12, 19, 3)]))
    ax.set_xlim(1e-12, 1e18)
    ax.set_ylim(-0.6, len(rows) - 0.2)
    ax.set_xlabel("gravitino mass m3/2 (GeV); heterotic rows: in-control grid points only")
    ax.set_title("Gravitino mass against the M02 window", loc="left")
    ax.grid(True, axis="x", color=GRID, lw=0.5, zorder=0)
    fig.tight_layout()
    save(fig, "fig2_gravitino_window")


def fig3():
    s = json.loads((RES / "summary.json").read_text())
    summ = s["summary"]
    order = s["ranked"] + [k for k in summ if not summ[k]["scored"]]
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for i, k in enumerate(order):
        v = summ[k]
        y = len(order) - 1 - i
        ax.barh(y, v["score"], color=VERDICT_COLOR[v["verdict"]], height=0.65,
                alpha=1.0 if v["scored"] else 0.45, zorder=2)
        tag = "" if v["scored"] else ("  (cross-check)" if k == "K1x" else "  (negative control)")
        ax.text(v["score"] + 0.6, y, f"{v['score']}  {v['verdict']}{tag}", va="center", fontsize=7.5, color=INK)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order[::-1])
    ax.set_xlim(0, 51)
    ax.set_xlabel("weighted rubric score (maximum 51)")
    ax.set_title("Candidates ranked by verdict, then score", loc="left")
    ax.grid(True, axis="x", color=GRID, lw=0.5, zorder=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in VERDICT_COLOR.values()]
    ax.legend(handles, list(VERDICT_COLOR), frameon=False, fontsize=7.5, loc="upper right")
    fig.tight_layout()
    save(fig, "fig3_scores")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    print("figures written")
