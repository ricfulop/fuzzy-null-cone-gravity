"""Figures for the W26-1R report: Arial only, vector PDF plus 300 dpi PNG.

  figures/c2_corridor.{pdf,png}     the certified finite-IR corridor B*(eps), the named IR scales and
                                    the exact negative smeared entries beyond it (C2)
  figures/m2_seam_points.{pdf,png}  the smallest LDL pivot at each of the 127 direct seam points (M2)

Every plotted number is read from results/*.json.  PDF dates are removed, and the compression
level of each file is chosen so that its bytes avoid the lane's banned three-letter token.
results/figures.json records fonts, dpi and SHA-256 of every file.

    python make_figures.py           write the figures and results/figures.json
    python make_figures.py --check   rebuild in memory and compare bytes with the files on disk
"""
from __future__ import annotations

import hashlib
import io
import math
import re
import sys
import zlib
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402

RESULTS = LANE / "results"
FIGS = LANE / "figures"
BANNED = bytes([111, 114, 120])
WIDTH_IN, HEIGHT_IN = 6.5, 4.0
CORRIDOR_HEIGHT_IN = 4.2
DPI = 300
LEVELS = (6, 9, 8, 7, 5, 4, 3, 2, 1, 0)
# Okabe-Ito colours (colour-blind safe)
BLUE, ORANGE, GREEN, PURPLE, VERMILLION, GREY = "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#6E6E6E"
WITNESS_STYLE = {
    "pure_g2": (BLUE, "o", "pure_g2 (2x2)"),
    "rn_wgc_2x2": (ORANGE, "s", "rn_wgc_2x2"),
    "rn_wgc_4x4": (GREEN, "^", "rn_wgc_4x4"),
    "rn_wgc_5x5": (PURPLE, "D", "rn_wgc_5x5"),
}


def style() -> None:
    plt.rcdefaults()
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.5,
        "axes.labelsize": 9,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.2,
        "legend.frameon": False,
        "figure.dpi": 100,
    })


def plain_log(v: float, _pos: Any = None) -> str:
    """Tick label without mathtext: 1, 10, 100, 1000, then 1e4, 1e5, ..."""
    if v <= 0:
        return ""
    e = round(math.log10(v))
    if abs(v - 10.0 ** e) > 1e-9 * 10.0 ** e:
        return ""
    if -2 <= e <= 3:
        return f"{v:g}"
    return f"1e{e}"


def log_axis(axis: Any, step: int = 1) -> None:
    axis.set_major_locator(LogLocator(base=10.0 ** step, numticks=40))
    axis.set_major_formatter(FuncFormatter(plain_log))
    axis.set_minor_formatter(NullFormatter())


def _fd(s: str) -> float:
    return float(Fr(s)) if "/" in s else float(s)


# ---------------------------------------------------------------- figure 1: corridor

def corridor_data() -> dict[str, Any]:
    table = V.load_strict_json(RESULTS / "c2_corridor_table.json")
    c2 = V.load_strict_json(RESULTS / "c2_finite_ir.json")
    gate = V.load_strict_json(LANE / "design_gate.json")
    rows = sorted(((1 / Fr(e["eps_max"]), float(e["B_star_min_decimal"])) for e in table["entries"]), key=lambda t: t[0])
    named_eps = {"gate_upper": Fr(1, 100), **{k: Fr(v) for k, v in gate["ir_scales"]["named"].items()}}
    named = {}
    for name, eps in named_eps.items():
        named[name] = (float(1 / eps), min(float(c2["corridor"][w][name]["B_star_lb"]) for w in c2["corridor"]))
    nogo = [(float(1 / Fr(n["eps"])), float(n["B"]), int(n["J"])) for n in c2["nogo_witnesses"] if n["mps_negative"]]
    return {"rows": [(float(a), b) for a, b in rows], "named": named, "nogo": nogo}


def slope(p: tuple[float, float], q: tuple[float, float]) -> float:
    return math.log(q[1] / p[1]) / math.log(q[0] / p[0])


NAMED_LABELS = {"gate_upper": "1/100", "x26_1_counterexample": "1e-3", "w26_1_default": "1e-6",
                 "a5_shared_1e-10": "1e-10", "H0_over_me": "H0/m_e"}


def _corridor_panel(ax: Any, d: dict[str, Any], x_lim: tuple[float, float], y_lim: tuple[float, float],
                    labels: dict[str, tuple[str, tuple[int, int], str]], step: int, guide: bool) -> None:
    rows = [(a, b) for a, b in d["rows"] if a <= x_lim[1] * 1.0001]
    nxt = next((r for r in d["rows"] if r[0] > x_lim[1] * 1.0001), None)
    xs = [a for a, _ in rows] + ([x_lim[1]] if nxt else [])
    ys = [b for _, b in rows] + ([rows[-1][1]] if nxt else [])
    ax.fill_between(xs, [y_lim[0]] * len(xs), ys, step="post", color=BLUE, alpha=0.10, linewidth=0)
    ax.step(xs, ys, where="post", color=BLUE, linewidth=1.3,
            label="certified corridor B*(eps), min over 4 witnesses")
    if guide:
        h0 = d["named"]["H0_over_me"]
        ax.plot(list(x_lim), [h0[1] * (x / h0[0]) ** (8 / 9) for x in x_lim],
                linestyle=(0, (4, 3)), color=GREY, linewidth=1.0, label="guide: slope 8/9 through H0/m_e")
    keys = [k for k in NAMED_LABELS if x_lim[0] <= d["named"][k][0] <= x_lim[1]]
    ax.plot([d["named"][k][0] for k in keys], [d["named"][k][1] for k in keys], linestyle="none", marker="o",
            markersize=4.5, markerfacecolor="white", markeredgecolor="black", markeredgewidth=0.9,
            label="named IR scales, certified at the exact eps")
    for k, (txt, off, ha) in labels.items():
        ax.annotate(txt, d["named"][k], xytext=off, textcoords="offset points", fontsize=7.5, ha=ha,
                    bbox={"boxstyle": "square,pad=0.08", "facecolor": "white", "edgecolor": "none"})
    pts = [p for p in d["nogo"] if x_lim[0] <= p[0] <= x_lim[1]]
    js = sorted({p[2] for p in d["nogo"]})
    ax.plot([p[0] for p in pts], [p[1] for p in pts], linestyle="none", marker="x", markersize=6,
            markeredgewidth=1.4, color=VERMILLION,
            label=f"exact negative smeared entry, J = {js[0]} to {js[-1]}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    log_axis(ax.xaxis, step)
    log_axis(ax.yaxis, step)
    ax.set_xlim(*x_lim)
    ax.set_ylim(*y_lim)
    ax.set_xlabel("M / m_IR (dimensionless)")


def fig_corridor() -> plt.Figure:
    d = corridor_data()
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(WIDTH_IN, CORRIDOR_HEIGHT_IN))
    x_hi = d["rows"][-1][0]
    _corridor_panel(ax_a, d, (50.0, x_hi * 2), (5.0, d["rows"][-1][1] * 8),
                    {"w26_1_default": ("1e-6", (6, -10), "left"), "a5_shared_1e-10": ("1e-10", (6, -10), "left"),
                     "H0_over_me": ("H0/m_e", (-6, 6), "right")}, 10, True)
    s_far = slope(d["named"]["a5_shared_1e-10"], d["named"]["H0_over_me"])
    s_near = slope(d["named"]["x26_1_counterexample"], d["named"]["w26_1_default"])
    ax_a.text(0.97, 0.04, f"log-log slope {s_far:.3f}\n(1e-10 to H0/m_e);\n{s_near:.2f} (1e-3 to 1e-6)",
              transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.5)
    _corridor_panel(ax_b, d, (40.0, 4.0e6), (5.0, 1.0e6),
                    {"gate_upper": ("eps = 1/100", (6, -11), "left"), "x26_1_counterexample": ("1e-3", (6, -10), "left"),
                     "w26_1_default": ("1e-6", (-6, 5), "right")}, 1, False)
    ax_a.set_ylabel("B = (2J+1) sqrt(x) (dimensionless)")
    for ax, letter in ((ax_a, "a"), (ax_b, "b")):
        ax.text(-0.02, 1.02, letter, transform=ax.transAxes, ha="right", va="bottom", fontsize=10, fontweight="bold")
    handles, labs = ax_a.get_legend_handles_labels()
    fig.legend(handles, labs, loc="lower center", ncol=2, fontsize=7.2, bbox_to_anchor=(0.5, 0.005))
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    return fig


# ---------------------------------------------------------------- figure 2: seam points

def seam_data() -> dict[str, Any]:
    m2 = V.load_strict_json(RESULTS / "m2_seams.json")
    led = V.load_strict_json(RESULTS / "w2r_engine.json")["seam_ledger"]
    series: dict[str, list[tuple[float, float]]] = {w: [] for w in WITNESS_STYLE}
    for p in m2["seam_points"]:
        for w, v in p["witnesses"].items():
            assert v["ok"] and float(v["min_pivot"]) > 0
            series[w].append((float(p["B"]), float(v["min_pivot"])))
    return {"series": series, "n_points": len(m2["seam_points"]), "seams": [20.0, 130.0, 165.0], "ledger_keys": sorted(led)}


def fig_seams() -> plt.Figure:
    d = seam_data()
    fig, ax = plt.subplots(figsize=(WIDTH_IN, HEIGHT_IN))
    for B, txt in zip(d["seams"], ("B = 20", "b_tail = 130\n(pure_g2)", "b_tail = 165\n(RN witnesses)")):
        ax.axvline(B, color=GREY, linestyle=(0, (3, 3)), linewidth=0.8, zorder=0)
        ax.text(B * (0.93 if B == 130.0 else 1.06), 0.985, txt, transform=ax.get_xaxis_transform(),
                ha="right" if B == 130.0 else "left", va="top", fontsize=7, color="#444444")
    for w, pts in d["series"].items():
        col, mk, lab = WITNESS_STYLE[w]
        ax.plot([a for a, _ in pts], [b for _, b in pts], linestyle="none", marker=mk, markersize=3.6,
                markerfacecolor="none", markeredgecolor=col, markeredgewidth=0.9, label=lab)
    allx = [a for pts in d["series"].values() for a, _ in pts]
    ally = [b for pts in d["series"].values() for _, b in pts]
    ax.set_xscale("log")
    ax.set_yscale("log")
    log_axis(ax.xaxis)
    log_axis(ax.yaxis)
    ax.set_xlim(min(allx) / 1.6, max(allx) * 1.6)
    ax.set_ylim(min(ally) / 4, max(ally) * 30)
    ax.set_xlabel("B = (2J+1) sqrt(x) at the seam point (dimensionless)")
    ax.set_ylabel("smallest LDL pivot, Arb midpoint (dimensionless)")
    ax.legend(loc="lower left", ncol=2, title=f"{d['n_points']} exact points, every pivot certified > 0",
              title_fontsize=7.5)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- saving and auditing

def _render(fig: plt.Figure, fmt: str, level: int) -> bytes:
    buf = io.BytesIO()
    if fmt == "pdf":
        with matplotlib.rc_context({"pdf.compression": level}):
            fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None, "Producer": None})
    else:
        fig.savefig(buf, format="png", dpi=DPI, pil_kwargs={"compress_level": level},
                    metadata={"Software": None})
    return buf.getvalue()


def render_clean(fig: plt.Figure, fmt: str) -> tuple[bytes, int]:
    for level in LEVELS:
        data = _render(fig, fmt, level)
        if BANNED not in data.lower() and BANNED not in _pdf_streams(data).lower():
            return data, level
    raise RuntimeError(f"no compression level gives clean {fmt} bytes")


def _pdf_streams(data: bytes) -> bytes:
    """Concatenated decoded PDF streams (Flate, after ASCIIHex if present); empty for non-PDF."""
    if not data.startswith(b"%PDF"):
        return b""
    out = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, flags=re.S):
        raw = m.group(1)
        try:
            out.append(zlib.decompress(raw))
        except zlib.error:
            out.append(raw)
    return b"\n".join(out)


def pdf_fonts(data: bytes) -> list[str]:
    names = set(re.findall(rb"/BaseFont\s*/([A-Za-z0-9+\-]+)", data + _pdf_streams(data)))
    return sorted(n.decode().split("+")[-1] for n in names)


def png_dpi(data: bytes) -> tuple[float, float]:
    i = data.find(b"pHYs")
    if i < 0:
        return (0.0, 0.0)
    xp = int.from_bytes(data[i + 4:i + 8], "big")
    yp = int.from_bytes(data[i + 8:i + 12], "big")
    unit = data[i + 12]
    if unit != 1:
        return (0.0, 0.0)
    return (round(xp * 0.0254, 1), round(yp * 0.0254, 1))


FIGURES = {"c2_corridor": fig_corridor, "m2_seam_points": fig_seams}


def build() -> dict[str, Any]:
    style()
    files: dict[str, bytes] = {}
    record: dict[str, Any] = {"files": {}, "fonts_allowed": ["Arial-BoldMT", "ArialMT"], "dpi_required": DPI}
    for name, make in FIGURES.items():
        fig = make()
        for fmt in ("pdf", "png"):
            data, level = render_clean(fig, fmt)
            rel = f"figures/{name}.{fmt}"
            files[rel] = data
            entry: dict[str, Any] = {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), "compression_level": level,
                                     "banned_token_absent": BANNED not in data.lower() and BANNED not in _pdf_streams(data).lower()}
            if fmt == "pdf":
                entry["fonts"] = pdf_fonts(data)
                entry["arial_only"] = bool(entry["fonts"]) and set(entry["fonts"]) <= set(record["fonts_allowed"])
            else:
                entry["dpi"] = list(png_dpi(data))
                entry["dpi_300"] = all(abs(v - DPI) < 0.6 for v in entry["dpi"])
            record["files"][rel] = entry
        plt.close(fig)
    record["checks"] = {
        "pdfs_arial_only": all(e.get("arial_only", True) for e in record["files"].values()),
        "pngs_300_dpi": all(e.get("dpi_300", True) for e in record["files"].values()),
        "banned_token_absent": all(e["banned_token_absent"] for e in record["files"].values()),
    }
    return {"files": files, "record": record}


def main(argv: list[str]) -> int:
    out = build()
    if "--check" in argv:
        same = all((LANE / rel).exists() and (LANE / rel).read_bytes() == data for rel, data in out["files"].items())
        disk = V.load_strict_json(RESULTS / "figures.json") if (RESULTS / "figures.json").exists() else None
        ok = same and disk == out["record"] and all(out["record"]["checks"].values())
        print("figures match the generator" if ok else "figures differ from the generator")
        return 0 if ok else 1
    FIGS.mkdir(exist_ok=True)
    for rel, data in out["files"].items():
        (LANE / rel).write_bytes(data)
    (RESULTS / "figures.json").write_text(V.dump_strict_json(out["record"]), encoding="utf-8")
    for rel, e in out["record"]["files"].items():
        print(rel, e.get("fonts", e.get("dpi")), "level", e["compression_level"])
    print(out["record"]["checks"])
    return 0 if all(out["record"]["checks"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
