"""W47-XEIKONAL figures: Arial-only PDF plus 300 dpi PNG for each figure, drawn from results/*.json only.

fig1_ceiling_bridge     Probe 3: species ceilings and the W45 ladder against A_min under F1 and F4
fig2_dense_grid         Probe 2: W46-evaluator CEMZ delay and Im delta minima over the dense grid
fig3_inherited_repairs  Probe 1: channel-phase change under the repaired W45 prefactors (F3)
fig4_report_audit       report audit: deviation over tolerance for every checked report number
fig5_trigger_board      frozen-gate triggers and notes behind the verdict

No mathtext is used (plain-text tick labels on log axes). PDF and PNG metadata are removed so that the bytes are
deterministic; the compression level is cycled until no file holds a banned byte pattern.
"""
from __future__ import annotations

import io
import math
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import ticker  # noqa: E402

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

FIGURES = LANE / "figures"
BANNED = bytes((111, 114, 120))
COMPRESSION_LEVELS = (6, 9, 5, 7, 8, 4, 3, 2, 1)
INK, GRID, MUTED = "#1f1f1f", "#d9d9d9", "#7a7a7a"
BLUE, ORANGE, RED, GREEN = "#2b6cb0", "#dd6b20", "#c53030", "#2f855a"

matplotlib.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.unicode_minus": False,
    "axes.formatter.use_mathtext": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.dpi": 100,
    "savefig.dpi": 300,
})


def res(name: str) -> dict[str, Any]:
    return AC.load_strict_json(AC.RESULTS / f"{name}.json")


def plain_log(v: float, _pos: int | None = None) -> str:
    if v <= 0:
        return ""
    e = math.log10(v)
    if abs(e - round(e)) > 1e-9:
        return ""
    e = int(round(e))
    if e >= 4:
        return f"{int(round(v)):,}"
    if e >= 0:
        return f"{int(round(v))}"
    if e >= -3:
        return f"{v:.{-e}f}"
    return f"1e{e}"


def log_axis(axis: Any) -> None:
    axis.set_major_locator(ticker.LogLocator(base=10.0, numticks=12))
    axis.set_major_formatter(ticker.FuncFormatter(plain_log))
    axis.set_minor_locator(ticker.LogLocator(base=10.0, subs=tuple(range(2, 10)), numticks=12))
    axis.set_minor_formatter(ticker.NullFormatter())


def _render(fig: Any, fmt: str, level: int) -> bytes:
    buf = io.BytesIO()
    if fmt == "pdf":
        with matplotlib.rc_context({"pdf.compression": level}):
            fig.savefig(buf, format="pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
    else:
        fig.savefig(buf, format="png", dpi=300, metadata={"Software": None}, pil_kwargs={"compress_level": level})
    return buf.getvalue()


def save(fig: Any, stem: str, out_dir: Path = FIGURES) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in ("pdf", "png"):
        data = b""
        for level in COMPRESSION_LEVELS:
            data = _render(fig, fmt, level)
            if BANNED not in data.lower():
                break
        else:
            raise RuntimeError(f"{stem}.{fmt}: banned byte pattern at every compression level")
        path = out_dir / f"{stem}.{fmt}"
        path.write_bytes(data)
        paths.append(path)
    plt.close(fig)
    return paths


def style(ax: Any) -> None:
    ax.grid(True, which="major", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


# ------------------------------------------------------------------------------------------------ figure 1
def fig1(out_dir: Path) -> list[Path]:
    p3, e3 = res("p3_ceiling"), res("e3_rebuild")
    f1, f4 = e3["F1"], p3["F4_E3"]
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.0, 1.25]})

    bars = [("SM48, alpha_max 20.5 (W46, F1)", f1["lambda_SM48_over_M_P"], BLUE),
            ("SM48, alpha_max 100.5 (F4)", f4["lambda_SM48_over_M_P"], ORANGE),
            ("N_f = 48, alpha_max 20.5 (W46)", f1["lambda_Nf48_over_M_P"], BLUE),
            ("N_f = 48, alpha_max 100.5 (F4)", f4["lambda_Nf48_over_M_P"], ORANGE)]
    ys = list(range(len(bars)))[::-1]
    for y, (label, val, col) in zip(ys, bars):
        ax_a.barh(y, val - 0.004, color=col, height=0.6, left=0.004)
        ax_a.text(0.0046, y, f"{val:.4g}", va="center", ha="left", fontsize=7.5, color="white")
    m_cell = p3["derived"]["M_cell_max_M_P"]
    ax_a.axvline(m_cell, color=MUTED, linestyle="--", linewidth=1.0)
    ax_a.text(m_cell * 0.93, -0.75, "cell area\n= 200 ln 2", ha="right", va="bottom", fontsize=7, color=MUTED)
    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([b[0] for b in bars], fontsize=7.5)
    ax_a.set_xscale("log")
    ax_a.set_xlim(0.004, 1.5)
    log_axis(ax_a.xaxis)
    ax_a.set_ylim(-0.9, len(bars) - 0.4)
    ax_a.set_xlabel("species ceiling lambda / M_P")
    ax_a.set_title("a  Ceiling input to E2 and E3", loc="left")
    style(ax_a)

    rows = [r["A_Pl"] for r in f1["ladder"]["rows"]]
    sets = [("tightened ceiling (F4)", f4["ladder"], ORANGE, 0.0), ("W46 ceiling (F1)", f1["ladder"], BLUE, 1.0)]
    for label, lad, col, y in sets:
        a_min = lad["A_min_SM48_BH"]
        above = [a for a in rows if a >= a_min]
        below = [a for a in rows if a < a_min]
        ax_b.scatter(below, [y] * len(below), s=26, facecolors="white", edgecolors=col, linewidths=1.2, zorder=3)
        ax_b.scatter(above, [y] * len(above), s=26, color=col, zorder=3)
        ax_b.plot([a_min, a_min], [y - 0.16, y + 0.16], color=col, linewidth=1.6)
        ax_b.text(a_min, y + 0.27, f"A_min = {a_min:,.0f}", fontsize=7.5, color=col, va="center", ha="center")
        n = lad["subdominance_set_size"]
        ax_b.text(rows[0] * 0.92, y - 0.3, f"{n} ladder rows above A_min" + (" (empty set)" if n == 0 else ""),
                  fontsize=7.5, color=INK, va="center")
    ax_b.set_xscale("log")
    ax_b.set_xlim(90, 3.0e6)
    log_axis(ax_b.xaxis)
    ax_b.tick_params(axis="x", labelsize=7.5)
    ax_b.set_yticks([0.0, 1.0])
    ax_b.set_yticklabels(["F4", "F1"])
    ax_b.set_ylim(-0.6, 1.55)
    ax_b.set_xlabel("horizon area A (Planck units)")
    ax_b.text(rows[0] * 0.92, 1.45, "dots: W45 ladder rows, A = 128 to 65,536", fontsize=7.5, color=MUTED, va="center")
    ax_b.set_title("b  E3 subdominance set", loc="left")
    style(ax_b)
    fig.tight_layout()
    return save(fig, "fig1_ceiling_bridge", out_dir)


# ------------------------------------------------------------------------------------------------ figure 2
def fig2(out_dir: Path) -> list[Path]:
    p2 = res("p2_dense")
    recs = [r for r in p2["records"] if r["sweep"] == "dense"]
    rungs = sorted({r["M_UV_GeV"] for r in recs})
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.75))
    cols = [BLUE, ORANGE, GREEN, RED]
    for col, m in zip(cols, rungs):
        sub = [r for r in recs if r["M_UV_GeV"] == m]
        xs = sorted({r["sqrt_s"] for r in sub})
        d_min = [min(r["w46_eval"]["min_delay"] for r in sub if r["sqrt_s"] == x) for x in xs]
        i_min = [min(r["w46_eval"]["min_im"] for r in sub if r["sqrt_s"] == x) for x in xs]
        lab = f"M_UV = {m:.3g} GeV"
        axes[0].plot(xs, d_min, color=col, linewidth=1.0, marker="o", markersize=1.6, label=lab)
        pos = [(x, v) for x, v in zip(xs, i_min) if v > 0]
        axes[1].plot([x for x, _ in pos], [v for _, v in pos], color=col, linewidth=1.0, marker="o", markersize=1.6)
    axes[0].set_title("a  Smallest CEMZ delay", loc="left", fontsize=9)
    axes[0].set_ylabel("min over b in [R_s, 10 R_s]")
    axes[1].set_title("b  Smallest Im delta eigenvalue", loc="left", fontsize=9)
    axes[1].text(0.97, 0.04, "0 below threshold (alpha < 1),\nnot drawn; no value < 0", transform=axes[1].transAxes,
                 ha="right", va="bottom", fontsize=6.5, color=MUTED)
    for ax in axes[:2]:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("sqrt(s) / M_P")
        log_axis(ax.xaxis)
        log_axis(ax.yaxis)
        style(ax)
    axes[0].legend(fontsize=6.2, frameon=False, loc="upper left")

    ax = axes[2]
    pairs = p2["boundaries"]["pairs"]
    for kind, col, lab in (("alpha_1", BLUE, "alpha = 1 boundary"), ("alpha_25", ORANGE, "alpha = 25 boundary")):
        pts = [(j["lower_side"], j["upper_side"]) for pr in pairs if pr["kind"] == kind for j in pr["w46_jumps"]
               if j["quantity"].endswith(".re") or "re_eig" in j["quantity"]]
        ax.scatter([a for a, _ in pts], [b for _, b in pts], s=5, color=col, alpha=0.6, label=f"{lab} ({len(pts)})")
    lim = (1e-4, 1.0)
    ax.plot(lim, lim, color=INK, linewidth=0.8, linestyle="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    log_axis(ax.xaxis)
    log_axis(ax.yaxis)
    ax.set_xlabel("Re delta at sqrt(s)(1 - 1e-9)")
    ax.set_ylabel("Re delta at sqrt(s)(1 + 1e-9)")
    ax.set_title("c  Phase across the splice", loc="left", fontsize=9)
    ax.text(0.97, 0.04, "below the diagonal:\nRe delta drops", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=6.5, color=MUTED)
    ax.legend(fontsize=6.2, frameon=False, loc="upper left")
    style(ax)
    fig.tight_layout(w_pad=0.8)
    return save(fig, "fig2_dense_grid", out_dir)


# ------------------------------------------------------------------------------------------------ figure 3
def fig3(out_dir: Path) -> list[Path]:
    p1 = res("p1_inherited")
    ch = p1["max_channel_rel_change_F1_to_F3"]
    names = sorted(ch, key=lambda k: -ch[k])
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    ys = list(range(len(names)))[::-1]
    for y, n in zip(ys, names):
        ax.barh(y, 100.0 * ch[n], color=BLUE, height=0.6)
        ax.text(100.0 * ch[n] + 0.06, y, f"{100.0 * ch[n]:.2f}%", va="center", fontsize=8, color=INK)
    ax.set_yticks(ys)
    ax.set_yticklabels(names)
    ax.set_xlim(0, 4.6)
    ax.set_xlabel("largest relative change of the channel phase, F1 to F3 (%)")
    ext = p1["headline_extrema_F1_F3_F3a"]
    d = ext["min_dReDelta_dE_ge_Rs"]
    ax.text(4.55, -0.85, f"F3 and F3a: no threshold or resolved violation on the W46 grids\n"
                         f"min CEMZ delay {d['F1']:.5f} (F1), {d['F3']:.5f} (F3), {d['F3a']:.5f} (F3a)",
            ha="right", va="bottom", fontsize=7.2, color=INK)
    ax.set_ylim(-1.0, len(names) - 0.4)
    ax.set_title("Probe 1: W45 prefactors replaced by the repair rule (F3)", loc="left", fontsize=9)
    style(ax)
    fig.tight_layout()
    return save(fig, "fig3_inherited_repairs", out_dir)


# ------------------------------------------------------------------------------------------------ figure 4
def fig4(out_dir: Path) -> list[Path]:
    rr = res("r_report")
    floor = 1e-6
    def excess(printed: float, ref: float, tol: float, kind: str) -> float:
        if tol <= 0:
            return 0.0
        if kind == "le":
            return max(0.0, ref - printed) / tol
        if kind == "ge":
            return max(0.0, printed - ref) / tol
        return abs(printed - ref) / tol

    xs, ys, bad, approx = [], [], [], []
    for c in rr["claims"]:
        ratio = max(excess(c["printed_value"], k["value"], k["tolerance"], c["kind"]) for k in c["checks"])
        if c["approximate"]:
            approx.append((c["line"], max(ratio, floor), c["id"]))
            continue
        xs.append(c["line"])
        ys.append(max(ratio, floor))
        if c["mismatch"]:
            bad.append((c["line"], max(ratio, floor), c["id"]))
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    ax.scatter(xs, ys, s=10, color=BLUE, alpha=0.75, zorder=3, label=f"{len(xs)} numbers stated as exact")
    for x, y, cid in approx:
        ax.scatter([x], [y], s=30, marker="D", facecolors="white", edgecolors=MUTED, linewidths=1.2, zorder=4,
                   label=f"{len(approx)} stated as approximate (note)")
    for x, y, cid in bad:
        ax.scatter([x], [y], s=34, color=RED, zorder=4)
        ax.annotate(f"{cid} (line {x})", (x, y), xytext=(6, 4), textcoords="offset points", fontsize=7.5, color=RED)
    ax.axhline(1.0, color=INK, linestyle="--", linewidth=1.0)
    ax.text(90.0, 1.3, "tolerance", fontsize=7.5, ha="center", va="bottom", color=INK)
    ax.set_yscale("log")
    log_axis(ax.yaxis)
    ax.set_ylim(floor / 3, 3e3)
    ax.set_xlabel("line of the W46 report.md")
    ax.set_ylabel("|printed - reference| / tolerance")
    ax.set_title("Report audit: tolerance max(half a unit of the last digit, 1e-3 relative); "
                 f"floor {floor:g} marks exact agreement", loc="left", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.93))
    style(ax)
    fig.tight_layout()
    return save(fig, "fig4_report_audit", out_dir)


# ------------------------------------------------------------------------------------------------ figure 5
def fig5(out_dir: Path) -> list[Path]:
    v = res("verdict")
    vi = res("verdict_inputs")
    groups = [("refute", vi["refute_triggers"], RED), ("amend", vi["amend_triggers"], ORANGE),
              ("note", vi["notes"], BLUE)]
    labels, colors, fired = [], [], []
    for _g, d, col in groups:
        for k in sorted(d):
            labels.append(k)
            colors.append(col)
            fired.append(bool(d[k]))
    n = len(labels)
    fig, ax = plt.subplots(figsize=(5.6, 0.22 * n + 1.0))
    for i, (lab, col, f) in enumerate(zip(labels, colors, fired)):
        y = n - 1 - i
        if f:
            ax.scatter([0], [y], s=48, color=col, zorder=3)
        else:
            ax.scatter([0], [y], s=48, facecolors="white", edgecolors=MUTED, linewidths=1.0, zorder=3)
        ax.text(0.35, y, lab, va="center", fontsize=7.5, color=INK if f else MUTED)
        word = "raised" if lab.startswith("N.") else "fired"
        ax.text(5.6, y, word if f else f"not {word}", va="center", ha="right", fontsize=7.5,
                color=col if f else MUTED)
    ax.set_xlim(-0.4, 5.7)
    ax.set_ylim(-0.8, n - 0.2)
    ax.axis("off")
    ax.set_title(f"Frozen gate: verdict {v['verdict']} (rule {v['rule_applied']}); red refute, orange amend, "
                 "blue note", loc="left", fontsize=8)
    fig.tight_layout()
    return save(fig, "fig5_trigger_board", out_dir)


BUILDERS = {"fig1_ceiling_bridge": fig1, "fig2_dense_grid": fig2, "fig3_inherited_repairs": fig3,
            "fig4_report_audit": fig4, "fig5_trigger_board": fig5}


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    out_dir = FIGURES
    names = list(BUILDERS)
    if args and args[0] == "--out":
        out_dir = Path(args[1])
        args = args[2:]
    if args:
        names = args
    for name in names:
        for p in BUILDERS[name](out_dir):
            print(p.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
