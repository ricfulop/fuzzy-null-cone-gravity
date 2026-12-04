"""Figures for Track 17C (Arial only, no mathtext, 300-dpi PNG plus PDF).

fig1_ray_brackets   per-ray endpoints t along 16C's 24 rays: 16C's J <= 600 outside certificates (cutoff
                    artefacts, erratum B17), the new complete-spin outside certificates, the new exact
                    inside witnesses and 16C's screened inside points.
fig2_tail_budget    ray 0: Arb spin-tail bound per mass node; all rays: tail share of the certified support.
fig3_ray0_trend     ray 0: numerical maximal t of the explicit-spin restrictions against the certified
                    complete-spin outside endpoint and the certified inside witness.
fig4_bracket3d      the 14 directions of the 3D set in (g0, g2, g3) at fixed g4: certified outside (all J)
                    and exact inside (J <= 1000) endpoints.
fig5_linkage        Task 3: dispersive Re a_J(s) below the gap for the centre and ray-end witnesses against
                    the necessary bound |Re a_J| <= 1/2.
"""
from __future__ import annotations

import json
from fractions import Fraction as F
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.unicode_minus": False, "text.usetex": False, "svg.fonttype": "none"})
C_OUT, C_16, C_IN, C_SCR = "#1f5fa8", "#9a9a9a", "#2e8b57", "#c0504d"


def plain_log(ax, axis="y", ticks=None):
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    a = ax.yaxis if axis == "y" else ax.xaxis
    if ticks is not None:
        a.set_major_locator(FixedLocator(ticks))
    a.set_major_formatter(fmt)
    a.set_minor_locator(NullLocator())
    a.set_minor_formatter(NullFormatter())


def save(fig, name):
    """PNG at 300 dpi and PDF; the PDF is re-saved at another compression level if a compressed stream
    happens to contain the banned 3-byte token."""
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=300)
    banned = bytes([111, 114, 120])
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        with matplotlib.rc_context({"pdf.compression": level}):
            fig.savefig(FIG / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
        if banned not in (FIG / f"{name}.pdf").read_bytes().lower():
            break
    else:
        raise RuntimeError(f"{name}.pdf contains the banned token at every compression level")
    plt.close(fig)


def load(p):
    return json.loads(Path(p).read_text())


def fig1():
    isl = load(HERE / "island_v2.json")
    old = load(HERE / "vendor16c" / "island_boundary.json")["rays"]
    k = list(range(24))
    out_new = [r["outside_certified_float"] for r in isl["rays"]]
    out_old = [float(F(r["outside"])) for r in old]
    scr_in = [float(F(r["inside"])) for r in old]
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ax.plot(k, out_old, "s", ms=4, mfc="none", color=C_16, label="16C outside, J <= 600 only (cutoff artefact)")
    ax.plot(k, out_new, "o", ms=4, color=C_OUT, label="17C outside, complete spins (exact separator + Arb tail)")
    ins = [(r["ray"], r["inside_certified_float"]) for r in isl["rays"] if r.get("inside_certified_float") is not None]
    if ins:
        ax.plot([a for a, _ in ins], [b for _, b in ins], "^", ms=5, color=C_IN, label="17C inside, exact witness")
    ax.plot(k, scr_in, "v", ms=4, mfc="none", color=C_SCR, label="16C inside (screened set)")
    ax.set_yscale("log")
    plain_log(ax, "y", [1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000])
    ax.set_ylim(1, 400000)
    ax.set_xticks(k)
    ax.set_xticklabels([str(i) for i in k], fontsize=7)
    ax.set_xlabel("16C ray index (direction (0, d2, d3, 0) from the 16C centre)")
    ax.set_ylabel("ray parameter t")
    ax.legend(fontsize=7, loc="upper left", ncol=2, frameon=False)
    ax.grid(alpha=0.25, which="major")
    fig.tight_layout()
    save(fig, "fig1_ray_brackets")


def fig2():
    o = load(HERE / "certs" / "outside_b300_j1000_ray00.json")
    nodes = load(HERE / "results" / "nodes_b300_j1000.json")
    x = [n["x"] for n in nodes]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    a1.plot(x, o["tail_per_node"], ".", ms=4, color=C_OUT)
    a1.set_xscale("log"); a1.set_yscale("log")
    plain_log(a1, "x", [1, 10, 100, 1000, 4000])
    a1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0e}".replace("e-0", "e-").replace("e+0", "e")))
    a1.yaxis.set_minor_formatter(NullFormatter())
    a1.set_xlabel("mass node x = m^2 / M_gap^2")
    a1.set_ylabel("spin-tail upper bound (ray 0)")
    a1.set_title("Arb Parseval tail per node, J > J_A(x)", fontsize=8)
    isl = load(HERE / "island_v2.json")
    shares = []
    for r in isl["rays"]:
        c = load(HERE / r["outside_file"])
        tail, sig = float(F(c["tail_upper"])), float(F(c["sigma_explicit_upper"]))
        shares.append(100 * tail / (tail + sig))
    a2.bar(range(24), shares, color=C_OUT, width=0.7)
    a2.set_xlabel("16C ray index")
    a2.set_ylabel("tail share of certified support (%)")
    a2.set_title("all 24 rays", fontsize=8)
    a2.set_xticks(range(0, 24, 3))
    fig.tight_layout()
    save(fig, "fig2_tail_budget")


def fig3():
    p = HERE / "results" / "ray0_trend.json"
    if not p.exists():
        return
    tr = load(p)
    isl = load(HERE / "island_v2.json")
    r0 = isl["rays"][0]
    num = [e for e in tr["entries"] if "t_max_numerical" in e]
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    ax.plot(range(len(num)), [e["t_max_numerical"] for e in num], "o-", color=C_IN, ms=5,
            label="numerical max t, explicit spins only")
    ins = [(i, e["inside_certified_float"]) for i, e in enumerate(num) if e.get("inside_certified_float") is not None]
    if ins:
        ax.plot([i for i, _ in ins], [v for _, v in ins], "^", ms=7, mfc="none", color=C_IN, label="exact inside witness")
    outs = [r0["outside_certified_float"]] + [e["outside_certified_float"] for e in tr["entries"] if "outside_certified_float" in e]
    ax.axhline(min(outs), color=C_OUT, lw=1.2, label="certified outside, complete spins")
    ax.axhline(float(F(load(HERE / "vendor16c" / "island_boundary.json")["rays"][0]["outside"])), color=C_16, lw=1.0, ls=":",
               label="16C outside, J <= 600 (artefact)")
    ax.set_xticks(range(len(num)))
    ax.set_xticklabels([e["label"].replace("J <= J_A(x), ", "J_A, ") for e in num], fontsize=7)
    ax.set_ylim(250, 520)
    ax.set_xlim(-0.5, len(num) - 0.5)
    ax.set_ylabel("ray 0 parameter t")
    ax.set_xlabel("explicit spin set")
    ax.legend(fontsize=6.5, frameon=True, framealpha=0.9, loc="center left")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    save(fig, "fig3_ray0_trend")


def fig4():
    isl = load(HERE / "island_v2.json")
    dirs = isl["bracket3d"]["directions"]
    if not dirs:
        return
    names = [d["name"].replace("b3d_", "") for d in dirs]
    k = range(len(dirs))
    fig, ax = plt.subplots(figsize=(7.0, 3.2))
    ax.plot(k, [d["outside_certified_float"] for d in dirs], "o", ms=4, color=C_OUT, label="outside, complete spins (exact)")
    ins = [(i, d["inside_certified_float"]) for i, d in enumerate(dirs) if d.get("inside_certified_float") is not None]
    if ins:
        ax.plot([a for a, _ in ins], [b for _, b in ins], "^", ms=5, color=C_IN, label="inside, exact witness (J <= 1000)")
    ax.set_yscale("log")
    plain_log(ax, "y", [100, 300, 1000, 3000, 10000, 30000])
    ax.set_ylim(80, 60000)
    ax.set_xticks(list(k))
    ax.set_xticklabels(names, fontsize=7, rotation=45, ha="right")
    ax.set_xlabel("direction from the 16C centre in (g0, g2, g3), g4 fixed (p = +1, m = -1)")
    ax.set_ylabel("parameter t")
    ax.legend(fontsize=7, frameon=True, framealpha=0.9, loc="upper left")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    save(fig, "fig4_bracket3d")


def fig5():
    p = HERE / "results" / "linkage.json"
    if not p.exists():
        return
    d = load(p)
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.8), sharey=True)
    cols = {"inside_b300_j1000_center.json": (C_OUT, "centre")}
    other = [C_IN, "#7f7f7f", "#b07aa1", "#c0504d"]
    for i, e in enumerate(d["evaluations"]):
        if e["witness"] not in cols:
            cols[e["witness"]] = (other[(i - 1) % len(other)], e["witness"].replace("inside_b300_j1000_", "").replace(".json", ""))
    for ax, J in zip(axes, (0, 2, 4)):
        for e in d["evaluations"]:
            r = [x for x in e["rows"] if x["J"] == J]
            c, lab = cols[e["witness"]]
            ax.plot([x["s"] for x in r], [x["re_dispersive"] for x in r], "o-", ms=3, lw=1, color=c, label=lab)
        ax.axhline(0.5, color="black", lw=0.8, ls="--")
        ax.axhline(-0.5, color="black", lw=0.8, ls="--")
        ax.set_title(f"J = {J}", fontsize=8)
        ax.set_xlabel("s / M_gap^2")
        ax.set_ylim(-0.6, 0.6)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("dispersive Re a_J(s)")
    axes[1].legend(fontsize=6, frameon=False, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.1))
    fig.tight_layout()
    save(fig, "fig5_linkage")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    print("figures written")
