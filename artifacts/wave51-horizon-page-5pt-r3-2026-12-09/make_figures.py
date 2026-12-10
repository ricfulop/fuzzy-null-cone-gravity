"""Render the measured R3 evidence as 300 dpi PNG and vector PDF figures (Arial only)."""
import io
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, PURPLE, GREEN, GREY = "#136891", "#b4441c", "#6250a0", "#3b7d3a", "#5b6171"
BANNED = (bytes((111, 114, 120)), bytes((119, 50, 54, 45, 49)), bytes((97, 98, 48, 97, 101, 50, 53, 50)))
NAMES = ("h1_convergence", "page_ablation", "klt_residues", "regge_klt", "a13_scales")


def style():
    font_manager.findfont("Arial", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 300,
        "axes.unicode_minus": False, "axes.formatter.use_mathtext": False,
    })


def decades(ax, axis="y"):
    """Plain-text power-of-ten labels on a log axis (no mathtext)."""
    fmt = FuncFormatter(lambda v, _: f"1e{round(math.log10(v))}" if v > 0 else "")
    target = ax.yaxis if axis == "y" else ax.xaxis
    lo, hi = (ax.get_ylim() if axis == "y" else ax.get_xlim())
    exps = range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1)
    step = max(1, len(exps) // 6)
    target.set_major_locator(FixedLocator([10.0 ** e for e in exps if e % step == 0]))
    target.set_major_formatter(fmt)
    target.set_minor_locator(NullLocator())


def annotate(ax, letter):
    ax.text(-.14, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=9)
    ax.grid(alpha=.18, linewidth=.5)
    ax.set_axisbelow(True)


def clean(data):
    low = data.lower()
    return not any(t in low for t in BANNED)


def save(fig, name):
    target = HERE / "figures"
    target.mkdir(exist_ok=True)
    for level in range(10):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", pil_kwargs={"compress_level": 9 - level})
        if clean(buf.getvalue()):
            (target / f"{name}.png").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError(f"no clean PNG encoding for {name}")
    for level in range(10):
        plt.rcParams["pdf.compression"] = 9 - level
        buf = io.BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
        if clean(buf.getvalue()):
            (target / f"{name}.pdf").write_bytes(buf.getvalue())
            break
    else:
        raise RuntimeError(f"no clean PDF encoding for {name}")
    plt.rcParams["pdf.compression"] = 6
    plt.close(fig)


def h1_convergence(h1):
    rows = h1["rotation"]
    x = [math.log2(r["A"]) for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), layout="constrained")
    ax = axes[0]
    series = (("comm_defect", "Commutator, area-scaled k(A)", BLUE, "o", "-"),
              ("adapted_intertwiner_defect", "Adapted intertwiner, area-scaled", PURPLE, "s", "-"),
              ("cg_intertwiner_defect", "R2 Clebsch-Gordan intertwiner", ORANGE, "^", "-"),
              ("k4_comm_defect", "Commutator, fixed k = 4", BLUE, None, "--"),
              ("k4_cg_intertwiner_defect", "Intertwiner, fixed k = 4", ORANGE, None, "--"))
    for key, label, color, mark, ls in series:
        ax.semilogy(x, [r[key] for r in rows], color=color, marker=mark, ms=3, ls=ls, lw=1, label=label)
    ax.set_xlabel("log2 of horizon area A (Planck units)")
    ax.set_ylabel("Defect norm")
    ax.set_ylim(1e-14, 3)
    decades(ax)
    ax.legend(loc="lower left", ncols=1)
    annotate(ax, "a")
    ax = axes[1]
    scaled = (("comm_defect", 2, "Commutator x p^2", BLUE, "o"),
              ("adapted_intertwiner_defect", 2, "Adapted intertwiner x p^2", PURPLE, "s"),
              ("leakage", 1, "Block leakage x p", GREEN, "D"),
              ("cg_intertwiner_defect", 1, "R2 Clebsch-Gordan intertwiner x p", ORANGE, "^"))
    for key, power, label, color, mark in scaled:
        ax.plot(x, [r[key] * r["p"] ** power for r in rows], color=color, marker=mark, ms=3, lw=1, label=label)
    ax.set_xlabel("log2 of horizon area A (Planck units)")
    ax.set_ylabel("Defect times p(A) power")
    ax.set_ylim(0, 5.2)
    ax.legend(loc="center", bbox_to_anchor=(0.5, 0.33))
    annotate(ax, "b")
    save(fig, "h1_convergence")


def marker_style(variant, color, marker="o"):
    """Filled small markers for the area-scaled rows, larger hollow ones for the fixed-level control."""
    if variant == "area_scaled":
        return {"marker": marker, "ms": 2.5, "mfc": color, "mec": color}
    return {"marker": marker, "ms": 4.5, "mfc": "none", "mec": color, "mew": .8}


def page_ablation(h1):
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0), layout="constrained")
    steps = range(9)
    colors = {"area_scaled": BLUE, "fixed_k4": ORANGE}
    labels = {"area_scaled": "Area-scaled level k = p_cell - 2", "fixed_k4": "Fixed level k = 4 (R2 control)"}
    for ax, w, letter in zip(axes[0], (292, 411), "ab"):
        for row in h1["page"]:
            if row["W"] != w:
                continue
            c = colors[row["variant"]]
            ax.plot(steps, row["full"], color=c, lw=1, label=labels[row["variant"]], **marker_style(row["variant"], c),
                    zorder=3 if row["variant"] == "area_scaled" else 2)
            ax.plot(steps, row["control"], color=c, ls="--", lw=1)
        ax.plot([], [], color=GREY, ls="--", lw=1, label="Cell cross terms removed")
        ax.set_title(f"W = {w}, Page trajectory")
        ax.set_xlabel("Emission step")
        ax.set_ylabel("Radiation entropy (nats)")
        ax.set_xticks(list(steps))
        ax.legend(loc="lower center", fontsize=6)
        annotate(ax, letter)
    canon = {(r["W"], r["variant"]): r for r in h1["page_canonical_basis"]}
    for ax, source, title, letter in ((axes[1][0], None, "Ablation signal, LAPACK eigenbasis (gated)", "c"),
                                      (axes[1][1], canon, "Ablation signal, canonical degenerate basis", "d")):
        for row in h1["page"]:
            ref = row if source is None else source[(row["W"], row["variant"])]
            mark = "o" if row["W"] == 292 else "s"
            ls = "-" if row["W"] == 292 else "--"
            c = colors[row["variant"]]
            ax.plot(steps, [a - b for a, b in zip(ref["full"], ref["control"])], color=c, lw=1, ls=ls,
                    **marker_style(row["variant"], c, mark))
        ax.axhline(0, color=GREY, lw=.6)
        ax.set_title(title)
        ax.set_xlabel("Emission step")
        ax.set_ylabel("Full minus ablated entropy (nats)")
        ax.set_xticks(list(steps))
        annotate(ax, letter)
    handles = [plt.Line2D([], [], color=colors[v], lw=1, ls=ls, label=f"W = {w}, {labels[v]}",
                          **marker_style(v, colors[v], m))
               for w, m, ls in ((292, "o", "-"), (411, "s", "--")) for v in ("area_scaled", "fixed_k4")]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, fontsize=6.5)
    save(fig, "page_ablation")


def eig_min(matrix):
    import numpy as np
    m = np.array(matrix, dtype=float)
    size = float(np.abs(m).max())
    return float(np.linalg.eigvalsh(0.5 * (m + m.T))[0]) / size if size > 0 else 0.0


def klt_residues(four):
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), layout="constrained")
    ax = axes[0]
    marks = "osD^v"
    for row, mark in zip(four["fixed"], marks):
        n = row["n"]
        blocks = [b for b in row["blocks"] if b["J"] <= 2 * n + 2]
        ax.plot([b["J"] for b in blocks], [eig_min(b["matrix"]) for b in blocks], marker=mark, ms=3, lw=.8,
                label=f"Level n = {n}")
    legacy = four["legacy"]["minima"]
    ax.plot([1, 2, 3], [min(r) for r in legacy], color=GREY, marker="x", ms=4, ls=":", lw=.8,
            label="Legacy R2 n = 1 to 3 (lowest)")
    ax.axhline(0, color=GREY, lw=.6)
    ax.set_xlabel("Spin J")
    ax.set_ylabel("Lowest eigenvalue / largest entry")
    ax.legend(ncols=1, loc="upper right")
    annotate(ax, "a")
    ax = axes[1]
    pts = [(row["s"], min(eig_min(b["matrix"]) for b in row["blocks"] if b["J"] < 2 * row["levels"][-1] + 2),
            max(abs(eig_min(b["matrix"])) for b in row["blocks"] if b["J"] == 2 * row["levels"][-1] + 2))
           for row in four["smeared"]]
    ax.semilogy([p[0] for p in pts], [p[1] for p in pts], color=PURPLE, marker="o", ms=3, lw=1,
                label="Below the leading spin (all such J)")
    ax.semilogy([p[0] for p in pts], [max(p[2], 1e-19) for p in pts], color=GREY, marker="x", ms=3, lw=.8, ls=":",
                label="Leading spin, rank one (|lowest|, roundoff)")
    ax.set_ylim(1e-19, 1)
    decades(ax)
    ax.set_xlabel("Smeared energy s (closed-string units)")
    ax.set_ylabel("Lowest eigenvalue / largest entry")
    ax.legend(loc="center right")
    annotate(ax, "b")
    save(fig, "klt_residues")


def regge_klt(rg):
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8), layout="constrained")
    ax = axes[0]
    marks = {"hhhhh": ("o", 3.5), "hhh_gg": ("s", 5.5), "hhh_psipsi": ("^", 7.5)}
    colors = {"fixed": BLUE, "smeared": ORANGE}
    for form in ("fixed", "smeared"):
        rows = [r for r in rg["rows"] if r["form"] == form]
        for sector, (mark, size) in marks.items():
            sel = [r for r in rows if r["sector"] == sector]
            ax.loglog([-(r["t"][0] + r["t"][1]) for r in sel], [2 - r["alpha"] for r in sel], ls="none",
                      marker=mark, ms=size, mfc="none", mec=colors[form], mew=.8)
        xs = sorted({-(r["t"][0] + r["t"][1]) for r in rows})
        ax.loglog(xs, [x / rows[0]["T_max"] for x in xs], color=colors[form], lw=.8, ls="--")
    handles = [plt.Line2D([], [], color=BLUE, lw=.8, ls="--",
                          label="2 + t1 + t2: fixed T = 1 trajectory, smeared lower edge"),
               plt.Line2D([], [], color=ORANGE, lw=.8, ls="--", label="Smeared endpoint 2 + (t1 + t2) / 2.5"),
               Patch(facecolor=BLUE, edgecolor="none", label="Fixed tension"),
               Patch(facecolor=ORANGE, edgecolor="none", label="Friedrichs-smeared tension")]
    handles += [plt.Line2D([], [], color=GREY, ls="none", marker=m, ms=s, mfc="none", mew=.8, label=k)
                for k, (m, s) in marks.items()]
    ax.legend(handles=handles, loc="upper left", fontsize=6)
    ax.set_xlabel("-(t1 + t2) (closed-string units)")
    ax.set_ylabel("2 minus final local slope")
    ax.set_title("KLT five-point double-Regge exponent")
    decades(ax, "x")
    decades(ax, "y")
    annotate(ax, "a")
    ax = axes[1]
    checks = rg["diagnostics"]["prescription_checks"]
    for item, color, mark in zip(checks["extended_fixed"], (GREY, BLUE), ("x", "o")):
        grid = item["s_grid"]
        mids = [math.sqrt(a * b) for a, b in zip(grid, grid[1:])]
        ax.semilogx(mids, item["local_slopes"], color=color, marker=mark, ms=3, lw=.8,
                    label=f"Imaginary offset w = {item['width']}")
    t1, t2 = item["t"]
    ax.axhline(2 + t1 + t2, color=ORANGE, lw=.8, ls="--", label=f"Trajectory 2 + t1 + t2 = {2 + t1 + t2:g}")
    ax.set_xlabel("Total energy S (closed-string units)")
    ax.set_ylabel("Local slope d log|M5| / d log S")
    ax.set_title(f"Fixed tension, hhhhh, (t1, t2) = ({t1:g}, {t2:g})")
    decades(ax, "x")
    ax.legend(loc="upper right")
    annotate(ax, "b")
    save(fig, "regge_klt")


def a13_scales(h3):
    a = h3["a13"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), layout="constrained")
    ax = axes[0]
    hz = a["horizons"]
    alphas = [h["alpha"] for h in hz]
    mp = 2.43536e18
    ax.loglog(alphas, [h["energy_over_mp"] for h in hz], color=BLUE, marker="o", ms=3, lw=1,
              label="Ceiling collision energy E / MP")
    ax.loglog(alphas, [h["root_gev"] / mp for h in hz], color=ORANGE, marker="s", ms=3, lw=1, ls="--",
              label="Ceiling root mass M / MP")
    ax.axhline(a["lambda_sp_over_mp"], color=PURPLE, lw=1, label="Species scale (W = 411) / MP")
    ax.set_xlabel("Horizon alpha = s / M^2")
    ax.set_ylabel("Scale / reduced Planck mass")
    ax.set_ylim(1e-3, 2)
    decades(ax, "y")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.legend(loc="lower left")
    annotate(ax, "a")
    ax = axes[1]
    eik = a["eikonal"]
    rows = eik["rows"]
    ax.loglog([r["energy_over_mp"] for r in rows], [r["two_delta"] for r in rows], color=BLUE, marker="o", ms=3,
              lw=1, label="2 max |delta|, J = 2")
    ax.axhline(1.0, color=GREY, lw=.8, ls="--", label="Threshold 2 |delta| = 1")
    ax.axvline(hz[-1]["energy_over_mp"], color=ORANGE, lw=.8, ls=":", label="Ceiling energy, alpha = 1000.5")
    if eik["boundary_energy_over_mp"] is not None:
        ax.axvline(eik["boundary_energy_over_mp"], color=PURPLE, lw=.8, ls="-.", label="Eikonal boundary")
    ax.set_xlabel("Collision energy E / MP")
    ax.set_ylabel("Twice the largest eikonal phase")
    decades(ax, "y")
    lo, hi = ax.get_xlim()
    ax.xaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.5, 1, 2, 5, 10) if lo <= v <= hi]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    annotate(ax, "b")
    save(fig, "a13_scales")


def main(path):
    style()
    data = json.loads(Path(path).read_text())
    h1_convergence(data["h1"])
    page_ablation(data["h1"])
    klt_residues(data["h2"]["four"])
    regge_klt(data["h2"]["regge"])
    a13_scales(data["h3"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE / "results" / "spark_payload.json")
