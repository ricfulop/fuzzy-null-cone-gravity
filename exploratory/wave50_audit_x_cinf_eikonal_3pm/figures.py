"""W50-XCINF-EIKONAL figures: Arial-only vector PDFs and 300-dpi PNGs, drawn from committed results only.

Usage: python figures.py           (writes figures/fig*.pdf and figures/fig*.png)
       python figures.py --check   (redraws in memory and byte-compares with the committed files)

Text uses plain Unicode (no mathtext). Each file is re-encoded at another compression level until its bytes
are free of the repository's banned token; the script stops with an error if no level is clean.
"""
import io
import json
import math
from pathlib import Path
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SPARK = RES / "spark"
OUT = HERE / "figures"
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
MERGE = "731667c77a853149b5156509b66de45c74ccb138"
W49_REL = "exploratory/wave49_cinf_eikonal_3pm_bridge"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.5,
    "axes.titlesize": 9,
    "axes.labelsize": 8.5,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.linewidth": 0.7,
    "lines.linewidth": 1.2,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.default": "regular",
    "axes.spines.top": False,
    "axes.spines.right": False,
})
# Okabe-Ito colour-blind-safe palette
C = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "red": "#D55E00", "purple": "#CC79A7",
     "sky": "#56B4E9", "yellow": "#F0E442", "black": "#000000", "grey": "#7F7F7F"}
MASS_COLORS = [C["blue"], C["sky"], C["green"], C["orange"], C["red"]]


def _json(path):
    with open(path) as fh:
        return json.load(fh)


def _rows(kind):
    return _json(SPARK / f"{kind}.json")["rows"]


def _w49(rel):
    return json.loads(subprocess.run(["git", "-C", str(HERE.parents[1]), "show", f"{MERGE}:{W49_REL}/{rel}"],
                                     capture_output=True, check=True).stdout)


def _sci(v, _pos=None):
    """Plain-text tick label: 1e-6 style for small or large magnitudes, plain numbers otherwise."""
    if v == 0:
        return "0"
    a = abs(v)
    if 1e-2 <= a < 1e4:
        s = f"{v:g}"
    else:
        exp = int(math.floor(math.log10(a) + 1e-12))
        mant = v / 10 ** exp
        s = (f"{'-' if v < 0 else ''}1e{exp}" if abs(abs(mant) - 1) < 1e-9 else f"{mant:g}e{exp}")
    return s.replace("-", "−")


def _logx(ax):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.xaxis.set_major_formatter(FuncFormatter(_sci))
    ax.xaxis.set_minor_formatter(NullFormatter())


def _logy(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_major_formatter(FuncFormatter(_sci))
    ax.yaxis.set_minor_formatter(NullFormatter())


def _symlogy(ax, linthresh):
    ax.set_yscale("symlog", linthresh=linthresh)
    ax.yaxis.set_major_formatter(FuncFormatter(_sci))
    ax.yaxis.set_minor_formatter(NullFormatter())


def _clean_bytes(fig, fmt):
    levels = range(9, -1, -1) if fmt == "pdf" else range(9, 0, -1)
    for level in levels:
        buf = io.BytesIO()
        if fmt == "pdf":
            with plt.rc_context({"pdf.compression": level}):
                fig.savefig(buf, format="pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
        else:
            fig.savefig(buf, format="png", dpi=300, metadata={"Software": None}, pil_kwargs={"compress_level": level})
        data = buf.getvalue()
        if TOKEN not in data.lower():
            return data
    raise RuntimeError(f"no compression level gives token-free {fmt} bytes")


CHECK = {"active": False, "mismatches": []}


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    for fmt in ("pdf", "png"):
        data = _clean_bytes(fig, fmt)
        path = OUT / f"{name}.{fmt}"
        if CHECK["active"]:
            if not path.is_file() or path.read_bytes() != data:
                CHECK["mismatches"].append(path.name)
        else:
            path.write_bytes(data)
    plt.close(fig)


def _panel_label(ax, text):
    ax.text(-0.13, 1.04, text, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


# ---------------------------------------------------------------- figure 1: box root cause
def fig_box(details, design):
    w48 = _json(RES / "w48_control.json")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    rules = ["gl128", "gl256", "gl384", "res1", "res2"]
    labels = ["GL 128", "GL 256", "GL 384", "Composite\n1,344 nodes", "Composite\n5,088 nodes"]
    rows = {r["rule"]: r for r in w48["rows"] if r["alpha"] == 1000.0}
    xs = range(len(rules))
    ax.plot(xs, [rows[r]["min_delay_unsubtracted"] for r in rules], "o-", color=C["red"],
            label="W48 model, box unsubtracted")
    ax.plot(xs, [rows[r]["min_delay_iter_sub"] for r in rules], "s--", color=C["blue"],
            label="W48 model, box minus i·δ0²")
    ax.set_xticks(list(xs), labels)
    ax.set_ylabel("Minimum time delay (1/M_P)")
    ax.set_title("W48 model at α = 1000, b = R_s, M = 0.632 M_P")
    ax.legend(frameon=False, loc="lower left")
    _panel_label(ax, "a")

    ax = axes[1]
    anchors = [a for a in details["p2"]["box"]["anchors"] if a["mass"] > 0.6 and a["b_over_rs"] == 1.0]
    anchors.sort(key=lambda a: a["alpha"])
    al = [a["alpha"] for a in anchors]
    tol = design["p2"]["box"]["resolution_rel_tol"]
    for key, mk, ls, col, lab in (("min_delay_w49", "o", "-", C["green"], "W49 phase (box dropped, 2PM + 3PM added)"),
                                  ("min_delay_iter_sub", "s", "--", C["blue"], "Model box minus i·δ0²"),
                                  ("min_delay_unsubtracted", "^", ":", C["red"], "Model box, unsubtracted")):
        ys = [a[key] for a in anchors]
        ax.plot(al, ys, ls, color=col, lw=1.0)
        res = [a["resolution_rel"] <= tol for a in anchors]
        ax.plot([x for x, r in zip(al, res) if r], [y for y, r in zip(ys, res) if r], mk, color=col, ms=4, label=lab)
        ax.plot([x for x, r in zip(al, res) if not r], [y for y, r in zip(ys, res) if not r], mk, mfc="white",
                color=col, ms=4)
    ax.axhline(0.0, color=C["grey"], lw=0.7)
    _logx(ax)
    _symlogy(ax, 1.0)
    ax.set_ylim(-2000.0, 100.0)
    ax.set_xlabel("α = s/M²")
    ax.set_ylabel("Minimum time delay (1/M_P)")
    ax.set_title("C∞ model box at b = R_s, M = 0.632 M_P")
    ax.legend(frameon=False, loc="lower left", fontsize=6.5)
    ax.text(0.03, 0.97, "Open marker: the two quadrature\nresolutions differ by more than 1e−6", transform=ax.transAxes,
            ha="left", va="top", fontsize=6.5, color=C["grey"])
    _panel_label(ax, "b")
    save(fig, "fig1_box_root_cause")


# ---------------------------------------------------------------- figure 2: regulator and IR dependence
VARIANT_LABELS = {
    "no_2pm": "Drop 2PM quantum term δ1", "no_3pm": "Drop 3PM term δ2",
    "tree_only": "Drop 2PM and 3PM terms", "flip_2pm": "Flip sign of 2PM term",
    "ir_mu2_1e-10": "IR μ² = 1e−10 M²", "ir_mu2_1e-8": "IR μ² = 1e−8 M²",
    "ir_mu2_1e-6": "IR μ² = 1e−6 M²", "ir_mu2_1e-4": "IR μ² = 1e−4 M²",
    "nonuniversal": "Remove universal 1PM Shapiro delay",
    "reg2pm_c0p25": "2PM regulator c = 0.25", "reg2pm_c4": "2PM regulator c = 4",
    "reg3pm_M2x": "3PM cut-off M → 2M", "reg3pm_Mhalf": "3PM cut-off M → M/2",
    "reg3pm_mu10": "3PM IR μ → 10μ",
}


def fig_regulator(evidence, design):
    reg = evidence["p2"]["regulator"]
    groups = [("inserted_group", C["orange"], "Inserted terms"), ("ir_group", C["purple"], "IR regulator and 1PM term"),
              ("regulator_group", C["sky"], "UV regulators")]
    names, vals, cols = [], [], []
    for key, col, _ in groups:
        for n in design["p2"]["regulator"][key]:
            names.append(VARIANT_LABELS.get(n, n))
            vals.append(reg["variants"][n]["min_delay_plus_err"])
            cols.append(col)
    fig, ax = plt.subplots(figsize=(7.2, 3.6), constrained_layout=True)
    y = list(range(len(names)))[::-1]
    ax.barh(y, vals, color=cols, height=0.7)
    ax.axvline(0.0, color=C["black"], lw=0.8)
    ax.axvline(reg["v0_min_delay_minus_err"], color=C["green"], lw=1.0, ls="--")
    ax.set_yticks(y, names)
    ax.set_xscale("symlog", linthresh=1e-5)
    ax.set_xlim(-20.0, 1e-2)
    ax.xaxis.set_major_formatter(FuncFormatter(_sci))
    ax.xaxis.set_minor_formatter(NullFormatter())
    for yy, v in zip(y, vals):
        ax.text(v * (1.6 if v > 0 else 1.15), yy, _sci(float(f"{v:.3g}")), va="center", ha="left" if v > 0 else "right",
                fontsize=6.5)
    ax.set_xlabel("Minimum over the grid of (time delay + FD error) (1/M_P)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for _, col, _ in groups]
    handles.append(plt.Line2D([0], [0], color=C["green"], ls="--"))
    ax.legend(handles, [g[2] for g in groups] + ["W49 phase: min(delay − error)"], frameon=False,
              loc="lower left")
    ax.set_title("One analytic term changed at a time on the W49 grid")
    save(fig, "fig2_regulator_dependence")


# ---------------------------------------------------------------- figure 3: boundary step halving
def fig_boundary(details, design):
    recs = details["p2"]["boundary"]
    tol = design["p2"]["boundary"]["slope_gap_tol"]
    diag = _json(RES / "boundary_diag.json")
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), constrained_layout=True)
    for ax, rec, tag in zip(axes.flat, recs, "abcd"):
        lv = rec["levels"]
        hs = [x["h"] for x in lv]
        gap = [max(x["gap"], 1e-300) for x in lv]
        err = [max(x["err"], 1e-300) for x in lv]
        res = [x["resolved"] for x in lv]
        ax.plot(hs, gap, "-", color=C["blue"], lw=0.8)
        ax.plot([h for h, r in zip(hs, res) if r], [g for g, r in zip(gap, res) if r], "o", color=C["blue"],
                ms=4, label="First-order gap, resolved")
        ax.plot([h for h, r in zip(hs, res) if not r], [g for g, r in zip(gap, res) if not r], "o", mfc="white",
                color=C["blue"], ms=4, label="First-order gap, not resolved")
        ax.plot(hs, err, "--", color=C["grey"], lw=0.8, label="Rounding estimate")
        sec = rec["second"]
        ax.plot([s["h"] for s in sec], [max(s["gap"], 1e-300) for s in sec], "s", color=C["orange"], ms=3.5,
                label="Second-order gap (W49 spectral order 16)")
        hi = next(r for r in diag["records"] if r["alpha"] == rec["alpha"] and r["order"] == 128
                  and r["spectral_order"] == 32)
        ax.plot([lv["h"] for lv in hi["levels"]], [lv["gap2"] for lv in hi["levels"]], "^", color=C["purple"], ms=3.5,
                label="Second-order gap, spectral order 32 (follow-up)")
        ax.axhline(tol, color=C["red"], lw=0.7, ls=":", label="Frozen gap tolerance (finest resolved h)")
        _logx(ax)
        _logy(ax)
        ax.set_xlabel("Relative energy step h")
        ax.set_ylabel("Scaled one-sided slope gap")
        ratio = rec["ratio_max_resolved"]
        ax.set_title(f"α = {rec['alpha']:g}: worst resolved halving ratio {ratio:.3f}")
        _panel_label(ax, tag)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=6.5)
    save(fig, "fig3_boundary_step_halving")


# ---------------------------------------------------------------- figure 4: dense grid and trans-Planckian sweep
def fig_dense_tp():
    rows = [row for r in _rows("dense_e2") for row in r["result"]["rows"]]
    masses = sorted({row[1] for row in rows})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    for m, col in zip(masses, MASS_COLORS):
        sel = sorted((row[0], row[7]) for row in rows if row[1] == m)
        ax.plot([s[0] for s in sel], [s[1] for s in sel], "-", color=col, lw=0.9, label=f"M = {m:.4g} M_P")
    _logx(ax)
    if min(row[7] for row in rows) > 0:
        _logy(ax)
    else:
        _symlogy(ax, 1e-6)
        ax.axhline(0.0, color=C["grey"], lw=0.7)
    ax.set_xlabel("α = s/M²")
    ax.set_ylabel("min over b of (delay − FD error) (1/M_P)")
    ax.set_title("Dense grid, W49 definition, b/R_s in [1, 10]")
    ax.legend(frameon=False, loc="lower right", fontsize=6.5)
    _panel_label(ax, "a")

    ax = axes[1]
    tp = sorted((r["result"]["alpha"], r["result"]["min_delay_minus_fd_error"], r["result"]["energy"])
                for r in _rows("tp"))
    ax.plot([t[0] for t in tp], [t[1] for t in tp], "-", color=C["blue"], lw=1.2,
            label=f"Audit sweep ({len(tp)} α values, M = 0.0194 M_P)")
    w49_tp = _w49("results/e2.json")["transplanckian_sub_ceiling"]
    w_rows = w49_tp["rows"]
    if w_rows and isinstance(w_rows[0], dict):
        wa = sorted((r["alpha"], r["min_delay_minus_fd_error"]) for r in w_rows if "min_delay_minus_fd_error" in r)
        if wa:
            ax.plot([w[0] for w in wa], [w[1] for w in wa], "s", color=C["orange"], ms=3, label="W49 rows")
    _logx(ax)
    _logy(ax)
    ax.set_xlabel("α = s/M² (E up to 20 M_P)")
    ax.set_ylabel("min over b of (delay − FD error) (1/M_P)")
    ax.set_title("Trans-Planckian sub-ceiling sweep")
    ax.legend(frameon=False, loc="upper left")
    _panel_label(ax, "b")
    save(fig, "fig4_dense_grid_and_transplanckian")


# ---------------------------------------------------------------- figure 5: P3 saddle and coupled block
def fig_p3(details, design):
    sad = details["p3"]["saddle"]
    cfg = [c for c in sad["configs"] if c["used"]] or sad["configs"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    xs = list(range(1, len(cfg) + 1))
    for key, target, col, mk, lab in (("coeff_bJ", 4.0 / 3.0, C["blue"], "o", "b_J form, target 4/3"),
                                      ("coeff_be", 7.0 / 3.0, C["orange"], "s", "b_e form, target 7/3"),
                                      ("coeff_sin", 2.0, C["green"], "^", "sin form, target 2")):
        ax.plot(xs, [abs(c[key] / target - 1.0) for c in cfg], mk, color=col, ms=4, label=lab)
    ax.axhline(design["p3"]["theta_3pm_tol"], color=C["red"], lw=0.8, ls=":", label="Frozen tolerance (b_J form)")
    _logy(ax)
    ax.set_xticks(xs)
    ax.set_xlabel("Saddle configuration (α, b·M)")
    ax.set_ylabel("|coefficient / target − 1|")
    ax.set_title("3PM deflection / (R_s/b)³ from the W49 phase")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.64), fontsize=6.5)
    _panel_label(ax, "a")

    ax = axes[1]
    ws = sorted((r["result"]["alpha"], min(m["w49_min"] for m in r["result"]["masses"]),
                 min(m["ws_min"] for m in r["result"]["masses"])) for r in _rows("ws"))
    ax.plot([w[0] for w in ws], [w[1] for w in ws], "-", color=C["green"], lw=1.6, label="W49 definition")
    ax.plot([w[0] for w in ws], [w[2] for w in ws], "--", color=C["purple"], lw=1.0, label="Wigner–Smith matrix")
    _logx(ax)
    if min(min(w[1], w[2]) for w in ws) > 0:
        _logy(ax)
    else:
        _symlogy(ax, 1e-6)
        ax.axhline(0.0, color=C["grey"], lw=0.7)
    ax.set_xlabel("α = s/M²")
    ax.set_ylabel("Lowest delay eigenvalue (1/M_P)")
    ax.set_title(f"Coupled 3×3 block, min over 5 masses, {len(ws)} α")
    ax.legend(frameon=False, loc="lower right")
    _panel_label(ax, "b")
    save(fig, "fig5_saddle_and_coupled_block")


# ---------------------------------------------------------------- figure 6: P1 species ceiling and dense partial waves
def fig_p1(details, design):
    mp_gev = 2435360000000000000
    tp_mass = design["p1"]["species_horizon"]["tp_mass_over_mp"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
    ax = axes[0]
    w49 = _w49("results/e1.json")["species"]["horizons"]
    rb = _json(RES / "p1_rebuild.json")["details"]["species"]["horizons"]
    hz = sorted(w49, key=float)
    ax.plot([float(h) for h in hz], [w49[h]["root_over_mp_250"] for h in hz], "o", color=C["orange"], ms=5,
            label="W49 horizons (binding α = horizon)")
    ax.plot([float(h) for h in hz], [rb[h]["root_gev_250"] / mp_gev for h in hz], "x", color=C["blue"], ms=5,
            label="Audit rebuild at the horizons")
    tab = details["p1"]["species_horizon"]["table"]
    pts = [(t["alpha"], t["roots_gev"][-1] / mp_gev) for t in tab if t["roots_gev"] and t["roots_gev"][-1]]
    ax.plot([p[0] for p in pts], [p[1] for p in pts], "s-", color=C["green"], ms=3.5, lw=0.9,
            label="Audit roots above the W49 horizons")
    ax.axhline(tp_mass, color=C["red"], lw=0.8, ls="--", label="W49 trans-Planckian mass 0.01943 M_P")
    _logx(ax)
    _logy(ax)
    ax.set_xlabel("Horizon α")
    ax.set_ylabel("Species root Λ_sp / M_P")
    ax.set_title("Species ceiling versus the α horizon")
    ax.legend(frameon=False, loc="lower left", fontsize=6.5)
    _panel_label(ax, "a")

    ax = axes[1]
    pw = sorted((r["result"]["alpha"], r["result"]["min_lam_plus_10err"]) for r in _rows("dense_pw"))
    ax.plot([p[0] for p in pw], [p[1] for p in pw], ".", color=C["blue"], ms=1.5, label=f"{len(pw):,} α values")
    _logx(ax)
    if min(p[1] for p in pw) > 0:
        _logy(ax)
    else:
        _symlogy(ax, 1e-14)
        ax.axhline(0.0, color=C["grey"], lw=0.7)
    ax.set_xlabel("α = s/M²")
    ax.set_ylabel("min eigenvalue + 10 × error")
    ax.set_title("Dense linear partial waves, J ≤ 60, 2J ≤ 79")
    ax.legend(frameon=False, loc="upper left", markerscale=4)
    _panel_label(ax, "b")
    save(fig, "fig6_species_and_partial_waves")


def main(check=False):
    CHECK["active"] = check
    design = _json(HERE / "design_gate.json")
    evidence = _json(RES / "evidence.json")
    details = _json(RES / "analysis_details.json")
    fig_box(details, design)
    fig_regulator(evidence, design)
    fig_boundary(details, design)
    fig_dense_tp()
    fig_p3(details, design)
    fig_p1(details, design)
    if check:
        print(json.dumps({"figures_reproduce": not CHECK["mismatches"], "mismatches": CHECK["mismatches"]}))
        sys.exit(1 if CHECK["mismatches"] else 0)
    print("figures:", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main(check="--check" in sys.argv[1:])
