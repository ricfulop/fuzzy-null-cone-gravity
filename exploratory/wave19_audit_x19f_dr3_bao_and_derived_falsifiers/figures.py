"""Audit X19F figures (Arial only, 300-dpi PNG plus PDF, no mathtext). Reads the audit JSON outputs."""
import json
import sys
from math import sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402
from scipy.stats import norm  # noqa: E402

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import power as pw  # noqa: E402

FIG = ROOT / "figures"
BANNED = (chr(111) + chr(114) + chr(120)).encode()
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
                     "text.usetex": False, "mathtext.default": "regular", "axes.spines.top": False,
                     "axes.spines.right": False})
INK, MUTED, GRID = "#1f2933", "#7b8794", "#d9dde3"
BLUE, ORANGE, GREEN, RED, PURPLE = "#2f6db5", "#d9822b", "#3f8f5a", "#c23b3b", "#7a5bb5"


def clean(data):
    return BANNED not in data.lower()


def save(fig, stem):
    FIG.mkdir(exist_ok=True)
    png, pdf = FIG / f"{stem}.png", FIG / f"{stem}.pdf"
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(png, dpi=300, pil_kwargs={"compress_level": level}, metadata={"Software": None})
        if clean(png.read_bytes()):
            break
    else:
        raise RuntimeError(f"{png.name}: banned byte sequence at every compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        matplotlib.rcParams["pdf.compression"] = level
        fig.savefig(pdf, metadata={"Creator": None, "Producer": None, "CreationDate": None})
        if clean(pdf.read_bytes()):
            break
    else:
        raise RuntimeError(f"{pdf.name}: banned byte sequence at every compression level")
    matplotlib.rcParams["pdf.compression"] = 6
    plt.close(fig)


def log_ticks(ax, lo_exp, hi_exp):
    ticks = [10.0**k for k in range(lo_exp, hi_exp + 1)]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}" if v >= 1e-3 else f"1e{int(round(np.log10(v)))}"))


def fig_power(pa):
    fr = pa["frozen_rule_own_jacobian"]
    wf = pa["attribution"]["waterfall"]
    ad = pa["addendum"]
    rows = [
        ("19F frozen rule, route B", fr["B"]["power_reject_LCDM_given_Union3"], RED, "frozen"),
        ("19F frozen rule, route A", fr["A"]["power_reject_LCDM_given_Union3"], RED, "frozen"),
        ("A minus DR2 guard (Planck-only null)*", wf[1]["power"], MUTED, "ideal"),
        ("  ... minus 0.02 kernel pad*", wf[2]["power"], MUTED, "ideal"),
        ("  ... 1 slot instead of 8*", wf[3]["power"], MUTED, "ideal"),
        ("  ... one-sided*", wf[4]["power"], MUTED, "ideal"),
        ("Single bin, DR2-conditional, 2 one-sided slots", ad["single_bin_one_sided_2slots_conditional"]["power_mc"], BLUE, "blind"),
        ("Multi-bin, 2-dof (w0, wa) chi-square", ad["two_dof_w0wa_family"]["power"], BLUE, "blind"),
        ("Multi-bin directional, worst-case bias bound", ad["primary_multibin_worst_case_bias_bound"]["power_mc"], BLUE, "blind"),
        ("Multi-bin directional (proposed addendum)", ad["primary_multibin_reject_LCDM"]["power_mc"], GREEN, "blind"),
        ("  same, known rho (no envelope)", ad["primary_multibin_no_envelope"]["power_mc"], BLUE, "blind"),
        ("  same at 2.5 sigma (size 4e-3)", ad["thresholds"]["2.5"]["power_mc"], MUTED, "blind"),
        ("  same at 2.0 sigma (size 2e-2)", ad["thresholds"]["2.0"]["power_mc"], MUTED, "blind"),
    ]
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    y = np.arange(len(rows))[::-1]
    for yy, (lab, p, col, kind) in zip(y, rows):
        ax.barh(yy, p, left=1e-7, height=0.62, color=col, alpha=0.9 if kind != "ideal" else 0.55)
        ax.text(p * 1.25, yy, f"{p:.2g}", va="center", fontsize=8, color=INK,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6})
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xscale("log")
    ax.set_xlim(1e-7, 2.0)
    log_ticks(ax, -7, 0)
    ax.axvline(norm.sf(3.0), color=INK, lw=0.8, ls=":")
    ax.text(norm.sf(3.0) * 1.1, len(rows) - 0.35, "one-sided 3 sigma size", fontsize=7.5, color=INK)
    ax.set_xlabel("Probability of rejecting LCDM when the Union3 C4 CPL point is true")
    ax.set_title("Power of the DR3 BAO test: frozen rule versus blind alternatives", loc="left")
    ax.grid(axis="x", color=GRID, lw=0.6)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(0.01, 0.015, "* Not valid given the observed DR2 vector (conditional size inflated); shown only to attribute "
             "the loss of power.", fontsize=7.5, color=MUTED)
    save(fig, "fig1_power_waterfall")


def fig_volume(pa):
    inp = pw.load_inputs()
    vol = pa["attribution"]["volume_sensitivity_route_A"]
    xs = np.array([float(k) for k in vol])
    frozen = np.array([vol[k]["frozen_rule"] for k in vol])
    ideal = np.array([vol[k]["best_single_bin_planck_null_3sigma"] for k in vol])
    grid = np.geomspace(0.2, 8.0, 40)
    curve = []
    for x in grid:
        r = 1.0 + x
        rho = 1.0 / sqrt(r)
        st = pw.directional(inp, pw.conditional(inp, "LCDM", rho, r), pw.conditional(inp, "Union3", rho, r),
                            rho, r, sys_frac=1e-3)
        curve.append(norm.sf((3.0 - st["D"]) / sqrt(st["v_alt"])))
    band = pa["addendum"]["volume_band"]
    bx = np.array([float(k) - 1.0 for k in band])
    by = np.array([band[k]["power_mc"] for k in band])
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.plot(grid, curve, color=BLUE, lw=1.6, label="Multi-bin directional, known rho (analytic)")
    ax.plot(bx, by, "o", color=GREEN, ms=5, label="Proposed addendum with rho envelope (Monte Carlo)")
    ax.plot(xs, frozen, "s-", color=RED, ms=4, lw=1.2, label="19F frozen rule, route A")
    ax.plot(xs, ideal, "^--", color=MUTED, ms=4, lw=1.0, label="Single bin, Planck-only null, 3 sigma (invalid given DR2)")
    ax.axvline(2.0 / 3.0, color=INK, lw=0.8, ls=":")
    ax.text(0.69, 0.5, "19F central increment (2/3 DR2)", fontsize=7.5, va="center", color=INK)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(FixedLocator([0.2, 0.5, 1, 2, 5]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_major_locator(FixedLocator([1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}" if v >= 1e-3 else f"1e{int(round(np.log10(v)))}"))
    ax.set_ylim(1e-6, 1.0)
    ax.set_xlabel("New BAO volume beyond DR2, in units of the DR2 effective volume")
    ax.set_ylabel("Power: reject LCDM when Union3 C4 is true")
    ax.set_title("Power versus DR3 volume", loc="left")
    ax.grid(color=GRID, lw=0.6)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    fig.tight_layout()
    save(fig, "fig2_power_vs_volume")


def fig_strip(pred, pa):
    inp = pw.load_inputs()
    i = inp["i"]
    lat = inp["refs"]["LCDM"]
    camb = pred["camb_path"]
    ch = pred["chain_path"]
    an = pred["analytic_path"]
    dr2 = pred["dr2"]
    pts = [
        ("Planck LCDM, CAMB 2.0.5 (this audit)", camb["DM_over_rd"], camb["sigma_richardson"], INK),
        ("Planck LCDM, official chain samples", ch["DM_over_rd_mean"], ch["DM_over_rd_sd"], INK),
        ("Planck LCDM, CAMB-free analytic", an["DM_over_rd"], an["target_sigma_full_cov"], INK),
        ("LCDM latent after DR2 update", float(lat["post_mean"][i]), float(sqrt(lat["post_cov"][i, i])), PURPLE),
        ("Union3 C4 CPL point (A_L free)", float(inp["refs"]["Union3"]["mu"][i]), 0.0, ORANGE),
        ("DES-SN5YR C4 CPL point (A_L free)", float(inp["refs"]["DES-SN5YR"]["mu"][i]), 0.0, ORANGE),
        ("Pantheon+ C4 CPL point (A_L free)", float(inp["refs"]["Pantheon+"]["mu"][i]), 0.0, ORANGE),
        ("DESI DR2, likelihood file", dr2["DM_over_rd"], dr2["sigma_likelihood"], GREEN),
        ("DESI DR2, paper Table 4", dr2["DM_over_rd_table4_v3"], dr2["sigma_table4_v3"], GREEN),
    ]
    fr = pa["frozen_rule_own_jacobian"]
    bands = [("19F route A acceptance, LCDM", fr["A"]["acceptance_intervals"]["LCDM"], RED),
             ("19F route B acceptance, LCDM", fr["B"]["acceptance_intervals"]["LCDM"], RED),
             ("19F route A acceptance, Union3", fr["A"]["acceptance_intervals"]["Union3"], BLUE),
             ("19F route B acceptance, Union3", fr["B"]["acceptance_intervals"]["Union3"], BLUE)]
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    n = len(pts) + len(bands)
    y = np.arange(n)[::-1]
    labels = []
    for yy, (lab, m, s, col) in zip(y[: len(pts)], pts):
        if s > 0:
            ax.errorbar(m, yy, xerr=s, fmt="o", color=col, ms=4, capsize=2.5, lw=1.1)
            ax.text(m + s + 0.02, yy, f"{m:.3f} +/- {s:.3f}", va="center", fontsize=7.5, color=INK)
        else:
            ax.plot(m, yy, "D", color=col, ms=4)
            ax.text(m + 0.03, yy, f"{m:.3f}", va="center", fontsize=7.5, color=INK)
        labels.append(lab)
    for yy, (lab, (lo, hi), col) in zip(y[len(pts):], bands):
        ax.plot([lo, hi], [yy, yy], color=col, lw=5, alpha=0.35, solid_capstyle="butt")
        ax.text(hi + 0.02, yy, f"[{lo:.3f}, {hi:.3f}]", va="center", fontsize=7.5, color=INK)
        labels.append(lab)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(20.85, 23.35)
    ax.set_xlabel("D_M / r_d at z_eff = 0.934 (LRG3+ELG1, 0.8 < z < 1.1)")
    ax.set_title("Prediction, references and 19F acceptance intervals in the target bin", loc="left")
    ax.grid(axis="x", color=GRID, lw=0.6)
    fig.tight_layout()
    save(fig, "fig3_dm_rd_strip")


def main():
    pa = json.loads((ROOT / "power_audit.json").read_text())
    pred = json.loads((ROOT / "prediction_independent.json").read_text())
    fig_power(pa)
    fig_volume(pa)
    fig_strip(pred, pa)
    print(sorted(p.name for p in FIG.iterdir()))


if __name__ == "__main__":
    main()
