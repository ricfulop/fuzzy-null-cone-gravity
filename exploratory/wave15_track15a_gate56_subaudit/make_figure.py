#!/usr/bin/env python3
"""Figure 1 of the Track 15A Gate 5a/6 sub-audit (PDF + PNG, Arial only, no mathtext).

Panel A: SU(2) <Tr X0^2/N>, real and imaginary deviations of the audited estimators from this audit's exact value.
Panel B: the exact complex value against four estimators that drop the phase (exact quadrature, no noise).
Panel C: thawing and CPL chi2 improvements over LambdaCDM, audited vs re-fitted (and without SDSS f sigma8).
Panel D: GW190519 / GW200208 nominal echo p-values across matched-filter variants vs the audited values.

Reads only this folder's JSON outputs. Usage: python3 make_figure.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False,
                     "font.size": 8, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.labelsize": 8, "text.usetex": False,
                     "mathtext.default": "regular", "svg.fonttype": "none"})

INK, MUTED, ACCENT, ACCENT2, GRID = "#1f2933", "#7b8794", "#c2410c", "#1d4ed8", "#e4e7eb"


def load(name):
    return json.loads((HERE / name).read_text())


def panel_su2(ax):
    """Real and imaginary deviations from this audit's exact complex reference, in each estimator's own SE."""
    p1 = load("p1_ikkt_results.json")["su2"]
    jt = load("p1b_complex_reference.json")["audited_estimators_joint_test"]
    rows = [("Audited tilted spectral, 8 x 2^17", jt["tilted_17_spectral"], ACCENT),
            ("Audited real-contour spectral", jt["real_17_spectral"], MUTED),
            ("Audited HMC, floor 0.30 (block SE)", jt["hmc_su2_floor_0.30_block"], MUTED),
            ("Audited HMC, floor 0.16 (block SE)", jt["hmc_su2_floor_0.16_block"], MUTED)]
    c = p1["comparison"]
    rows.append(("This audit: raw spatial sampling", {"z_re": c["semiraw_mc_minus_exact_in_se"],
                                                      "z_im": c["semiraw_mc_im_minus_exact_in_se"]}, ACCENT2))
    for i, (lab, r, col) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot([r["z_re"]], [y + 0.12], marker="o", ms=4, color=col, lw=0)
        ax.plot([r["z_im"]], [y - 0.12], marker="D", ms=4, mfc="white", mec=col, lw=0)
        ax.text(-5.85, y, lab, va="center", ha="left", fontsize=6.5, color=INK)
    ax.axvspan(-2, 2, color=GRID, lw=0)
    ax.axvline(0, color=INK, lw=0.8, ls="--")
    ax.set_xlim(-6, 4)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_yticks([])
    ax.set_xlabel("Deviation from exact value, in the estimator's SE")
    ax.set_title("A  SU(2) <Tr X0^2 / N>: real and imaginary parts", loc="left")
    h = [plt.Line2D([], [], marker="o", color=MUTED, ms=4, lw=0, label="real part"),
         plt.Line2D([], [], marker="D", mfc="white", mec=MUTED, ms=4, lw=0, label="imaginary part")]
    ax.legend(handles=h, fontsize=6, frameon=False, loc="lower right")


def panel_complex(ax):
    """The exact value against estimators that drop the phase, in the complex plane."""
    b = load("p1b_complex_reference.json")
    ex = b["exact"]
    ax.plot([ex["re"]], [ex["im"]], marker="*", ms=10, color=INK, lw=0)
    ax.annotate("exact value (audited tilted spectral\nrule coincides at this scale)", (ex["re"], ex["im"]),
                xytext=(0.042, -0.085), fontsize=6.5, color=INK, arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.6})
    labels = {"ppq_real_contour": "residual phase dropped, real contour",
              "ppq_tilted_contour": "residual phase dropped, tilted contour",
              "pq_real_contour": "fully phase-quenched, real contour",
              "pq_tilted_contour": "fully phase-quenched, tilted contour"}
    pos = {"ppq_real_contour": (0.0655, -0.031, "left"), "ppq_tilted_contour": (0.1025, -0.051, "right"),
           "pq_real_contour": (0.0875, -0.010, "left"), "pq_tilted_contour": (0.072, -0.168, "left")}
    for k, lab in labels.items():
        r = b["phase_dropping_estimators"][k]
        ax.plot([r["re"]], [r["im"]], marker="o", ms=5, color=ACCENT, lw=0)
        x, y, ha = pos[k]
        ax.text(x, y, lab, fontsize=6, color=INK, ha=ha)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xlim(0.04, 0.12)
    ax.set_ylim(-0.18, 0.01)
    ax.set_xlabel("Real part")
    ax.set_ylabel("Imaginary part")
    ax.set_title("B  Exact value vs phase-dropping estimators", loc="left")
    ax.grid(color=GRID, lw=0.6)


def panel_cosmo(ax):
    p3 = load("p3_cosmology_results.json")
    aud = {}
    mine = {}
    for r in p3["fits"]:
        key = (r["release"], r["sn"])
        aud.setdefault(key, {})[r["model"]] = r["audited_chi2"]
        mine.setdefault(key, {})[r["model"]] = r["my_bestfit"]["chi2"]
    nof = {}
    for r in p3["no_fs8_and_cross_cov"]:
        if r["rho"] is None:
            nof.setdefault((r["release"], r["sn"]), {})[r["model"]] = r["components"]["chi2"]
    combos = [("DR2", "DES-SN5YR"), ("DR1", "DES-SN5YR"), ("DR2", "Pantheon+"), ("DR1", "Pantheon+")]
    labels = ["DR2 + DES-SN5YR", "DR1 + DES-SN5YR", "DR2 + Pantheon+", "DR1 + Pantheon+"]
    for i, k in enumerate(combos):
        for model, color, off in (("thawing", ACCENT, -0.18), ("CPL", ACCENT2, 0.18)):
            a = aud[k][model] - aud[k]["LambdaCDM"]
            m = mine[k][model] - mine[k]["LambdaCDM"]
            ax.plot([i + off], [a], marker="s", ms=6, mfc="none", mec=color, lw=0)
            ax.plot([i + off], [m], marker="o", ms=3, color=color, lw=0)
            if k in nof and model in nof[k]:
                n = nof[k][model] - nof[k]["LambdaCDM"]
                ax.plot([i + off], [n], marker="x", ms=5, color=INK, lw=0)
    ax.axhline(0, color=INK, lw=0.6)
    ax.set_xticks(range(4))
    ax.set_xticklabels(labels, rotation=18, ha="right", fontsize=7)
    ax.set_ylabel("Best-fit chi2 minus LambdaCDM")
    ax.set_title("C  Dark-energy fits, re-optimised", loc="left")
    ax.grid(axis="y", color=GRID, lw=0.6)
    h = [plt.Line2D([], [], marker="s", mfc="none", mec=MUTED, lw=0, label="audited"),
         plt.Line2D([], [], marker="o", color=MUTED, ms=3, lw=0, label="this audit"),
         plt.Line2D([], [], marker="x", color=INK, lw=0, label="this audit, no SDSS f sigma8"),
         plt.Line2D([], [], color=ACCENT, lw=2, label="thawing"), plt.Line2D([], [], color=ACCENT2, lw=2, label="CPL")]
    ax.legend(handles=h, fontsize=6, frameon=False, loc="lower right", ncol=2)


def panel_gw(ax):
    p4 = load("p4_gwosc_results.json")["events"]
    styles = {"GW190519_153544": (ACCENT, 0.1506849315068493), "GW200208_222617": (ACCENT2, 0.9452054794520548)}
    for name, (color, audp) in styles.items():
        grid = [r for r in p4[name]["matched_filter_sensitivity"] if r["tukey_alpha"] == 0.08]
        for gate, ls, mk in ((False, "-", "o"), (True, ":", "^")):
            pts = sorted((r["nperseg_s"], r["p"]) for r in grid if r["merger_gate"] == gate)
            ax.plot([p[0] for p in pts], [p[1] for p in pts], ls=ls, marker=mk, ms=3, color=color, lw=1)
        ax.axhline(audp, color=color, lw=0.8, ls="--")
    ax.axhline(0.05, color=INK, lw=0.6)
    ax.text(0.85, 0.052, "p = 0.05", fontsize=6, color=INK, va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3, 1.0]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_ylim(0.01, 1.1)
    ax.set_xlim(0.8, 11)
    ax.set_xlabel("Welch PSD segment length (s)")
    ax.set_ylabel("Nominal off-source p")
    ax.set_title("D  Echo p-value vs analysis choice", loc="left")
    ax.grid(color=GRID, lw=0.6)
    h = [plt.Line2D([], [], color=ACCENT, lw=1.5, label="GW190519"), plt.Line2D([], [], color=ACCENT2, lw=1.5, label="GW200208"),
         plt.Line2D([], [], color=MUTED, lw=1, ls="-", marker="o", ms=3, label="no gate"),
         plt.Line2D([], [], color=MUTED, lw=1, ls=":", marker="^", ms=3, label="merger gated"),
         plt.Line2D([], [], color=MUTED, lw=0.8, ls="--", label="audited p")]
    ax.legend(handles=h, fontsize=6, frameon=False, loc="lower left")


def main():
    fig, axes = plt.subplots(2, 2, figsize=(10.0, 7.2))
    panel_su2(axes[0, 0]); panel_complex(axes[0, 1]); panel_cosmo(axes[1, 0]); panel_gw(axes[1, 1])
    fig.tight_layout()
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "track15a_gate56_audit.pdf")
    fig.savefig(out / "track15a_gate56_audit.png", dpi=300)
    print("written")


if __name__ == "__main__":
    main()
