"""Render deterministic 300-dpi PNG and Arial-embedded vector PDF figures from verified results."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from cinf_kernel import S_uv_inf, W, rho_inf  # noqa: E402
from verdict import MP_GEV  # noqa: E402

OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)
DPI = 300

ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
if ARIAL.is_file():
    font_manager.fontManager.addfont(ARIAL)
font_manager.findfont("Arial", fallback_to_default=False)

plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.cal": "Arial",
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "savefig.dpi": DPI,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

# Colorblind-safe Okabe-Ito palette
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
VERMILION = "#B2182B"
GRAY = "#555555"


def read(name):
    return json.loads((HERE / "results" / f"{name}.json").read_text())


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=DPI)
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def make_e1_figure():
    e1 = read("e1")
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.55), layout="constrained")

    # Panel a: Smooth C^infty S_uv_inf vs W48 hard-edge square-root cusp S_uv across alpha in [0.5, 3.0]
    ax = axes[0]
    al = np.linspace(0.55, 3.0, 400)
    s_cinf = S_uv_inf(al)
    s_w48 = W.S_uv(al, 1.0)
    # Normalize both to S(0) = 1 so shapes & cusp at alpha=1 compare cleanly
    s_cinf_n = s_cinf.real / float(S_uv_inf(np.array([0.0]))[0].real)
    s_w48_n = s_w48.real / float(W.S_uv(np.array([0.0]), 1.0)[0].real)
    ax.plot(al, s_cinf_n, color=BLUE, lw=1.3, label=r"W49 $C^\infty$ $\mathrm{Re}\,S_{\mathrm{UV}}^\infty(\alpha)/S_{\mathrm{UV}}^\infty(0)$")
    ax.plot(al, s_w48_n, color=ORANGE, lw=1.1, ls="--", label=r"W48 hard-edge $\mathrm{Re}\,S_{\mathrm{UV}}(\alpha)/S_{\mathrm{UV}}(0)$")
    ax.axvline(1.0, color=GRAY, lw=0.6, ls=":")
    ax.axvline(2.5, color=GRAY, lw=0.6, ls=":")
    ax.axhline(0.0, color=GRAY, lw=0.5)
    ax.set(xlabel=r"Reduced energy $\alpha = s/M^2$", ylabel="Normalized contact dispersion", ylim=(-5.2, 7.2))
    ax.legend(frameon=False, fontsize=5.6, loc="upper right")

    # Panel b: Dense linear partial-wave J=2 gg_pp absorptive profile across threshold & bump
    ax = axes[1]
    prof = np.array(e1["linear_pw"]["gg_pp_J2_profile"])
    sel = (prof[:, 0] >= 0.85) & (prof[:, 0] <= 2.65)
    p = prof[sel]
    ax.plot(p[:, 0], p[:, 1], color=BLUE, lw=1.25, label=r"$\mathrm{Im}\,A_{J=2}(\gamma\gamma_{++})$")
    ax.fill_between(
        p[:, 0],
        np.maximum(0.0, p[:, 1] - 10.0 * p[:, 2]),
        p[:, 1] + 10.0 * p[:, 2],
        color=SKY,
        alpha=0.35,
        label=r"$\pm 10\times$ quadrature error",
    )
    ax.axhline(0.0, color=GRAY, lw=0.6)
    ax.axvline(1.0, color=GRAY, lw=0.6, ls=":")
    ax.axvline(2.5, color=GRAY, lw=0.6, ls=":")
    ax.set(xlabel=r"Reduced energy $\alpha = s/M^2$", ylabel=r"Linear partial wave $\mathrm{Im}\,A_{J=2}$")
    ax.legend(frameon=False, fontsize=6.0, loc="upper left")

    # Panel c: SM48 all-alpha J=2 species ceiling vs horizon alpha_max
    ax = axes[2]
    hs = sorted((float(k), v) for k, v in e1["species"]["horizons"].items())
    x_h = [k for k, _ in hs]
    y250 = [v["root_gev_250"] / 1e16 for _, v in hs]
    y125 = [v["root_gev_125"] / 1e16 for _, v in hs]
    ax.plot(x_h, y250, color=BLUE, marker="o", ms=3.8, lw=1.2, label="SM48 (250 levels)")
    ax.plot(x_h, y125, color=ORANGE, marker="^", ms=3.5, lw=0.9, ls="--", label="SM48 (125 levels)")
    ax.axhline(0.329, color=GREEN, lw=0.8, ls=":", label=r"$M_{\mathrm{SMG}} = 3.29\times10^{15}\,\mathrm{GeV}$")
    ax.axhline(MP_GEV / 2e16, color=VERMILION, lw=0.8, ls="-.", label=r"AMD-01 wall $M_P/2$")
    ax.set_yscale("log")
    ax.set(xlabel=r"Horizon $\alpha_{\max}$", ylabel=r"SM48 ceiling ($10^{16}$ GeV)", ylim=(0.18, 250))
    ax.legend(frameon=False, fontsize=5.7, loc="lower left", bbox_to_anchor=(0.01, 0.14))

    for lbl, ax_i in zip(("a", "b", "c"), axes):
        ax_i.text(-0.16, 1.03, lbl, fontweight="bold", transform=ax_i.transAxes, ha="right")
    save(fig, "cinf_spectral_e1")


def make_e2_figure():
    e2 = read("e2")
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.65), layout="constrained")

    # Panel a: Unbiased centered-FD minimum time delay across E/M_P for all 5 mass rungs + trans-Planckian sub-ceiling
    ax = axes[0]
    rows = e2["rows"]
    masses = e2["grid"]["mass_rungs_over_mp"]
    labels = [
        r"$M_{\mathrm{SMG}}$ ($1.35\times10^{-3}M_P$)",
        r"$\Lambda_{\mathrm{sp}}$ ($1.94\times10^{-2}M_P$)",
        r"$0.10\,M_P$",
        r"$0.45\,M_P$",
        r"$0.632\,M_P$ (> $M_P/2$)",
    ]
    colors = [BLUE, GREEN, SKY, PURPLE, ORANGE]
    for m_val, lbl, col in zip(masses, labels, colors):
        pts = sorted((r[2], min(r[6])) for r in rows if abs(r[1] - m_val) < 1e-12)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=col, lw=1.05, label=lbl)
    tp_rows = e2["transplanckian_sub_ceiling"]["rows"]
    ax.plot(
        [r["energy"] for r in tp_rows],
        [min(r["min_delay_by_mode"]) for r in tp_rows],
        color=GREEN,
        lw=1.35,
        ls="--",
        label=r"$\Lambda_{\mathrm{sp}}$ Regge ext. ($20\,M_P$)",
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set(xlabel=r"Energy $E/M_P$", ylabel=r"Min delay $\partial_E\,\mathrm{Re}\,\delta$ ($M_P^{-1}$)")
    ax.legend(frameon=False, fontsize=5.3, loc="lower right")

    # Panel b: Boundary C^1 / C^infty slope gaps across alpha = 1, 2.5, 25, 32 vs frozen 1e-4 gate and W48 cusp
    ax = axes[1]
    b_rows = e2["boundary"]
    x_pos = np.arange(len(b_rows))
    g1 = [r["one_sided_slope_gap_1st_fine"] for r in b_rows]
    g2 = [r["one_sided_slope_gap_2nd"] for r in b_rows]
    w = 0.34
    ax.bar(x_pos - w / 2, g1, width=w, color=BLUE, label=r"W49 1st-ord ($h=2.5\times10^{-6}$)")
    ax.bar(x_pos + w / 2, g2, width=w, color=GREEN, label=r"W49 2nd-ord ($h=10^{-4}$)")
    ax.scatter([0], [1.73593], color=VERMILION, marker="x", s=26, zorder=5, label=r"W48 $\alpha=1$ cusp (1.736)")
    ax.axhline(1e-4, color=ORANGE, lw=0.9, ls="--", label=r"Frozen $C^1$ gate ($10^{-4}$)")
    ax.set_yscale("log")
    ax.set_xticks(x_pos, [f"{r['alpha']:g}" for r in b_rows])
    ax.set(xlabel=r"Boundary $\alpha$", ylabel="Scaled one-sided slope gap", ylim=(1e-10, 5.0))
    ax.legend(frameon=False, fontsize=5.4, loc="upper right")

    # Panel c: PM matching & quadrature convergence vs frozen thresholds and W48 failures
    ax = axes[2]
    pm = e2["pm"]
    q_max = max(e2["quadrature_errors"])
    cats = ["1PM\nShapiro", "2PM\ncl.=0", "3PM\nACV", r"$\Theta_{\mathrm{3PM}}$" + "\n4/3", "Quad\nN to 2N"]
    vals_w49 = [pm["scaled_errors"][0], pm["scaled_errors"][1], pm["scaled_errors"][2], pm["theta_3pm_rel_err"], q_max]
    vals_w48 = [2.82e-7, 1.0, 1.0, 1.0, 0.1247]
    xc = np.arange(len(cats))
    ax.bar(xc - 0.17, vals_w49, width=0.32, color=BLUE, label="W49 measured")
    ax.scatter(xc + 0.17, vals_w48, color=VERMILION, marker="x", s=22, zorder=5, label="W48 reference")
    ax.axhline(1e-4, color=ORANGE, lw=0.85, ls="--", label=r"PM gate ($10^{-4}$)")
    ax.axhline(2e-3, color=GRAY, lw=0.75, ls=":", label=r"Quad gate ($2\times10^{-3}$)")
    ax.set_yscale("log")
    ax.set_xticks(xc, cats)
    ax.set(ylabel="Relative / scaled error", ylim=(1e-9, 120.0))
    ax.legend(frameon=False, fontsize=5.3, loc="upper center", ncol=2, columnspacing=0.8, handletextpad=0.4)

    for lbl, ax_i in zip(("a", "b", "c"), axes):
        ax_i.text(-0.16, 1.03, lbl, fontweight="bold", transform=ax_i.transAxes, ha="right")
    save(fig, "eikonal_3pm_e2")


if __name__ == "__main__":
    make_e1_figure()
    make_e2_figure()
    print("Generated figures in", OUT)
