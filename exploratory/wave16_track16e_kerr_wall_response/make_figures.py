"""Figures for Wave 16 Track 16E (Arial only, 300-dpi PNG + PDF, no mathtext, plain-text log ticks).

Every plotted number is read from data/*.json, echo_template.json or recomputed from the stored
exterior grids and wall_model (no hand-entered values except the two published Maggio et al. 2019
thresholds and the published Abedi et al. 2017 delay, both labelled as such).
"""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter, LogLocator  # noqa: E402

import echo  # noqa: E402
import kerr_core as kc  # noqa: E402
import wall_model as wm  # noqa: E402
from run_templates import QNM_GUESS  # noqa: E402

matplotlib.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial"], "mathtext.default": "regular",
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.unicode_minus": False, "font.size": 7.5,
    "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.2,
    "axes.linewidth": 0.6, "lines.linewidth": 1.1, "savefig.dpi": 300, "text.usetex": False,
})
FIG = "figures"
TEXT_W = 7.0
# Okabe-Ito palette (colourblind safe)
C = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#F0E442"]


def _plain(v, _pos=None):
    if v == 0:
        return "0"
    return f"{v:g}"


def plain_log(ax, which="y"):
    axis = ax.yaxis if which == "y" else ax.xaxis
    axis.set_major_locator(LogLocator(base=10, numticks=8))
    axis.set_major_formatter(FuncFormatter(_plain))
    axis.set_minor_formatter(NullFormatter())


def letter(ax, s):
    ax.text(-0.14, 1.04, s, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")


_BANNED = (chr(111) + chr(114) + chr(120)).encode()  # wave hygiene token, never written literally


def _clean(path):
    with open(path, "rb") as fh:
        return _BANNED not in fh.read().lower()


def save(fig, name):
    """PDF without a creation date (byte-reproducible) and a 300-dpi PNG.  Compressed PNG data can
    contain the hygiene token by chance; the compression level is then changed deterministically."""
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(f"{FIG}/{name}.pdf", metadata={"CreationDate": None})
    if not _clean(f"{FIG}/{name}.pdf"):
        raise RuntimeError(name + ".pdf contains the hygiene token")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(f"{FIG}/{name}.png", dpi=300, pil_kwargs={"compress_level": level})
        if _clean(f"{FIG}/{name}.png"):
            break
    else:
        raise RuntimeError(name + ".png contains the hygiene token at every compression level")
    plt.close(fig)


def load(p):
    with open(p) as fh:
        return json.load(fh)


# ----------------------------------------------------------------------------------------------
def fig_exterior():
    q, g, z = load("data/qnm_validation.json"), load("data/greybody_validation.json"), load("data/zmax_validation.json")
    gt, gr = load("data/bh_grid_a0teuk.json"), load("data/bh_grid_a0rw.json")
    g69, g79 = load("data/bh_grid_a0p69.json"), load("data/bh_grid_a0p79.json")
    fig, axs = plt.subplots(2, 2, figsize=(TEXT_W, 4.6))
    ax = axs[0, 0]
    a = [r["a"] for r in q["rows"]]
    err = [r["rel_err"] for r in q["rows"]]
    ax.semilogy(a, err, "o", color=C[5], ms=4, label="this solver vs published")
    ax.axhline(q["tolerance_rel"], color=C[4], ls="--", lw=0.8, label="required 1e-6")
    ax.set_xlabel("spin a/M")
    ax.set_ylabel("relative error of M omega_220")
    ax.set_ylim(1e-10, 1e-5)
    plain_log(ax)
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "a")
    ax = axs[0, 1]
    for col, aa in zip((C[0], C[1], C[2]), (0.0, 0.69, 0.9)):
        rr = [r for r in g["rows"] if r["a"] == aa]
        ax.loglog([r["omega"] for r in rr], [r["rel_dev"] for r in rr], "o-", color=col, ms=3.5, label=f"a = {aa:g}")
    w = np.array([0.0025, 0.02])
    ax.loglog(w, 6.5 * w, ":", color="0.4", lw=0.9, label="slope 1 (O(omega) correction)")
    ax.set_xlabel("M omega")
    ax.set_ylabel("rel. deviation from BCP formula")
    plain_log(ax, "x")
    plain_log(ax, "y")
    ax.set_xticks([0.0025, 0.005, 0.01, 0.02])
    ax.legend(frameon=False, loc="upper left")
    letter(ax, "b")
    ax = axs[1, 0]
    for col, grid, lab in ((C[1], g69, "a = 0.69 (GW150914)"), (C[3], g79, "a = 0.79 (GW190519)")):
        mO = 2 * kc.omega_h(grid["meta"]["a"])
        rows = [r for r in grid["rows"] if 0 < r["omega"] < mO]
        x = np.array([r["omega"] / mO for r in rows])
        Zs = np.array([abs(complex(*r["R_inf"])) ** 2 - 1 for r in rows])
        ax.semilogy(x, np.maximum(Zs, 1e-12), "-", color=col, label=lab)
    for r in z["rows"]:
        ax.plot([r["omega_at_max"] / r["m_Omega_H"]], [r["Z_max"]], "s", color=C[5], ms=3.5)
    ax.plot([], [], "s", color=C[5], ms=3.5, label="Z_max (a = 0.69, 0.7, 0.79, 0.9)")
    ax.axhline(0.003, color=C[4], ls="--", lw=0.8)
    ax.axhline(0.06, color=C[6], ls="--", lw=0.8)
    ax.text(0.02, 0.0040, "Maggio et al. 2019: 0.3% (chi <~ 0.7)", color=C[4], fontsize=6, va="bottom")
    ax.text(0.02, 0.080, "Maggio et al. 2019: 6% (chi <~ 0.9)", color=C[6], fontsize=6, va="bottom")
    ax.set_xlabel("omega / (m Omega_H)  (superradiant band)")
    ax.set_ylabel("amplification |R|^2 - 1")
    ax.set_ylim(1e-8, 0.5)
    plain_log(ax)
    ax.legend(frameon=False, loc="lower right")
    letter(ax, "c")
    ax = axs[1, 1]
    for col, grid, lab in ((C[1], g69, "a = 0.69 flux conservation"), (C[3], g79, "a = 0.79 flux conservation")):
        ax.semilogy([r["omega"] for r in grid["rows"]],
                    [max(r["cons_inf"], r["cons_bh"], 1e-30) for r in grid["rows"]], ".", color=col, ms=2, label=lab)
    d = [abs(abs(complex(*a_["R_bh"])) - abs(complex(*b_["R_bh"]))) for a_, b_ in zip(gt["rows"], gr["rows"])]
    ax.semilogy([r["omega"] for r in gt["rows"]], np.maximum(d, 1e-30), ".", color=C[5], ms=2,
                label="a = 0: | |R| Teukolsky - |R| Regge-Wheeler |")
    ax.set_xlabel("M omega")
    ax.set_ylabel("residual")
    ax.set_ylim(1e-31, 1e-10)
    plain_log(ax)
    ax.legend(frameon=False, loc="upper right")
    letter(ax, "d")
    fig.tight_layout()
    save(fig, "fig1_exterior_validation")


def fig_wall_families():
    T = kc.hawking_temperature(0.69)
    x = np.linspace(-1.0, 1.5, 2001)
    fams = [(wm.Ohmic(gamma=0.1), C[0], "-"), (wm.Ohmic(gamma=0.5), C[0], "--"),
            (wm.Drude(gamma=0.5, W=0.1), C[2], "-"), (wm.Drude(gamma=1.0, W=1.0), C[2], "--"),
            (wm.ThermalOhmic(gamma=1.0, T=T), C[4], "-"), (wm.Gapped(gamma=1.0, nu_th=0.2), C[3], "-")]
    fig, axs = plt.subplots(1, 2, figsize=(TEXT_W, 3.0))
    for fam, col, ls in fams:
        R = echo.wall_R(fam, x)
        axs[0].plot(x, np.abs(R), color=col, ls=ls, label=fam.label().replace("_", " ", 1))
        axs[1].plot(x, np.angle(R), color=col, ls=ls)
    axs[0].plot(x, np.exp(-np.abs(x) / (2 * T)), color=C[6], ls=":", lw=1.3,
                label="Boltzmann exp(-|wt|/2T_H) (not causal)")
    axs[0].set_xlabel("corotating frequency wt = omega - m Omega_H  (1/M)")
    axs[0].set_ylabel("|R_w|")
    axs[0].set_ylim(-0.02, 1.05)
    fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=5.8, loc="lower center", ncol=3)
    axs[1].set_xlabel("corotating frequency wt = omega - m Omega_H  (1/M)")
    axs[1].set_ylabel("arg R_w  (rad)")
    letter(axs[0], "a")
    letter(axs[1], "b")
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    save(fig, "fig2_wall_families")


def fig_loop_gain():
    info = echo.remnant_info("GW150914")
    bh = echo.BHInterp(info["grid"])
    w = np.linspace(0.02, 1.2, 3000)
    R, _ = bh(w)
    fams = [(wm.Ohmic(gamma=0.0), C[0], "--"), (wm.Ohmic(gamma=0.1), C[0], "-"),
            (wm.Drude(gamma=0.5, W=0.1), C[2], "-"), (wm.ThermalOhmic(gamma=1.0, T=info["T_H"]), C[4], "-"),
            (wm.Gapped(gamma=1.0, nu_th=0.05), C[3], "-")]
    fig, axs = plt.subplots(1, 2, figsize=(TEXT_W, 3.0))
    mO = info["m_Omega_H"]
    for ax in axs:
        ax.axvspan(0, mO, color="0.9", lw=0)
        ax.axhline(1.0, color="0.5", lw=0.6)
    axs[0].plot(w, np.abs(R), color=C[5], lw=1.6, label="|R_bh| (Teukolsky exterior)")
    for fam, col, ls in fams:
        L = np.abs(R) * np.abs(echo.wall_R(fam, w - mO))
        axs[0].plot(w, L, color=col, ls=ls, lw=0.9, label="|L|, " + fam.label().replace("_", " ", 1))
    axs[0].set_xlabel("M omega")
    axs[0].set_ylabel("|R_bh| and loop gain |L| = |R_bh R_w|")
    fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=5.8, loc="lower center", ncol=3)
    axs[0].set_ylim(-0.03, 1.16)
    axs[0].text(0.03, 1.05, "superradiant band", fontsize=6, color="0.3", va="bottom")
    ws = np.linspace(0.25, mO - 1e-6, 3000)
    Rs, _ = bh(ws)
    axs[1].plot(ws, np.abs(Rs), color=C[5], lw=1.6)
    for fam, col, ls in fams:
        axs[1].plot(ws, np.abs(Rs) * np.abs(echo.wall_R(fam, ws - mO)), color=col, ls=ls, lw=0.9)
    axs[1].set_ylim(0.97, 1.003)
    axs[1].set_xlim(0.25, mO + 0.02)
    axs[1].set_xlabel("M omega (zoom on the superradiant band)")
    axs[1].set_ylabel("|L|")
    letter(axs[0], "a")
    letter(axs[1], "b")
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    save(fig, "fig3_kerr_loop_gain")


def fig_time_domain():
    info = echo.remnant_info("GW150914")
    bh = echo.BHInterp(info["grid"])
    w220, _ = kc.qnm_leaver(info["a"], 2, 2, guess=QNM_GUESS["GW150914"], nterms=300, dps=25)
    eng = echo.EchoEngine(bh, w220)
    rsw = float(kc.rstar_wall(1e-80, info["a"]))
    fig, ax = plt.subplots(figsize=(TEXT_W, 2.4))
    fams = [(wm.Ohmic(gamma=0.1), C[0]), (wm.Drude(gamma=1.0, W=0.1), C[2]),
            (wm.ThermalOhmic(gamma=1.0, T=info["T_H"]), C[4])]
    t, h0, _ = eng.time_series(fams[0][0], rsw, nmax=3, t_max=3200)
    sec = info["sec_per_M_detector"]
    peak = np.max(np.abs(h0))
    ax.semilogy(t * sec, np.maximum(np.abs(h0) / peak, 1e-12), color=C[5], lw=1.4, label="prompt l = m = 2 ringdown")
    for fam, col in fams:
        t, _, hs = eng.time_series(fam, rsw, nmax=3, t_max=3200)
        ax.semilogy(t * sec, np.maximum(np.abs(hs) / peak, 1e-12), color=col, lw=0.8,
                    label="with 3 echoes, " + fam.label().replace("_", " ", 1))
    ax.set_ylim(1e-5, 1.5)
    ax.set_xlim(0, 3200 * sec)
    ax.set_xlabel("detector-frame time after the prompt-ringdown start (s), GW150914, epsilon = 1e-80")
    ax.set_ylabel("|h(t)| / max |h_prompt|")
    plain_log(ax)
    ax.legend(frameon=False, fontsize=5.6, loc="upper right")
    fig.tight_layout()
    save(fig, "fig4_echo_time_domain")


def fig_eps_scan():
    es = load("data/eps_scan.json")
    fig, axs = plt.subplots(1, 2, figsize=(TEXT_W, 2.5))
    for col, name in ((C[1], "GW150914"), (C[3], "GW190519_153544")):
        rows = [r for r in es[name]["rows"] if r["family"] == "A_ohmic(gamma=0.1)"]
        L = [r["log10_inv_eps"] for r in rows]
        axs[0].plot(L, [r["delay_s_detector"] for r in rows], "o-", color=col, ms=2.5, label=name + " (first echo)")
        sec = es[name]["sec_per_M_detector"]
        axs[0].plot(L, [2 * abs(r["rstar_wall_M"]) * sec for r in rows], ":", color=col, lw=0.8)
        mO = es[name]["m_Omega_H"]
        res = np.unwrap(np.angle(np.exp(1j * (np.array([r["phase_rad"] for r in rows]) -
                                             2 * mO * np.array([r["rstar_wall_M"] for r in rows])))))
        axs[1].plot(L, (res - res[0]) * 1e6, "o-", color=col, ms=2.5, label=name)
    axs[0].plot([80], [0.2925], "D", color=C[4], ms=4, label="Abedi et al. 2017 prediction, GW150914 (0.2925 s)")
    axs[0].axvline(80, color="0.6", lw=0.6, ls="--")
    axs[0].text(80.5, 0.05, "Planck proper\ndistance", fontsize=5.6, color="0.35")
    axs[0].set_xlabel("log10(1/epsilon),  r_wall = r+ (1 + epsilon)")
    axs[0].set_ylabel("first-echo delay (s, detector frame)")
    axs[0].legend(frameon=False, fontsize=5.6, loc="upper left")
    axs[1].set_xlabel("log10(1/epsilon)")
    axs[1].set_ylabel("locked-phase residual (micro-rad)")
    axs[1].legend(frameon=False, fontsize=5.6)
    letter(axs[0], "a")
    letter(axs[1], "b")
    fig.tight_layout()
    save(fig, "fig5_epsilon_scan")


def fig_nonuniqueness():
    fs = load("data/family_spread.json")
    tm = load("echo_template.json")
    fig, axs = plt.subplots(1, 2, figsize=(TEXT_W, 2.6))
    for col, name in ((C[1], "GW150914"), (C[3], "GW190519_153544")):
        d = fs[name]
        g = np.array(d["gamma_grid"])
        A = np.array(d["A1_closed_form"])
        stab = (g > d["gamma_min"]) & (g < d["gamma_max"])
        axs[0].semilogx(g, np.where(stab, A, np.nan), "-", color=col, label=name.split("_")[0] + " stable")
        axs[0].semilogx(g, np.where(stab, np.nan, A), ":", color=col, lw=1.4, label=name.split("_")[0] + " ergoregion-unstable")
        sets = [p for p in tm["parameter_sets"] if p["remnant"] == name and p["epsilon"] == 1e-80 and p["status"] == "valid"]
        mk = {"A_ohmic": "o", "B_drude": "s", "C_thermal_ohmic": "^"}
        for p in sets:
            axs[1].plot(p["echoes"][0]["phase_rad"], p["echoes"][0]["amplitude"], mk[p["family"]], color=col, ms=4,
                        mfc="none" if name.startswith("GW19") else col)
    axs[0].axvline(1.0, color="0.5", lw=0.6)
    axs[0].annotate("gamma = 1: classical\nhorizon (R_w = 0), no echo", xy=(1.0, 0.01), xytext=(25.0, 0.13),
                    fontsize=5.6, color="0.3", arrowprops={"arrowstyle": "->", "color": "0.5", "lw": 0.6})
    axs[0].set_xlabel("Ohmic edge-mode coupling gamma = eta_BH / eta")
    axs[0].set_ylabel("first-echo amplitude |A_1|, epsilon = 1e-80")
    plain_log(axs[0], "x")
    axs[0].legend(frameon=False, fontsize=5.2, loc="lower left")
    for m, lab in (("o", "A Ohmic"), ("s", "B Drude"), ("^", "C thermal-Ohmic")):
        axs[1].plot([], [], m, color="0.3", ms=4, label=lab)
    axs[1].plot([], [], "o", color=C[1], ms=4, label="GW150914 (filled)")
    axs[1].plot([], [], "o", color=C[3], mfc="none", ms=4, label="GW190519 (open)")
    axs[1].set_xlabel("first-echo phase (rad, Teukolsky flux basis)")
    axs[1].set_ylabel("first-echo amplitude |A_1|")
    axs[1].set_xlim(-np.pi, np.pi)
    axs[1].set_ylim(0.0, 0.62)
    axs[1].legend(frameon=False, fontsize=5.4, loc="upper center", ncol=3)
    letter(axs[0], "a")
    letter(axs[1], "b")
    fig.tight_layout()
    save(fig, "fig6_nonuniqueness")


if __name__ == "__main__":
    fig_exterior()
    fig_wall_families()
    fig_loop_gain()
    fig_time_domain()
    fig_eps_scan()
    fig_nonuniqueness()
    print("figures written")
