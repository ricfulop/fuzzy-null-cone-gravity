"""Figures for Track 17F: 300-dpi PNG and PDF, Arial only, no mathtext, plain-text log ticks.

usage: python3 -s make_figures.py
Inputs: echo_injections.json, echo_onsource.json, echo_results.json, cosmo_fit_results.json,
cosmo_calibration_results.json and the simulated-Q arrays in the cache (cosmo_grid.py calibrate).
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

from common import CACHE, HERE  # noqa: E402

BANNED = bytes([111, 114, 120])
OUT = HERE / "figures"
EVENTS = ("GW150914", "GW190519_153544")
COMBOS = ("C1", "C2", "C3", "C4", "C5", "C6")
SNS = ("DES-SN5YR", "Pantheon+", "Union3")
# Okabe-Ito
BLUE, ORANGE, GREEN, VERM, PURPLE, SKY, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#7F7F7F"
SN_COLOR = {"DES-SN5YR": BLUE, "Pantheon+": ORANGE, "Union3": GREEN}
SN_MARK = {"DES-SN5YR": "o", "Pantheon+": "s", "Union3": "^"}
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.formatter.use_mathtext": False, "text.usetex": False, "mathtext.default": "regular",
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300,
})


def load(name):
    p = HERE / name
    return json.loads(p.read_text()) if p.exists() else None


def letter(ax, s):
    ax.text(-0.14, 1.04, s, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")


def save(fig, stem):
    OUT.mkdir(exist_ok=True)
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        fig.savefig(OUT / f"{stem}.png", dpi=300, bbox_inches="tight", pil_kwargs={"compress_level": level})
        if BANNED not in (OUT / f"{stem}.png").read_bytes().lower():
            break
    else:
        raise RuntimeError(f"{stem}.png contains the banned byte sequence at every compression level")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        plt.rcParams["pdf.compression"] = level
        fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", metadata={"Creator": None, "Producer": None})
        if BANNED not in (OUT / f"{stem}.pdf").read_bytes().lower():
            break
    else:
        raise RuntimeError(f"{stem}.pdf contains the banned byte sequence at every compression level")
    plt.close(fig)


AN_LABEL = {"primary": "primary analysis", "secondary_transient_vetoed": "secondary (transient veto)"}


def fig_echo_recovery():
    inj = load("echo_injections.json")
    analyses = [a for a in ("primary", "secondary_transient_vetoed") if all(a in inj[e] for e in EVENTS)]
    fig, axes = plt.subplots(len(analyses), 2, figsize=(7.0, 2.4 * len(analyses) + 0.4), squeeze=False)
    for i, an in enumerate(analyses):
        for j, ev in enumerate(EVENTS):
            ax = axes[i, j]
            w = inj[ev][an]
            a = np.array(w["alphas"])[1:]
            prim = [np.array(r["recovery_fraction"])[1:] for r in w["rows"] if r["family_for_P"] == "primary"]
            th = [np.array(r["recovery_fraction"])[1:] for r in w["rows"] if r["family_for_P"] != "primary"]
            for k, f in enumerate(prim):
                ax.plot(a, f, color=GREY, lw=0.5, alpha=0.6, label="primary-family rows" if k == 0 else None)
            for k, f in enumerate(th):
                ax.plot(a, f, color=ORANGE, lw=0.8, ls="--", label="thermal rows (separate family)" if k == 0 else None)
            if prim:
                ax.plot(a, np.median(prim, axis=0), color=BLUE, lw=1.6, label="median primary-family row")
            ax.axvline(1.0, color=VERM, lw=0.8, ls=":", label="alpha = 1")
            ax.axhline(0.5, color="k", lw=0.5, ls=":", label="recovery 0.5 and 0.9 (alpha_50, alpha_90)")
            ax.axhline(0.9, color="k", lw=0.5, ls=":")
            ax.set_xscale("log")
            ax.xaxis.set_major_formatter(PLAIN)
            ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
            ax.set_ylim(-0.03, 1.03)
            ax.set_xlabel("injected echo amplitude alpha (1 = 16E symmetric source)")
            ax.set_ylabel("fraction with familywise P <= 0.0027")
            n = w["calibration_windows"]
            ax.text(0.03, 0.82, f"{ev}\n{AN_LABEL[an]}\nN = {n} windows", transform=ax.transAxes, va="top",
                    fontsize=6.5)
            if prim and max(f.max() for f in prim + th) == 0.0:
                ax.text(0.03, 0.40, "no injection reaches\nP <= 0.0027 at any alpha", transform=ax.transAxes,
                        ha="left", va="top", fontsize=6.5, color=VERM)
            letter(ax, "abcd"[2 * i + j])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=6.5)
    save(fig, "echo_recovery")


def fig_echo_onsource():
    on = load("echo_onsource.json")
    if on is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for j, ev in enumerate(EVENTS):
        ax = axes[j]
        o = on[ev]["primary"]
        rows = o["rows"]
        x = np.arange(len(rows))
        prim = np.array([r["use"] == "conditional_injection" for r in rows])
        ps = np.array([r["p_row"] for r in rows])
        ax.scatter(x[prim], ps[prim], s=12, color=BLUE, marker="o", linewidths=0,
                   label="primary-family rows, primary analysis")
        ax.scatter(x[~prim], ps[~prim], s=14, color=ORANGE, marker="^", linewidths=0,
                   label="thermal rows, primary analysis")
        sec = on[ev].get("secondary_transient_vetoed")
        if sec is not None and not sec.get("vetoed"):
            ax.scatter(x + 0.25, [r["p_row"] for r in sec["rows"]], s=12, facecolors="none", edgecolors=GREEN,
                       marker="s", linewidths=0.6, label="all rows, secondary (transient veto)")
        ax.axhline(0.0027, color=VERM, lw=0.8, ls=":", label="registered threshold 0.0027")
        ax.axhline(1.0 / (o["calibration_windows"] + 1), color=GREY, lw=0.8, ls="--",
                   label="smallest attainable p, 1/(N + 1), primary analysis")
        lines = [ev, "familywise P (95% CI):"]
        for an, short in (("primary", "primary"), ("secondary_transient_vetoed", "secondary")):
            oo = on[ev].get(an)
            if oo is None or oo.get("vetoed"):
                continue
            fam = oo["families"]["primary"]
            lo, hi = fam["P_CI95"]
            lines.append(f"  {short}: {fam['P']:.3g} ({lo:.3g} to {hi:.3g})")
        ax.text(0.03, 0.74, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=6.5)
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(PLAIN)
        ax.set_ylim(5e-5, 1.5)
        ax.set_xlabel("searchable bank row (event order)")
        ax.set_ylabel("on-source per-row p (pooled rank)")
        letter(ax, "ab"[j])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=6.5)
    save(fig, "echo_onsource")


def fig_cosmo_q():
    fits, cal = load("cosmo_fit_results.json"), load("cosmo_calibration_results.json")
    sup = load("cosmo_calibration_supplement.json") or {}
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for k, sn in enumerate(SNS):
        xs, q, z, zlo, zhi = [], [], [], [], []
        for i, c in enumerate(COMBOS):
            key = f"{c}|{sn}|AL_free=True"
            if key not in fits or "summary" not in fits[key]:
                continue
            xs.append(i + (k - 1) * 0.18)
            q.append(fits[key]["summary"]["Q"])
            ce = (cal or {}).get(f"{c}|{sn}")
            if ce is not None:
                sp = ce["sup_p"]
                z.append(sp["z_one_sided"])
                zlo.append(sp["z_one_sided"] - sp["z_one_sided_95_interval"][0])
                zhi.append(min(sp["z_one_sided_95_interval"][1], 5.0) - sp["z_one_sided"])
            else:
                z.append(np.nan)
                zlo.append(0.0)
                zhi.append(0.0)
        axes[0].scatter(xs, q, color=SN_COLOR[sn], marker=SN_MARK[sn], s=16, label=sn)
        ok = np.isfinite(z)
        axes[1].errorbar(np.array(xs)[ok], np.array(z)[ok], yerr=[np.array(zlo)[ok], np.array(zhi)[ok]],
                         fmt=SN_MARK[sn], color=SN_COLOR[sn], ms=4, lw=0.8, capsize=2, label=sn)
        if sup:
            xz = [(x + 0.07, sup[f"{c}|{sn}"]["full_box"]["Q_exact"]["z_one_sided"])
                  for x, c in zip(xs, [c for c in COMBOS if f"{c}|{sn}|AL_free=True" in fits
                                       and "summary" in fits[f"{c}|{sn}|AL_free=True"]])
                  if f"{c}|{sn}" in sup]
            if xz:
                axes[1].plot(*zip(*xz), ls="none", marker=SN_MARK[sn], ms=4, mfc="white", mec=SN_COLOR[sn], mew=0.7,
                             label="200,000-simulation supplement (open markers)" if k == 0 else None)
    for ax in axes:
        ax.set_xticks(range(len(COMBOS)))
        ax.set_xticklabels(COMBOS)
        ax.set_xlabel("likelihood combination (A_L free)")
    axes[0].set_ylabel("Q = chi2(non-phantom) - chi2(CPL)")
    axes[1].set_ylabel("calibrated one-sided z\n(sup p over 9 null points)")
    axes[1].axhline(3.0, color=VERM, lw=0.8, ls=":", label="registered preference threshold, p = 0.00135 (z = 3)")
    axes[1].axhline(2.0, color=GREY, lw=0.8, ls="--", label="registered falsification threshold, p = 0.0228 (z = 2)")
    axes[1].set_ylim(0.5, 3.6)
    h0, l0 = axes[0].get_legend_handles_labels()
    h1, l1 = axes[1].get_legend_handles_labels()
    extra = [(h, lab) for h, lab in zip(h1, l1) if lab.startswith("200,000")]
    th = [(h, lab) for h, lab in zip(h1, l1) if lab.startswith("registered")]
    fig.legend(h0 + [h for h, _ in extra], l0 + [lab for _, lab in extra], loc="lower center", ncol=4, frameon=False,
               fontsize=6.5, bbox_to_anchor=(0.5, 0.06))
    fig.legend([h for h, _ in th], [lab for _, lab in th], loc="lower center", ncol=2, frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, 0.0))
    letter(axes[0], "a")
    letter(axes[1], "b")
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    save(fig, "cosmo_Q")


def fig_cosmo_wplane():
    fits = load("cosmo_fit_results.json")
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.9), sharex=True, sharey=True)
    for i, c in enumerate(COMBOS):
        ax = axes.flat[i]
        p = CACHE / "cosmo" / f"qsim_{c}_DES-SN5YR.npz"
        if not p.exists():
            ax.set_visible(False)
            continue
        d = np.load(p)
        pts, chi = d["box_points"], d["obs_box"]
        dchi = chi - chi.min()
        w0u, wau = np.unique(pts[:, 0]), np.unique(pts[:, 1])
        grid = np.full((wau.size, w0u.size), np.nan)
        iw0 = np.searchsorted(w0u, pts[:, 0])
        iwa = np.searchsorted(wau, pts[:, 1])
        grid[iwa, iw0] = dchi
        ax.contour(w0u, wau, grid, levels=[2.30, 6.18], colors=[BLUE, SKY], linewidths=1.0)
        ax.plot([], [], color=BLUE, lw=1.0, label="emulator profile, delta chi2 = 2.30")
        ax.plot([], [], color=SKY, lw=1.0, label="emulator profile, delta chi2 = 6.18")
        # non-phantom region w0 >= -1, w0 + wa >= -1 (and w0 + wa <= -0.02, the CAMB margin)
        ax.fill([-1.0, -1.0, -0.77, -0.55, -0.55], [0.0, 0.75, 0.75, 0.53, -0.45], color=GREY, alpha=0.15, lw=0,
                label="non-phantom region")
        ax.plot([-1.0, -1.0], [0.0, 0.75], color="k", lw=0.5)
        ax.plot([-1.0, -0.55], [0.0, -0.45], color="k", lw=0.5)
        f = fits.get(f"{c}|DES-SN5YR|AL_free=True", {})
        for m, col, mk in (("CPL", VERM, "*"), ("nonphantom", GREEN, "D")):
            if m in f:
                ax.plot(*f[m]["w0_wa"], marker=mk, color=col, ms=6 if mk == "*" else 4, ls="none",
                        label=f"{m} best fit (exact)")
        ax.plot(-1.0, 0.0, marker="+", color="k", ms=6, ls="none")
        ax.set_xlim(-1.3, -0.55)
        ax.set_ylim(-1.95, 0.75)
        ax.text(0.97, 0.95, f"{c}, DES-SN5YR", transform=ax.transAxes, ha="right", va="top", fontsize=7)
        if i % 3 == 0:
            ax.set_ylabel("wa")
        if i >= 3:
            ax.set_xlabel("w0")
        letter(ax, "abcdef"[i])
    handles, labels = axes.flat[0].get_legend_handles_labels()
    labels = [lab.replace("nonphantom", "non-phantom") for lab in labels]
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=6.5)
    save(fig, "cosmo_wplane")


def fig_cosmo_null():
    cal = load("cosmo_calibration_results.json")
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.2))
    for i, c in enumerate(COMBOS):
        ax = axes.flat[i]
        ce = cal.get(f"{c}|DES-SN5YR")
        p = CACHE / "cosmo" / f"qsim_{c}_DES-SN5YR.npz"
        if ce is None or not p.exists():
            ax.set_visible(False)
            continue
        d = np.load(p)
        name = ce["sup_p_null"]
        q = d[name]
        bins = np.linspace(0, max(q.max(), ce["Q_exact_fit"]) * 1.05 + 1e-9, 50)
        ax.hist(q, bins=bins, color=SKY, edgecolor="none", label=f"null {name.replace('_', ' ')}")
        ax.vlines(ce["Q_exact_fit"], 0.5, 3e4, color=VERM, lw=1.0, label="observed Q (exact fits)")
        ax.set_yscale("log")
        ax.set_ylim(0.5, 3e6)
        ax.set_yticks([1, 10, 100, 1000, 10000])
        ax.yaxis.set_major_formatter(PLAIN)
        sp = ce["sup_p"]
        ax.text(0.97, 0.97, f"{c}, DES-SN5YR\nsup p = {sp['p']:.3g}\n95%: {sp['p95'][0]:.3g} to {sp['p95'][1]:.3g}",
                transform=ax.transAxes, ha="right", va="top", fontsize=6.5, zorder=5,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
        ax.set_xlabel("simulated Q")
        if i % 3 == 0:
            ax.set_ylabel("simulations (of 20,000)")
        letter(ax, "abcdef"[i])
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.legend(handles, ["simulated Q at the sup-p null (Lambda corner, A_L free)", "observed Q (exact fits)"],
               loc="lower center", ncol=2, frameon=False, fontsize=7)
    save(fig, "cosmo_null_Q")


def fig_alens():
    fits = load("cosmo_fit_results.json")
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    for k, (m, col, mk) in enumerate((("LCDM", GREY, "o"), ("CPL", VERM, "*"), ("nonphantom", GREEN, "D"))):
        xs, ys = [], []
        for i, c in enumerate(COMBOS):
            f = fits.get(f"{c}|DES-SN5YR|AL_free=True", {})
            if m in f:
                xs.append(i + (k - 1) * 0.18)
                ys.append(f[m]["A_L"])
        ax.plot(xs, ys, marker=mk, color=col, ls="none", ms=5 if mk == "*" else 4, label=m.replace("nonphantom", "non-phantom"))
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.set_xticks(range(len(COMBOS)))
    ax.set_xticklabels(COMBOS)
    ax.set_xlabel("likelihood combination, DES-SN5YR")
    ax.set_ylabel("best-fit A_L")
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, "cosmo_AL")


if __name__ == "__main__":
    fig_echo_recovery()
    fig_echo_onsource()
    if load("cosmo_calibration_results.json") is not None:
        fig_cosmo_q()
        fig_cosmo_wplane()
        fig_cosmo_null()
    fig_alens()
