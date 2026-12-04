"""Figures from tier_b.json (Arial only, no mathtext, plain log tick labels, clean bytes)."""
from __future__ import annotations

import io
import json
import math
from fractions import Fraction as Fr

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

import proton as pr  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "mathtext.default": "regular", "axes.unicode_minus": False,
                     "pdf.fonttype": 42, "font.size": 9})
BANNED = bytes([111, 114, 120])
OUT = "figures"


def _clean(b):
    return BANNED not in b.lower()


def save(fig, stem):
    import os
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "pdf"):
        ok = False
        for level in (6, 9, 1, 3, 5, 7, 8, 2, 4):
            buf = io.BytesIO()
            if ext == "png":
                fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level}, metadata={"Software": None})
            else:
                plt.rcParams["pdf.compression"] = level
                fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "Creator": None, "Producer": None})
            data = buf.getvalue()
            if _clean(data):
                with open("%s/%s.%s" % (OUT, stem, ext), "wb") as f:
                    f.write(data)
                ok = True
                break
        if not ok:
            raise RuntimeError("could not write clean bytes for %s.%s" % (stem, ext))
    plt.close(fig)


def logfmt(x, _pos=None):
    if x <= 0:
        return ""
    e = math.log10(x)
    if abs(e - round(e)) > 1e-9:
        return ""
    return "1e%d" % round(e)


def fig_bands(d):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True)
    chans = (("tau_epi", "p -> e+ pi0", pr.SK_EPI, pr.HK_EPI_90, None, d["kill_reach"]["HK_epi"], None),
             ("tau_nuk", "p -> nubar K+", pr.SK_NUK, pr.HK_NUK_90, pr.DUNE_NUK_90, d["kill_reach"]["HK_nuk"], d["kill_reach"]["DUNE_nuk"]))
    labels = ["BU dim-6 (all cosets)", "TD dim-6 P0", "TD dim-6 B45/C45", "P0 dim-4 at R010 max", "Tier B band P0", "Tier B band B45/C45"]
    for ax, (key, title, sk, hk, dune, khk, kdune) in zip(axes, chans):
        rows = []
        rows.append(d["dim6_BU"]["band"][key])
        rows.append(d["cosets"]["P0"]["dim6_TD"]["band"][key])
        rows.append(d["cosets"]["B45"]["dim6_TD"]["band"][key])
        t4 = d["cosets"]["P0"]["band"]["dim4_tau_min"]["epi" if key == "tau_epi" else "nuk"]
        rows.append([t4, None])
        rows.append([0.0, d["cosets"]["P0"]["band"]["tau_hi"]["epi" if key == "tau_epi" else "nuk"]])
        rows.append([0.0, d["cosets"]["B45"]["band"]["tau_hi"]["epi" if key == "tau_epi" else "nuk"]])
        colors = ["#4477aa", "#228833", "#66ccee", "#cc6677", "#555555", "#999999"]
        for i, (lo, hi) in enumerate(rows):
            y = len(rows) - 1 - i
            if lo == 0.0:
                ax.plot([1e10, hi], [y, y], lw=6, color=colors[i], solid_capstyle="butt")
                ax.plot([1e10], [y], marker="<", markersize=7, color=colors[i], clip_on=False)
            elif hi is None:
                ax.plot([lo], [y], marker="|", markersize=12, color=colors[i])
                ax.annotate("", xy=(1e48, y), xytext=(lo, y), arrowprops={"arrowstyle": "->", "color": colors[i], "lw": 1.2})
            else:
                ax.plot([lo, hi], [y, y], lw=6, color=colors[i], solid_capstyle="butt")
        ax.axvline(sk, color="k", lw=1.0)
        ax.text(sk, len(rows) - 0.4, "SK", ha="right", va="bottom", fontsize=7)
        ax.axvline(hk, color="k", lw=0.8, ls="--")
        ax.axvline(khk, color="#aa3377", lw=0.8, ls=":")
        if dune:
            ax.axvline(dune, color="k", lw=0.8, ls="-.")
        ax.set_xscale("log")
        ax.set_xlim(1e10, 1e48)
        ax.xaxis.set_major_locator(FixedLocator([10.0 ** k for k in range(10, 49, 6)]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(logfmt))
        ax.set_xlabel("lifetime (years)")
        ax.set_title(title, fontsize=9)
        ax.set_ylim(-0.7, len(rows) - 0.1)
    axes[0].set_yticks(range(len(labels)))
    axes[0].set_yticklabels(list(reversed(labels)), fontsize=7)
    fig.text(0.5, 0.005, "solid: Super-K 90% CL; dashed: Hyper-K 90% CL; dash-dot: DUNE 90% CL; dotted: HK kill reach (alpha_local = 9e-5).\n"
             "Tier B bands extend to 0 (left arrow; R009: dimension 5 NOT-COMPUTED).", ha="center", fontsize=6)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, "fig_lifetime_bands")


def fig_actions(d):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for ax, name, ops in ((axes[0], "P0", ("QLd", "LHu", "QQQL")), (axes[1], "B45", ("mu_HuHd",))):
        rows = d["cosets"][name]["instanton_rows"]
        cols = {"QLd": "#cc6677", "LHu": "#ddcc77", "QQQL": "#4477aa", "mu_HuHd": "#228833"}
        for op in ops:
            xs, lb, xu, ub = [], [], [], []
            for r in rows:
                o = r["ops"].get(op)
                if not o:
                    continue
                rho = float(Fr(r["rho"]))
                scale = 23.0 / float(Fr(r["tau_sigma_raw"])) * 2 * math.pi
                if o["lb_tau_raw"] is not None:
                    xs.append(rho)
                    lb.append(float(Fr(o["lb_tau_raw"])) * scale)
                if o["ub_tau_raw"] is not None:
                    xu.append(rho)
                    ub.append(float(Fr(o["ub_tau_raw"])) * scale)
            lab = {"QLd": "QLd, udd, LLe (x S2^2)", "LHu": "LHu (x S2^4)", "QQQL": "QQQL, uude (x S2^4)", "mu_HuHd": "mu, T_u T_d, QQQL, uude"}[op]
            ax.plot(xs, lb, color=cols[op], lw=1.4, label=lab + " LB")
            ax.plot(xu, ub, color=cols[op], lw=1.0, ls="--", label=lab + " toric UB")
        if name == "P0":
            ax.axhline(d["cosets"]["P0"]["dim4"]["S_LB_needed_for_SK_safety"], color="k", lw=0.8, ls=":")
            ax.text(0.02, d["cosets"]["P0"]["dim4"]["S_LB_needed_for_SK_safety"] * 1.05, "S needed for SK at R010 max", fontsize=6)
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator([1, 3, 10, 30, 100, 300, 1000]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: "%g" % x))
        ax.set_ylim(1, 2000)
        ax.set_xlim(0, 1)
        ax.set_xlabel("shape parameter rho (alpha_GUT^-1 = 23)")
        ax.set_ylabel("instanton action S = 2 pi tau")
        ax.set_title("%s least action: exact LB (solid), toric ILP UB (dashed)" % name, fontsize=8)
        ax.legend(fontsize=5.5, loc="lower right" if name == "P0" else "center right", frameon=False)
    fig.tight_layout()
    save(fig, "fig_instanton_actions")


def fig_bu(d):
    rows = d["dim6_BU"]["central_alpha_s"]
    ms = [r["msusy"] / 1e3 for r in rows]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    ax[0].plot(ms, [r["tau_epi"] for r in rows], color="#4477aa", marker="o", ms=3, label="p -> e+ pi0")
    ax[0].plot(ms, [r["tau_nuk"] for r in rows], color="#228833", marker="s", ms=3, label="p -> nubar K+")
    ax[0].axhline(pr.SK_EPI, color="#4477aa", lw=0.8, ls=":")
    ax[0].axhline(pr.SK_NUK, color="#228833", lw=0.8, ls=":")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].xaxis.set_major_locator(FixedLocator([1, 3, 10, 30, 100]))
    ax[0].xaxis.set_minor_locator(NullLocator())
    ax[0].xaxis.set_major_formatter(FuncFormatter(lambda x, p: "%g" % x))
    ax[0].yaxis.set_major_locator(FixedLocator([10.0 ** k for k in range(32, 40)]))
    ax[0].yaxis.set_minor_locator(NullLocator())
    ax[0].yaxis.set_major_formatter(FuncFormatter(logfmt))
    ax[0].set_xlabel("M_SUSY (TeV)")
    ax[0].set_ylabel("dimension-6 lifetime (years)")
    ax[0].set_title("BU route, central inputs, kappa_X = 1 (dotted: Super-K)", fontsize=8)
    ax[0].legend(fontsize=7, frameon=False)
    ax[1].plot(ms, [r["alpha_inv"] for r in rows], color="k", marker="o", ms=3)
    ax[1].axhspan(23, 26, color="#dddddd")
    ax[1].set_xscale("log")
    ax[1].xaxis.set_major_locator(FixedLocator([1, 3, 10, 30, 100]))
    ax[1].xaxis.set_minor_locator(NullLocator())
    ax[1].xaxis.set_major_formatter(FuncFormatter(lambda x, p: "%g" % x))
    ax[1].set_xlabel("M_SUSY (TeV)")
    ax[1].set_ylabel("alpha_GUT^-1 at the alpha_1 = alpha_2 crossing")
    ax[1].set_title("grey: frozen region M001 (23 to 26)", fontsize=8)
    fig.tight_layout()
    save(fig, "fig_bu_running")


def main():
    with open("tier_b.json") as f:
        d = json.load(f)
    fig_bands(d)
    fig_actions(d)
    fig_bu(d)


if __name__ == "__main__":
    main()
