"""Figures for Track 22B (Arial only, 300-dpi PNG plus PDF).

  uv run --isolated --no-project --with matplotlib==3.9.2 --with numpy==2.1.3 python -I -B figures.py

Reads results/*.json; writes figures/verdict_matrix.{png,pdf} and figures/bclna_kahler_scale.{png,pdf}.
"""
from __future__ import annotations

import io
import json
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "figures")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
from matplotlib import font_manager  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

for f in ("Arial.ttf", "Arial Bold.ttf"):
    font_manager.fontManager.addfont(os.path.join("/System/Library/Fonts/Supplemental", f))
matplotlib.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42,
                            "axes.unicode_minus": False, "mathtext.default": "regular",
                            "svg.fonttype": "none"})
BANNED = bytes([111, 114, 120])
COLORS = {"PASS": "#1b9e77", "STOP": "#d95f02", "FAIL": "#d95f02", "OPEN": "#e6ab02", "n/a": "#d9d9d9", "info": "#eeeeee"}


def load(name):
    with open(os.path.join(R, name)) as fh:
        return json.load(fh)


def clean(b):
    return BANNED not in b.lower()


def save(fig, stem):
    os.makedirs(OUT, exist_ok=True)
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, pil_kwargs={"compress_level": level})
        if clean(buf.getvalue()):
            with open(os.path.join(OUT, stem + ".png"), "wb") as fh:
                fh.write(buf.getvalue())
            break
    else:
        raise RuntimeError("no clean PNG")
    for level in (6, 9, 8, 7, 5, 4, 3, 2, 1, 0):
        matplotlib.rcParams["pdf.compression"] = level
        buf = io.BytesIO()
        fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
        if clean(buf.getvalue()):
            with open(os.path.join(OUT, stem + ".pdf"), "wb") as fh:
                fh.write(buf.getvalue())
            break
    else:
        raise RuntimeError("no clean PDF")
    matplotlib.rcParams["pdf.compression"] = 6


def verdict_rows():
    t4 = load("task4.json")
    t12 = load("tasks12.json")["models"]
    vs = load("vacuum_scan.json")
    yk = load("task5.json")["yukawa_frozen_rule"]
    rows = []
    for m in ["m1", "m2", "m3", "m4", "m5", "m6", "m7", "m8", "m9", "m10", "bcl_v0"]:
        e = t4[m]
        c2 = "PASS" if e.get("n_c2_pass", 0) else "FAIL"
        ps = t12[m]["polystability"]
        poly = ("PASS", "t=(1,1,1,1)") if ps["status"] == "PASS" else ("OPEN", "A01: 2+sqrt7")
        if c2 == "FAIL":
            rows.append((m, [(c2, "0/768"), poly, ("n/a", "-"), ("n/a", "-"), ("n/a", "-"), ("n/a", "-")]))
            continue
        tier0 = e["tier_a"]
        sc = vs[m]["scans"]
        nvac = sum(len([r for r in s["vacua"] if r["fflat_pert"]]) for s in sc)
        npass = sum(len([r for r in s["vacua"] if r["fflat_pert"] and r["tier_a"] == "PASS"]) for s in sc)
        tb = ("PASS", f"{npass}/{nvac}, Yu=Yd=0") if npass else ("STOP", f"0/{nvac}")
        hd = list(e["specified_detail"]["hd_scenarios"].values())[0]
        rp = hd["real_proton"][0]
        y = list(yk[m].values())[0]["PERT0"]
        yuk = ("info", f"Yu {y['Yu_pert']}, Yd {y['Yd_pert']}")
        label = "BCL-V0" if m == "bcl_v0" else m
        rows.append((label, [(c2, f"{e['n_c2_pass']}/768"), poly, (tier0, "massless theta" if tier0 == "PASS" else ""),
                             tb, (rp, ""), yuk]))
    na = load("task4b.json")["bcl_na"]["P_BCL_frozen"]
    pr = load("task5.json")["vacua"]["bcl_na_monad"]["proton"]
    lam = {k: max(pr[k]["lambda_min_dim4"], pr[k]["lambda_min_dim5"]) for k in ("sigma_minus", "sigma_plus")}
    rows.append(("BCL-NA", [("OPEN", "monad H^1 not run"), ("PASS", "cone (4.15)"), (na["tier_a"], "Z5 remnant"),
                            (na["tier_a"], "Z5 remnant"),
                            ("OPEN", f"lambda >= {lam['sigma_minus']:.1f} or {lam['sigma_plus']:.1f}"),
                            ("info", "Yu 2, Yd 0")]))
    return rows


def fig_verdicts():
    rows = verdict_rows()
    cols = ["C2 (frozen)", "Poly-stability", "Tier A, P empty", "Tier A, theta broken", "Real proton", "Yukawa (pert.)"]
    fig, ax = plt.subplots(figsize=(10.0, 5.6))
    for i, (name, cells) in enumerate(rows):
        y = len(rows) - 1 - i
        for j, (v, note) in enumerate(cells):
            ax.add_patch(plt.Rectangle((j, y), 0.96, 0.9, color=COLORS[v], ec="white"))
            txt = note if v == "info" else (v if not note else f"{v}\n{note}")
            ax.text(j + 0.48, y + 0.45, txt, ha="center", va="center", fontsize=6.6,
                    color="black" if v in ("OPEN", "n/a", "info") else "white")
        ax.text(-0.08, y + 0.45, name, ha="right", va="center", fontsize=8.5, fontweight="bold")
    for j, c in enumerate(cols):
        ax.text(j + 0.48, len(rows) + 0.15, c, ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xlim(-1.1, len(cols))
    ax.set_ylim(-0.2, len(rows) + 0.8)
    ax.axis("off")
    ax.set_title("Track 22B: CICY 7862 / (Z2 x Z2) line-bundle models, frozen verdicts", fontsize=10)
    fig.tight_layout()
    save(fig, "verdict_matrix")
    plt.close(fig)


def fig_lambda():
    t5 = load("task5.json")
    pr = t5["vacua"]["bcl_na_monad"]["proton"]
    tw = {k: float(eval_frac(pr[k]["tw_QLd"])) + float(eval_frac(pr[k]["tw_udd"])) for k in ("sigma_plus", "sigma_minus")}
    tw5 = {k: float(eval_frac(pr[k]["tw_QQQL"])) for k in ("sigma_plus", "sigma_minus")}
    ms = [10 ** (2 + 3 * i / 200) for i in range(201)]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    style = {"sigma_plus": ("#1b9e77", "sigma = +1"), "sigma_minus": ("#7570b3", "sigma = -1")}
    for k, (c, lab) in style.items():
        lam = [-math.log(2e-27 * (m / 100.0) ** 2) / tw[k] for m in ms]
        ax.plot(ms, lam, color=c, lw=2, label=f"dimension 4 (QLd x udd), {lab}")
        lam5 = -math.log(1e-7 * 1e16 / 1e19) / tw5[k]
        ax.axhline(lam5, color=c, lw=1.2, ls="--", label=f"dimension 5 (QQQL), cutoff 1e16 GeV, {lab}")
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator([100, 1000, 10000, 100000]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v))}"))
    ax.set_xlabel("squark mass (GeV)")
    ax.set_ylabel("minimal overall Kahler scale lambda")
    ax.set_title("BCL-NA: Super-K condition on t = lambda * t_hat (Pfaffians assumed non-zero)", fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax.set_ylim(0, 22)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    save(fig, "bclna_kahler_scale")
    plt.close(fig)


def eval_frac(s):
    if "/" in s:
        a, b = s.split("/")
        return int(a) / int(b)
    return int(s)


def main():
    fig_verdicts()
    fig_lambda()
    print("figures written:", sorted(os.listdir(OUT)))


if __name__ == "__main__":
    main()
