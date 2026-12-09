"""W48-XDESERT figures (Arial only; PDF plus 300-dpi PNG) from the archived Spark results.

Every plotted number is read from results/spark/*.json or results/analysis.json.

    python3 -B figures.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RES = HERE / "results"
SPARK = RES / "spark"
FIG = HERE / "figures"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.fallback": None,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "lines.linewidth": 1.0, "savefig.dpi": 300,
})
# Okabe-Ito colour-blind-safe palette
BLUE, ORANGE, GREEN, VERMIL, SKY, PURPLE, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7", "#999999"


def load(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def save(fig, name: str) -> None:
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
    fig.savefig(FIG / f"{name}.png", dpi=300, metadata={"Software": None})
    plt.close(fig)


def panel_letter(ax, s: str) -> None:
    ax.text(-0.14, 1.04, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def fig_input_box() -> None:
    fine = load(SPARK / "p1a_fine.json")["records"]
    box = load(SPARK / "p1a_box.json")["records"]
    an = load(RES / "analysis.json")
    cr = an["diagnostics"]["a7_crossings"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), constrained_layout=True)
    for ax, arch, letter in ((axes[0], "N1", "a"), (axes[1], "N2", "b")):
        rs = [r for r in fine if r["arch"] == arch and r["found"]]
        sp = next(r for r in box if r["arch"] == arch)["species"]
        ok = [r for r in rs if r["a7_pass"]]
        bad = [r for r in rs if not r["a7_pass"]]
        jit = lambda r: r["ks"] + 0.035 * r["kt"] + 0.012 * r["kh"]  # noqa: E731
        ax.scatter([jit(r) for r in ok], [r["M_U_GeV"] / 1e16 for r in ok], s=2.5, color=BLUE, lw=0, label="passes A7 criteria")
        ax.scatter([jit(r) for r in bad], [r["M_U_GeV"] / 1e16 for r in bad], s=2.5, color=VERMIL, lw=0, label="fails a criterion")
        ax.axhline(sp["ceiling_100p5_GeV"] / 1e16, color=PURPLE, lw=0.9, ls="--", label=r"species ceiling ($\alpha$ = 100.5)")
        ax.axhline(1.11, color=GREEN, lw=0.9, ls=":", label="fixed proton floor 1.11e16 GeV")
        ax.axvspan(-2.25, 2.25, color=GREY, alpha=0.12, lw=0, label="decision box (2 sigma)")
        if arch == "N2":
            ax.axvline(cr["N2_alpha_s_offset_sigma_at_ceiling"], color=VERMIL, lw=0.7, ls="-.")
            ax.text(cr["N2_alpha_s_offset_sigma_at_ceiling"] - 0.08, 1.35,
                    f"crossing at {cr['N2_alpha_s_offset_sigma_at_ceiling']:+.2f} sigma", rotation=90,
                    fontsize=6, ha="right", va="bottom", color=VERMIL)
        else:
            ax.axvline(cr["N1_alpha_s_offset_sigma_at_floor"], color=VERMIL, lw=0.7, ls="-.")
            ax.text(cr["N1_alpha_s_offset_sigma_at_floor"] + 0.08, 2.4,
                    f"crossing at {cr['N1_alpha_s_offset_sigma_at_floor']:+.2f} sigma", rotation=90,
                    fontsize=6, ha="left", va="bottom", color=VERMIL)
        ax.set_xlabel(r"$\alpha_s(M_Z)$ offset (units of $\sigma$ = 0.0009)")
        ax.set_ylabel(r"$M_U$ ($10^{16}$ GeV), $M_{VL}$ re-solved")
        ax.set_xlim(-3.3, 3.3)
        ax.set_ylim(0.9, 4.7)
        ax.text(0.02, 0.97, f"C1a_{arch}: {len(ok)} pass, {len(bad)} fail of {len(rs)}", transform=ax.transAxes,
                va="top", fontsize=6.5)
        panel_letter(ax, letter)
    axes[1].legend(loc="upper left", bbox_to_anchor=(0.0, 0.92), frameon=False, markerscale=3)
    save(fig, "fig1_input_box_MU_vs_alpha_s")


def fig_flavon_map() -> None:
    recs = load(SPARK / "p1e_flavon.json")["records"]
    grid = [r for r in recs if r["label"] == "grid"]
    vevs = sorted({r["vev_GeV"] for r in grid})
    lsg = sorted({r["lambda_sigma"] for r in grid})
    fig, ax = plt.subplots(figsize=(3.5, 3.6), constrained_layout=True)
    colors = {"stable": BLUE, "pert": ORANGE, "nonpert": "#DDDDDD"}
    lv = [math.log10(v) for v in vevs]
    ll = [math.log10(v) for v in lsg]
    dv = (lv[1] - lv[0]) / 2.0
    dl = (ll[1] - ll[0]) / 2.0
    for r in grid:
        key = "stable" if r["stable_and_perturbative"] else ("pert" if r["perturbative_to_MP"] else "nonpert")
        x, y = math.log10(r["lambda_sigma"]), math.log10(r["vev_GeV"])
        ax.add_patch(plt.Rectangle((x - dl, y - dv), 2 * dl, 2 * dv, color=colors[key], lw=0))
    for lab, mk, txt in (("literal_w47", "X", "W47 literal <sigma> = 3e11"), ("radial_reading", "D", "radial reading 7.5e11")):
        r = next(q for q in recs if q["label"] == lab)
        ax.plot(math.log10(r["lambda_sigma"]), math.log10(r["vev_GeV"]), mk, color=VERMIL, ms=5, mec="black", mew=0.4)
        ax.annotate(txt, (math.log10(r["lambda_sigma"]), math.log10(r["vev_GeV"])), xytext=(4, 2),
                    textcoords="offset points", fontsize=6)
    ax.set_xlim(ll[0] - dl, ll[-1] + dl)
    ax.set_ylim(lv[0] - dv, lv[-1] + dv)
    ax.set_xlabel(r"log$_{10}$ $\lambda_\sigma$ at threshold")
    ax.set_ylabel(r"log$_{10}$ <$\sigma$> (GeV), $h_i$ = $M_i$ / <$\sigma$>")
    ax.legend(handles=[Patch(color=BLUE, label="perturbative and stable to M_P"),
                       Patch(color=ORANGE, label="perturbative, flavon potential unstable"),
                       Patch(color="#DDDDDD", label="nonperturbative below M_P")],
              loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False, fontsize=6, ncol=1)
    save(fig, "fig2_flavon_sector_map")


def fig_decay_yukawa() -> None:
    dec = load(SPARK / "p1c_decay.json")
    fig, ax = plt.subplots(figsize=(3.5, 2.7), constrained_layout=True)
    styles = {("N1", 0): (BLUE, "-"), ("N1", 2): (BLUE, "--"), ("N2", 0): (ORANGE, "-"), ("N2", 2): (ORANGE, "--")}
    for (arch, kt), (c, ls) in styles.items():
        rs = sorted([r for r in dec["records"] if r["arch"] == arch and r["kt"] == kt and r["y"] > 0 and r.get("found")],
                    key=lambda r: r["y"])
        ax.plot([r["y"] for r in rs], [r["lH_at_MP"] if r["lH_at_MP"] is not None else float("nan") for r in rs],
                ls=ls, color=c, marker="o", ms=2, label=f"C1a_{arch}, m_t {'+2 sigma' if kt else 'central'}")
    for b in dec["boundaries"]:
        ax.axvline(b["y_first_fail"], color=GREY, lw=0.5, ls=":")
    ax.axvspan(1e-8, 1e-2, color=GREEN, alpha=0.10, lw=0, label="A7 window (y <= 1e-2)")
    ax.axhline(0.0, color="black", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("decay Yukawa y (q3 H D_R and Q H~ t_R)")
    ax.set_ylabel(r"$\lambda_H(M_P)$, $M_{VL}$ re-solved")
    ax.set_ylim(-0.6, 0.09)
    ax.legend(loc="lower left", frameon=False)
    save(fig, "fig3_decay_yukawa_scan")


def fig_boltzmann() -> None:
    bm = load(SPARK / "p2_benchmarks.json")["boltz_selftest"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9), constrained_layout=True)
    ax = axes[0]
    rows = [("N1", bm["n1"], "at_w47_sin_delta_star"), ("N2", bm["n2"], "at_w47_z13_im_star")]
    for i, (arch, rec, key) in enumerate(rows):
        printed = rec["standard"]["w47_printed"]["eta_B"]
        w47v = rec["w47"][key]["eta_B"]
        std = rec["standard"][key]["eta_B"]
        ax.plot([i - 0.15], [printed], "s", color=GREY, ms=5, label="W47 printed" if i == 0 else None)
        ax.plot([i], [w47v], "o", color=ORANGE, ms=5, label="W48 network, W47 factors" if i == 0 else None)
        ax.plot([i + 0.15], [std], "D", color=BLUE, ms=5, label="W48 network, literature normalisation" if i == 0 else None)
    ax.axhspan(6.08e-10, 6.16e-10, color=GREEN, alpha=0.25, lw=0, label="A6 window")
    ax.set_yscale("log")
    ax.set_xticks([0, 1], ["C1a_N1 (Dirac)", "C1a_N2 (thermal N_1)"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel(r"$\eta_B$ at W47's benchmark point")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), frameon=False, ncol=2)
    panel_letter(ax, "a")
    ax = axes[1]
    n1 = bm["n1"]
    vals = [n1["standard"]["w47_printed"]["Delta_Neff"], n1["w47"]["Delta_Neff_at_sin_delta_star"],
            n1["standard"]["Delta_Neff_at_sin_delta_star"]]
    cap = n1["standard"]["at_w47_sin_delta_star"]["Delta_Neff_full_thermal_cap"]
    ax.bar([0, 1, 2], vals, color=[GREY, ORANGE, BLUE], width=0.6)
    ax.axhline(cap, color=VERMIL, ls="--", lw=0.8)
    ax.text(2.35, cap, "one fully thermal nu_R", fontsize=6, va="bottom", ha="right", color=VERMIL)
    ax.set_xticks([0, 1, 2], ["W47 printed", "W47 factors", "literature"])
    ax.set_ylabel(r"C1a_N1 $\Delta N_{eff}$ at W47's $\sin\delta$")
    panel_letter(ax, "b")
    save(fig, "fig4_boltzmann_benchmarks")


def fig_triggers() -> None:
    v = load(RES / "verdict.json")
    trig = list(v["refute_triggers"].items()) + sorted(v["amend_triggers"].items(), key=lambda kv: int(kv[0].split("_")[0][1:]))
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.3), constrained_layout=True, gridspec_kw={"width_ratios": [1.15, 1.0]})
    ax = axes[0]
    for i, (k, val) in enumerate(trig):
        y = len(trig) - 1 - i
        ax.add_patch(plt.Rectangle((0, y - 0.4), 1, 0.8, color=VERMIL if val else "#E8E8E8", lw=0))
        ax.text(0.5, y, "fired" if val else "not fired", ha="center", va="center", fontsize=6,
                color="white" if val else "black")
        ax.text(-0.05, y, k.replace("_", " "), ha="right", va="center", fontsize=6)
    ax.set_xlim(-2.9, 1.05)
    ax.set_ylim(-0.6, len(trig) - 0.4)
    ax.axis("off")
    ax.text(-0.9, len(trig) - 0.2, f"Frozen W48 reducer: {v['label']}", fontsize=7.5, fontweight="bold", ha="center")
    panel_letter(ax, "a")
    ax = axes[1]
    order = ["F0", "F1", "F2", "F3", "F123"]
    dorder = ["F1_strict_N2_full_flow_unification", "F2_name_faithful", "F123_name_faithful",
              "F2_radial_vev_reading", "F123_radial_vev_reading"]
    labs = [(k, v["w47_labels"][k]) for k in order] + [(k, v["diagnostic_w47_labels"][k]) for k in dorder]
    full = load(RES / "analysis.json")["frozen_w47_label"]
    for i, (k, lab) in enumerate(labs):
        y = len(labs) - 1 - i
        good = lab == full
        ax.add_patch(plt.Rectangle((0, y - 0.4), 1, 0.8, color=BLUE if good else VERMIL, lw=0))
        ax.text(0.5, y, "FULL (unchanged)" if good else lab.split("_")[0] + " (flipped)", ha="center", va="center",
                fontsize=6, color="white")
        tag = k.replace("_", " ")
        if i >= len(v["w47_labels"]):
            tag = "diag: " + tag
        ax.text(-0.05, y, tag, ha="right", va="center", fontsize=6)
    ax.set_xlim(-1.9, 1.05)
    ax.set_ylim(-0.6, len(labs) - 0.4)
    ax.axis("off")
    ax.text(-0.45, len(labs) - 0.2, "W47 reducer per repair set", fontsize=7.5, fontweight="bold", ha="center")
    panel_letter(ax, "b")
    save(fig, "fig5_triggers_and_w47_labels")


def main() -> int:
    fig_input_box()
    fig_flavon_map()
    fig_decay_yukawa()
    fig_boltzmann()
    fig_triggers()
    print("figures written:", sorted(p.name for p in FIG.iterdir()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
