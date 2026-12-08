"""Figures for W42-INV2 (Arial only, no mathtext, PDF and 300-dpi PNG).

Every plotted number is read from results/*.json; nothing is recomputed here.
fig1: probe defect and IR leak against horizon area for 2A, 2B, 2C and the controls.
fig2: Theorem A floor, ||D||_rho >= ||L||_rho, in the Bisognano-Wichmann states of every numeric rung.
fig3: corner area law and sewing positivity (compact SU(2)_k corner; twisted form as diagnostic).
fig4: 2C state dependence: no-signaling under the reduced-state rule and the scalar-stress test.
"""
from __future__ import annotations

import math

import common as C  # noqa: E402
import numpy as np

COL = {"2A": "#D55E00", "2B": "#0072B2", "2C": "#009E73", "stat": "#E69F00", "ref": "#555555"}
FLOOR = 3e-17  # exact zeros are drawn on this line (hollow markers)
ZERO_BAND = 1e-14  # values below this are rounding-level zeros


def load():
    return {name: C.read_json(C.RESULTS / f"{name}.json")
            for name in ("s1_inv2a", "s2_inv2b", "s3_inv2c", "s4_corner")}


def clip(values):
    return [max(float(v), FLOOR) for v in values]


def zero_band(ax):
    ax.axhspan(FLOOR / 3, ZERO_BAND, color="#DDDDDD", linewidth=0, zorder=0)
    ax.text(0.985, 0.035, "rounding-level zero (below 1e-14)", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.5, color=COL["ref"])


def panel_label(ax, letter):
    ax.text(-0.13, 1.02, letter, transform=ax.transAxes, fontsize=8.5, fontweight="bold", va="bottom")


def area_axis(ax, areas):
    ax.set_xscale("log", base=2)
    ax.set_xticks(areas)
    ax.set_xticklabels([str(a) if i % 2 == 0 else "" for i, a in enumerate(areas)])
    ax.minorticks_off()
    ax.set_xlabel("Horizon area A (Planck units)")


def fig1(plt, data):
    s1, s2, s3 = data["s1_inv2a"], data["s2_inv2b"], data["s3_inv2c"]
    areas = [r["area"] for r in s1["rows"]]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.75))
    ax = axes[0]
    zero_band(ax)
    ax.axhline(C.B_EXACT, color=COL["ref"], linestyle="--", linewidth=0.8, zorder=1)
    ax.text(areas[0], C.B_EXACT * 1.9, "static wall 5 sqrt(109)/7 = 7.457 (dashed)",
            fontsize=5.5, color=COL["ref"], va="bottom")
    a_probe = [r["probe_op"] for r in s1["rows"]]
    ax.plot(areas, clip(a_probe), color=COL["2A"], marker="o", markersize=6.0, markerfacecolor="white",
            zorder=2, label="2A, probe at its own ceiling")
    ax.plot(areas, [r["k_probe_stationary"] for r in s1["rows"]], color=COL["stat"], marker="s",
            markersize=3.0, linewidth=0.8, zorder=3, label="2A, stationary KMS state")
    ax.plot(areas, [r["probe_op"] for r in s2["rows"]], color=COL["2B"], marker="^",
            label="2B, level k = A/4")
    ax.plot(areas, [r["probe_analytic"] for r in s2["rows"]], color=COL["2B"], linewidth=0.5, linestyle="-")
    ax.plot(areas, clip(r["probe_op"] for r in s3["rows"]), color=COL["2C"], marker="D", markersize=2.6,
            linewidth=0.8, zorder=4, label="2C, state-dependent code")
    ax.set_yscale("log")
    ax.set_ylim(FLOOR / 3, 3e2)
    C.plain_log_axis(ax, "y")
    area_axis(ax, areas)
    ax.set_ylabel("Probe defect ||D psi|| (dimensionless)")
    ax.legend(loc="center left", bbox_to_anchor=(0.12, 0.42), frameon=False, fontsize=5.5)
    panel_label(ax, "a")

    ax = axes[1]
    zero_band(ax)
    ax.axhline(1e-3, color=COL["ref"], linestyle="--", linewidth=0.8)
    ax.text(areas[-1], 1.6e-3, "IR_CLEAN threshold 1e-3", fontsize=5.5, color=COL["ref"], ha="right", va="bottom")
    ax.plot(areas, [r["ir_leak"] for r in s1["rows"]], color=COL["2A"], marker="o", markersize=6.0, zorder=2,
            label="2A dynamical ceiling")
    ax.plot(areas, clip(r["C0_static_brown_york_ir_leak"] for r in s1["rows"]), color=COL["ref"], marker="x",
            linestyle=":", zorder=3, label="C0 static ceiling n_F(A)")
    ax.plot(areas, [r["ir_leak"] for r in s2["rows"]], color=COL["2B"], marker="^", label="2B")
    ax.plot(areas, [r["ir_analytic"] for r in s2["rows"]], color=COL["2B"], linewidth=0.5)
    ax.plot(areas, clip(r["ir_leak"] for r in s3["rows"]), color=COL["2C"], marker="D", markersize=2.6,
            linewidth=0.8, zorder=4, label="2C, own code")
    ax.plot(areas, [r["ir_leak_fixed_code"] for r in s3["rows"]], color=COL["2C"], marker="D", markersize=2.6,
            markerfacecolor="white", linestyle="--", linewidth=0.7, zorder=4, label="2C, probe's code")
    ax.set_yscale("log")
    ax.set_ylim(FLOOR / 3, 3e2)
    C.plain_log_axis(ax, "y")
    area_axis(ax, areas)
    ax.set_ylabel("IR leak E = max ||D phi|| (dimensionless)")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.36), frameon=False, fontsize=5.5)
    panel_label(ax, "b")
    fig.tight_layout(w_pad=2.0)
    return fig


def bw_points(data):
    s1, s2, s3 = data["s1_inv2a"], data["s2_inv2b"], data["s3_inv2c"]
    pts = {"2A": {"single": [(r["bw"]["l_rms"], r["bw"]["k_bw"], r["bw"]["dim"]) for r in s1["bw_single"]],
                  "two": [(r["bw"]["l_rms"], r["bw"]["k_bw"], r["bw"]["dim"]) for r in s1["bw_two"]]},
           "2B": {"single": [(r["l_rms"], r["k_bw"], r["dim"]) for r in s2["bw_single"]],
                  "two": [(r["l_rms"], r["k_bw"], r["dim"]) for r in s2["bw_two"]]},
           "2C": {"single": [(r["l_rms"], r["k_bw"], r["dim"]) for r in s3["bw_single"]],
                  "two": [(r["l_rms"], r["k_bw"], r["dim"]) for r in s3["bw_two"]]}}
    return pts


def fig2(plt, data):
    pts = bw_points(data)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.75))
    ax = axes[0]
    top = 24.0
    ax.fill_between([0, top], [0, 0], [0, top], color="#EEEEEE", linewidth=0, zorder=0)
    ax.plot([0, top], [0, top], color=COL["ref"], linewidth=0.8)
    ax.axvline(1.0, color=COL["ref"], linestyle=":", linewidth=0.8)
    ax.text(17.5, 11.0, "excluded by Theorem A:\n||D|| < ||L|| impossible", fontsize=5.5, color=COL["ref"],
            ha="center")
    ax.text(1.25, 21.0, "single spin-2 floor\n||L_z|| >= 1", fontsize=5.5, color=COL["ref"], va="top")
    markers = {"2A": "o", "2B": "^", "2C": "D"}
    for inv in ("2A", "2B", "2C"):
        single = pts[inv]["single"]
        two = pts[inv]["two"]
        ax.scatter([p[0] for p in single], [p[1] for p in single], color=COL[inv], marker=markers[inv], s=14,
                   label=f"{inv} single graviton", zorder=3)
        ax.scatter([p[0] for p in two], [p[1] for p in two], facecolor="white", edgecolor=COL[inv],
                   marker=markers[inv], s=14, linewidth=0.8, label=f"{inv} two gravitons", zorder=3)
    ax.set_xlim(0, top)
    ax.set_ylim(0, top)
    ax.set_xlabel("||L_z|| in the BW state (dimensionless)")
    ax.set_ylabel("KMS defect ||D|| in the BW state (dimensionless)")
    leg = ax.legend(loc="lower right", frameon=True, fontsize=5.5, ncol=2, borderpad=0.5)
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_edgecolor("white")
    panel_label(ax, "a")

    ax = axes[1]
    for inv in ("2A", "2B", "2C"):
        for kind, face in (("single", None), ("two", "white")):
            series = sorted(pts[inv][kind], key=lambda p: p[2])
            ax.plot([p[2] for p in series], [p[1] for p in series], color=COL[inv], marker=markers[inv],
                    markerfacecolor=face if face else COL[inv], linestyle="-" if kind == "single" else "--",
                    linewidth=0.8, label=f"{inv} {'single' if kind == 'single' else 'two'}")
    ax.set_xscale("log")
    C.plain_log_axis(ax, "x")
    ax.set_ylim(0, 24)
    ax.set_xlabel("Hilbert-space dimension of the numeric rung")
    ax.set_ylabel("KMS defect ||D|| in the BW state (dimensionless)")
    ax.text(0.03, 0.96, "wall criterion needs ||D|| <= 1e-3 at the top rung", transform=ax.transAxes,
            fontsize=5.5, color=COL["ref"], va="top")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.9), frameon=False, fontsize=5.5, ncol=2)
    panel_label(ax, "b")
    fig.tight_layout(w_pad=2.0)
    return fig


def fig3(plt, data):
    s4 = data["s4_corner"]
    areas = [r["area"] for r in s4["area"]]
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.45))
    ax = axes[0]
    corner = [r["log_paths_verlinde"] for r in s4["area"]]
    guide = [corner[-1] * a / areas[-1] for a in areas]
    ax.plot(areas, guide, color=COL["ref"], linestyle=":", linewidth=0.8, label="slope 1 guide")
    ax.plot(areas, corner, color=COL["ref"], marker="x", label=f"corner only (alpha {s4['corner_only_alpha_local_top']:.4f})")
    markers = {"2A": "o", "2B": "^", "2C": "D"}
    for inv in ("2A", "2B", "2C"):
        ax.plot(areas, s4["S_tot"][inv], color=COL[inv], marker=markers[inv], markersize=2.6, linewidth=0.7,
                markerfacecolor="white", label=f"{inv} total (alpha {s4['alpha_local_top'][inv]:.4f})")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_xticks(areas)
    ax.set_xticklabels([str(a) if i % 3 == 0 else "" for i, a in enumerate(areas)])
    ax.minorticks_off()
    ax.set_xlabel("Horizon area A (Planck units)")
    ax.set_ylabel("Entropy S_tot (nats)")
    ax.legend(loc="upper left", frameon=False, fontsize=5.2)
    panel_label(ax, "a")

    ax = axes[1]
    top = s4["sewing"][-1]
    low = s4["sewing"][0]
    for row, style, name in ((low, "--", f"A = {low['area']}"), (top, "-", f"A = {top['area']}")):
        pts = [(g["points"], g["min_rel_eig"]) for g in row["gram"]]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=COL["2B"], linestyle=style, marker="o",
                markersize=2.6, linewidth=0.8, label=f"compact SU(2)_k, {name}")
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_xticks(list(range(2, 15, 2)))
    ax.set_xlabel("Interface points n")
    ax.set_ylabel("Smallest Gram eigenvalue / largest")
    ax.text(0.97, 0.97, f"ghosts: {s4['gate_common']['sew_ghosts_total']} at every area", transform=ax.transAxes,
            ha="right", va="top", fontsize=5.5, color=COL["ref"])
    ax.legend(loc="lower left", frameon=False, fontsize=5.2)
    panel_label(ax, "b")

    ax = axes[2]
    tw = s4["twisted_noncompact_2B_diagnostic"][-1]["ghosts_by_points"]
    ns = sorted(int(n) for n in tw)
    ax.bar(ns, [tw[str(n)] for n in ns], color=COL["ref"], width=0.7, label="twisted loop value -[2]_q")
    ax.bar(ns, [0 for _ in ns], color=COL["2B"], width=0.7, label="compact loop value [2]_q (0 ghosts)")
    for n in ns:
        if tw[str(n)] > 0:
            ax.text(n, tw[str(n)] * 1.15, str(tw[str(n)]), ha="center", va="bottom", fontsize=5.2)
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_ylim(0, 2000)
    ax.set_yticks([0, 1, 10, 100, 1000])
    ax.set_yticklabels(["0", "1", "10", "100", "1000"])
    ax.minorticks_off()
    ax.set_xticks(list(range(2, 15, 2)))
    ax.set_xlabel("Interface points n")
    ax.set_ylabel("Negative-norm states (count)")
    ax.legend(loc="upper left", frameon=False, fontsize=5.2)
    panel_label(ax, "c")
    fig.tight_layout(w_pad=1.6)
    return fig


def fig4(plt, data):
    s3 = data["s3_inv2c"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6))
    ax = axes[0]
    sig = s3["signaling"]
    x = np.arange(len(sig))
    red = [r["reduced_state"]["max_abs"] for r in sig]
    branch = [r["branch_wise"]["max_abs"] for r in sig]
    ax.axhline(1e-12, color=COL["ref"], linestyle="--", linewidth=0.8, label="NO_SIGNAL threshold 1e-12")
    ax.scatter(x, branch, color=COL["ref"], marker="x", s=22, label="branch-wise rule (diagnostic)", zorder=3)
    ax.scatter(x, red, color=COL["2C"], marker="D", s=14, label="reduced-state rule (declared)", zorder=3)
    ax.set_yscale("log")
    ax.set_ylim(1e-40, 1e5)
    C.plain_log_axis(ax, "y")
    ax.set_xlim(-0.6, len(sig) - 0.4)
    ax.set_xticks(x)
    ax.set_xticklabels([f"l={r['l']}\np={r['p']}" for r in sig])
    ax.set_xlabel("Code budget l and Alice's weight p")
    ax.set_ylabel("Max change of Alice's <W> (dimensionless)")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.40), frameon=False, fontsize=5.5)
    panel_label(ax, "a")

    ax = axes[1]
    ss = s3["scalar_stress"]
    lin = {round(r["q"], 6): -r["delta_S_gen_linear_scalar"] for r in ss["linear_scalar_rows"]}
    qs = sorted(lin)
    worst_mod = {}
    for r in ss["jump_rows"]:
        q = round(r["q"], 6)
        worst_mod[q] = max(worst_mod.get(q, 0.0), abs(r["delta_S_gen"]))
    ax.plot(qs, clip(worst_mod[q] for q in qs), color=COL["2C"], marker="D", markersize=3.0,
            label="2C modular area response, max over m")
    ax.plot([q for q in qs if lin[q] > 0], [lin[q] for q in qs if lin[q] > 0], color=COL["ref"], marker="x",
            label="stress-only linear response (W34-B): KL")
    ax.axhline(ss["scalar_same_stress_gap_nats"], color=COL["ref"], linestyle=":", linewidth=0.8)
    ax.text(0.95, ss["scalar_same_stress_gap_nats"] / 5.0, "same-stress coherent gap 0.1458 nats (W34-B)",
            fontsize=5.5, color=COL["ref"], va="top", ha="right")
    ax.axhspan(FLOOR / 3, ZERO_BAND, color="#DDDDDD", linewidth=0, zorder=0)
    ax.text(0.02, 0.10, "rounding-level zero; exact zeros on the lower edge", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=5.5, color=COL["ref"])
    ax.set_yscale("log")
    ax.set_ylim(FLOOR / 3, 1e2)
    C.plain_log_axis(ax, "y")
    ax.set_xlabel("Jump target q (reference p = 1/4)")
    ax.set_ylabel("|Delta S_gen| (nats)")
    ax.legend(loc="center right", frameon=False, fontsize=5.5)
    panel_label(ax, "b")
    fig.tight_layout(w_pad=2.0)
    return fig


def main() -> list:
    plt = C.setup_matplotlib()
    data = load()
    written = []
    for name, builder in (("fig1_probe_ir_vs_area", fig1), ("fig2_theorem_a_kms_floor", fig2),
                          ("fig3_corner_area_sewing", fig3), ("fig4_2c_signaling_scalar_stress", fig4)):
        fig = builder(plt, data)
        written += C.save_figure(fig, C.FIGURES / name)
        plt.close(fig)
    return written


if __name__ == "__main__":
    print(main())
    _ = math.pi
