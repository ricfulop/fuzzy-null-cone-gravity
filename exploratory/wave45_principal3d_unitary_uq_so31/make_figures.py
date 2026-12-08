"""Figures for W45-PRINCIPAL3D (Arial only, no mathtext, PDF + 300-dpi PNG).

Every plotted number is read from results/*.json. Writes figures/fig1..fig4 (.pdf and .png).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402
import verdict as V  # noqa: E402

BLUE, VERM, GREEN, ORANGE, SKY, PURPLE, GREY = ("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7",
                                                "#7F7F7F")
XTICKS = [128, 512, 2048, 8192, 32768]
WIDE = 7.0


def area_axis(ax):
    ax.set_xscale("log", base=2)
    C.plain_log2_axis(ax, "x", XTICKS)
    ax.set_xlim(100, 85000)
    ax.set_xlabel("Area A (Planck units)")


def panel_letter(ax, letter: str):
    ax.text(-0.16, 1.02, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def fit_line(ax, values, color, label_xy, text):
    n = V.THR["monotone_rungs"]
    s = V.scaling_slope(values)
    xs = C.AREAS[-n:]
    lx = [math.log(x) for x in xs]
    ly = [math.log(v) for v in values[-n:]]
    mx, my = sum(lx) / n, sum(ly) / n
    ax.plot(xs, [math.exp(my + s * (x - mx)) for x in lx], color=color, lw=0.8, ls="--")
    if text:
        ax.text(label_xy[0], label_xy[1], text.format(s=s), color=color, fontsize=6, transform=ax.transAxes)
    return s


def fig1(plt, s1: dict) -> list:
    """IR boost Hermiticity versus the W44 floor and the |q| = 1 diagnostic; P3D-B UV edge."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDE, 2.75))
    ax = axes[0]
    area = C.AREAS
    ua, ub = s1["designs"]["A"]["unitarity"], s1["designs"]["B"]["unitarity"]
    ax.plot(area, s1["w44_reference"]["ir_herm_lb_by_rung_A"], color="black", ls="--", lw=1.0,
            label="W44 finite modules: floor 2 max|a - b| = 8 (g x g)")
    a1 = s1["a1_diagnostic"]["two_herm_ir_by_rung"]
    ax.plot(area, a1, color=VERM, marker="^", label="|q| = 1 diagnostic: two-particle, IR")
    fit_line(ax, a1, VERM, (0.50, 0.63), "slope {s:.3f} (top 4 rungs)")
    ax.plot(area, ua["two_herm_by_rung"], color=BLUE, marker="s", mfc="white", ls="none",
            label="P3D-A: two-particle generators, full space")
    ax.plot(area, ua["ir_boost_two_by_rung"], color=BLUE, marker="s", ls="-", label="P3D-A: boost, two-particle IR")
    ax.plot(area, ua["ir_boost_single_by_rung"], color=BLUE, marker="o", ls=":", label="P3D-A: boost, single-particle IR")
    assert max(ub["single_herm_by_rung"] + ub["two_herm_by_rung"] + ub["ir_boost_single_by_rung"]
               + ub["ir_boost_two_by_rung"]) == 0.0
    ax.text(0.03, 0.21, "P3D-B: every Hermiticity defect exactly 0.0 (not drawn on the log axis)", fontsize=5.8,
            transform=ax.transAxes, color=GREEN)
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-17, 1e3)
    ax.set_ylabel("Hermiticity defect (operator norm)")
    area_axis(ax)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.58), frameon=False, fontsize=5.4)
    panel_letter(ax, "a")

    ax = axes[1]
    edge = s1["uv_edge_B"]["edge_norm_by_rung"]
    jmax = [2 + C.shells(a) for a in area]
    ax.plot(area, edge, color="black", lw=1.0, label="J (2J + 3) |C(J+1)|^2, exact (Lean-checked)")
    ax.plot(area, s1["designs"]["A"]["single_full_truncation_worst_by_rung"], color=BLUE, marker="s", mfc="white",
            ms=5.5, ls="none", label="P3D-A: worst defect on the full truncation")
    ax.plot(area, s1["designs"]["B"]["single_full_truncation_worst_by_rung"], color=GREEN, marker="o", ms=2.6,
            ls="none", zorder=4, label="P3D-B: worst defect on the full truncation")
    ax.plot(area, [j * j / 2.0 for j in jmax], color=GREY, ls=":", label="J^2/2 (J = top shell of g)")
    ax.text(0.04, 0.70, f"edge-law residual max {s1['uv_edge_B']['edge_law_residual_max']:.1e}\n"
                        f"P3D-B IR commutators: rounding (3.3e-15)", fontsize=6, transform=ax.transAxes)
    ax.set_ylabel("UV-edge commutator defect (operator norm)")
    area_axis(ax)
    ax.set_ylim(0, 160)
    ax.legend(loc="lower right", frameon=False, fontsize=5.6)
    panel_letter(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig1_unitarity_uv_edge")
    plt.close(fig)
    return out


def fig2(plt, s1: dict) -> list:
    """Worst IR commutator defects and convergence of the deformed pairs to their (pi/p)^2 laws."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDE, 2.9))
    ax = axes[0]
    area = C.AREAS
    ca, cb = s1["designs"]["A"]["comm15"], s1["designs"]["B"]["comm15"]
    s_single = V.scaling_slope(ca["single_worst_by_rung"])
    s_two = V.scaling_slope(ca["two_worst_by_rung"])
    ax.plot(area, ca["single_worst_by_rung"], color=BLUE, marker="o", ls="none",
            label=f"P3D-A single particle (slope {s_single:.3f}, top 4 rungs)")
    ax.plot(area, ca["two_worst_by_rung"], color=BLUE, marker="s", mfc="white", ls="none",
            label=f"P3D-A two particles (slope {s_two:.3f}, top 4 rungs)")
    fit_line(ax, ca["single_worst_by_rung"], BLUE, (0.0, 0.0), "")
    fit_line(ax, ca["two_worst_by_rung"], BLUE, (0.0, 0.0), "")
    ax.plot(area, ca["exact_pairs_two_by_rung"], color=ORANGE, marker="v", ls="-", lw=0.8,
            label="P3D-A eleven undeformed pairs, two particles")
    ax.plot(area, cb["single_worst_by_rung"], color=GREEN, marker="o", ls="-", lw=0.8, label="P3D-B single particle")
    ax.plot(area, cb["two_worst_by_rung"], color=GREEN, marker="s", mfc="white", ls="--", lw=0.8,
            label="P3D-B two particles")
    ax.axhline(V.THR["comm15_top_abs"], color=GREY, ls=":", lw=0.8, label="gate on the top rung (1e-3)")
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-17, 3)
    ax.set_ylabel("worst IR commutator defect (operator norm)")
    area_axis(ax)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.24), frameon=False, fontsize=5.3)
    panel_letter(ax, "a")

    ax = axes[1]
    dps = s1["designs"]["A"]["deformed_pair_series"]
    colors = {"f": BLUE, "g": VERM, "gf": GREEN, "gg": PURPLE}
    names = {"f": "f", "g": "g", "gf": "g x f", "gg": "g x g"}
    for part in ("f", "g", "gf", "gg"):
        dev = [max(abs(dps[part][pair][i] / dps[part + "_law"][pair][i] - 1.0)
                   for pair in ("KxKy", "LxLy", "LxKy", "LyKx")) for i in range(len(area))]
        sl = V.scaling_slope(dev)
        ax.plot(area, dev, color=colors[part], marker="o", ms=3.0, lw=0.8,
                label=f"{names[part]}: slope {sl:.2f} (top 4 rungs)")
    ax.text(0.03, 0.05, "law: (pi/p)^2 (L^3 - 3K^2 L - L)/6 for [Lx, Ly], [Kx, Ky];\n"
                        "(pi/p)^2 (3K L^2 - K^3 - K)/6 for [Lx, Ky], [Ly, Kx]", fontsize=5.6, transform=ax.transAxes)
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-10, 1)
    ax.set_ylabel("|measured / leading law - 1|, worst deformed pair")
    area_axis(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=5.4)
    panel_letter(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig2_comm15_scaling")
    plt.close(fig)
    return out


def fig3(plt, s2: dict) -> list:
    """Hopf layer of P3D-A: closure, R-matrix, QYBE, star compatibility, non-cocommutativity, R unitarity."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDE, 2.75))
    ax = axes[0]
    area = C.AREAS
    h = s2["designs"]["A"]["hopf"]
    ax.plot(area, h["closure_by_rung"], color=BLUE, marker="o", label="closure: 15 relations on Delta images")
    ax.plot(area, h["r_matrix_by_rung"], color=VERM, marker="s", label="R-matrix factor tests T1-T4")
    ax.plot(area, h["qybe_by_rung"], color=GREEN, marker="^", label="QYBE of R_A and R_B (f x f x f)")
    ax.plot(area, h["star_compat_by_rung"], color=PURPLE, marker="D", ms=2.8,
            label="Lorentz star compatibility, full space")
    ax.axhline(V.THR["hopf_rel"], color=GREY, ls=":", lw=0.8)
    ax.text(140, V.THR["hopf_rel"] * 2.0, "gate 1e-10", fontsize=5.6, color=GREY)
    ax.text(0.63, 0.45, f"coassociativity <= {h['coassociativity_max']:.1e}\n(f x f x f, g x f x f)\n"
                        f"P3D-B: closure {max(s2['designs']['B']['hopf']['closure_by_rung']):.1e},\n"
                        f"R = 1, Delta = Delta^op", fontsize=5.6, transform=ax.transAxes)
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-17, 1)
    ax.set_ylabel("residual on IR states (relative)")
    area_axis(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=5.4)
    panel_letter(ax, "a")

    ax = axes[1]
    nonco = s2["designs"]["A"]["noncocommutative_by_rung"]
    ax.plot(area, nonco, color=BLUE, marker="o", label="||Delta - Delta^op|| on g x g IR states")
    fit_line(ax, nonco, BLUE, (0.45, 0.80), "slope {s:.3f}: O(1/p)")
    diag = s2["designs"]["A"]["r_unitarity_diagnostic"]
    ax.plot([r["area"] for r in diag], [r["r_dagger_r_minus_1_ir"] for r in diag], color=GREEN, marker="^",
            ls=":", label="||R^dagger R - 1|| on IR states (dense, 4 shells, 3 rungs)")
    ax.plot([r["area"] for r in diag], [r["r_dagger_r_minus_1"] for r in diag], color=ORANGE, marker="v",
            ls=":", label="||R^dagger R - 1|| on the full truncation (3 rungs)")
    ax.set_yscale("log")
    C.plain_log_axis(ax, "y")
    ax.set_ylim(1e-16, 1e3)
    ax.set_ylabel("operator norm")
    area_axis(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=5.4)
    panel_letter(ax, "b")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig3_hopf_layer")
    plt.close(fig)
    return out


def fig4(plt, s3: dict, s4: dict) -> list:
    """Outgoing-sign sewing, charged gff norm, area law and Theorem A."""
    fig, axes = plt.subplots(2, 2, figsize=(WIDE, 5.2))
    ax = axes[0][0]
    rows = s3["designs"]["B"]["sewing"]["rungs"][-1]["f_rows"]
    ns = sorted({r["n"] for r in rows})
    inh = [sum(r["inherited_ghosts"] for r in rows if r["n"] == n) for n in ns]
    outg = [sum(r["outgoing_ghosts"] for r in rows if r["n"] == n) for n in ns]
    dims = [sum(r["dim"] for r in rows if r["n"] == n) for n in ns]
    ax.bar(ns, [i / d for i, d in zip(inh, dims)], width=0.6, color=VERM,
           label="inherited sign rev(n): negative-definite share")
    ax.plot(ns, [o / d for o, d in zip(outg, dims)], color=BLUE, marker="D", ms=3.2, ls="none",
            label="outgoing sign rev(n) rev(t): ghost share")
    ax.text(0.03, 0.70, f"inherited: {sum(inh)} of {sum(dims)} link states are ghosts\n"
                        f"(21 sectors, exactly those with t mod 4 in {{2, 3}})\n"
                        f"outgoing: {sum(outg)} ghosts in {len(rows)} sectors and 255 doubled sectors",
            fontsize=5.8, transform=ax.transAxes)
    ax.set_ylim(-0.03, 1.0)
    ax.set_xticks(ns)
    ax.set_xlabel("number of Fermi strands n (all through-line sectors t)")
    ax.set_ylabel("fraction of link states that are ghosts")
    ax.legend(loc="upper left", frameon=False, fontsize=5.4)
    panel_letter(ax, "a")

    ax = axes[0][1]
    area = C.AREAS
    na = [r["charged_gff"]["norm"] for r in s3["designs"]["A"]["sewing"]["rungs"]]
    ex = [r["charged_gff"]["norm_exact"] for r in s3["designs"]["A"]["sewing"]["rungs"]]
    ax.plot(area, na, color=BLUE, marker="o", ls="none", label="P3D-A: v^T G v, outgoing sign (rank 1)")
    ax.plot(area, ex, color=BLUE, lw=0.8, label="[5]_q/[3]_q at q = exp(-pi/p)")
    ax.axhline(5.0 / 3.0, color=GREEN, ls="--", lw=0.9, label="P3D-B: 5/3")
    ax.text(0.30, 0.55, "0 outgoing ghosts at every rung; the inherited sign\nrev(2) = -1 makes this sector one ghost",
            fontsize=5.8, transform=ax.transAxes)
    ax.set_ylabel("charged g f f norm")
    area_axis(ax)
    ax.legend(loc="upper right", frameon=False, fontsize=5.4)
    panel_letter(ax, "b")

    ax = axes[1][0]
    alpha = s3["designs"]["A"]["area"]["alpha_local_series"]
    xa = area[1:]
    ax.fill_between([100, 85000], 1 - V.THR["alpha_abs"], 1 + V.THR["alpha_abs"], color="#E8E8E8", lw=0,
                    label="gate |alpha - 1| <= 0.01 at the top rung")
    ax.plot(xa, alpha, color=BLUE, marker="o", label="local area exponent alpha (both designs)")
    ax.axhline(1.0, color="black", lw=0.6)
    ax.text(0.30, 0.10, f"alpha at A = 65536: {alpha[-1]:.4f}\nsubdivision deviation: 0 nats (exact integers)",
            fontsize=5.8, transform=ax.transAxes)
    ax.set_ylabel("alpha_local = d log S / d log A")
    area_axis(ax)
    ax.set_ylim(0.85, 1.07)
    ax.legend(loc="upper right", frameon=False, fontsize=5.4)
    panel_letter(ax, "c")

    ax = axes[1][1]
    for d, color, marker, ms in (("B", GREEN, "s", 4.2), ("A", BLUE, "o", 1.6)):
        rows4 = s4["designs"][d]["single_rows"] + s4["designs"][d]["two_rows"]
        ax.plot([r["l_norm"] for r in rows4], [r["d_norm"] for r in rows4], color=color, marker=marker, ls="none",
                ms=ms, mfc="white" if d == "B" else color,
                label=f"P3D-{d}: {len(rows4)} instances, 3 boosts x 2 rotations")
    ga, gb = s4["designs"]["A"], s4["designs"]["B"]
    ax.text(0.40, 0.08, f"identity residual max: A {ga['gated']['identity_residual_max']:.1e}, "
                        f"B {gb['gated']['identity_residual_max']:.1e}\n"
                        f"min ||D|| / ||L_b||: A {ga['min_d_over_l']:.3f}, B {gb['min_d_over_l']:.3f}",
            fontsize=5.6, transform=ax.transAxes)
    lo, hi = 1, 100
    ax.plot([lo, hi], [lo, hi], color="black", lw=0.7, label="||D|| = ||L_b|| (Theorem A bound)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    C.plain_log_axis(ax, "x")
    C.plain_log_axis(ax, "y")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("||L_b||_rho")
    ax.set_ylabel("||D||_rho, D = [K_a, Y] + i L_b")
    ax.legend(loc="upper left", frameon=False, fontsize=5.4)
    panel_letter(ax, "d")
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig4_chirality_sewing_area_theorem_a")
    plt.close(fig)
    return out


def main() -> list:
    plt = C.setup_matplotlib()
    s1 = C.read_json(C.RESULTS / "s1_unitarity_comm15.json")
    s2 = C.read_json(C.RESULTS / "s2_hopf.json")
    s3 = C.read_json(C.RESULTS / "s3_chirality_sewing_area.json")
    s4 = C.read_json(C.RESULTS / "s4_theorem_a.json")
    written = fig1(plt, s1) + fig2(plt, s1) + fig3(plt, s2) + fig4(plt, s3, s4)
    return written


if __name__ == "__main__":
    print(main())
