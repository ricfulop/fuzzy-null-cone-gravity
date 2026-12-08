"""Figures for W43-FUSION-B (Arial only, no mathtext, PDF + 300-dpi PNG), read from results/*.json.

fig1_b1_hopf_defect_scaling   commutator defect against area: genuine Hopf (H), primitive (U), 2B q-GN (G)
fig2_b1_sewing_area           naive versus Koszul-graded fermion Grams, mixed graviton + fermion Grams, alpha_loc
fig3_b1_theorem_a             ||D||_rho, ||L||_rho and helicity floors on the Hopf physical sectors; residuals
fig4_b2_spectral              B2 IR log, ghost interlacing at A = 128, ghost counts, unitary diagnostic W'
"""
from __future__ import annotations

import json

import common as C  # noqa: E402
import numpy as np
import verdict as V
from matplotlib.ticker import FuncFormatter, NullFormatter

DESIGN = json.loads((C.HERE / "design_gate.json").read_text(encoding="utf-8"))
THR = DESIGN["thresholds"]
AREAS = DESIGN["scales"]["areas_planck"]

BLUE, ORANGE, GREEN, RED, PURPLE, GREY, BROWN = ("#1f77b4", "#e8710a", "#2ca02c", "#d62728", "#7b4fa0", "#7f7f7f",
                                                 "#8c564b")


def _slope_label(name: str, values: list) -> str:
    s = V.scaling_slope([float(v) for v in values])
    return f"{name} (slope {s:.2f})"


def fig1(plt, s1: dict) -> list:
    rows = s1["rows"]
    a = [r["area"] for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
    ax = axes[0]
    series = [("H probe, 2 gravitons M = 5", "H_probe", BLUE, "o", "-"),
              ("H IR max (M = 4 lowest pair)", "H_ir", BLUE, "s", "--"),
              ("H graviton + Weyl, M = 5/2", "H_gf", GREEN, "^", "-"),
              ("U primitive probe", "U_probe", ORANGE, "D", "-"),
              ("G 2B q-GN probe", "G_probe", PURPLE, "v", "-"),
              ("G 2B q-GN IR max", "G_ir", PURPLE, "<", "--")]
    for name, key, color, marker, ls in series:
        vals = [r[key] for r in rows]
        ax.loglog(a, vals, ls, color=color, marker=marker, label=_slope_label(name, vals), markersize=3)
    ax.axhline(THR["probe_top_abs"], color=GREY, lw=0.7, ls=":")
    ax.text(a[0], THR["probe_top_abs"] * 1.4, "gate at top area: 1e-3", color=GREY, fontsize=5.5)
    ax.set_xlabel("area A (Planck units), level k = A/4")
    ax.set_ylabel("||([Kx, Ky] + i Lz) psi||")
    ax.set_title("(a) Two-particle defect at the primary level")
    C.plain_log_axis(ax, "y")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="lower left", frameon=False, fontsize=5.2)
    ax = axes[1]
    series2 = [("H probe at k = floor(sqrt A)", "H_probe_secondary", BLUE, "o", "-"),
               ("H IR at k = floor(sqrt A)", "H_ir_secondary", BLUE, "s", "--"),
               ("first action ||Delta(K) psi - K_prim psi||", "first_action_delta", RED, "D", "-"),
               ("naive Hermiticity ||(Delta Kx - h.c.) psi||", "naive_hermiticity_defect", BROWN, "^", "-")]
    for name, key, color, marker, ls in series2:
        vals = [r[key] for r in rows]
        ax.loglog(a, vals, ls, color=color, marker=marker, label=_slope_label(name, vals), markersize=3)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("norm")
    ax.set_title("(b) Secondary level and O(1/p) Hopf diagnostics")
    C.plain_log_axis(ax, "y")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="lower left", frameon=False, fontsize=5.2)
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig1_b1_hopf_defect_scaling")
    plt.close(fig)
    return out


def fig2(plt, s2: dict) -> list:
    top = s2["sewing"][-1]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    ax = axes[0]
    ns = [g["points"] for g in top["grams"]]
    naive = [g["f_naive"]["ghosts"] for g in top["grams"]]
    graded = [g["f_graded"]["ghosts"] for g in top["grams"]]
    dims = [g["dim"] for g in top["grams"]]
    ax.bar(ns, dims, color="#c7d7ea", width=0.75, label="link states")
    ax.bar(ns, naive, color=RED, width=0.45, label=f"naive Fermi-loop ghosts ({sum(naive)})")
    ax.plot(ns, graded, "o", color=GREEN, markersize=3, label=f"Koszul-graded ghosts ({sum(graded)})")
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_yticks([0, 1, 10, 100])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("interface points n")
    ax.set_ylabel("count")
    ax.set_title(f"(a) Fermion Grams, A = {top['area']}")
    ax.set_xticks(ns)
    ax.legend(loc="upper left", frameon=False, fontsize=5.2)
    ax = axes[1]
    nf = [m["n_f"] for m in top["mixed"]]
    mdim = [m["f_graded"]["dim"] for m in top["mixed"]]
    mnaive = [m["f_naive"]["ghosts"] for m in top["mixed"]]
    mgraded = [m["f_graded"]["ghosts"] for m in top["mixed"]]
    ax.bar(nf, mdim, color="#c7d7ea", width=0.75, label="singlet states")
    ax.bar(nf, mnaive, color=RED, width=0.45, label=f"naive ghosts ({sum(mnaive)})")
    ax.plot(nf, mgraded, "o", color=GREEN, markersize=3, label=f"graded ghosts ({sum(mgraded)})")
    ax.set_xlabel("Weyl fermion points n_f (plus one spin-2 puncture)")
    ax.set_ylabel("count")
    ax.set_title("(b) Graviton + fermion Grams")
    ax.set_xticks(nf)
    ax.legend(loc="upper left", frameon=False, fontsize=5.2)
    ax = axes[2]
    alpha = s2["alpha_local_series"]
    mids = [float(np.sqrt(x * y)) for x, y in zip(AREAS[:-1], AREAS[1:])]
    ax.semilogx(mids, alpha, "o-", color=BLUE, label="alpha_loc, total entropy")
    ax.axhspan(1.0 - THR["alpha_abs"], 1.0 + THR["alpha_abs"], color="#dfeedd", lw=0)
    ax.axhline(1.0, color=GREY, lw=0.7, ls=":")
    ax.set_xlabel("area A (geometric midpoint of the rung pair)")
    ax.set_ylabel("alpha_loc")
    ax.set_title(f"(c) Area exponent, top value {alpha[-1]:.4f}")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="lower right", frameon=False, fontsize=5.2)
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig2_b1_sewing_area")
    plt.close(fig)
    return out


def fig3(plt, s3: dict) -> list:
    rungs = s3["rungs"]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    ax = axes[0]
    styles = {"two_graviton_physical": (BLUE, "o", "2 gravitons"),
              "graviton_fermion_physical": (GREEN, "^", "graviton + Weyl"),
              "single_graviton": (ORANGE, "s", "single graviton"),
              "single_fermion": (PURPLE, "D", "single Weyl")}
    for sector, (color, marker, name) in styles.items():
        rs = [r for r in rungs if r["model"] == "H" and r["sector"] == sector]
        ps = [r["p"] for r in rs]
        ax.plot(ps, [r["k_bw"] for r in rs], "-", color=color, marker=marker, markersize=3,
                label=f"{name}: ||D||_rho")
        ax.plot(ps, [r["l_rms"] for r in rs], ":", color=color, marker=marker, markersize=3, mfc="white",
                label=f"{name}: ||L||_rho")
        ax.axhline(rs[0]["floor"], color=color, lw=0.6, ls="--")
    ax.text(64, 1.0, "dashed: helicity floors 4, 5/2, 2, 1/2", ha="right", fontsize=5.5, color=GREY)
    ax.set_ylim(0.0, 34.0)
    ax.set_xlabel("p = k + 2 (H physical sectors)")
    ax.set_ylabel("norm in the Bisognano-Wichmann state")
    ax.set_title("(a) Theorem A on the Hopf physical sectors")
    ax.legend(loc="upper left", frameon=False, fontsize=4.9, ncol=2)
    ax = axes[1]
    idx = np.arange(len(rungs))
    floor = 1e-17
    ax.semilogy(idx, [max(r["identity_residual_rel"], floor) for r in rungs], "o", color=BLUE, markersize=2.6,
                label="identity residual")
    ax.semilogy(idx, [max(r["stationarity"], floor) for r in rungs], "s", color=ORANGE, markersize=2.6,
                label="stationarity ||[X, rho]||")
    ax.semilogy(idx, [max(r["kms_residual"], floor) for r in rungs], "^", color=GREEN, markersize=2.6,
                label="KMS residual")
    ax.axhline(THR["kms_residual"], color=GREY, lw=0.7, ls=":")
    ax.text(0, THR["kms_residual"] * 2.0, "gate 1e-10 (stationarity, KMS)", color=GREY, fontsize=5.5)
    nh = sum(1 for r in rungs if r["model"] == "H")
    nu = sum(1 for r in rungs if r["model"] == "U")
    for x in (nh - 0.5, nh + nu - 0.5):
        ax.axvline(x, color=GREY, lw=0.5)
    ax.text(nh / 2.0, 1e-7, "H", ha="center", fontsize=6)
    ax.text(nh + nu / 2.0, 1e-7, "U", ha="center", fontsize=6)
    ax.text(len(rungs) - 3, 1e-7, "G", ha="center", fontsize=6)
    ax.text(len(rungs) - 1, 2e-18, "exact zeros drawn at 1e-17", ha="right", fontsize=5.5, color=GREY)
    ax.set_ylim(1e-18, 1e-6)
    ax.set_xlabel("rung index")
    ax.set_ylabel("residual")
    ax.set_title(f"(b) Residuals on all {len(rungs)} rungs")
    C.plain_log_axis(ax, "y")
    ax.legend(loc="center right", frameon=False, fontsize=5.2)
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig3_b1_theorem_a")
    plt.close(fig)
    return out


def fig4(plt, s4: dict) -> list:
    rows = s4["rows"]
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0))
    ax = axes[0, 0]
    ir = s4["ir_curve_top"]
    ax.semilogx(ir["x"], ir["pi_q"], "-", color=BLUE, label=f"Pi_q(-x), q-lattice, A = {rows[-1]['area']}")
    ax.semilogx(ir["x"], ir["continuum"], "--", color=ORANGE, label="continuum, slope -kappa/pi")
    ax.set_xlabel("Euclidean x = -s (M_P = 1)")
    ax.set_ylabel("Pi(-x)")
    ratio = s4["gate_fields"]["ir_log_slope_ratio_top"]
    ax.set_title(f"(a) IR log at the top rung, slope ratio {ratio:.4f}")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="upper right", frameon=False, fontsize=5.5)
    ax = axes[0, 1]
    for r, color, marker in ((rows[0], RED, "o"), (rows[5], ORANGE, "s"), (rows[-1], BLUE, "^")):
        frac = np.array(r["sample_gap_index"], dtype=float) / r["n_levels"]
        ax.semilogy(frac, r["delta_over_gap_sample"], marker, color=color, markersize=2.8,
                    label=f"A = {r['area']}: {r['ghost_count']} zeros in {r['n_levels']} gaps")
    ax.axhline(1.0, color=GREY, lw=0.7, ls=":")
    ax.set_ylim(top=30.0)
    ax.text(0.02, 1.6, "a zero would leave its gap at 1", color=GREY, fontsize=5.5)
    ax.set_xlabel("gap index n / n_max (sampled)")
    ax.set_ylabel("(t_n - z_n) / (t_n - t_(n-1))")
    ax.set_title("(b) One zero of D strictly inside every gap")
    C.plain_log_axis(ax, "y")
    ax.legend(loc="lower right", frameon=False, fontsize=5.5)
    ax = axes[1, 0]
    a = [r["area"] for r in rows]
    ax.loglog(a, [r["n_levels"] for r in rows], "s-", color=GREY, mfc="white", label="n_max levels")
    ax.loglog(a, [r["ghost_count"] for r in rows], "o", color=RED, markersize=2.8, label="ghost poles counted")
    ax.loglog(a, [-r["residue_sum"] for r in rows], "^-", color=PURPLE, markersize=2.8,
              label="minus ghost residue sum = 1 - 1/W")
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("count / weight")
    ax.set_title("(c) Ghosts at every rung (INV-3 literal convention)")
    C.plain_log_axis(ax, "y")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="center left", frameon=False, fontsize=5.5)
    ax = axes[1, 1]
    ax.loglog(a, s4["diagnostics"]["task_W_prime"], "o-", color=GREEN, markersize=2.8,
              label="task map, Lambda_q^2 = M_P^2/k")
    ax.loglog(a, s4["diagnostics"]["horizon_W_prime"], "s-", color=RED, markersize=2.8, label="horizon map, mu = 1/R")
    ax.axhline(1.0, color=GREY, lw=0.7, ls=":")
    ax.text(a[-1], 1.4, "above W' = 1: tachyonic ghost", ha="right", color=GREY, fontsize=5.5)
    ax.set_xlabel("area A (Planck units)")
    ax.set_ylabel("W' = sum of lattice weights")
    ax.set_title("(d) Unitary-convention diagnostic")
    C.plain_log_axis(ax, "y")
    C.plain_log_axis(ax, "x")
    ax.legend(loc="center right", frameon=False, fontsize=5.5)
    fig.tight_layout()
    out = C.save_figure(fig, C.FIGURES / "fig4_b2_spectral")
    plt.close(fig)
    return out


def main() -> list:
    plt = C.setup_matplotlib()
    s1 = C.read_json(C.RESULTS / "s1_b1_hopf.json")
    s2 = C.read_json(C.RESULTS / "s2_b1_sewing_area.json")
    s3 = C.read_json(C.RESULTS / "s3_b1_theorem_a.json")
    s4 = C.read_json(C.RESULTS / "s4_b2_spectral.json")
    written = fig1(plt, s1) + fig2(plt, s2) + fig3(plt, s3) + fig4(plt, s4)
    return written


if __name__ == "__main__":
    print(main())
