"""Generate the 3 audited Phase 3 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from orx_figstyle import (
    BASELINE,
    PALETTE,
    WIDE,
    figure_grid,
    panel_labels,
    save,
    use_style,
)

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)


def make_fig8(p3a: dict, p3ae: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): K_holo Ghost Transition Ladder D=4..12 -> D_crit(inf) = 0
    gh = p3a["kholo_ghost_theorem"]
    ff = gh["first_fail_by_D"]
    ds = sorted(int(k) for k in ff.keys())
    nfails = [ff[str(d)]["n_fail"] for d in ds]
    ax_a.plot(ds, nfails, "o-", color=PALETTE["red"], ms=4.5, label="$K_{\\mathrm{holo}}$ first ghost $n_{\\mathrm{fail}}(D)$")
    ax_a.fill_between(ds, 0, nfails, color=PALETTE["cyan"], alpha=0.18, label="Low-$n$ mirage window")
    ax_a.axhline(40, color=BASELINE, ls=":", lw=0.8)
    ax_a.axhline(80, color=BASELINE, ls="--", lw=0.8)
    ax_a.text(4.2, 43.0, "Phase 1 ($n\\leq 40$): $D_{\\mathrm{crit}}=10$", fontsize=5.8, color=BASELINE)
    ax_a.text(4.2, 83.0, "Phase 2 ($n\\leq 80$): $D_{\\mathrm{crit}}=7$", fontsize=5.8, color=BASELINE)
    ax_a.annotate("$D=4$ fails $n=105$\n($J=116$)", xy=(4, 105), xytext=(5.5, 111), fontsize=5.9, color=PALETTE["red"], arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=0.7))
    ax_a.set_xlim(3.5, 12.5)
    ax_a.set_ylim(0, 128)
    ax_a.set_xticks(ds)
    ax_a.set_xlabel("Spacetime dimension $D$")
    ax_a.set_ylabel("First ghost spin-level $n_{\\mathrm{fail}}(D)$")
    ax_a.legend(loc="lower left", frameon=False, fontsize=5.8)

    # Panel (b): M_theta Exponential Extinction theta_max(n, D)
    ext = gh["M_theta_extinction"]
    fits = gh["extinction_exp_fits"]
    for dkey, col, mk in (("D=10", PALETTE["red"], "o"), ("D=4", PALETTE["blue"], "s")):
        pts = [r for r in ext[dkey] if r["theta_max"] < 0.99]
        ns = [r["n"] for r in pts]
        ths = [r["theta_max"] for r in pts]
        gam = fits[dkey]["gamma_decay_rate"]
        ax_b.plot(ns, ths, f"{mk}-", color=col, ms=3.8, label=f"${dkey}$ ($\\gamma={gam:.4f}$)")
    ax_b.set_yscale("log")
    ax_b.set_xlim(52, 136)
    ax_b.set_ylim(1.5e-3, 1.5)
    ax_b.set_xlabel("Spin level $n$ of $M_{\\theta}=(1-\\theta)M_{\\mathrm{VS}}+\\theta M^{(\\mathrm{holo})}$")
    ax_b.set_ylabel("Max unitary weight $\\theta_{\\max}(n, D)$")
    ax_b.legend(loc="lower left", frameon=False, fontsize=6.0)

    # Panel (c): Universal q < 1 Closed-String Accumulation-Point Ghost Scaling
    sc_q = p3ae["q095_high_n_and_scaling"]["accumulation_scaling_D4"]
    inv_1mq = [1.0 / r["one_minus_q"] for r in sc_q]
    n4s = [r["n_fail_D4"] for r in sc_q]
    x_line = np.linspace(1.5, 22.0, 50)
    ax_c.plot(x_line, 3.30 * x_line, "--", color=BASELINE, lw=0.9, label="Exact law $3.30/(1-q)$")
    ax_c.plot(inv_1mq, n4s, "D-", color=PALETTE["purple"], ms=4.5, label="Measured $n_{\\mathrm{fail}}(q, D=4)$")
    for r in sc_q:
        xi = 1.0 / r["one_minus_q"]
        yi = r["n_fail_D4"]
        off = (-22, 8) if r["q"] == 0.95 else (6, -8)
        ax_c.annotate(f"$q={r['q']}$", xy=(xi, yi), xytext=off, textcoords="offset points", fontsize=5.8, color=PALETTE["purple"])
    ax_c.set_xlim(0.5, 23.0)
    ax_c.set_ylim(0, 80)
    ax_c.set_xlabel("Accumulation scale $(1 - q)^{-1}$")
    ax_c.set_ylabel("First $D=4$ ghost level $n_{\\mathrm{fail}}$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.8)

    # Panel (d): delta-VS Fixed-t Crossing Violation vs K_2.0 D=8..9 Trace
    cr = p3ae["delta_vs_crossing_and_cone"]["fixed_t_crossing"]
    deltas = [r["delta"] for r in cr]
    viols = [r["rel_crossing_violation"] for r in cr]
    ax_d.plot(deltas, viols, "s-", color=PALETTE["orange"], ms=4.5, label="$\\delta$-VS fixed-$t$ crossing error")
    ax_d.set_yscale("log")
    ax_d.set_xlim(-0.02, 0.28)
    ax_d.set_ylim(5e-9, 1e-3)
    ax_d.text(
        0.045,
        2.5e-7,
        f"$\\delta=0.25$ cone dist: $0.058$ ($D=10$)\n$K_{{2.0}}$ ($N=34$): $D_{{\\mathrm{{crit}}}}=8$\n$K_{{\\mathrm{{poly}}}}$: $(\\sigma_2^2+\\sigma_2-3\\sigma_3)^2$, $D\\leq {p3a['kpoly_symbolic']['D_crit_m60']}$",
        fontsize=5.8,
        color=PALETTE["blue"],
    )
    ax_d.set_xlabel("Virasoro-Shapiro pole shift $\\delta$")
    ax_d.set_ylabel("Rel. $s \\leftrightarrow t$ crossing violation")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.8)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig8_worldsheet_mirage_and_candidates"))


def make_fig9(p3b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Lean-4 Pythagorean 2*pi Obstruction vs UV-Schur Convergence
    sch = p3b["pythagorean_and_schur"]["schur_decomposition"]
    Ls = [r["L"] for r in sch]
    full_d = [r["full_defect"] for r in sch]
    intr_d = [r["intrinsic_TypeI_defect"] for r in sch]
    sch_r = [r["uv_schur_residual"] for r in sch]
    ax_a.axhline(2.0 * math.pi, color=BASELINE, ls="--", lw=0.8)
    ax_a.plot(Ls, intr_d, "D:", color=PALETTE["red"], ms=4.0, label="Intrinsic Type I ($\\geq 2\\pi$, Lean 4)")
    ax_a.plot(Ls, sch_r, "^--", color=PALETTE["orange"], ms=3.8, label="UV-bath Schur part")
    ax_a.plot(Ls, full_d, "o-", color=PALETTE["blue"], ms=4.2, label="Total chiral defect ($O(L^{-2})$)")
    ax_a.text(20, 2.0 * math.pi * 1.15, "$2\\pi$ Pythagorean floor", fontsize=5.8, color=BASELINE)
    ax_a.set_xscale("log", base=2)
    ax_a.set_yscale("log")
    ax_a.set_ylim(0.01, 22.0)
    ax_a.set_xlabel("Fermion chain length $L$")
    ax_a.set_ylabel("Borchers-Wiesbrock residual / gap")
    ax_a.legend(loc="lower left", frameon=False, fontsize=5.7)

    # Panel (b): Unitary Finite-Time Borchers-Wiesbrock Group Law Convergence
    gr = p3b["unitary_group_and_rindler"]["group_law_scaling"]
    Lg = np.array([r["L"] for r in gr], dtype=float)
    eg = np.array([r["max_group_law_err"] for r in gr], dtype=float)
    ax_b.plot(Lg, eg, "o-", color=PALETTE["green"], ms=4.5, label="Unitary group error ($t,s\\leq 0.1$)")
    ref_line = eg[0] * (Lg[0] / Lg) ** 2
    ax_b.plot(Lg, ref_line, "--", color=BASELINE, lw=0.9, label="$\\propto L^{-2}$ slope")
    ax_b.set_xscale("log", base=2)
    ax_b.set_yscale("log")
    ax_b.set_ylim(1e-4, 3e-2)
    ax_b.text(85, 2.5e-4, f"$L=512$: err $= {eg[-1]:.2e}$\n$U_M(t)C_M U_M^{{\\dagger}}$ err $< 4\\times 10^{{-15}}$", fontsize=5.9, color=PALETTE["green"])
    ax_b.set_xlabel("Fermion chain length $L$")
    ax_b.set_ylabel("Group law defect $\\|U_M V U_M^\\dagger - V(e^{-2\\pi t}s)\\|$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.8)

    # Panel (c): Emergent CFT_2 Rindler Bulk Trajectory (L=512)
    rh5 = p3b["unitary_group_and_rindler"]["rindler_horizon"]["L=512"]
    traj = rh5["trajectory"]
    ss = np.array([r["s"] for r in traj])
    xs_o = np.array([r["x_bar_over_L"] for r in traj])
    v_th = -abs(rh5["v_cft_predicted_abs"])
    ax_c.plot(ss, 0.45 + v_th * ss, "--", color=BASELINE, lw=1.0, label="Continuum $\\mathrm{CFT}_2$ lapse")
    ax_c.plot(ss, xs_o, "o", color=PALETTE["blue"], ms=3.0, label="Discrete $e^{isG}\\psi_0$ ($L=512$)")
    ax_c.text(-0.33, 0.422, f"$v_{{\\mathrm{{meas}}}}={rh5['v_meas_dxbar_ds_over_L']:.4f}$\n$v_{{\\mathrm{{CFT}}}}={v_th:.4f}$ (err ${rh5['velocity_rel_err']*100:.2f}\\%$)", fontsize=5.9, color=PALETTE["blue"])
    ax_c.set_xlim(-0.38, 0.38)
    ax_c.set_ylim(0.405, 0.492)
    ax_c.set_xlabel("Null modular translation parameter $s$")
    ax_c.set_ylabel("Wavepacket centroid $\\bar{x}(s) / L$")
    ax_c.legend(loc="upper right", frameon=False, fontsize=5.8)

    # Panel (d): Causal Rindler Horizon Crossing (x_0 = 0.29 L)
    for lk, col, ls in (("L=256", PALETTE["orange"], "--"), ("L=512", PALETTE["purple"], "-")):
        sw = p3b["unitary_group_and_rindler"]["rindler_horizon"][lk]["horizon_crossing_sweep"]
        ax_d.plot([r["s"] for r in sw], [r["P_outside_N"] for r in sw], ls, color=col, lw=1.6, label=f"${lk}$ ($x_0=0.29L$)")
    ax_d.axvline(0.23, color=BASELINE, ls=":", lw=0.8)
    ax_d.text(0.245, 0.22, "Horizon\n$x=0.25L$", fontsize=5.9, color=BASELINE)
    ax_d.set_xlim(-0.30, 0.75)
    ax_d.set_ylim(-0.04, 1.06)
    ax_d.set_xlabel("Null modular shift $s$")
    ax_d.set_ylabel("Probability outside wedge $P(x < a)$")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.8)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig9_pythagorean_nogo_and_rindler_horizon"))


def make_fig10(p3c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 1-Mat Anharmonic QM (g=1) Planar Ridge bracketing exact BIPZ
    c1 = p3c["calib_1mat_planar"]
    r1 = c1["g1_ridge"]
    pts1 = r1["ridge_pts"]
    e0s_1 = [q["E0"] for q in pts1]
    mgs_1 = [q["margin"] for q in pts1]
    ebipz = c1["g1_bipz_exact"]["E0"]
    ax_a.axhline(0.0, color=BASELINE, ls="--", lw=0.8)
    ax_a.axvline(ebipz, color=PALETTE["green"], ls="-.", lw=1.1, label=f"Exact BIPZ ({ebipz:.5f})")
    ax_a.plot(e0s_1, mgs_1, "o-", color=PALETTE["blue"], ms=3.0, label="Planar $L_w=5$ + $L_3$ margin")
    ax_a.set_xlim(min(e0s_1) - 0.0003, max(e0s_1) + 0.0003)
    ax_a.set_ylim(-0.0018, 0.00025)
    eb = r1["E0_bounds"]
    ax_a.text(ebipz + 0.00015, -0.00135, f"Feasible interval:\n[{eb[0]:.5f}, {eb[1]:.5f}]\nWidth = {eb[1]-eb[0]:.5f}", fontsize=5.7, color=PALETTE["blue"])
    ax_a.set_xlabel("1-Mat ground-state energy $E_0 / N^2$ ($g=1$)")
    ax_a.set_ylabel("Max PSD slack margin $t_{\\mathrm{sl}}$")
    ax_a.legend(loc="lower right", frameon=False, fontsize=5.6)

    # Panel (b): 2-Mat Mini-BFSS m=1, g=1.0 Ridge Filament & Margin Contour + N=1 Exclusion
    runs2 = p3c["mini_bfss_2mat_ridges"]["runs"]
    r2_g1 = next(r for r in runs2 if r["m"] == 1.0 and r["g"] == 1.0)
    cg = r2_g1["contour_grid"]
    ux = sorted({round(q["x2"], 8) for q in cg})
    up = sorted({round(q["p2"], 8) for q in cg})
    if len(ux) * len(up) == len(cg):
        Z = np.zeros((len(up), len(ux)))
        idx_map = {(round(q["x2"], 8), round(q["p2"], 8)): q["margin"] for q in cg}
        for i, pv in enumerate(up):
            for j, xv in enumerate(ux):
                Z[i, j] = idx_map[(xv, pv)]
        ax_b.contourf(ux, up, np.maximum(Z, -0.025), levels=np.linspace(-0.025, 0.0, 11), cmap="Blues", alpha=0.65)
        ax_b.contour(ux, up, Z, levels=[-2e-4], colors=[PALETTE["red"]], linewidths=1.1)
    f_pts = [q for q in r2_g1["ridge_pts"] if q["feasible"]]
    if f_pts:
        ax_b.plot([q["x2"] for q in f_pts], [q["p2"] for q in f_pts], "o-", color=PALETTE["red"], ms=3.2, label="Feasible filament ($m=1, g=1$)")
    ax_b.plot(0.5, 0.5, "X", color=PALETTE["orange"], ms=6.0, label="$N=1$ $(0.5,0.5)$ excl.")
    ax_b.text(min(ux) + 0.002, max(up) - 0.003, f"Vert. thickness\n$\\Delta p_2={r2_g1['vertical_p2_thickness']:.1e}$", fontsize=5.7, color=PALETTE["red"], va="top")
    ax_b.set_xlim(min(ux), 0.508)
    ax_b.set_ylim(0.492, max(up))
    ax_b.set_xlabel("2-Mat position variance $\\langle\\mathrm{Tr}\\,X_1^2\\rangle$")
    ax_b.set_ylabel("2-Mat momentum variance $\\langle\\mathrm{Tr}\\,P_1^2\\rangle$")
    ax_b.legend(loc="lower left", frameon=False, fontsize=5.5)

    # Panel (c): Ground-State Energy E0(g)/N^2 Bounds vs Perturbation Theory (2-Mat & 3-Mat)
    pert = p3c["mini_bfss_2mat_ridges"]["perturbation_theory"]
    gs_m = [0.0] + [r["g"] for r in runs2 if r["m"] == 1.0]
    e_lo2 = [1.0] + [r["E0_bounds"][0] for r in runs2 if r["m"] == 1.0]
    e_hi2 = [1.0] + [r["E0_bounds"][1] for r in runs2 if r["m"] == 1.0]
    e_mid2 = [0.5 * (a + b) for a, b in zip(e_lo2, e_hi2)]
    gf = np.linspace(0.0, 1.35, 40)
    ax_c.plot(gf, 1.0 + pert["c1"] * gf ** 2, "--", color=BASELINE, lw=0.9, label="2-Mat 1-loop $1+g^2/8$")
    ax_c.plot(gf, 1.0 + pert["c1"] * gf ** 2 - pert["c2"] * gf ** 4, ":", color=PALETTE["green"], lw=1.1, label=f"2-Mat 2-loop ($c_2={pert['c2']:.4f}$)")
    ax_c.errorbar(gs_m, e_mid2, yerr=[np.array(e_mid2) - np.array(e_lo2), np.array(e_hi2) - np.array(e_mid2)], fmt="o-", color=PALETTE["blue"], capsize=3, ms=3.8, label="2-Mat BFSS bounds")

    runs3 = p3c["mini_bfss_3mat_ridges"]["runs"]
    gs3 = [0.0] + [r["g"] for r in runs3 if r["m"] == 1.0]
    e_lo3 = [1.5] + [r["E0_bounds"][0] for r in runs3 if r["m"] == 1.0]
    e_hi3 = [1.5] + [r["E0_bounds"][1] for r in runs3 if r["m"] == 1.0]
    e_mid3 = [0.5 * (a + b) for a, b in zip(e_lo3, e_hi3)]
    ax_c.errorbar(gs3, e_mid3, yerr=[np.array(e_mid3) - np.array(e_lo3), np.array(e_hi3) - np.array(e_mid3)], fmt="s-", color=PALETTE["purple"], capsize=3, ms=3.8, label="3-Mat SO(3) BFSS")
    ax_c.set_xlim(-0.08, 2.15)
    ax_c.set_ylim(0.92, max(e_hi3 + e_hi2) * 1.12)
    ax_c.set_xlabel("Yang-Mills coupling $g$ ($m=1$)")
    ax_c.set_ylabel("Planar energy $E_0 / N^2$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.3)

    # Panel (d): Massless (m=0, g=1) & Massive Non-Abelian Commutator Condensate -<[X1, X2]^2>
    r2_m0 = next(r for r in runs2 if r["m"] == 0.0)
    r3_g05 = next(r for r in runs3 if r["m"] == 1.0 and r["g"] == 0.5)
    r3_g1 = next(r for r in runs3 if r["m"] == 1.0 and r["g"] == 1.0)
    r3_m0 = next(r for r in runs3 if r["m"] == 0.0)
    r2_g05 = next(r for r in runs2 if r["m"] == 1.0 and r["g"] == 0.5)

    labels_d = ["2M\n$m=1,g=.5$", "2M\n$m=1,g=1$", "2M\n$m=0,g=1$", "3M\n$m=1,g=1$", "3M\n$m=0,g=1$"]
    recs = [r2_g05, r2_g1, r2_m0, r3_g1, r3_m0]
    cols_d = [PALETTE["cyan"], PALETTE["blue"], PALETTE["red"], PALETTE["purple"], PALETTE["orange"]]
    xpos = np.arange(len(recs))
    for i, (rc, cl) in enumerate(zip(recs, cols_d)):
        lo, hi = rc["comm_cond_bounds"]
        mid = 0.5 * (lo + hi)
        ax_d.plot([i, i], [lo, hi], "-", color=cl, lw=3.0)
        ax_d.plot(i, mid, "o", color=cl, ms=5.0)
    ax_d.axhline(0.25 * 2, color=BASELINE, ls=":", lw=0.8)
    ax_d.text(0.05, 0.52, "Perturbative 0-loop $=0.50$", fontsize=5.6, color=BASELINE)
    ax_d.set_xticks(xpos)
    ax_d.set_xticklabels(labels_d, fontsize=5.8)
    ax_d.set_xlim(-0.5, len(recs) - 0.5)
    ax_d.set_ylim(0.05, max(rc["comm_cond_bounds"][1] for rc in recs) * 1.18)
    ax_d.set_ylabel("Commutator $-\\langle \\mathrm{Tr}[X_1, X_2]^2 \\rangle$")

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig10_planar_bfss_islands"))


def main() -> None:
    p3a = json.loads((ARTIFACTS_DIR / "phase3a_worldsheet_results.json").read_text())
    p3ae = json.loads((ARTIFACTS_DIR / "phase3a_q095_ext.json").read_text())
    p3b = json.loads((ARTIFACTS_DIR / "phase3b_rindler_results.json").read_text())
    p3c = json.loads((ARTIFACTS_DIR / "phase3c_bfss_results.json").read_text())

    make_fig8(p3a, p3ae)
    make_fig9(p3b)
    make_fig10(p3c)
    print("All 3 Phase 3 figures generated.")


if __name__ == "__main__":
    main()
