"""Generate the 3 audited Phase 2 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from orx_figstyle import (
    BASELINE,
    MUTED,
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


def make_fig5(p2a: dict, f1b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): K_holo D=10 trace through n=80 + n=80 worst_by_D across D=4..10
    au = p2a["kholo_high_n_audit"]
    tr10 = au["D10_trace"]
    ns10 = sorted(int(k) for k in tr10.keys())
    y10 = [tr10[str(n)]["min_rel_l1"] for n in ns10]
    ax_a.axhline(0.0, color=BASELINE, ls="--", lw=0.8)
    ax_a.axvline(40.5, color=PALETTE["red"], ls=":", lw=0.9)
    ax_a.plot(ns10, y10, "o-", color=PALETTE["red"], ms=3.0, label="$D=10$ trace ($n\\leq 80$)")
    # Overlay n=80 min_rel across D=4..10 at x=80 as markers vs inset/panel (b) — wait show M_theta & D_crit here!
    n80 = au["n80_by_D"]
    ds_h = sorted(int(k) for k in n80.keys())
    ax_a.set_yscale("symlog", linthresh=1e-7, linscale=0.5)
    ax_a.set_yticks([-1e-2, -1e-5, 0.0, 1e-5, 1e-2])
    ax_a.set_yticklabels(["$-10^{-2}$", "$-10^{-5}$", "$0$", "$10^{-5}$", "$10^{-2}$"])
    ax_a.minorticks_off()
    ax_a.set_ylim(-0.06, 0.25)
    ax_a.set_xlim(0, 84)
    ax_a.text(42.0, 0.015, "$n=41$: $D=10$\nfails ($-1.05\\times 10^{-7}$)", fontsize=6.0, color=PALETTE["red"])
    ax_a.text(3.0, -0.028, f"$n\\leq 80$: $D=4..{au['D_crit_through_n80']}$ pass;\n$D=8$ fails $n=75$; $D=9$ $n=65$", fontsize=5.9, color=PALETTE["blue"])
    ax_a.set_xlabel("Spin-level $n$ ($K_{\\mathrm{holo}}$)")
    ax_a.set_ylabel("Worst rel. partial wave $\\min c_{n,J}$")

    # Panel (b): First-failing level vs D for K_holo & M_theta critical mixing curve (n<=60)
    mt = p2a["mobius_theta_family"]
    mt_keys = sorted((k for k in mt.keys() if k != "elapsed_sec"), key=float)
    thetas = [float(k) for k in mt_keys]
    dcrit_th = [mt[k]["D_crit_n60"] for k in mt_keys]
    ax_b.plot(thetas, dcrit_th, "o-", color=PALETTE["blue"], ms=4.5, label="$M_{\\theta}$ $D_{\\mathrm{crit}}$ ($n\\leq 60$)")
    ax_b.axhline(au["D_crit_through_n80"], color=PALETTE["green"], ls="--", lw=0.9)
    ax_b.text(0.05, au["D_crit_through_n80"] + 0.18, f"Pure $K_{{\\mathrm{{holo}}}}$ ($n\\leq 80$): $D_{{\\mathrm{{crit}}}}={au['D_crit_through_n80']}$", fontsize=6.0, color=PALETTE["green"])
    ax_b.set_xlim(-0.05, 1.05)
    ax_b.set_ylim(6.0, 12.0)
    ax_b.set_yticks([7, 8, 9, 10, 11])
    ax_b.set_xlabel("Convex mixture $\\theta$: $(1-\\theta)M_{\\mathrm{VS}} + \\theta M^{(\\mathrm{holo})}$")
    ax_b.set_ylabel("Max unitary dimension $D_{\\mathrm{crit}}$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=6.2)

    # Panel (c): Fine 4D Lambda trajectory in IR Wilson space (g00, g20)
    lp = p2a["cone_independence_lp"]
    ds_lp = [4, 6, 8, 10]
    ir_tr = p2a["fine_4d_lambda"]["ir_trajectory"]
    lams = sorted(int(k) for k in ir_tr.keys())
    g00s = [ir_tr[str(l)]["g00"] for l in lams]
    g20s = [ir_tr[str(l)]["g20"] for l in lams]
    ax_c.plot(g00s, g20s, "o-", color=PALETTE["orange"], ms=4.0, label="$K_{\\mathrm{holo}}^{(\\Lambda)}$ ($\\Lambda \\in [-30,+15]$)")
    offsets = {-30: (-38, 2), 0: (8, -3), 15: (-34, -12)}
    for l_v, x_v, y_v in zip(lams, g00s, g20s):
        if l_v in offsets:
            ax_c.annotate(
                f"$\\Lambda={l_v}$",
                xy=(x_v, y_v),
                xytext=offsets[l_v],
                textcoords="offset points",
                fontsize=5.8,
                color=PALETTE["orange"],
                arrowprops=dict(arrowstyle="-", color=PALETTE["orange"], lw=0.6),
            )
    d10_up = f1b["scalar_gravity_D5_to_D10"]["D=10"]["B2_only"]["g00_upper"]
    ax_c.text(
        1.582,
        0.8715,
        f"Far inside $D=10$ bound\n($g_{{0,0}}\\leq {d10_up:.2f}$)",
        ha="right",
        va="top",
        fontsize=5.8,
        color=PALETTE["blue"],
    )
    ax_c.set_xlim(1.534, 1.584)
    ax_c.set_ylim(0.847, 0.873)
    ax_c.set_xlabel("IR Wilson coefficient $g_{0,0}(\\Lambda)$")
    ax_c.set_ylabel("IR Wilson coefficient $g_{2,0}(\\Lambda)$")
    ax_c.legend(loc="lower right", frameon=False, fontsize=5.8)

    # Panel (d): LP Cone Distance & 5-pt PT^2 uplift SVD spectrum
    sv5 = p2a["parke_taylor_5pt_uplift"]["n1_singular_values_rel"]
    ks5 = np.arange(1, len(sv5) + 1)
    ax_d.plot(ks5, sv5, "s-", color=PALETTE["purple"], ms=3.5, label="$K_{\\mathrm{holo}}^{(5)}$ SVD ($n=1$)")
    ax_d.axhline(1e-6, color=BASELINE, ls="--", lw=0.8)
    ax_d.set_yscale("log")
    ax_d.set_ylim(1e-17, 3.0)
    ax_d.set_xlim(0.6, len(sv5) + 0.4)
    ax_d.set_xticks(ks5)
    cone_txt = "Cone LP rel. $\\ell_1$ dist:\n" + ", ".join(f"D{d}={lp[f'D={d}']['min_rel_l1_distance']:.2f}" for d in ds_lp)
    ax_d.text(1.2, 1e-11, f"{cone_txt}\n$s_{{12}}\\to 0$ err: {p2a['parke_taylor_5pt_uplift']['collinear_s12_to_0_max_err_vs_K4']:.1e}", fontsize=5.9, color=PALETTE["blue"])
    ax_d.set_xlabel("5-pt factorization SVD mode $k$")
    ax_d.set_ylabel("Normalized singular value $\\sigma_k / \\sigma_0$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=6.2)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig5_kholo_high_n_and_cone"))


def make_fig6(p2b: dict, p2b_unc: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(1, 2, width=WIDE, ratio=0.45)
    ax_a, ax_b = axes[0], axes[1]

    # Panel (a): Finite-D plateau (~2*pi) vs Unclipped Peschel & Eisler-Peschel convergence to 0
    # Finite-D min defect at D=8, 16, 32
    fin_Ds = [8, 16, 32]
    fin_min = [
        min(r["top_gap_defect"] for r in p2b["finite_D_gap_dominant"] if r["D"] == d)
        for d in fin_Ds
    ]
    ep_lvls = p2b_unc["eisler_peschel_scaling"]["levels"]
    ep_Ls = [r["L"] for r in ep_lvls]
    ep_def = [r["chiral_proj_defect"] for r in ep_lvls]

    clip_lvls = p2b["peschel_continuum_scaling"]["levels"]
    cl_Ls = [r["L"] for r in clip_lvls]
    cl_def = [r["chiral_proj_defect"] for r in clip_lvls]

    unc_lvls = p2b_unc["unclipped_mpmath_peschel"]
    un_Ls = [r["L"] for r in unc_lvls]
    un_def = [r["chiral_proj_defect"] for r in unc_lvls]

    ax_a.axhline(2.0 * math.pi, color=BASELINE, ls="--", lw=0.8)
    ax_a.plot(fin_Ds, fin_min, "D:", color=PALETTE["purple"], ms=4.2, label="Finite-$D$ Type I (top gap)")
    ax_a.plot(cl_Ls, cl_def, "^--", color=PALETTE["orange"], ms=4.0, label="Float64 Peschel (clipped)")
    ax_a.plot(un_Ls, un_def, "s-", color=PALETTE["green"], ms=4.2, label="Unclipped mpmath ($80$ dig.)")
    ax_a.plot(ep_Ls, ep_def, "o-", color=PALETTE["blue"], ms=4.0, label="Eisler-Peschel $T_M$ ($O(L^{-2})$)")
    ax_a.set_xscale("log", base=2)
    ax_a.set_yscale("log")
    ax_a.set_ylim(0.01, 15.0)
    ax_a.set_xlabel("System cutoff $D$ or chain size $L$")
    ax_a.set_ylabel("Borchers-Wiesbrock chiral boost defect")
    ax_a.legend(loc="lower left", frameon=False, fontsize=5.8)

    # Panel (b): Commutator norm ratio ||[T_M|_N, T_N]|| / (2*pi*||Delta T||) -> 1.000
    comm_rat = [r["comm_over_2pi_gap"] for r in ep_lvls]
    un_rat = [r["comm_over_2pi_gap"] for r in unc_lvls]
    ax_b.axhline(1.0, color=BASELINE, ls="--", lw=0.8)
    ax_b.plot(ep_Ls, comm_rat, "o-", color=PALETTE["blue"], label="Eisler-Peschel $T_M$")
    ax_b.plot(un_Ls, un_rat, "s--", color=PALETTE["green"], label="Unclipped Peschel $h_M$")
    ax_b.set_xscale("log", base=2)
    ax_b.set_ylim(0.3, 1.08)
    ax_b.set_xlabel("Fermion interval length $L$")
    ax_b.set_ylabel("Ratio $\\|[h_M|_N, h_N]\\|_F / (2\\pi \\|\\Delta h\\|_F)$")
    ax_b.text(128, 0.45, f"$L=512$ defect: {ep_def[-1]:.4f}\nRatio $\\to {comm_rat[-1]:.4f}$", fontsize=6.2, color=PALETTE["blue"])
    ax_b.legend(loc="lower right", frameon=False, fontsize=6.2)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig6_modular_finiteD_vs_peschel"))


def make_fig7(p2c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 4-matrix IKKT critical feasibility boundary eta_{0,c}(g) & g^2 |eta_{0,c}|
    cr = p2c["ikkt_critical_curve"]["eta_crit_curve"]
    gs_c = [r["g"] for r in cr]
    eta_hi = [r["eta_0_crit_upper_feas"] for r in cr]
    eta_lo = [r["eta_0_infeas_edge"] for r in cr]
    eta_mid = [0.5 * (lo + hi) for lo, hi in zip(eta_lo, eta_hi)]
    g2_eta = [r["g2_abs_eta_c"] for r in cr]
    ax_a.axhline(-1.0, color=BASELINE, ls="--", lw=0.8)
    ax_a.plot(gs_c, eta_mid, "o-", color=PALETTE["red"], ms=4.0, label="Critical boundary $\\eta_{0,c}(g)$")
    ax_a.fill_between(gs_c, eta_mid, 0.0, color=PALETTE["cyan"], alpha=0.22, label="Feasible phase")
    ax_a.set_ylim(-4.1, 0.2)
    ax_a.set_xlim(0.15, 1.06)
    ax_a.text(0.48, -1.35, "Lorentzian $\\eta_0=-1$", fontsize=6.0, color=BASELINE)
    ax_a.set_xlabel("IKKT Yang-Mills coupling $g$ ($m_0=1$)")
    ax_a.set_ylabel("Critical signature $\\eta_{0,c}(g)$")
    ax_a.legend(loc="lower right", frameon=False, fontsize=6.0)

    # Panel (b): 2-matrix YM L=6 vs L=8 interval tightening
    ym_c = p2c["ym2_L8_comparison"]["comparisons"]
    gs_y = np.array([r["g"] for r in ym_c])
    l6_lo = [r["L6"]["min"] for r in ym_c]
    l6_hi = [r["L6"]["max"] for r in ym_c]
    l8_lo = [r["L8"]["min"] for r in ym_c]
    l8_hi = [r["L8"]["max"] for r in ym_c]
    x_y = np.arange(len(gs_y))
    for i in range(len(gs_y)):
        if l6_lo[i] is not None:
            ax_b.plot([i - 0.14, i - 0.14], [l6_lo[i], l6_hi[i]], "o-", color=PALETTE["cyan"], lw=2.5, ms=4, label="$L_{\\max}=6$" if i == 0 else None)
        if l8_lo[i] is not None:
            ax_b.plot([i + 0.14, i + 0.14], [l8_lo[i], l8_hi[i]], "s-", color=PALETTE["blue"], lw=2.5, ms=4, label="$L_{\\max}=8$" if i == 0 else None)
    ax_b.set_xticks(x_y)
    ax_b.set_xticklabels([f"g={g}" for g in gs_y])
    ax_b.set_xlim(-0.5, len(gs_y) - 0.5)
    ax_b.set_ylim(0.32, 1.06)
    ax_b.set_xlabel("2-Matrix Yang-Mills coupling $g$")
    ax_b.set_ylabel("Bounded $\\langle \\mathrm{Tr}\\, X^2 \\rangle$")
    ax_b.legend(loc="lower left", frameon=False, fontsize=6.2)

    # Panel (c): Unitary 1D Mini-BFSS ground-state energy E0/N^2 bounds vs g (+ 1-mat BIPZ inset text)
    qm = p2c["unitary_qm_bootstrap"]
    bfss = [r for r in qm["mini_bfss_2mat"] if r["m"] == 1.0]
    bfss_m0 = next((r for r in qm["mini_bfss_2mat"] if r["m"] == 0.0), None)
    gb = [r["g"] for r in bfss]
    e0_lo = [r["E0"]["min"] for r in bfss]
    e0_hi = [r["E0"]["max"] if r["E0"]["max"] is not None else np.nan for r in bfss]
    ax_c.plot(gb, e0_lo, "o-", color=PALETTE["blue"], ms=4.2, label="2-mat BFSS $E_0/N^2$ min ($m=1$)")
    valid_hi = [(g, h) for g, h in zip(gb, e0_hi) if np.isfinite(h) and h < 10.0]
    if valid_hi:
        ax_c.plot([p[0] for p in valid_hi], [p[1] for p in valid_hi], "s--", color=PALETTE["purple"], ms=3.8, label="Upper bound")
    if bfss_m0 and bfss_m0["E0"]["min"] is not None:
        ax_c.axhline(bfss_m0["E0"]["min"], color=PALETTE["red"], ls=":", lw=0.9)
        ax_c.plot(1.0, bfss_m0["E0"]["min"], marker="^", ms=5.0, color=PALETTE["red"], ls="none")
        ax_c.text(0.42, bfss_m0["E0"]["min"] + 0.07, f"$m=0, g=1$: $E_0\\geq {bfss_m0['E0']['min']:.3f}$", fontsize=5.8, color=PALETTE["red"])
    c1 = qm["calib_1mat_g1"]
    ax_c.text(0.10, 1.24, f"1-mat $g=1$: exact {c1['exact_bipz_E0']:.4f}\nin [{c1['E0_min']:.4f}, {c1['E0_max']:.4f}]", fontsize=5.8, color=PALETTE["green"])
    ax_c.set_xlim(-0.08, 2.15)
    ax_c.set_ylim(-0.08, 1.48)
    ax_c.set_xlabel("2D Mini-BFSS coupling $g$ ($m=1$)")
    ax_c.set_ylabel("Ground-state energy $E_0 / N^2$")
    ax_c.legend(loc="center right", frameon=False, fontsize=5.8)

    # Panel (d): Unitary Mini-BFSS wavepacket variance <Tr X1^2> bounds vs g
    x2_lo = [r["X1_sq"]["min"] for r in bfss]
    x2_hi = [r["X1_sq"]["max"] for r in bfss]
    has_both = [i for i in range(len(gb)) if x2_lo[i] is not None and x2_hi[i] is not None and x2_hi[i] < 10.0]
    if has_both:
        ax_d.fill_between([gb[i] for i in has_both], [x2_lo[i] for i in has_both], [x2_hi[i] for i in has_both], color=PALETTE["orange"], alpha=0.22)
    ax_d.plot([gb[i] for i in range(len(gb)) if x2_lo[i] is not None], [x2_lo[i] for i in range(len(gb)) if x2_lo[i] is not None], "o-", color=PALETTE["green"], label="$\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$ min")
    hi_ok = [(gb[i], x2_hi[i]) for i in range(len(gb)) if x2_hi[i] is not None and x2_hi[i] < 10.0]
    if hi_ok:
        ax_d.plot([p[0] for p in hi_ok], [p[1] for p in hi_ok], "s--", color=PALETTE["orange"], label="$\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$ max")
    if bfss_m0 and bfss_m0["X1_sq"]["min"] is not None:
        ax_d.plot(1.0, bfss_m0["X1_sq"]["min"], marker="^", ms=6.0, color=PALETTE["red"], ls="none", label=f"$m=0,g=1$ min ({bfss_m0['X1_sq']['min']:.3f})")
    ax_d.set_xlim(-0.08, 2.15)
    ax_d.set_ylim(0.15, 0.65)
    ax_d.set_xlabel("2D Mini-BFSS coupling $g$ ($m=1$)")
    ax_d.set_ylabel("Unitary wavepacket $\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.8)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig7_ikkt_critical_and_minibfss"))


def main() -> None:
    p2a = json.loads((ARTIFACTS_DIR / "phase2a_kholo_results.json").read_text())
    f1b = json.loads((ARTIFACTS_DIR / "front1b_smeared_sdp_results.json").read_text())
    p2b = json.loads((ARTIFACTS_DIR / "phase2b_modular_results.json").read_text())
    p2b_unc = json.loads((ARTIFACTS_DIR / "phase2b_unclipped_results.json").read_text())
    p2c = json.loads((ARTIFACTS_DIR / "phase2c_matrix_results.json").read_text())

    make_fig5(p2a, f1b)
    make_fig6(p2b, p2b_unc)
    make_fig7(p2c)
    print("All 3 Phase 2 figures generated.")


if __name__ == "__main__":
    main()
