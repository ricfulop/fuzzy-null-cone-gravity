"""Generate the 4 audited Phase 1 publication-style vector figures (PDF + SVG)."""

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


def make_fig1(f1: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    c1c = f1["track_1c_worldsheet"]

    # Panel (a): K_holo min_rel vs level n=1..40 across D=4..12 (symlog-like signed log transform)
    nt = c1c["K_holo_n40"]["n_trace"]
    ns_sorted = sorted(nt.keys(), key=int)
    ns_vals = [int(k) for k in ns_sorted]
    D_series = [
        ("4", PALETTE["blue"], "-", "D=4"),
        ("8", PALETTE["cyan"], "-", "D=8"),
        ("10", PALETTE["green"], "-", "D=10"),
        ("11", PALETTE["orange"], "--", "D=11"),
        ("12", PALETTE["red"], ":", "D=12"),
    ]
    # Use asinh-scaled display on y so tiny positive tails (+1.2e-15) and negative ghosts (-1e-2) are both legible
    # Actually log10 magnitude sign-separated cleanly with symlog!
    ax_a.axhline(0.0, color=BASELINE, lw=0.8, ls="--")
    for dk, col, ls, lbl in D_series:
        ys = [nt[nk][dk] for nk in ns_sorted]
        ax_a.plot(ns_vals, ys, marker="o", ms=2.6, color=col, ls=ls, label=lbl)
    ax_a.set_yscale("symlog", linthresh=1e-6, linscale=0.5)
    ax_a.set_ylim(-0.08, 0.2)
    ax_a.set_yticks([-1e-2, -1e-4, 0.0, 1e-4, 1e-2])
    ax_a.set_yticklabels(["$-10^{-2}$", "$-10^{-4}$", "$0$", "$10^{-4}$", "$10^{-2}$"])
    ax_a.minorticks_off()
    ax_a.set_xlim(0.5, 42)
    ax_a.set_xlabel("Spin-level $n$ ($K_{\\mathrm{holo}}$)")
    ax_a.set_ylabel("Worst rel. partial wave $\\min c_{n,J}$")
    ax_a.legend(loc="lower left", ncol=2, frameon=False, fontsize=6.5)

    # Panel (b): Critical dimension comparison K_holo (D_crit=10) vs K_2.0 (D_crit=8)
    kholo_w = c1c["K_holo_n40"]["worst_by_D"]
    k2_w = c1c["K_2.0_Dcrit"]["worst_by_D"]
    d_holo = sorted(int(k) for k in kholo_w.keys())
    y_holo = [kholo_w[str(d)][0] for d in d_holo]
    d_k2 = sorted(int(k) for k in k2_w.keys())
    y_k2 = [k2_w[str(d)][0] for d in d_k2]
    ax_b.axhline(0.0, color=BASELINE, lw=0.8, ls="--")
    ax_b.plot(d_holo, y_holo, "o-", color=PALETTE["blue"], label="$K_{\\mathrm{holo}}$ ($D_{\\mathrm{crit}}=10$)")
    ax_b.plot(d_k2, y_k2, "s--", color=PALETTE["orange"], label="$K_{2.0}$ ($D_{\\mathrm{crit}}=8$)")
    ax_b.set_yscale("symlog", linthresh=1e-8, linscale=0.5)
    ax_b.set_ylim(-2.5, 0.1)
    ax_b.set_yticks([-1.0, -1e-4, 0.0, 1e-5])
    ax_b.set_yticklabels(["$-1$", "$-10^{-4}$", "$0$", "$10^{-5}$"])
    ax_b.minorticks_off()
    ax_b.set_xlim(3.5, 12.5)
    ax_b.set_xticks(range(4, 13))
    ax_b.set_xlabel("Spacetime dimension $D$")
    ax_b.set_ylabel("Worst rel. residue across levels")
    ax_b.legend(loc="lower left", frameon=False, fontsize=6.5)

    # Panel (c): j-invariant deformation window Lambda sweep
    jh = c1c["j_deformations"]["holo"]
    jnh = c1c["j_deformations"]["nonholo"]
    lams = sorted(int(k) for k in jh.keys())
    x_idx = np.arange(len(lams))
    y_h_d4 = [jh[str(l)]["worst_D4_D10_D11"]["4"] for l in lams]
    y_h_d10 = [jh[str(l)]["worst_D4_D10_D11"]["10"] for l in lams]
    y_nh_d4 = [jnh[str(l)]["worst_D4_D10_D11"]["4"] for l in lams]
    ax_c.axhline(0.0, color=BASELINE, lw=0.8, ls="--")
    ax_c.axvspan(2 - 0.35, 4 + 0.35, color=MUTED, alpha=0.45, zorder=0)
    ax_c.plot(x_idx, y_h_d4, "o-", color=PALETTE["blue"], label="$K_{\\mathrm{holo}}^{(\\Lambda)}$ ($D=4$)")
    ax_c.plot(x_idx, y_h_d10, "^--", color=PALETTE["green"], label="$K_{\\mathrm{holo}}^{(\\Lambda)}$ ($D=10$)")
    ax_c.plot(x_idx, y_nh_d4, "s:", color=PALETTE["red"], label="$K_{\\mathrm{nonholo}}^{(\\Lambda)}$ ($D=4$)")
    ax_c.set_yscale("symlog", linthresh=1e-5, linscale=0.5)
    ax_c.set_ylim(-2.0, 0.05)
    ax_c.set_yticks([-1.0, -1e-3, 0.0, 1e-3])
    ax_c.set_yticklabels(["$-1$", "$-10^{-3}$", "$0$", "$10^{-3}$"])
    ax_c.minorticks_off()
    ax_c.set_xticks(x_idx)
    ax_c.set_xticklabels([str(l) for l in lams], rotation=30, ha="right", fontsize=6.5)
    ax_c.set_xlabel("Elliptic deformation parameter $\\Lambda$")
    ax_c.set_ylabel("Worst rel. residue ($n \\leq 14$)")
    ax_c.text(3.0, -0.0025, "$D=4$ ghost-free\n$[-32,+16]$", ha="center", va="top", fontsize=6.0, color=PALETTE["blue"])
    ax_c.legend(loc="lower right", frameon=False, fontsize=6.0)

    # Panel (d): Generalized beta-sweep showing isolated rational islands
    bs = c1c["beta_sweep"]
    betas = [b["beta"] for b in bs]
    vals = [
        min(b["min_leg_s_le_10"], b["first_fail"]["min_leg_rel"] if b["first_fail"] else 0.0)
        for b in bs
    ]
    colors_b = [PALETTE["green"] if v > -1e-6 else PALETTE["red"] for v in vals]
    xb = np.arange(len(betas))
    ax_d.axhline(0.0, color=BASELINE, lw=0.8, ls="--")
    ax_d.bar(xb, vals, color=colors_b, width=0.62, edgecolor="none")
    for idx_b, (b_val, v_val) in enumerate(zip(betas, vals)):
        if v_val > -1e-6:
            ax_d.plot(idx_b, 0.02, marker="v", ms=3.5, color=PALETTE["green"])
    ax_d.set_ylim(-1.12, 0.14)
    ax_d.set_xticks(xb)
    ax_d.set_xticklabels([f"{b:.2g}" if abs(b - 1/3) > 1e-3 else "1/3" for b in betas], rotation=40, ha="right", fontsize=6.2)
    ax_d.set_xlabel("General radial exponent $\\beta$")
    ax_d.set_ylabel("Min Legendre partial wave ($s \\leq 15$)")
    ax_d.text(1.0, -0.42, "Ghost-free islands:\n$\\beta \\in \\{1/4, 1/3, 1/2, 1, 2\\}$", fontsize=6.2, color=PALETTE["green"])

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig1_worldsheet_critical_dimensions"))


def make_fig2(f1: dict, f1b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Certified D=5..10 scalar gravity SDP upper bounds vs candidate Wilson g00
    Ds = [10, 8, 6, 5]
    x_pos = np.arange(len(Ds))
    w = 0.32
    sb = f1b["scalar_gravity_D5_to_D10"]
    up_b2 = [sb[f"D={d}"]["B2_only"]["g00_upper"] for d in Ds]
    up_b24 = [sb[f"D={d}"]["B2_B4"]["g00_upper"] for d in Ds]
    ax_a.bar(x_pos - w / 2, up_b2, width=w, color=PALETTE["cyan"], label="Certified $B_2$ only")
    ax_a.bar(x_pos + w / 2, up_b24, width=w, color=PALETTE["blue"], label="Certified $B_2 + B_4$")

    pl = f1b["worldsheet_placement"]
    for cname, col, ls in (
        ("K_holo", PALETTE["red"], "--"),
        ("K_2", PALETTE["orange"], ":"),
        ("K_1", PALETTE["green"], "-."),
    ):
        g00 = pl[cname]["g00_sigma2"]
        ax_a.axhline(g00, color=col, ls=ls, lw=1.0)
    ax_a.text(0.02, pl["K_holo"]["g00_sigma2"] + 0.18, "$M^{(\\mathrm{holo})}: 1.57$", color=PALETTE["red"], fontsize=6.2)
    ax_a.text(0.02, pl["K_2"]["g00_sigma2"] + 0.16, "$M^{(2)}: 0.45$", color=PALETTE["orange"], fontsize=6.2)
    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels([f"D={d}" for d in Ds])
    ax_a.set_ylim(0, 11.8)
    ax_a.set_xlabel("Dimension $D$ (4-scalar gravity)")
    ax_a.set_ylabel("Upper bound $g_{0,0} M_{\\mathrm{gap}}^4 / 8\\pi G$")
    ax_a.legend(loc="upper left", frameon=False, fontsize=6.5)

    # Panel (b): Certified 4D IR divergence curve g00_upper vs 1/p_ir
    ir_sw = f1b["scalar_gravity_D4_ir_sweep"]
    inv_pir = np.array([1.0 / r["p_ir_cut"] for r in ir_sw])
    g4_up = np.array([r["g00_upper"] for r in ir_sw])
    fit = f1b["D4_ir_log_fit"]
    x_line = np.geomspace(inv_pir.min() * 0.8, inv_pir.max() * 1.2, 100)
    y_line = fit["slope"] * np.log(x_line) + fit["intercept"]
    ax_b.plot(x_line, y_line, "--", color=BASELINE, lw=1.0, label=f"Fit: {fit['slope']:.2f} $\\ln(1/p_{{\\mathrm{{IR}}}})$ {fit['intercept']:+.2f}")
    ax_b.plot(inv_pir, g4_up, "o", color=PALETTE["blue"], ms=4.5, label="Certified Clarabel SDP ($D=4$)")
    ax_b.set_xscale("log")
    ax_b.set_ylim(12, 78)
    ax_b.set_xlabel("Inverse IR cutoff $1/p_{\\mathrm{IR}}$")
    ax_b.set_ylabel("$D=4$ upper bound $g_{0,0}^{\\mathrm{max}}$")
    ax_b.legend(loc="upper left", frameon=False, fontsize=6.3)

    # Panel (c): Track 1A 5-point factorization SVD spectra (n=1, n=2)
    svd = f1["track_1a_5pt"]["factorization_svd"]
    ks = np.arange(1, 11)
    ax_c.axhline(1e-6, color=BASELINE, ls="--", lw=0.8)
    ax_c.plot(ks, svd["n=1"]["pure_VS"]["singular_values_rel"], "o-", color=PALETTE["blue"], label="VS $n=1$ (rank 6)")
    ax_c.plot(ks, svd["n=1"]["mult_all10"]["singular_values_rel"], "s--", color=PALETTE["orange"], label="Fam 5 all10 $n=1$ (rank 6)")
    ax_c.plot(ks, svd["n=2"]["pure_VS"]["singular_values_rel"], "^-", color=PALETTE["green"], label="VS $n=2$ (rank 1)")
    ax_c.plot(ks, svd["n=2"]["open_klt_internal"]["singular_values_rel"], "d:", color=PALETTE["red"], label="Open-KLT $n=2$ (rank 1)")
    ax_c.set_yscale("log")
    ax_c.set_ylim(1e-16, 3.0)
    ax_c.set_xlim(0.6, 10.4)
    ax_c.set_xticks(ks)
    ax_c.set_xlabel("Singular mode index $k$ (5-pt SVD)")
    ax_c.set_ylabel("Normalized singular value $\\sigma_k / \\sigma_0$")
    ax_c.legend(loc="lower left", frameon=False, fontsize=6.0)

    # Panel (d): IR Wilson (g00, g20) trade-off + certified D=10 4-scalar & 4-graviton bounds
    ir_w = f1["track_1c_worldsheet"]["ir_wilson"]
    pts = []
    for key, lbl, col, mk in (
        ("K_1", "$M^{(1)}$ (VS)", PALETTE["green"], "o"),
        ("K_2", "$M^{(2)}$ ($D_{\\mathrm{crit}}=8$)", PALETTE["orange"], "s"),
        ("K_holo", "$M^{(\\mathrm{holo})}$ ($D_{\\mathrm{crit}}=10$)", PALETTE["red"], "^"),
    ):
        d_k = ir_w[key]
        g00 = float(d_k["M_grav_g00_sigma2"])
        g20_k = [kk for kk in d_k.keys() if "g20" in kk][0]
        g20 = float(d_k[g20_k])
        pts.append((g00, g20, lbl, col, mk))
    ax_d.plot([p[0] for p in pts], [p[1] for p in pts], "-", color=MUTED, lw=1.2, zorder=1)
    for g00, g20, lbl, col, mk in pts:
        ax_d.plot(g00, g20, marker=mk, ms=5.5, color=col, zorder=3)
    ax_d.text(0.08, 2.38, "$M^{(1)}$ (0.00, 2.40)", fontsize=6.2, color=PALETTE["green"], va="center")
    ax_d.text(0.54, 1.94, "$M^{(2)}$ (0.45, 1.91)", fontsize=6.2, color=PALETTE["orange"], va="center")
    ax_d.text(1.62, 0.89, "$M^{(\\mathrm{holo})}$ (1.57, 0.86)", fontsize=6.2, color=PALETTE["red"], va="center")

    d10_scalar_up = sb["D=10"]["B2_only"]["g00_upper"]
    d10_grav_up = f1b["graviton_sugra_D10"]["g00_F_upper"]
    ax_d.axvline(d10_scalar_up, color=PALETTE["blue"], ls="--", lw=1.0)
    ax_d.text(d10_scalar_up - 0.08, 2.25, f"4-scalar $D=10$\nbound {d10_scalar_up:.2f}", ha="right", fontsize=6.0, color=PALETTE["blue"])
    ax_d.axvline(d10_grav_up, color=PALETTE["purple"], ls=":", lw=1.0)
    ax_d.text(d10_grav_up - 0.08, 1.45, f"4-grav $D=10$\nbound {d10_grav_up:.2f}", ha="right", fontsize=6.0, color=PALETTE["purple"])
    ax_d.set_xlim(-0.2, 3.8)
    ax_d.set_ylim(0.5, 2.75)
    ax_d.set_xlabel("IR Wilson coefficient $g_{0,0}$ ($\\sigma_2$)")
    ax_d.set_ylabel("IR Wilson coefficient $g_{2,0}$ ($\\sigma_2^2$)")

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig2_smeared_efthedron_and_5pt"))


def make_fig3(f2: dict, f3: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(1, 2, width=WIDE, ratio=0.45)
    ax_a, ax_b = axes[0], axes[1]

    # Panel (a): Front 2 Borchers-Wiesbrock modular inclusion defect vs algebra cutoff D
    Ds = [8, 16, 32, 64]
    full_d = [f2["scaling_by_D"][str(d)]["optimized"]["full_defect"] for d in Ds]
    ir_d = [f2["scaling_by_D"][str(d)]["optimized"]["ir_defect_gap"] for d in Ds]
    vac_d = [f2["scaling_by_D"][str(d)]["optimized"]["ir_defect_with_vac"] for d in Ds]
    ax_a.axhline(2.0 * math.pi, color=BASELINE, ls="--", lw=0.8)
    ax_a.text(9.0, 2.0 * math.pi - 0.16, "$2\\pi \\approx 6.283$ floor", fontsize=6.2, color=BASELINE)
    ax_a.axhline(f2["paper2_prop3_baseline"], color=PALETTE["purple"], ls=":", lw=0.9)
    ax_a.text(9.0, f2["paper2_prop3_baseline"] + 0.08, "Prior Prop. 3 (7.14)", fontsize=6.2, color=PALETTE["purple"])

    ax_a.plot(Ds, full_d, "o-", color=PALETTE["blue"], label="Full-space defect")
    ax_a.plot(Ds, ir_d, "s--", color=PALETTE["orange"], label="IR gap subspace")
    ax_a.plot(Ds, vac_d, "^:", color=PALETTE["green"], label="IR + vacuum subspace")
    ax_a.set_xscale("log", base=2)
    ax_a.set_xticks(Ds)
    ax_a.set_xticklabels([str(d) for d in Ds])
    ax_a.set_ylim(5.85, 7.45)
    ax_a.set_xlabel("Subalgebra cutoff dimension $D$ ($\\mathrm{dim}\\, \\mathcal{H}_N = (D/2)^2$)")
    ax_a.set_ylabel("Boost defect $\\|[K_M|_N,K_N] \\pm 2\\pi i\\Delta K\\|_F / \\|\\Delta K\\|_F$")
    ax_a.legend(loc="center right", frameon=False, fontsize=6.2)

    # Panel (b): Front 3 Infinitesimal Rigidity & Non-Self-Dual Jacobi Elimination Summary
    rig = f3["nsd_closure_search"]["infinitesimal_rigidity_O_eps"]
    nl = f3["nsd_closure_search"]["nonlinear_blocks"]
    cats = [
        "{2,3} d2\n$O(\\varepsilon)$",
        "{1..3} d1\n$O(\\varepsilon)$",
        "{1..3} d2\n$O(\\varepsilon)$",
        "Blk A\n{2}",
        "Blk B2\ngr.{2,3}",
        "Blk C\nun.{2,3}",
    ]
    n_eqs = [
        rig["spin2_3_deg2"]["n_unique_linear_rows"],
        rig["spins_1_to_3_deg1"]["n_unique_linear_rows"],
        rig["spins_1_to_3_deg2"]["n_unique_linear_rows"],
        nl["block_A_spin2_deg2"]["n_eqs"],
        nl["block_B2_graded_2_3_deg2"]["n_eqs"],
        nl["block_C_ungraded_2_3_deg1"]["n_eqs"],
    ]
    n_vars = [
        rig["spin2_3_deg2"]["n_total_params"],
        rig["spins_1_to_3_deg1"]["n_total_params"],
        rig["spins_1_to_3_deg2"]["n_total_params"],
        nl["block_A_spin2_deg2"]["n_vars"],
        nl["block_B2_graded_2_3_deg2"]["n_vars"],
        nl["block_C_ungraded_2_3_deg1"]["n_vars"],
    ]
    x_c = np.arange(len(cats))
    w = 0.36
    ax_b.bar(x_c - w / 2, n_eqs, width=w, color=PALETTE["cyan"], label="Jacobi eqs")
    ax_b.bar(x_c + w / 2, n_vars, width=w, color=PALETTE["blue"], label="Ansatz params")
    ax_b.set_yscale("log")
    ax_b.set_ylim(3, 30000)
    ax_b.set_xticks(x_c)
    ax_b.set_xticklabels(cats, fontsize=5.8, rotation=20, ha="right")
    ax_b.set_ylabel("Exact system count (log scale)")
    ax_b.text(1.0, 7500, "0 first-order deformations\n(rank = 48, 375, 750)", fontsize=6.1, color=PALETTE["blue"])
    ax_b.text(4.0, 2200, "0 genuine $[w^3,\\bar{w}^3]$ mixings\n(only diagonal semidirect)", fontsize=6.1, color=PALETTE["red"], ha="center")
    ax_b.legend(loc="upper right", frameon=False, fontsize=6.2)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig3_modular_inclusions_and_twistor"))


def make_fig4(f4: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 1-matrix BIPZ convergence vs L_max
    cal = f4["calibration_1mat_BIPZ_g1"]["levels"]
    Ls = [c["L_max"] for c in cal]
    widths = [c["width"] for c in cal]
    ax_a.axhline(1e-4, color=BASELINE, ls="--", lw=0.8)
    ax_a.plot(Ls, widths, "o-", color=PALETTE["blue"])
    ax_a.set_yscale("log")
    ax_a.set_ylim(4e-5, 1.2)
    ax_a.set_xticks(Ls)
    ax_a.set_xlabel("Hankel truncation level $L_{\\max}$ (1-matrix BIPZ)")
    ax_a.set_ylabel("Clarabel interval width $\\Delta \\langle \\mathrm{Tr}\\, X^2 \\rangle$")
    ax_a.text(7.2, 2.0e-4, "Target $<10^{-4}$ met at $L=14$\n($8.14\\times 10^{-5}$, exact $0.51615$)", fontsize=6.1, color=PALETTE["blue"])

    # Panel (b): 2-matrix YM L=6 bounds vs coupling g
    ym = f4["ym_2mat_L6_sweep"]
    gs = [r["g"] for r in ym]
    ymins = [r["t_X2"]["min"] for r in ym]
    ymaxs = [r["t_X2"]["max"] for r in ym]
    ax_b.fill_between(gs, ymins, ymaxs, color=PALETTE["cyan"], alpha=0.28)
    ax_b.plot(gs, ymins, "o-", color=PALETTE["blue"], label="Lower bound")
    ax_b.plot(gs, ymaxs, "s--", color=PALETTE["purple"], label="Upper bound")
    ax_b.set_xscale("log")
    ax_b.set_ylim(0.05, 1.08)
    ax_b.set_xlabel("2-Matrix Yang-Mills coupling $g$ ($L_{\\max}=6$)")
    ax_b.set_ylabel("Bounded observable $\\langle \\mathrm{Tr}\\, X^2 \\rangle$")
    ax_b.legend(loc="lower left", frameon=False, fontsize=6.3)

    # Panel (c): 4-matrix IKKT <Tr X_0^2> Lorentzian sweep
    ikkt = f4["ikkt_4mat_L6_lorentzian_sweep"]
    feas = [r for r in ikkt if r["t_X0_sq"]["min"] is not None]
    etas = [r["eta_0"] for r in feas]
    x0_lo = [r["t_X0_sq"]["min"] for r in feas]
    x0_hi = [r["t_X0_sq"]["max"] for r in feas]
    ax_c.axvline(0.0, color=BASELINE, ls="--", lw=0.8)
    ax_c.axvline(-1.0, color=PALETTE["red"], ls=":", lw=1.0)
    ax_c.fill_between(etas, x0_lo, x0_hi, color=PALETTE["orange"], alpha=0.25)
    ax_c.plot(etas, x0_lo, "o-", color=PALETTE["blue"], label="$\\langle \\mathrm{Tr}\\, X_0^2 \\rangle$ min")
    ax_c.plot(etas, x0_hi, "s--", color=PALETTE["red"], label="$\\langle \\mathrm{Tr}\\, X_0^2 \\rangle$ max")
    ax_c.plot(-1.0, 1.5, marker="X", ms=6.5, color=PALETTE["red"], ls="none", label="Infeasible ($\\eta_0=-1$)")
    ax_c.set_yscale("log")
    ax_c.set_xlim(-1.12, 1.12)
    ax_c.set_ylim(0.4, 600.0)
    ax_c.set_xlabel("Temporal signature deformation $\\eta_0$")
    ax_c.set_ylabel("Bounded $\\langle \\mathrm{Tr}\\, X_0^2 \\rangle$ (log scale)")
    ax_c.legend(loc="upper right", frameon=False, fontsize=6.0)

    # Panel (d): 4-matrix IKKT <Tr X_1^2> Lorentzian sweep
    x1_lo = [r["t_X1_sq"]["min"] for r in feas]
    x1_hi = [r["t_X1_sq"]["max"] for r in feas]
    ax_d.axvline(0.0, color=BASELINE, ls="--", lw=0.8)
    ax_d.axvline(-1.0, color=PALETTE["red"], ls=":", lw=1.0)
    ax_d.fill_between(etas, x1_lo, x1_hi, color=PALETTE["green"], alpha=0.22)
    ax_d.plot(etas, x1_lo, "o-", color=PALETTE["green"], label="$\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$ min")
    ax_d.plot(etas, x1_hi, "s--", color=PALETTE["orange"], label="$\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$ max")
    ax_d.plot(-1.0, 1.5, marker="X", ms=6.5, color=PALETTE["red"], ls="none", label="Infeasible ($\\eta_0=-1$)")
    ax_d.set_yscale("log")
    ax_d.set_xlim(-1.12, 1.12)
    ax_d.set_ylim(0.5, 60.0)
    ax_d.set_xlabel("Temporal signature deformation $\\eta_0$")
    ax_d.set_ylabel("Bounded $\\langle \\mathrm{Tr}\\, X_1^2 \\rangle$ (log scale)")
    ax_d.legend(loc="upper right", frameon=False, fontsize=6.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig4_lorentzian_matrix_bootstrap"))


def main() -> None:
    f1 = json.loads((ARTIFACTS_DIR / "front1_worldsheet_5pt_results.json").read_text())
    f1b = json.loads((ARTIFACTS_DIR / "front1b_smeared_sdp_results.json").read_text())
    f2 = json.loads((ARTIFACTS_DIR / "front2_modular_results.json").read_text())
    f3 = json.loads((ARTIFACTS_DIR / "front3_twistor_results.json").read_text())
    f4 = json.loads((ARTIFACTS_DIR / "front4_matrix_bootstrap_results.json").read_text())

    make_fig1(f1)
    make_fig2(f1, f1b)
    make_fig3(f2, f3)
    make_fig4(f4)
    print("All 4 Phase 1 figures generated.")


if __name__ == "__main__":
    main()
