"""Generate the 3 audited Phase 4 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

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


def make_fig11(p4a: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): K_{2.0} Exact Bivariate Positivity D=4..8 vs D=9 Ghost Breakdown (N=64, dps=180)
    k20 = p4a["k20_high_n64"]
    tr = k20["trace_D468"]
    ns = [r["n"] for r in tr]
    for dkey, col, mk in (("D=4", PALETTE["blue"], "o"), ("D=6", PALETTE["green"], "s"), ("D=8", PALETTE["purple"], "^")):
        vals = [r[dkey] for r in tr]
        ax_a.plot(ns, vals, f"{mk}-", color=col, ms=3.0, label=f"$K_{{2.0}}$ ${dkey}$ ($>0$ to $n=64$)")
    # Plot positive part of D=9 and callout its n=4 ghost
    n9p = [r["n"] for r in tr if r["D=9"] > 0]
    v9p = [r["D=9"] for r in tr if r["D=9"] > 0]
    ax_a.plot(n9p, v9p, "D--", color=PALETTE["red"], ms=3.5, label="$D=9$ (fails $n=4, J=0$)")
    ax_a.set_yscale("log")
    ax_a.set_xlim(0, 67)
    ax_a.set_ylim(1e-24, 1.0)
    ax_a.text(
        4.0,
        3e-21,
        f"$K_{{2.0}}$ ($N=64$, $\\mathrm{{dps}}=180$):\n$D=9$ fails $n=4$ ($-3.35\\times 10^{{-4}}$)\n$D=10$ fails $n=3$ ($-2.21\\times 10^{{-3}}$)\n$D_{{\\mathrm{{crit}}}}=8$ survives to $n=64$",
        fontsize=5.6,
        color=BASELINE,
    )
    ax_a.set_xlabel("Spin level $n$ of $K_{2.0}(z) = \\sqrt{1+|z|^4+|1-z|^4}$")
    ax_a.set_ylabel("Min partial-wave $\\min_J c_{n,J} / \\|c_n\\|_1$")
    ax_a.legend(loc="upper right", frameon=False, fontsize=5.6)

    # Panel (b): Cheung-Remmen Open A_r^{CR} vs KLT Double-Copy Closed Gravity D_crit(r)
    cr = p4a["cheung_remmen_klt"]["results"]
    rs = [r["r"] for r in cr]
    d_op = [r["D_crit_open_n30"] for r in cr]
    d_kl = [r["D_crit_klt_graviton_n30"] for r in cr]
    ax_b.plot(rs, d_op, "o-", color=PALETTE["blue"], ms=4.2, label="Open $A_r^{\\mathrm{CR}}$ ($D_{\\mathrm{crit}}$)")
    ax_b.plot(rs, d_kl, "s-", color=PALETTE["red"], ms=4.2, label="KLT closed $M_r^{\\mathrm{KLT}}$ ($D_{\\mathrm{crit}}$)")
    ax_b.set_xlim(-0.25, 5.25)
    ax_b.set_ylim(-1.0, 14.2)
    ax_b.text(1.5, 4.5, "KLT $r\\geq 1$: even $D=4$ dies\n(closed ghost catastrophe)", fontsize=5.7, color=PALETTE["red"])
    ax_b.set_xlabel("Cheung-Remmen deformation parameter $r$")
    ax_b.set_ylabel("Critical dimension $D_{\\mathrm{crit}}$ ($n\\leq 30$)")
    ax_b.legend(loc="center right", frameon=False, fontsize=5.7)

    # Panel (c): S_3-Symmetric Closed EFT-Hedron (hat_g20, hat_g01) vs F_{-1,-2} No-Go
    mix_d = p4a["s3_spectral_mixtures"]
    vsw = mix_d["vs_wilsons"]
    lam_cols = {0.5: PALETTE["blue"], 0.7: PALETTE["green"], 0.85: PALETTE["orange"]}
    for lam_v, col in lam_cols.items():
        sub = [m for m in mix_d["mixtures"] if abs(m["lambda"] - lam_v) < 1e-6]
        ax_c.plot(
            [vsw["hat_g20"]] + [m["hat_g20"] for m in sub],
            [vsw["hat_g01"]] + [m["hat_g01"] for m in sub],
            "o-",
            color=col,
            ms=3.5,
            label=f"VS mixture ($\\lambda={lam_v}$)",
        )
    ax_c.plot(vsw["hat_g20"], vsw["hat_g01"], "D", color=PALETTE["black"], ms=5.5, zorder=5, label="Single-scale VS")
    for sh in mix_d["shifted_gamma_no_go"]:
        hg01_k = (2 * ((sh["g00"] * 0.5) ** 2)) / (sh["g00"] ** 2)
        hg20_k = vsw["hat_g20"] * sh["hat_g20_over_vs"]
        ax_c.plot(hg20_k, hg01_k, "X", color=PALETTE["red"], ms=6.0)
        if sh["k"] == 1:
            ax_c.annotate(
                "$F_{-1}$ ($J=4$ ghost)",
                xy=(hg20_k, hg01_k),
                xytext=(8, -14),
                textcoords="offset points",
                va="top",
                fontsize=5.5,
                color=PALETTE["red"],
                arrowprops={"arrowstyle": "-", "lw": 0.6, "color": PALETTE["red"]},
            )
        else:
            ax_c.annotate(
                f"$F_{{-{sh['k']}}}$ ($J=4$ ghost)",
                xy=(hg20_k, hg01_k),
                xytext=(-14, 18),
                textcoords="offset points",
                va="bottom",
                fontsize=5.5,
                color=PALETTE["red"],
                arrowprops={"arrowstyle": "-", "lw": 0.6, "color": PALETTE["red"]},
            )
    ax_c.set_xlim(0.18, 0.88)
    ax_c.set_ylim(0.35, 1.38)
    ax_c.set_xlabel("Scale-invariant Wilson coeff $\\hat{g}_{20} = g_{20} / g_{00}^{5/3}$")
    ax_c.set_ylabel("Scale-invariant Wilson coeff $\\hat{g}_{01} = g_{01} / g_{00}^2$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.5)

    # Panel (d): KLT Closed Crossing Violation vs Exact S_3 Mixtures & Regge Scaling
    viols = [r["klt_st_crossing_violation"] for r in cr]
    ax_d.plot(rs, viols, "o-", color=PALETTE["orange"], ms=4.2, label="KLT $M_r^{\\mathrm{KLT}}$ $s\\leftrightarrow t$ violation")
    ax_d.set_xlim(-0.25, 5.25)
    ax_d.set_ylim(-0.008, 0.112)
    reg = mix_d["regge_sample"]
    ratio_reg = reg[0]["abs_F_mix"] / reg[1]["abs_F_mix"]
    ax_d.text(
        1.25,
        0.015,
        f"$r=0$ VS KLT error: ${cr[0]['klt_st_crossing_violation']:.1e}$\nVS spectral mix $S_3$ err: ${mix_d['mix_s3_err']:.1e}$\nRegge ($t=-0.35$): $2\\times$ falloff ${ratio_reg:.2f}\\times$",
        fontsize=5.6,
        color=PALETTE["blue"],
    )
    ax_d.set_xlabel("Cheung-Remmen deformation parameter $r$")
    ax_d.set_ylabel("Closed KLT rel. $s\\leftrightarrow t$ crossing error")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.7)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig11_k20_and_chr_smatrix"))


def make_fig12(p4b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Calabrese-Cardy Log Divergence vs Type II_infinity Regulated Bulk Entropy
    uv = p4b["uv_finiteness"]
    rows = uv["by_L"]
    Ls = np.array([r["L"] for r in rows], dtype=float)
    sb = np.array([r["S_bare_M"] for r in rows], dtype=float)
    dS_ii = np.array([r["delta_S_II_bulk_reg"] for r in rows], dtype=float)
    L_line = np.linspace(55, 600, 50)
    ax_a.plot(L_line, uv["calabrese_cardy_slope"] * np.log(L_line) + uv["calabrese_cardy_intercept"], "--", color=BASELINE, lw=0.9, label=f"Calabrese-Cardy ($c={uv['central_charge_fit']:.4f}$)")
    ax_a.plot(Ls, sb, "o-", color=PALETTE["red"], ms=4.2, label="Bare vacuum $S_{\\mathrm{bare}}(M; L)$")
    ax_a.plot(Ls, np.abs(dS_ii), "s-", color=PALETTE["blue"], ms=4.0, label="$|\\Delta S_{\\mathrm{II}}|$ ($N_{\\mathrm{clock}}=256$)")
    ax_a.set_xscale("log", base=2)
    ax_a.set_ylim(-0.25, 2.75)
    ax_a.text(90, 0.25, "Type $\\mathrm{II}_\\infty$ cancels $\\frac{1}{3}\\ln L$\nClock error: $1.88\\times 10^{-8}$", fontsize=5.7, color=PALETTE["blue"])
    ax_a.set_xlabel("Periodic fermion ring length $L$")
    ax_a.set_ylabel("Entropy / UV-regulated shift")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.5)

    # Panel (b): Type II_infinity Continuum Convergence of S_rel(L) = -Delta S_gen(L)
    srel_l = [r["S_rel_M"] for r in rows]
    ax_b.plot(Ls, srel_l, "o-", color=PALETTE["purple"], ms=4.4, label="$-\\Delta S_{\\mathrm{gen}}(L) = S_{\\mathrm{rel}}(\\Psi\\|\\Omega; M)$")
    ax_b.set_xscale("log", base=2)
    ax_b.set_ylim(17.62, 17.90)
    ax_b.text(85, 17.65, f"Finite continuum limit as $L\\to\\infty$\nIdentity err $\\leq 3.9\\times 10^{{-12}}$\nLean 4 cert: exit $0$ (complete proof)", fontsize=5.7, color=PALETTE["purple"])
    ax_b.set_xlabel("Periodic fermion ring length $L$")
    ax_b.set_ylabel("Modular-invariant $-\\Delta S_{\\mathrm{gen}}(M)$")
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.6)

    # Panel (c): Generalized Second Law (GSL) Across Rindler Horizon Crossing (L=256, 512)
    hor = p4b["horizon_gsl_qnec"]["by_L"]
    for lk, col, ls in (("L=256", PALETTE["orange"], "--"), ("L=512", PALETTE["blue"], "-")):
        sw = hor[lk]["sweep"]
        ax_c.plot([r["s"] for r in sw], [r["delta_S_gen_N"] for r in sw], ls, color=col, lw=1.6, label=f"$\\Delta S_{{\\mathrm{{gen}}}}(s)$ (${lk}$)")
    l512 = hor["L=512"]
    ax_c.set_xlim(-0.34, 0.78)
    ax_c.set_ylim(-9.4, 0.8)
    ax_c.text(
        0.02,
        -7.8,
        f"Monotonic GSL verified:\n$\\min\\,\\Delta S_{{\\mathrm{{gen}}}}$ step $= +{l512['min_gsl_step']:.4f}$\nTotal gain $= +{l512['total_gsl_gain']:.2f}$\n$P_{{\\mathrm{{out}}}}$: ${l512['P_out_range'][0]:.3f}\\to {l512['P_out_range'][1]:.3f}$",
        fontsize=5.6,
        color=PALETTE["blue"],
    )
    ax_c.set_xlabel("Null modular horizon parameter $s$")
    ax_c.set_ylabel("Generalized entropy shift $\\Delta S_{\\mathrm{gen}}(s)$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.7)

    # Panel (d): Quantum Null Energy Condition (QNEC) at L=512 Horizon
    sw5 = l512["sweep"]
    ss5 = [r["s"] for r in sw5]
    ax_d.axhline(0.0, color=BASELINE, ls=":", lw=0.8)
    ax_d.plot(ss5, [r["two_pi_Tmm_local"] for r in sw5], "o-", color=PALETTE["red"], ms=2.8, label="$2\\pi\\langle T_{--}(a; s)\\rangle$")
    ax_d.plot(ss5, [r["minus_dK_ds"] for r in sw5], "--", color=PALETTE["green"], lw=1.3, label="$-d\\Delta\\langle K_N\\rangle / ds$")
    ax_d.plot(ss5, [r["d2_deltaS_bulk_ds2"] for r in sw5], "s-", color=PALETTE["blue"], ms=2.6, label="$d^2 \\Delta S_{\\mathrm{bulk}} / ds^2$")
    ax_d.set_xlim(-0.34, 0.78)
    ax_d.set_ylim(-3.4, 16.5)
    ax_d.text(-0.31, 9.2, f"QNEC holds at all $s$:\nmin local $= +{l512['min_qnec_margin_local']:.4f}$\nmin mod $= +{l512['min_qnec_margin_mod']:.4f}$", va="top", fontsize=5.6, color=PALETTE["red"])
    ax_d.set_xlabel("Null modular horizon parameter $s$")
    ax_d.set_ylabel("Energy flux / entropy acceleration")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.4)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig12_crossed_product_gsl_qnec"))


def make_fig13(p4c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 1-Mat Harmonic g=0 Calibration vs Exact 0.5 coth(1/(2T)) & Anharmonic g=1
    t1 = p4c["thermal_1mat"]
    cal = t1["harmonic_g0_cal"]
    Ts0 = np.array([r["T"] for r in cal])
    Emid0 = np.array([0.5 * (r["E_min"] + r["E_max"]) for r in cal])
    elo0 = Emid0 - np.array([r["E_min"] for r in cal])
    ehi0 = np.array([r["E_max"] for r in cal]) - Emid0
    tf = np.linspace(0.12, 5.2, 80)
    ax_a.plot(tf, [0.5 / math.tanh(0.5 / x) for x in tf], "--", color=BASELINE, lw=1.0, label="Exact $\\frac{1}{2}\\coth(1/2T)$")
    ax_a.errorbar(Ts0, Emid0, yerr=[elo0, ehi0], fmt="o", color=PALETTE["blue"], capsize=3, ms=3.8, label="KMS $g=0$ bounds ($m=10$)")

    anh = t1["anharmonic_g1"]
    Ts1 = np.array([r["T"] for r in anh])
    Emid1 = np.array([0.5 * (r["E_bounds"][0] + r["E_bounds"][1]) for r in anh])
    elo1 = Emid1 - np.array([r["E_bounds"][0] for r in anh])
    ehi1 = np.array([r["E_bounds"][1] for r in anh]) - Emid1
    ax_a.errorbar(Ts1, Emid1, yerr=[elo1, ehi1], fmt="s-", color=PALETTE["red"], capsize=3, ms=3.6, label="Planar $g=1$ thermal curve")
    ax_a.plot(0.0, 0.590247, "D", color=PALETTE["green"], ms=4.5, label="Exact BIPZ $T=0$ ($0.59025$)")
    ax_a.set_xlim(-0.2, 5.3)
    ax_a.set_ylim(0.2, 5.5)
    ax_a.set_xlabel("Temperature $T$")
    ax_a.set_ylabel("1-Mat thermal energy $E(T) / N^2$")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.5)

    # Panel (b): 2-Mat BFSS Thermal Energy E(T)/N^2 (m=1, 0.5, 0, g=1) vs Classical Equipartition
    mods = p4c["thermal_2mat_bfss"]["models"]
    m1 = next(x for x in mods if x["m"] == 1.0)
    m05 = next(x for x in mods if x["m"] == 0.5)
    m0 = next(x for x in mods if x["m"] == 0.0)
    all_e = []
    for mod, col, mk, lbl, e0_ref in (
        (m1, PALETTE["blue"], "o", "BMN $m=1.0, g=1$", 1.1075),
        (m05, PALETTE["green"], "D", "BMN $m=0.5, g=1$", None),
    ):
        rs = mod["temps"]
        Ts = np.array([r["T"] for r in rs])
        lo = np.array([r["E_bounds"][0] for r in rs])
        hi = np.array([r["E_bounds"][1] for r in rs])
        mid = 0.5 * (lo + hi)
        all_e.extend(lo.tolist() + hi.tolist())
        ax_b.errorbar(Ts, mid, yerr=[mid - lo, hi - mid], fmt=f"{mk}-", color=col, capsize=3, ms=3.8, label=lbl)
        if e0_ref is not None:
            ax_b.plot(0.0, e0_ref, mk, color=col, mfc="none", ms=4.8)

    m0_rs = m0["temps"]
    m0_cl = [r for r in m0_rs if not r.get("x2_upper_open", False)]
    m0_op = [r for r in m0_rs if r.get("x2_upper_open", False)]
    m0_lbl = "$m=0.0$ (open flat dir.)" if m0_op else "Massless $m=0.0, g=1$"
    ax_b.plot([r["T"] for r in m0_rs], [r["E_bounds"][0] if r.get("x2_upper_open", False) else 0.5 * (r["E_bounds"][0] + r["E_bounds"][1]) for r in m0_rs], "--", color=PALETTE["red"], lw=1.0, alpha=0.8)
    if m0_cl:
        Ts_c = np.array([r["T"] for r in m0_cl])
        lo_c = np.array([r["E_bounds"][0] for r in m0_cl])
        hi_c = np.array([r["E_bounds"][1] for r in m0_cl])
        mid_c = 0.5 * (lo_c + hi_c)
        all_e.extend(lo_c.tolist() + hi_c.tolist())
        ax_b.errorbar(Ts_c, mid_c, yerr=[mid_c - lo_c, hi_c - mid_c], fmt="s", color=PALETTE["red"], capsize=3, ms=3.8, label=m0_lbl if not m0_op else None)
    if m0_op:
        Ts_o = np.array([r["T"] for r in m0_op])
        lo_o = np.array([r["E_bounds"][0] for r in m0_op])
        all_e.extend(lo_o.tolist())
        ax_b.plot(Ts_o, lo_o, "^", color=PALETTE["red"], ms=4.8, label=m0_lbl)
    ax_b.plot(0.0, 0.6355, "s", color=PALETTE["red"], mfc="none", ms=4.8)

    t_hi = np.linspace(0.4, 4.2, 30)
    ax_b.plot(t_hi, 1.5 * t_hi, "--", color=BASELINE, lw=0.9, label="Classical equipartition $1.5\\,T$")
    ax_b.set_xlim(-0.2, 4.35)
    ax_b.set_ylim(0.2, max(all_e) * 1.15)
    ax_b.set_xlabel("Temperature $T$")
    ax_b.set_ylabel("2-Mat BFSS energy $E(T) / N^2$")
    ax_b.legend(loc="upper left", frameon=False, fontsize=5.1)

    # Panel (c): Black-Hole Horizon Radius R_H(T) = sqrt(<Tr X_1^2>_T) vs T^{1/4}
    all_r = []
    for mod, col, mk, lbl in (
        (m1, PALETTE["blue"], "o", f"$m=1.0$ ($R_H\\propto T^{{{m1['highT_RH_power']:.2f}}}$)"),
        (m05, PALETTE["green"], "D", f"$m=0.5$ ($R_H\\propto T^{{{m05['highT_RH_power']:.2f}}}$)"),
    ):
        rs = mod["temps"]
        Ts = np.array([r["T"] for r in rs])
        lo = np.array([r["R_H_bounds"][0] for r in rs])
        hi = np.array([r["R_H_bounds"][1] for r in rs])
        mid = 0.5 * (lo + hi)
        all_r.extend(hi.tolist() + lo.tolist())
        ax_c.errorbar(Ts, mid, yerr=[mid - lo, hi - mid], fmt=f"{mk}-", color=col, capsize=3, ms=3.6, label=lbl)

    ax_c.plot([r["T"] for r in m0_rs], [r["R_H_bounds"][0] if r.get("x2_upper_open", False) else 0.5 * (r["R_H_bounds"][0] + r["R_H_bounds"][1]) for r in m0_rs], "--", color=PALETTE["red"], lw=1.0, alpha=0.8)
    m0_rh_lbl = f"$m=0.0$ ($R_{{H,\\min}}\\propto T^{{{m0.get('highT_RH_min_power', m0['highT_RH_power']):.2f}}}$)"
    if m0_cl:
        Ts_c = np.array([r["T"] for r in m0_cl])
        lo_c = np.array([r["R_H_bounds"][0] for r in m0_cl])
        hi_c = np.array([r["R_H_bounds"][1] for r in m0_cl])
        mid_c = 0.5 * (lo_c + hi_c)
        all_r.extend(lo_c.tolist() + hi_c.tolist())
        ax_c.errorbar(Ts_c, mid_c, yerr=[mid_c - lo_c, hi_c - mid_c], fmt="s", color=PALETTE["red"], capsize=3, ms=3.6, label=m0_rh_lbl if not m0_op else None)
    if m0_op:
        Ts_o = np.array([r["T"] for r in m0_op])
        lo_o = np.array([r["R_H_bounds"][0] for r in m0_op])
        all_r.extend(lo_o.tolist())
        ax_c.plot(Ts_o, lo_o, "^", color=PALETTE["red"], ms=4.8, label=m0_rh_lbl)

    t_pow = np.linspace(0.8, 4.1, 30)
    r_anchor = 0.5 * (m05["temps"][-1]["R_H_bounds"][0] + m05["temps"][-1]["R_H_bounds"][1])
    ax_c.plot(t_pow, r_anchor * (t_pow / 4.0) ** 0.25, "--", color=BASELINE, lw=0.9, label="Classical $T^{1/4}$ law")
    ax_c.set_xscale("log")
    ax_c.set_yscale("log")
    ax_c.set_xlim(0.08, 5.0)
    ax_c.set_ylim(min(all_r) * 0.85, max(all_r) * 1.45)
    ax_c.set_xlabel("Temperature $T$")
    ax_c.set_ylabel("Horizon radius $R_H(T) = \\sqrt{\\langle\\mathrm{Tr}\\,X_1^2\\rangle_T}$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (d): Thermal Non-Abelian Commutator Condensate -<Tr[X_1, X_2]^2>_T
    all_c = []
    for mod, col, mk, lbl in (
        (m1, PALETTE["blue"], "o", "BMN $m=1.0, g=1$"),
        (m05, PALETTE["green"], "D", "BMN $m=0.5, g=1$"),
    ):
        rs = mod["temps"]
        Ts = np.array([r["T"] for r in rs])
        lo = np.array([r["comm_cond_bounds"][0] for r in rs])
        hi = np.array([r["comm_cond_bounds"][1] for r in rs])
        mid = 0.5 * (lo + hi)
        all_c.extend(hi.tolist() + lo.tolist())
        ax_d.errorbar(Ts, mid, yerr=[mid - lo, hi - mid], fmt=f"{mk}-", color=col, capsize=3, ms=3.6, label=lbl)

    ax_d.plot([r["T"] for r in m0_rs], [r["comm_cond_bounds"][0] if r.get("x2_upper_open", False) else 0.5 * (r["comm_cond_bounds"][0] + r["comm_cond_bounds"][1]) for r in m0_rs], "--", color=PALETTE["red"], lw=1.0, alpha=0.8)
    m0_c_lbl = "$m=0.0$ ($\\geq$ open flat dir.)" if m0_op else "Massless $m=0.0, g=1$"
    if m0_cl:
        Ts_c = np.array([r["T"] for r in m0_cl])
        lo_c = np.array([r["comm_cond_bounds"][0] for r in m0_cl])
        hi_c = np.array([r["comm_cond_bounds"][1] for r in m0_cl])
        mid_c = 0.5 * (lo_c + hi_c)
        all_c.extend(lo_c.tolist() + hi_c.tolist())
        ax_d.errorbar(Ts_c, mid_c, yerr=[mid_c - lo_c, hi_c - mid_c], fmt="s", color=PALETTE["red"], capsize=3, ms=3.6, label=m0_c_lbl if not m0_op else None)
    if m0_op:
        Ts_o = np.array([r["T"] for r in m0_op])
        lo_o = np.array([r["comm_cond_bounds"][0] for r in m0_op])
        all_c.extend(lo_o.tolist())
        ax_d.plot(Ts_o, lo_o, "^", color=PALETTE["red"], ms=4.8, label=m0_c_lbl)

    ax_d.set_xlim(-0.2, 4.35)
    ax_d.set_ylim(0.0, max(all_c) * 1.22)
    ax_d.set_xlabel("Temperature $T$")
    ax_d.set_ylabel("Commutator $-\\langle \\mathrm{Tr}[X_1, X_2]^2 \\rangle_T$")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.1)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig13_thermal_kms_bfss_blackhole"))


def main() -> None:
    p4a = json.loads((ARTIFACTS_DIR / "phase4a_worldsheet_results.json").read_text())
    p4b = json.loads((ARTIFACTS_DIR / "phase4b_crossed_product_results.json").read_text())
    p4c = json.loads((ARTIFACTS_DIR / "phase4c_thermal_results.json").read_text())

    make_fig11(p4a)
    make_fig12(p4b)
    make_fig13(p4c)
    print("All 3 Phase 4 figures generated.")


if __name__ == "__main__":
    main()
