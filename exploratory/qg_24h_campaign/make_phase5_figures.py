"""Generate the 3 audited Phase 5 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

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


def make_fig14(p5a: dict, p3a: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): K_holo vs K_2.0 Ghost Cascade (all-J and mid-spin J>=n/2 wave through D=4)
    kholo_f = p3a["kholo_ghost_theorem"]["first_fail_by_D"]
    k20 = p5a["k20_n115_verdict"]
    k20_all = k20["first_fail_by_D"]
    k20_mid = k20["mid_spin_first_fail_by_D"]

    Ds = np.array([4, 5, 6, 7, 8, 9, 10])
    nf_holo = [kholo_f[str(D)]["n_fail"] for D in Ds]
    nf_k2_all = [k20_all[str(D)]["n_fail"] for D in Ds]
    nf_k2_mid = [k20_mid[str(D)]["n_fail"] for D in Ds]

    ax_a.plot(Ds, nf_holo, "s--", color=PALETTE["orange"], ms=4.0, label="$K_{\\mathrm{holo}}$ first fail ($D=4$ at $n=105$)")
    ax_a.plot(Ds, nf_k2_mid, "o-", color=PALETTE["blue"], ms=4.2, label="$K_{2.0}$ mid-spin ($J\\geq n/2$) ghost wave")
    ax_a.plot(Ds, nf_k2_all, "^:", color=PALETTE["red"], ms=4.2, label="$K_{2.0}$ overall first fail ($J=0$ for $D\\geq 9$)")
    ax_a.axhline(64, color=BASELINE, ls=":", lw=0.8, label="Phase 4 horizon ($n=64$)")
    ax_a.text(4.15, 38, "$K_{2.0}$ collapses to $D_{\\mathrm{crit}}=0$:\n$D=8\\to n=66,\\; \\dots,\\; D=4\\to n=98$", fontsize=5.4, color=PALETTE["blue"])
    ax_a.set_xlim(3.6, 10.4)
    ax_a.set_ylim(-5, 118)
    ax_a.set_xlabel("Spacetime dimension $D$")
    ax_a.set_ylabel("First unitarity-violating level $n_{\\mathrm{fail}}$")
    ax_a.legend(loc="lower left", frameon=False, fontsize=5.1)

    # Panel (b): K_2.0 D=8 Even-Spin Partial Wave Profile at n=64, 90, 115
    prof = k20["profiles_n64_90_115"]
    for n_key, col, ls, lbl in (
        ("n=64", PALETTE["green"], "-", "$n=64$ ($>0$ everywhere)"),
        ("n=90", PALETTE["orange"], "--", "$n=90$ (negative trough $J\\approx n$)"),
        ("n=115", PALETTE["red"], "-", "$n=115$ (deepening ghost wave)"),
    ):
        arr = np.array(prof[n_key]["8"], dtype=float)
        j_frac = np.linspace(0.0, 1.0, len(arr))
        # Signed-log transform clipped below 1e-6 so +/- regions near trough remain crisp
        slog = np.sign(arr) * np.log10(1.0 + np.abs(arr) / 1e-6)
        ax_b.plot(j_frac, slog, ls, color=col, lw=1.25, label=lbl)
    ax_b.axhline(0.0, color=BASELINE, ls=":", lw=0.8)
    ax_b.set_xlim(0.25, 1.02)
    ax_b.set_xlabel("Normalized even spin $J / (2n)$ ($K_{2.0}$, $D=8$)")
    ax_b.set_ylabel("$\\mathrm{sgn}(c_{n,J})\\log_{10}(1 + |\\tilde c_{n,J}|/10^{-6})$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.2)

    # Panel (c): Meromorphic Rational Family K_{rat, c} Spike at VS c = 2.0
    kfam = p5a["orbifold_family_audit"]
    krat = kfam["K_rat_c"]
    cs = np.array([r["c"] for r in krat])
    dcrit = np.array([r["D_crit_D4_10"] for r in krat])
    left_r = [r for r in krat if r["c"] < 1.99 and "4" in r["first_fail_by_D"]]
    right_r = [r for r in krat if r["c"] > 2.01 and "4" in r["first_fail_by_D"]]
    h1, = ax_c.plot(cs, dcrit, "o-", color=PALETTE["blue"], ms=4.2, label="$D_{\\mathrm{crit}}(n\\leq 64, D\\leq 10)$")
    ax_c_r = ax_c.twinx()
    h2, = ax_c_r.plot([r["c"] for r in left_r], [r["first_fail_by_D"]["4"]["n_fail"] for r in left_r], "s--", color=PALETTE["orange"], ms=3.5, alpha=0.9, label="$D=4$ $n_{\\mathrm{fail}}$ ($c\\neq 2$)")
    ax_c_r.plot([r["c"] for r in right_r], [r["first_fail_by_D"]["4"]["n_fail"] for r in right_r], "s--", color=PALETTE["orange"], ms=3.5, alpha=0.9)
    ax_c_r.set_ylabel("$D=4$ fail level $n_{\\mathrm{fail}}$", color=PALETTE["orange"])
    ax_c_r.tick_params(axis="y", colors=PALETTE["orange"])
    ax_c_r.set_ylim(22, 74)
    ax_c_r.spines["top"].set_visible(False)
    ax_c.text(
        0.05,
        8.6,
        f"Exact needle at $c=2.0$ ($K_1$)\n$c\\neq 2$: $D_{{\\mathrm{{crit}}}}=0$ via $w_0=e^{{\\pm i\\pi/3}}$ pole\n$K_{{3.0}}$: $r_{{\\min}}={kfam['K_3.0']['r_min_root']:.3f}$, $D_{{\\mathrm{{crit}}}}=0$ ($n=2$)",
        fontsize=5.0,
        color=BASELINE,
    )
    ax_c.set_xlim(-0.2, 4.2)
    ax_c.set_ylim(-0.8, 12.6)
    ax_c.set_xlabel("Rational $S_3$ parameter $c$ in $K_{\\mathrm{rat},c}(z)$")
    ax_c.set_ylabel("Surviving $D_{\\mathrm{crit}}$ ($n\\leq 64$)")
    ax_c.legend([h1, h2], [h1.get_label(), h2.get_label()], loc="upper right", frameon=False, fontsize=5.1)

    # Panel (d): 6-Point Massless Pole SVD Rank-1 vs Naive Mixture Rank-2
    r6 = p5a["six_point_factorization_and_eft"]
    pure_s2 = r6["pure_VS_factorization"]["sigma2_over_sigma1"]
    m_names = ["Pure VS\n(rank 1)"] + [f"w={m['w']}\n$\\lambda$={m['lambda']}" for m in r6["mixture_6pt_scans"]] + ["Rank-1\nCompl."]
    s2_vals = [max(1e-16, pure_s2)] + [m["naive_sigma2_over_sigma1"] for m in r6["mixture_6pt_scans"]] + [
        max(1e-16, r6["mixture_6pt_scans"][0]["rank1_sigma2_over_sigma1"])
    ]
    xs = np.arange(len(m_names))
    cols = [PALETTE["green"]] + [PALETTE["red"]] * len(r6["mixture_6pt_scans"]) + [PALETTE["blue"]]
    ax_d.bar(xs, s2_vals, color=cols, alpha=0.85, width=0.62)
    ax_d.axhline(1e-6, color=BASELINE, ls="--", lw=0.9, label="Rank-2 SVD gate ($10^{-6}$)")
    ax_d.set_yscale("log")
    ax_d.set_ylim(3e-17, 1e-1)
    ax_d.set_xticks(xs)
    ax_d.set_xticklabels(m_names, fontsize=5.2)
    ax_d.set_ylabel("6-pt $s_{123}=0$ SVD ratio $\\sigma_2 / \\sigma_1$")
    c0_m = r6["mixture_6pt_scans"][0]["cross_sector_frobenius_frac"]
    ax_d.text(1.65, 1.8e-3, f"Naive mixtures require 2 gravitons\nRank-1 forces cross-poles: {c0_m:.1%}", fontsize=5.1, color=PALETTE["red"])
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.1)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig14_orbifold_ghost_and_6pt"))


def make_fig15(p5b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    r256 = next(r for r in p5b["page_curve_by_size"] if r["two_M"] == 256)
    tr256 = r256["trajectory"]
    ts = np.array([r["t_over_M"] for r in tr256])

    # Panel (a): 2M=256 Eternal vs Evaporating Page Curves
    ax_a.plot(ts, [r["S_no_isl"] for r in tr256], "--", color=PALETTE["red"], lw=1.3, label="Hawking no-island $S(R)$")
    ax_a.plot(ts, [r["S_isl_eternal"] for r in tr256], ":", color=PALETTE["orange"], lw=1.3, label="Eternal island saddle")
    ax_a.plot(ts, [r["S_page_eternal"] for r in tr256], "-", color=PALETTE["orange"], lw=1.8, label="Eternal AMMZ Page curve")
    ax_a.plot(ts, [r["S_isl_evap"] for r in tr256], ":", color=PALETTE["blue"], lw=1.2, label="Evaporating island saddle")
    ax_a.plot(ts, [r["S_page_evap"] for r in tr256], "-", color=PALETTE["blue"], lw=2.0, label="Evaporating Page curve")
    tp = r256["t_page_evap_over_M"]
    ax_a.axvline(tp, color=BASELINE, ls=":", lw=0.8)
    ax_a.text(0.03, 22.8, f"$2M=256$, $T_{{BH}}=1$\nEvap. $t_P/M={tp:.3f}$\nLean 4 turnover cert", fontsize=5.4, color=PALETTE["blue"])
    ax_a.set_xlim(-0.02, 0.74)
    ax_a.set_ylim(-2.5, 31.0)
    ax_a.set_xlabel("Two-sided ADM time $t / M$")
    ax_a.set_ylabel("Regulated entropy $\\Delta S_{\\mathrm{gen}}(t)$")
    ax_a.legend(loc="lower right", frameon=False, fontsize=5.0)

    # Panel (b): 2M=256 S_gen(a; t) Landscape & QES Minima at 4 Times
    lnds = r256["landscapes_2M256"]
    lcols = [PALETTE["purple"], PALETTE["green"], PALETTE["orange"], PALETTE["blue"]]
    for row, col in zip(lnds, lcols):
        ax_func = np.array(row["a_over_xH"])
        ys = np.array(row["S_gen_evap"])
        imin = int(np.argmin(ys))
        ax_b.plot(ax_func, ys, "-", color=col, lw=1.35, label=f"$t/M={row['t_over_M']:.2f}$ ($S_{{\\mathrm{{no}}}}={row['S_no_isl']:.1f}$)")
        ax_b.plot(ax_func[imin], ys[imin], "o", color=col, ms=4.5, zorder=5)
    ax_b.set_xlim(-0.02, 1.05)
    ax_b.set_ylim(6.0, 42.0)
    ax_b.set_xlabel("Candidate island size $a / x_H$")
    ax_b.set_ylabel("Evaporating $S_{\\mathrm{gen}}(R \\cup I(a); t)$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (c): Type II_inf UV-Cutoff Collapse Across 2M = 192, 256, 384
    size_cols = {192: PALETTE["green"], 256: PALETTE["blue"], 384: PALETTE["red"]}
    size_ls = {192: "-", 256: "--", 384: ":"}
    for rsz in p5b["page_curve_by_size"]:
        tw = rsz["two_M"]
        M = rsz["M"]
        t_arr = [q["t_over_M"] for q in rsz["trajectory"]]
        s_over_m = [q["S_page_evap"] / M for q in rsz["trajectory"]]
        ax_c.plot(t_arr, s_over_m, size_ls[tw], color=size_cols[tw], lw=1.6, label=f"$2M={tw}$ ($S_{{\\mathrm{{vac}}}}={rsz['S_vac_R_bare']:.3f}$)")
    ax_c.text(0.02, 0.132, "All 3 cutoffs collapse to\n$t_P/M=0.4050$, $S_{\\mathrm{peak}}/M\\approx 0.125$\nas bare $S_{\\mathrm{vac}}$ grows $\\propto \\ln M$", va="top", fontsize=5.2, color=BASELINE)
    ax_c.set_xlim(-0.02, 0.74)
    ax_c.set_ylim(-0.015, 0.148)
    ax_c.set_xlabel("Two-sided ADM time $t / M$")
    ax_c.set_ylabel("Renormalized density $S_{\\mathrm{Page}}(t) / M$")
    ax_c.legend(loc="lower right", frameon=False, fontsize=5.1)

    # Panel (d): Hayden-Preskill Diary Recovery Mutual Information (2M=256+1)
    hp = p5b["hayden_preskill_2M256"]
    hp_tr = hp["trajectory"]
    thp = np.array([q["t_over_M"] for q in hp_tr])
    ax_d.axhline(hp["two_ln2_nats"], color=BASELINE, ls="--", lw=0.9, label="Max $2\\ln 2 = 1.3863$ nats")
    ax_d.axhline(math.log(2.0), color=MUTED, ls=":", lw=1.0, label="Classical half $\\ln 2 = 0.6931$")
    ax_d.plot(thp, [q["I_no_island"] for q in hp_tr], "--", color=PALETTE["red"], lw=1.4, label="No-island $I(\\mathrm{ref}:R)$")
    ax_d.plot(thp, [q["I_with_island"] for q in hp_tr], ":", color=PALETTE["green"], lw=1.3, label="$I(\\mathrm{ref}:R\\cup I(a^*))$")
    ax_d.plot(thp, [q["I_page_wedge"] for q in hp_tr], "-", color=PALETTE["blue"], lw=1.8, label="Page wedge $I_{\\mathrm{EW}}(\\mathrm{ref}:\\mathrm{Rad})$")
    ax_d.axvline(tp, color=BASELINE, ls=":", lw=0.8)
    ax_d.text(0.02, 1.05, f"At $t_P/M={tp:.3f}$:\n$0.70\\to 1.3863$ nats ($2\\ln 2$)\nTotal gain $+1.3863$ nats", fontsize=5.2, color=PALETTE["blue"])
    ax_d.set_xlim(-0.02, 0.74)
    ax_d.set_ylim(-0.06, 1.58)
    ax_d.set_xlabel("Two-sided ADM time $t / M$")
    ax_d.set_ylabel("Diary mutual info $I(\\mathrm{ref}:\\mathrm{Rad})$ [nats]")
    ax_d.legend(loc="lower right", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig15_qes_page_curve_islands"))


def make_fig16(p5c: dict, p4c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.76)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    m3_mods = p5c["thermal_3mat_bfss"]["models"]
    m3_1 = next(x for x in m3_mods if x["m"] == 1.0)
    m3_0 = next(x for x in m3_mods if x["m"] == 0.0)
    m2_mods = p4c["thermal_2mat_bfss"]["models"]
    m2_1 = next(x for x in m2_mods if x["m"] == 1.0)
    m2_05 = next(x for x in m2_mods if x["m"] == 0.5)
    m2_0 = next(x for x in m2_mods if x["m"] == 0.0)

    # Panel (a): 3-Mat vs 2-Mat BFSS Thermal Energy E(T)/N^2 & Equipartition 2.25 T vs 1.50 T
    for mod, col, mk, lbl in (
        (m3_1, PALETTE["blue"], "o", f"3-Mat BMN $m=1$ (slope ${m3_1['highT_dE_dT']:.2f}$)"),
        (m2_1, PALETTE["green"], "s", f"2-Mat BMN $m=1$ (slope ${m2_1['highT_dE_dT']:.2f}$)"),
    ):
        rs = mod["temps"]
        Ts = np.array([r["T"] for r in rs])
        lo = np.array([r["E_bounds"][0] for r in rs])
        hi = np.array([r["E_bounds"][1] for r in rs])
        mid = 0.5 * (lo + hi)
        ax_a.errorbar(Ts, mid, yerr=[mid - lo, hi - mid], fmt=f"{mk}-", color=col, capsize=3, ms=3.8, label=lbl)
    ax_a.plot([r["T"] for r in m3_0["temps"]], [r["E_bounds"][0] for r in m3_0["temps"]], "^--", color=PALETTE["red"], ms=4.2, label=f"3-Mat $m=0$ floor ($dE_{{\\min}}/dT={m3_0['highT_E_min_dE_dT']:.2f}$)")
    tf = np.linspace(0.5, 4.1, 30)
    ax_a.plot(tf, 2.25 * tf, "--", color=BASELINE, lw=0.9, label="3-Mat equipartition $2.25\\,T$")
    ax_a.plot(tf, 1.50 * tf, ":", color=BASELINE, lw=0.9, label="2-Mat equipartition $1.50\\,T$")
    ax_a.set_xlim(-0.2, 4.3)
    ax_a.set_ylim(0.5, 13.0)
    ax_a.set_xlabel("Temperature $T$")
    ax_a.set_ylabel("Planar BFSS energy $E(T) / N^2$")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (b): 3-Matrix & 2-Matrix Horizon Radius R_H(T) vs T^{1/4}
    for mod, col, mk, lbl in (
        (m3_1, PALETTE["blue"], "o", f"3-Mat $m=1$ ($\\propto T^{{{m3_1['highT_RH_power']:.2f}}}$)"),
        (m2_1, PALETTE["green"], "s", f"2-Mat $m=1$ ($\\propto T^{{{m2_1['highT_RH_power']:.2f}}}$)"),
    ):
        rs = mod["temps"]
        Ts = np.array([r["T"] for r in rs])
        lo = np.array([r["R_H_bounds"][0] for r in rs])
        hi = np.array([r["R_H_bounds"][1] for r in rs])
        mid = 0.5 * (lo + hi)
        ax_b.errorbar(Ts, mid, yerr=[mid - lo, hi - mid], fmt=f"{mk}-", color=col, capsize=3, ms=3.8, label=lbl)
    ax_b.plot([r["T"] for r in m3_0["temps"]], [r["R_H_bounds"][0] for r in m3_0["temps"]], "^--", color=PALETTE["red"], ms=4.2, label=f"3-Mat $m=0$ $R_{{H,\\min}}$ ($\\propto T^{{{m3_0['highT_RH_min_power']:.2f}}}$)")
    tp = np.linspace(0.7, 4.2, 30)
    r_anc = 0.5 * (m3_1["temps"][-1]["R_H_bounds"][0] + m3_1["temps"][-1]["R_H_bounds"][1])
    ax_b.plot(tp, r_anc * (tp / 4.0) ** 0.25, "--", color=BASELINE, lw=0.9, label="Classical $T^{1/4}$ scaling")
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(0.08, 5.0)
    ax_b.set_ylim(0.55, 3.8)
    ax_b.set_xlabel("Temperature $T$")
    ax_b.set_ylabel("Horizon radius $R_H(T) = \\sqrt{d\\langle\\mathrm{Tr}\\,X_1^2\\rangle_T}$")
    ax_b.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (c): Exact SU(2) (N=2) ED vs N=inf Planar KMS Bounds (1/N^2 QG Shift)
    su2_mods = p5c["su2_exact_diagonalization"]["models"]
    for mv, m_inf, col, mk, lbl in (
        (1.0, m2_1, PALETTE["blue"], "o", "BMN $m=1.0$ ($N=2$ vs $N=\\infty$)"),
        (0.5, m2_05, PALETTE["green"], "D", "BMN $m=0.5$ ($N=2$ vs $N=\\infty$)"),
        (0.0, m2_0, PALETTE["red"], "^", "Massless $m=0.0$ ($N=2$ vs $N=\\infty\\,\\min$)"),
    ):
        smod = next(x for x in su2_mods if abs(x["m"] - mv) < 1e-6)
        T_d = [r["T"] for r in smod["temps_dense"]]
        E_d = [r["E_U2_per_N2"] for r in smod["temps_dense"]]
        ax_c.plot(T_d, E_d, "-", color=col, lw=1.4, label=lbl)
        Ts_i = np.array([r["T"] for r in m_inf["temps"]])
        if mv > 0.0:
            lo = np.array([r["E_bounds"][0] for r in m_inf["temps"]])
            hi = np.array([r["E_bounds"][1] for r in m_inf["temps"]])
            mid = 0.5 * (lo + hi)
            ax_c.errorbar(Ts_i, mid, yerr=[mid - lo, hi - mid], fmt=mk, color=col, mfc="none", capsize=2.5, ms=4.0)
        else:
            ax_c.plot(Ts_i, [r["E_bounds"][0] for r in m_inf["temps"]], mk, color=col, mfc="none", ms=4.5)
    ax_c.text(0.15, 6.2, "Solid: Exact $U(2)/N^2$ ($N=2$ ED)\nOpen markers: $N=\\infty$ planar KMS\nPositive $1/N^2$ deconfinement shift", fontsize=5.1, color=BASELINE)
    ax_c.set_xlim(-0.2, 4.3)
    ax_c.set_ylim(0.2, 9.2)
    ax_c.set_xlabel("Temperature $T$")
    ax_c.set_ylabel("Normalized energy $E(T) / N^2$")
    ax_c.legend(loc="lower right", frameon=False, fontsize=5.0)

    # Panel (d): Certified Entropy Delta S(0.1 -> T) Bounds vs Exact U(2)
    ent_mods = p5c["certified_entropy"]["models"]
    for key, col, mk, lbl in (
        ("3mat_m=1.0", PALETTE["purple"], "s", "3-Mat $m=1$ certified $\\Delta S$ band ($[\\mathrm{min},\\mathrm{max}]$)"),
        ("2mat_m=1.0", PALETTE["blue"], "o", "2-Mat $m=1$ certified $\\Delta S$ band ($[\\mathrm{min},\\mathrm{max}]$)"),
    ):
        erows = ent_mods[key]
        Ts = np.array([r["T"] for r in erows])
        slo = np.array([r["Delta_S_step"][0] for r in erows])
        shi = np.array([r["Delta_S_step"][1] for r in erows])
        ax_d.fill_between(Ts, slo, shi, color=col, alpha=0.18, label=lbl)
        ax_d.plot(Ts, slo, f"{mk}-", color=col, ms=3.2, lw=1.0)
        ax_d.plot(Ts, shi, "--", color=col, lw=0.9)
    # Exact U(2) m=1.0 & m=0.5 curves
    e2m1 = ent_mods["2mat_m=1.0"]
    ax_d.plot([r["T"] for r in e2m1], [r["Delta_S_U2_exact"] for r in e2m1], "-.", color=PALETTE["blue"], lw=1.3, label="Exact $U(2)/N^2$ $m=1.0$")
    e2m05 = ent_mods["2mat_m=0.5"]
    ax_d.plot([r["T"] for r in e2m05], [r["Delta_S_U2_exact"] for r in e2m05], ":", color=PALETTE["green"], lw=1.5, label="Exact $U(2)/N^2$ $m=0.5$")
    ax_d.set_xlim(-0.15, 4.25)
    ax_d.set_ylim(-0.5, 22.0)
    ax_d.set_xlabel("Temperature $T$")
    ax_d.set_ylabel("Entropy increase $\\Delta S(0.1\\to T) / N^2$")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig16_3mat_thermal_and_su2_qg"))


def main() -> None:
    p3a = json.loads((ARTIFACTS_DIR / "phase3a_worldsheet_results.json").read_text())
    p4c = json.loads((ARTIFACTS_DIR / "phase4c_thermal_results.json").read_text())
    p5a = json.loads((ARTIFACTS_DIR / "phase5a_orbifold_6pt_results.json").read_text())
    p5b = json.loads((ARTIFACTS_DIR / "phase5b_qes_page_results.json").read_text())
    p5c = json.loads((ARTIFACTS_DIR / "phase5c_3mat_su2_results.json").read_text())

    make_fig14(p5a, p3a)
    make_fig15(p5b)
    make_fig16(p5c, p4c)
    print("All 3 Phase 5 figures generated.")


if __name__ == "__main__":
    main()
