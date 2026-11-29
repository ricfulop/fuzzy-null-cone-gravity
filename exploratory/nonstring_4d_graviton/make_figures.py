"""Generate the 4 publication figures for the Non-String 4D Graviton Amplitude study."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import numpy as np


ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-solve-2026-11-29"
)
FIG_DIR = ART_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.titlesize": 13,
    "figure.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def _load(name: str) -> Dict:
    p = ART_DIR / name
    txt = p.read_text()
    assert "NaN" not in txt and "Infinity" not in txt, f"Found NaN/Inf in {p}"
    return json.loads(txt)


def make_fig1(f1: Dict, w1: Dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), constrained_layout=True)

    # Panel (a): Non-equidistant IST {1, r} 4D unitarity vs 11D CEMZ causality
    ax = axes[0, 0]
    scan_r = w1["w2_1a_ist_1r_scan"]
    rs = np.array([x["r"] for x in scan_r], dtype=float)
    s_min = np.array([x["s_channel_min_rel"] for x in scan_r], dtype=float)
    t_min = np.array([x["t_channel_min_rel"] for x in scan_r], dtype=float)
    cemz = np.array([x["cemz_min_deflection_grad"] for x in scan_r], dtype=float)

    ax.axhline(0.0, color="black", lw=1.0, ls="-")
    ax.plot(rs, s_min, "o-", color="#1b9e77", lw=2.0, ms=5, label=r"4D $s$-ch. $\min c_J$")
    ax.plot(rs, t_min, "s--", color="#7570b3", lw=1.6, ms=4.5, label=r"4D $t$-ch. $\min c_J$")
    ax.plot(rs, cemz, "^-", color="#d95f02", lw=2.0, ms=5.5, label=r"11D CEMZ $\min\,\partial_b\delta$")
    ax.axvline(2.0, color="#2b2b2b", lw=1.2, ls=":")
    ax.scatter([2.0], [scan_r[2]["cemz_min_deflection_grad"]], s=140, edgecolor="gold", facecolor="#d95f02", zorder=6, lw=2.0)
    ax.set_ylim(-0.69, 0.11)
    ax.annotate(
        r"Unique pinprick $\{1, 2\}$" + "\n" + r"(both $\geq 0$ only near $r=2$)",
        xy=(2.0, 0.005), xytext=(2.8, -0.22),
        arrowprops=dict(arrowstyle="->", color="#2b2b2b", lw=1.2),
        fontsize=8.5, bbox=dict(boxstyle="round,pad=0.3", fc="#fff8dc", ec="#d95f02", alpha=0.92),
    )
    ax.set_xscale("log")
    ax.set_xlabel(r"Second mass ratio $r = m_2^2 / m_1^2$")
    ax.set_ylabel("Minimum positivity / causality margin")
    ax.set_title(r"(a) Two-Level IST $\{1, r\}$: Unitarity vs. CEMZ Pinprick")
    ax.legend(loc="lower left", frameon=True)

    # Panel (b): Shifted VS F_{def,1}(mu) 4D positivity + Wilson ratio
    ax = axes[0, 1]
    s1 = f1["part1b_shifted_vs"]["scan_1level"]
    mus = np.array([x["mu"] for x in s1], dtype=float)
    pw_min = np.array([x["s_channel_min_rel"] for x in s1], dtype=float)
    g10_r = np.array([x["wilson"]["g10_over_g00"] for x in s1], dtype=float)

    ax.axhline(0.0, color="black", lw=1.0)
    ax.axvspan(0.40, 0.99, color="#1b9e77", alpha=0.12, label=r"4D PW pass ($n \leq 80$): $\mu \in [0.40, 0.99]$")
    ax.plot(mus, pw_min, "o-", color="#1b9e77", lw=2.0, ms=4.5, label=r"$\min\, c_{J}(s)$ ($n \leq 25$)")
    ax.set_xlabel(r"Shift parameter $\mu$")
    ax.set_ylabel(r"Minimum 4D partial wave $c_J(s)$", color="#1b9e77")
    ax.tick_params(axis="y", labelcolor="#1b9e77")
    ax.set_ylim(-0.24, 0.06)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(mus, g10_r, "s--", color="#e7298a", lw=1.6, ms=4, label=r"$g_{10}/g_{00}$")
    ax2.set_yscale("log")
    ax2.set_ylabel(r"Wilson ratio $g_{10}/g_{00}$", color="#e7298a")
    ax2.tick_params(axis="y", labelcolor="#e7298a")

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, fontsize=8)
    ax.set_title(r"(b) Mass-Shifted VS $F_{\mathrm{def},1}(\mu)$: 4D Partial-Wave Survival")

    # Panel (c): W2-1B Infinite fixed-mass spin tails & double poles
    ax = axes[1, 0]
    ist_n2 = w1["w2_1b_pathology_audit"]["ist_n2"]
    Js = np.array(ist_n2["J_vals"], dtype=float)
    c_ist = np.maximum(np.array(ist_n2["cJ_s_m1"], dtype=float), 1e-40)
    ax.semilogy(Js, c_ist, "k^-", lw=1.8, ms=4, label=rf"IST $N=2$ ($s=m_1^2$; $\sim e^{{-{ist_n2['exp_decay_slope_J12_48']:.2f} J}}$, d.p. $=1.20$)")

    cols_mu = {0.4: "#d95f02", 0.8: "#7570b3", 0.95: "#e7298a", 1.0: "#1b9e77"}
    for entry in w1["w2_1b_pathology_audit"]["shifted_vs_def1"]:
        mu = entry["mu"]
        if mu not in cols_mu:
            continue
        vals = np.array(entry["cJ_s_mu"], dtype=float)
        mask = vals > 1e-38
        if mu == 1.0:
            ax.semilogy(Js[mask], vals[mask], "o-", color=cols_mu[mu], lw=2.2, ms=6, label=r"VS $\mu=1.00$ (local poly: $c_{J \geq 2}=0$, no d.p.)")
        else:
            slope = entry["exp_decay_slope_mu_J12_48"]
            dp = entry["double_pole_smu_tmu"]
            ax.semilogy(
                Js[mask], vals[mask], "o-", color=cols_mu[mu], lw=1.7, ms=3.5,
                label=rf"$F_{{\mathrm{{def}},1}}(\mu={mu:.2f})$ ($\sim e^{{-{slope:.2f} J}}$, d.p.$={dp:.2f}$)"
            )
    ax.set_xlim(-1, 50)
    ax.set_ylim(1e-36, 5e1)
    ax.set_xlabel("Spin $J$ (even)")
    ax.set_ylabel(r"Fixed-mass residue $|c_J(s_{\mathrm{pole}})|$")
    ax.set_title("(c) Why Tree Detours Fail: Infinite Spin Towers & Double Poles")
    ax.legend(loc="lower left", frameon=True, fontsize=7.8)

    # Panel (d): W2-1C Regge-limit CEMZ pass
    ax = axes[1, 1]
    styles_mu = {1.0: ("#1b9e77", "-"), 0.8: ("#7570b3", "--"), 0.4: ("#d95f02", "-.")}
    for entry in w1["w2_1c_regge_cemz"]["regge_cemz_scans"]:
        mu = entry["mu"]
        if mu not in styles_mu:
            continue
        col, ls = styles_mu[mu]
        for ln_s, marker, alpha in [("4.0", "o", 1.0), ("12.0", "s", 0.55)]:
            blk = entry["by_ln_s"][ln_s]
            bs = np.array(blk["b_sample"], dtype=float)
            gs = np.array(blk["g_sample"], dtype=float)
            lbl = rf"$\mu={mu:.2f}, \ln s={int(float(ln_s))}$ (min$={blk['min_g']:.1e}$)"
            ax.loglog(bs, gs, ls=ls, marker=marker, ms=3.5, color=col, alpha=alpha, lw=1.6, label=lbl)

    ax.set_xlabel("Impact parameter $b$")
    ax.set_ylabel(r"Regge CEMZ deflection gradient $G_{\mathrm{CEMZ}}(b)$")
    ax.set_title(r"(d) Regge CEMZ Stays Strictly Positive ($\forall \mu \in [0.4, 1.0]$)")
    ax.legend(loc="lower right", frameon=True, fontsize=7.6)

    fig.suptitle("Front 1: Why Analytic Tree-Level Deformations (IST & Mass-Shifted VS) Fail in 4D", y=1.02)
    out = FIG_DIR / "fig1_front1_ist_and_shifted_vs.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2(f2: Dict, w2: Dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), constrained_layout=True)

    # Panel (a): 4D Non-perturbative islands across kappa^2 + zoomed inset for small kappa^2
    ax = axes[0, 0]
    pal = {"0.0": "#1b9e77", "0.05": "#7570b3", "0.25": "#e7298a", "5.0": "#d95f02"}
    axins = inset_axes(ax, width="48%", height="46%", loc="upper left", borderpad=2.2)

    for k_str in ["0.0", "0.05", "0.25", "5.0"]:
        isl = f2["exp_2c_islands"][k_str]
        pts = isl["vertices"]
        xs = [p["g00"] for p in pts] + [pts[0]["g00"]]
        ys = [p["g10"] / 1e3 for p in pts] + [pts[0]["g10"] / 1e3]
        lbl = rf"$\kappa^2={k_str}$ (area$={isl['area']:.2e}$)"
        ax.fill(xs, ys, color=pal[k_str], alpha=0.22)
        ax.plot(xs, ys, "-", color=pal[k_str], lw=2.0, label=lbl)
        if k_str != "5.0":
            axins.fill(xs, ys, color=pal[k_str], alpha=0.25)
            axins.plot(xs, ys, "-", color=pal[k_str], lw=1.7)

    # Type II VS tree point
    g00_vs = 2.4041138063191885
    g10_vs_k = 2.07385551028674 / 1e3
    axins.scatter([g00_vs], [g10_vs_k], marker="*", s=110, color="gold", edgecolor="black", zorder=10, label="Type II VS tree")
    axins.set_xlim(-30, 780)
    axins.set_ylim(-10, 115)
    axins.set_title(r"Zoom: $\kappa^2 \leq 0.25$ & VS", fontsize=8.5)
    axins.tick_params(labelsize=7.5)
    axins.grid(True, alpha=0.25, ls="--")

    ax.set_xlabel(r"$g_{00}$ (forward $s^2$ Wilson coefficient)")
    ax.set_ylabel(r"$g_{10} / 10^3$")
    ax.set_title(r"(a) Non-Perturbative 4D Islands ($N_{\max}=12, J_{\mathrm{SOCP}}=24$)")
    ax.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel (b): W2-2A Convergence sweeps
    ax = axes[0, 1]
    conv = w2["w2_2a_convergence"]
    cats, vals, notes, colors = [], [], [], []
    for r in conv["mu2_sweep"]:
        cats.append(rf"$\mu^2={r['mu2']:.2f}$" + "\n" + "(N12,J36)")
        vals.append(r["kappa2_max"])
        notes.append(f"J36={r['edge_dense36_max_S']:.5f}")
        colors.append("#1b9e77")
    for r in conv["nmax_sweep"]:
        if r["N_max"] == 12:
            continue
        cats.append(rf"$N={r['N_max']}$" + "\n" + "(J36)")
        vals.append(r["kappa2_max"])
        notes.append(f"J36={r['edge_dense36_max_S']:.5f}")
        colors.append("#7570b3")
    for r in conv["jsocp_sweep"]:
        if r["j_socp"] == 36:
            continue
        cats.append(rf"$J={r['j_socp']}$" + "\n" + "(N12)")
        vals.append(r["kappa2_max"])
        ok = r["edge_g00_min"] is not None
        notes.append(f"S48={r['edge_dense48_max_S']:.3f}" if ok else f"FAIL\nJ36={r['edge_dense36_max_S']:.2f}")
        colors.append("#d95f02" if ok else "#999999")

    xpos = np.arange(len(cats))
    bars = ax.bar(xpos, vals, color=colors, edgecolor="black", lw=0.7, alpha=0.88)
    ax.set_yscale("log")
    ax.set_ylim(0.5, 65)
    ax.set_xticks(xpos)
    ax.set_xticklabels(cats, fontsize=7.6)
    for b_patch, val, nt in zip(bars, vals, notes):
        ax.text(
            b_patch.get_x() + b_patch.get_width() / 2.0,
            val * 1.13,
            f"{val:.2f}\n({nt})" if "\n" not in nt else f"{val:.2f}\n{nt}",
            ha="center", va="bottom", fontsize=7.0,
        )
    ax.set_ylabel(r"Maximal gravity coupling $\kappa^2_{\max}$")
    ax.set_title(r"(b) W2-2A: $\kappa^2_{\max}$ vs. $\mu^2$, Truncation $N_{\max}$, & $J_{\mathrm{SOCP}}$ ($\mu^2=0.02$ def.)")

    # Panel (c): W2-2B Power-law scaling g00_min ~ kappa^4
    ax = axes[1, 0]
    fit = w2["w2_2b_scaling_and_resonances"]["g00_min_power_fit"]
    ks = np.array(fit["k2_pts"], dtype=float)
    gs = np.array(fit["g00_min_pts"], dtype=float)
    k_line = np.geomspace(ks.min() * 0.85, ks.max() * 1.15, 100)
    g_fit = fit["prefactor"] * (k_line ** fit["exponent_on_k2"])
    g_k4 = fit["prefactor"] * (k_line ** 2.0)

    ax.loglog(ks, gs, "o", color="#d95f02", ms=7, zorder=5, label=r"Measured $g_{00,\min}(\kappa^2)$")
    ax.loglog(
        k_line, g_fit, "-", color="#1b9e77", lw=2.0,
        label=rf"Fit: ${fit['prefactor']:.1f}\,(\kappa^2)^{{{fit['exponent_on_k2']:.4f}}}$ ($R^2={fit['r2']:.5f}$)"
    )
    ax.loglog(k_line, g_k4, "--", color="gray", lw=1.3, label=r"Reference slope $\propto (\kappa^2)^2 \propto \kappa^4$")
    ax.set_xlabel(r"Newton constant $\kappa^2 = 8\pi G$")
    ax.set_ylabel(r"Lower bound $g_{00,\min}(\kappa^2)$")
    ax.set_title(r"(c) W2-2B: Gravitational Running $g_{00,\min} \propto (\kappa^2)^{2.114}$")
    ax.legend(loc="upper left", frameon=True)

    # Panel (d): W2-2B Unitarity profile S_0(s) & UHP zeros
    ax = axes[1, 1]
    scans = w2["w2_2b_scaling_and_resonances"]["uhp_resonance_scans"]
    sc025 = next(x for x in scans if abs(x["kappa2"] - 0.25) < 1e-9)
    sc5 = next(x for x in scans if abs(x["kappa2"] - 5.0) < 1e-9)
    ax.axhline(1.0, color="black", lw=0.9, ls=":")
    ax.semilogx(sc025["s_grid"], sc025["abs_S0"], "-", color="#1b9e77", lw=2.0, label=rf"$\kappa^2=0.25$: $|S_0(s)|$ (wind={sc025['winding_info']['uhp_winding_estimate']:.0f}, 0 roots)")
    ax.semilogx(sc5["s_grid"], sc5["abs_S0"], "-", color="#d95f02", lw=2.0, label=rf"$\kappa^2=5.00$: $|S_0(s)|$ (wind={sc5['winding_info']['uhp_winding_estimate']:.0f}, {len(sc5['exact_uhp_zeros'])} UHP zeros)")
    for idx, z in enumerate(sc5["exact_uhp_zeros"], start=1):
        ax.axvline(z["re_s"], color="#e7298a", lw=1.2, ls="--")
        ax.text(
            z["re_s"] * 0.94, 0.20 + 0.14 * (idx % 2),
            rf"$s_{idx}={z['re_s']:.2f}+{z['im_s']:.2f}i$",
            ha="right", fontsize=8.0, color="#a50055",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#e7298a", alpha=0.9),
        )
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.semilogx(sc025["s_grid"], sc025["delta0_rad"], "--", color="#7570b3", lw=1.4, label=r"$\delta_0(s)$ ($\kappa^2=0.25$)")
    ax2.set_ylabel(r"Phase shift $\delta_0(s)$ [rad]", color="#7570b3")
    ax2.tick_params(axis="y", labelcolor="#7570b3")

    ax.set_xlabel("Center-of-mass energy squared $s$")
    ax.set_ylabel(r"Spin-0 partial wave $|S_0(s)|$")
    ax.set_ylim(-0.02, 1.30)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", frameon=True, fontsize=7.7)
    ax.set_title(r"(d) W2-2B: $|S_0(s)|$ Profile & Exact UHP Zeros at $\kappa^2=5.0$")

    fig.suptitle(r"Front 2: Non-Perturbative 4D Graviton S-Matrix Islands, Convergence & Resonances", y=1.02)
    out = FIG_DIR / "fig2_front2_nonperturbative_4d_bootstrap.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3(f3: Dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), constrained_layout=True)

    # Panel (a): Part 3A Coupled vs linear |alpha3|^max & g0_max vs p_ir
    ax = axes[0, 0]
    p3a = f3["part3a_pir_running"]
    pirs = np.array([r["p_ir"] for r in p3a], dtype=float)
    lin_mx = np.array([r["linear_alpha3_max"] for r in p3a], dtype=float)
    cpl_mx = np.array([r["coupled_alpha3_max"] for r in p3a], dtype=float)
    tfacs = [r["tightening_factor"] for r in p3a]
    g0_s = np.array([r["g0_max_susy_a3_0_f0_0"] for r in p3a], dtype=float)
    g0_m = np.array([r["g0_max_marginalized"] for r in p3a], dtype=float)

    ax.loglog(pirs, lin_mx, "s--", color="#7570b3", lw=1.8, ms=6, label=r"Linear $|\alpha_3|^{\max}$ ($\alpha_3^2=0$)")
    ax.loglog(pirs, cpl_mx, "o-", color="#d95f02", lw=2.3, ms=7, label=r"Coupled $|\alpha_3|^{\max}$ (exact $\alpha_3,\alpha_3^2$)")
    ax.loglog(pirs, g0_m, "^:", color="#1b9e77", lw=1.8, ms=6, label=r"$g_0^{\max}$ (marg.)")
    ax.loglog(pirs, g0_s, "v-.", color="#2ca25f", lw=1.5, ms=5, label=r"$g_0^{\max}$ (SUSY)")
    for xp, ym, tf in zip(pirs, cpl_mx, tfacs):
        ax.annotate(
            f"{tf:.1f}x tighter", xy=(xp, ym), xytext=(xp, ym * 0.42),
            ha="center", fontsize=8.2, color="#b34700", fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#b34700", lw=1.0),
        )
    ax.invert_xaxis()
    ax.set_xlabel(r"IR regulator scale $p_{\mathrm{IR}} / M$")
    ax.set_ylabel("Allowed upper bound magnitude")
    ax.set_ylim(0.5, 220)
    ax.set_title(r"(a) Coupled Quadratic Spin Positivity vs. Linear ($\alpha_3,\alpha_3^2$)")
    ax.legend(loc="upper left", frameon=True, fontsize=8)

    # Panel (b): Part 3B (alpha_3, g_0) Island at p_ir=0.01
    ax = axes[0, 1]
    p3b = f3["part3b_alpha3_g0_island"]
    pts_b = [r for r in p3b["points"] if r["feasible"]]
    xs_b = np.array([r["alpha3"] for r in pts_b])
    y_lo_b = np.array([r["g0_min"] for r in pts_b])
    y_hi_b = np.array([r["g0_max"] for r in pts_b])

    ax.fill_between(xs_b, y_lo_b, y_hi_b, color="#1b9e77", alpha=0.22, label=rf"Allowed island (area $= {p3b['area']:.1f}$)")
    ax.plot(xs_b, y_lo_b, "o-", color="#1b9e77", lw=2.0, ms=4.5)
    ax.plot(xs_b, y_hi_b, "o-", color="#1b9e77", lw=2.0, ms=4.5)

    p3d = f3["part3d_theory_placements"]
    t2 = p3d["type_II_superstring"]
    het = p3d["heterotic_dilaton_sub"]
    ax.scatter([t2["alpha3"]], [t2["g0"]], marker="*", s=180, color="gold", edgecolor="black", zorder=7, label=rf"Type II VS ($g_0={t2['g0']:.3f}$)")
    ax.scatter([het["alpha3"]], [het["g0"]], marker="D", s=70, color="#e7298a", edgecolor="black", zorder=7, label=rf"Heterotic ($g_0={het['g0']:.3f}$)")
    ax.axvline(1.0, color="#d95f02", lw=1.4, ls="--", label=r"Bosonic ref. $\alpha_3=1.0$ (inside at $\alpha_3^{\max}=2.39$)")
    ax.axvline(-1.0, color="#d95f02", lw=1.0, ls=":")
    ax.set_xlabel(r"$R^3$ coupling $\alpha_3$")
    ax.set_ylabel(r"$R^4$ coupling $g_0$")
    ax.set_title(r"(b) Audited 2D $(\alpha_3, g_0)$ Island ($p_{\mathrm{IR}}=0.01$, 13/13 Slices)")
    ax.legend(loc="upper center", frameon=True, fontsize=7.8)

    # Panel (c): Part 3C (f_0, g_0) Island & |2*f0| <= g0 cone
    ax = axes[1, 0]
    p3c = f3["part3c_f0_g0_island"]
    pts_c = [r for r in p3c["points"] if r["feasible"]]
    xs_c = np.array([r["f0"] for r in pts_c])
    y_lo_c = np.array([r["g0_min"] for r in pts_c])
    y_hi_c = np.array([r["g0_max"] for r in pts_c])

    ax.fill_between(xs_c, y_lo_c, y_hi_c, color="#7570b3", alpha=0.25, label=rf"Audited $(f_0,g_0)$ island (area $= {p3c['area']:.1f}$)")
    ax.plot(xs_c, y_lo_c, "o-", color="#7570b3", lw=2.0, ms=4.5)
    ax.plot(xs_c, y_hi_c, "o-", color="#7570b3", lw=2.0, ms=4.5)

    f_grid = np.linspace(-6.5, 6.5, 200)
    ax.plot(f_grid, 2.0 * np.abs(f_grid), "k--", lw=1.6, label=r"Exact helicity positivity cone $g_0 = 2|f_0|$")
    ax.scatter([t2["f0"]], [t2["g0"]], marker="*", s=160, color="gold", edgecolor="black", zorder=7, label=r"Type II VS ($f_0=0, g_0=2\zeta(3)$)")
    ax.set_xlabel(r"Non-SUSY $R^4$ singlet $f_0$")
    ax.set_ylabel(r"$R^4$ coupling $g_0$")
    ax.set_ylim(-2, 56)
    ax.set_title(r"(c) Audited 2D $(f_0, g_0)$ Island ($p_{\mathrm{IR}}=0.01, \alpha_3=0$)")
    ax.legend(loc="upper center", frameon=True, fontsize=7.8)

    # Panel (d): R=5 -> R=6 convergence & super-audit eigenvalues
    ax = axes[1, 1]
    conv = f3["convergence_R5_vs_R6"]
    r5 = conv["R5"]
    r6 = conv["R6"]
    labels = [r"$g_0^{\max}$ (SUSY)", r"$g_0^{\max}$ (Marg.)"]
    x = np.arange(2)
    w = 0.34
    b5 = ax.bar(x - w / 2, [r5["g0_max_susy"], r5["g0_max_marg"]], width=w, color="#9e9ac8", edgecolor="black", label=r"$R=5$ ($N_{\mathrm{var}}=32$)")
    b6 = ax.bar(x + w / 2, [r6["g0_max_susy"], r6["g0_max_marg"]], width=w, color="#1b9e77", edgecolor="black", label=r"$R=6$ ($N_{\mathrm{var}}=37$)")
    for b in list(b5) + list(b6):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 1.0, f"{h:.2f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"Upper bound $g_0^{\max}$ at $p_{\mathrm{IR}}=0.01$")
    ax.set_ylim(0, 112)
    ax.set_title(r"(d) Functional Convergence $R=5 \to 6$ & Super-Audit Certificate")

    # Inset placed cleanly above bars without occluding bar value labels
    axins = inset_axes(ax, width="46%", height="32%", loc="upper right", borderpad=1.0)
    eigs_b = [abs(r["rel_min_eig"]) for r in pts_b if r["rel_min_eig"] is not None]
    eigs_c = [abs(r["rel_min_eig"]) for r in pts_c if r["rel_min_eig"] is not None]
    neg_log_b = [-math.log10(max(e, 1e-16)) for e in eigs_b]
    neg_log_c = [-math.log10(max(e, 1e-16)) for e in eigs_c]
    axins.plot(range(len(neg_log_b)), neg_log_b, "o-", ms=3, color="#1b9e77", label="3B slices")
    axins.plot(range(len(neg_log_c)), neg_log_c, "s-", ms=3, color="#7570b3", label="3C slices")
    axins.axhline(6.0, color="red", lw=1.0, ls="--", label="Gate ($10^{-6}$)")
    axins.set_ylabel(r"$-\log_{10}|\lambda_{\min}^{\mathrm{rel}}|$", fontsize=7.5)
    axins.set_xlabel("Slice index", fontsize=7.5)
    axins.set_ylim(5, 16.5)
    axins.tick_params(labelsize=7)
    axins.legend(loc="lower right", fontsize=6.5, frameon=True)
    ax.legend(loc="upper left", frameon=True, fontsize=8.5)

    fig.suptitle(r"Front 3: Coupled Non-SUSY Spinning Gravity Islands in 4D ($N_{\mathrm{basis}}=37$, $m^2 \leq 4000, J \leq 84, b \leq 500$)", y=1.02)
    out = FIG_DIR / "fig3_front3_coupled_spinning_islands.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig4(f4: Dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.0), constrained_layout=True)
    p4a = f4["part4a_multipositivity"]
    p4b = f4["part4b_nonultrasoft_lp"]

    # Panel (a): Part 4A zero-KLT multipositivity eigenvalues vs mu for F_{def,1}
    ax = axes[0, 0]
    defs = p4a["shifted_vs_def1"]
    mus = np.array([r["mu"] for r in defs], dtype=float)
    dR0 = np.array([r["min_dRn0"] for r in defs], dtype=float)
    eig_dt = np.array([r["eig_H_dt"] for r in defs], dtype=float)

    ax.axhline(0.0, color="black", lw=1.0)
    ax.axvspan(0.20, 0.995, color="#1b9e77", alpha=0.12, label=r"Multipositive ($\mu \leq 0.99$, $dp=120$)")
    ax.axvspan(0.995, 1.07, color="#d95f02", alpha=0.14, label=r"Violated at $\mu=1.05$")
    ax.plot(mus, dR0, "o-", color="#1b9e77", lw=2.0, ms=5.5, label=r"$\min\,\partial_t R_{n=0}(t)$")
    ax.plot(mus, eig_dt, "s--", color="#d95f02", lw=1.8, ms=5, label=r"$\lambda_{\min}(\mathcal{H}_{\partial_t})$")
    ax.set_yscale("symlog", linthresh=1e-10)
    ax.annotate(
        rf"$\mu=1.05$ cliff:" + "\n" + rf"$\min\,\partial_t R_0=-0.0813$" + "\n" + rf"$\lambda_{{\min}}={eig_dt[-1]:.2f}$",
        xy=(1.05, eig_dt[-1]), xytext=(0.66, -1.5),
        arrowprops=dict(arrowstyle="->", color="#b34700", lw=1.2),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.25", fc="#fff0e6", ec="#d95f02"),
    )
    ax.set_xlabel(r"Deformation mass shift $\mu$ in $F_{\mathrm{def},1}(\mu)$")
    ax.set_ylabel("Signed Hankel / residue positivity margin")
    ax.set_title(r"(a) Part 4A Zero-KLT Multipositivity (Fam5 & IST Pass; $\mu=1.05$ Fails)")
    ax.legend(loc="lower left", frameon=True, fontsize=8)

    # Panel (b): Part 4B-3 Continuum-plus-gap LP intervals vs J_cap
    ax = axes[0, 1]
    cg8 = p4b["continuum_gap"]
    cg6 = p4b["continuum_gap_d6"]
    cg_s2 = p4b["continuum_gap_q1_spin2plus"]
    jcaps = [r["J_cap"] for r in cg8]
    x = np.arange(len(jcaps))
    g10_vs = p4b["unit_test_4b_0"]["g10_over_g00_exact"]
    ax.axhline(g10_vs, color="black", lw=1.2, ls=":", label=rf"$F_{{\mathrm{{VS}}}}$ exact $\zeta(5)/\zeta(3)={g10_vs:.4f}$")

    series = [
        ("q>=1, J>=0 (scalar loophole)", cg8, lambda r: r["q1"]["g10_over_g00"], -0.24, "#999999", "s"),
        ("q>=1, J>=2 (no scalar J=0)", cg_s2, lambda r: r["q1_spin2plus"]["g10_over_g00"], -0.08, "#e7298a", "^"),
        ("q>=0, d_max=6", cg6, lambda r: r["q0"]["g10_over_g00"], +0.08, "#7570b3", "D"),
        ("q>=0, d_max=8", cg8, lambda r: r["q0"]["g10_over_g00"], +0.24, "#1b9e77", "o"),
    ]
    for lbl, lst, getter, dx, col, mkr in series:
        added_line_lbl = False
        for i, row in enumerate(lst):
            bnd = getter(row)
            if bnd is not None:
                lo, hi = bnd
                ax.plot([x[i] + dx, x[i] + dx], [max(lo, 1e-3), max(hi, 1e-3)], color=col, lw=2.5,
                        label=lbl if not added_line_lbl else None)
                ax.scatter([x[i] + dx, x[i] + dx], [max(lo, 1e-3), max(hi, 1e-3)], color=col, marker=mkr, s=36, zorder=5)
                added_line_lbl = True
            else:
                ax.scatter([x[i] + dx], [2.5e-4], color=col, marker="x", s=45)
    ax.scatter([], [], color="black", marker="x", s=45, label=r"$\times$ = Infeasible under null sum")

    ax.set_yscale("log")
    ax.set_ylim(1.5e-4, 2.2)
    ax.set_xticks(x)
    ax.set_xticklabels([str(j) for j in jcaps])
    ax.set_xlabel(r"UV Spin Cap $J_{\mathrm{cap}}$ ($m^2 \in [1, 25]$)")
    ax.set_ylabel(r"Allowed $g_{10}/g_{00}$ interval ($\times$ = Infeasible)")
    ax.set_title(r"(b) Part 4B: Spin-Cap Threshold ($q \geq 0$ vs. $q \geq 1$ Loophole)")
    ax.legend(loc="lower right", frameon=True, fontsize=7.5)

    # Panel (c): Part 4B-1 Saturated trajectories (with vs without tail)
    ax = axes[1, 0]
    sat = p4b["saturated_trajectories"]
    jsats = sorted(set(r["J_sat"] for r in sat))
    xs_s = np.arange(len(jsats))
    w = 0.19
    configs = [
        (5.0, False, -1.5 * w, "#1b9e77", rf"$\lambda^2=5$, no tail"),
        (5.0, True, -0.5 * w, "#66c2a5", rf"$\lambda^2=5$, + tail $[26,40]$"),
        (15.0, False, +0.5 * w, "#7570b3", rf"$\lambda^2=15$, no tail"),
        (15.0, True, +1.5 * w, "#8da0cb", rf"$\lambda^2=15$, + tail $[26,40]$"),
    ]
    for lam2, wt, dx, col, lbl in configs:
        his, infeas = [], []
        for idx, js in enumerate(jsats):
            row = next(r for r in sat if r["lam2"] == lam2 and r["J_sat"] == js and r["with_tail"] == wt)
            g = row["q0"]["g10_over_g00"]
            if g is None:
                his.append(0.0)
                infeas.append(idx)
            else:
                his.append(g[1])
        ax.bar(xs_s + dx, his, width=w, color=col, edgecolor="black", lw=0.6, label=lbl)
        for idx in infeas:
            ax.text(xs_s[idx] + dx, 0.005, "×", ha="center", va="bottom", color="red", fontsize=10, fontweight="bold")
    ax.set_xticks(xs_s)
    ax.set_xticklabels([str(j) for j in jsats])
    ax.set_xlabel(r"Regge saturation cap $J_{\mathrm{sat}}$ ($\times$ = $q \geq 0$ Infeasible)")
    ax.set_ylabel(r"Upper bound $(g_{10}/g_{00})_{\max}$ under $q \geq 0$")
    ax.set_ylim(0, 0.30)
    ax.set_title(r"(c) Saturated Trajectories ($d_{\max}=8$): High-$m^2$ Tail Re-Opens Loophole")
    ax.legend(loc="upper left", frameon=True, fontsize=7.6)

    # Panel (d): Part 4B-2 Sublinear power-law trajectories
    ax = axes[1, 1]
    sub = p4b["sublinear_power_law"]
    sigmas = sorted(set(r["sigma"] for r in sub))
    xs_u = np.arange(len(sigmas))
    w2 = 0.32
    for wt, dx, col, lbl in [
        (False, -w2 / 2, "#d95f02", r"No tail ($n \leq 25$)"),
        (True, +w2 / 2, "#fc8d62", r"With spin-40 UV tail $[26,40]$"),
    ]:
        his, infeas = [], []
        for idx, sg in enumerate(sigmas):
            row = next(r for r in sub if r["sigma"] == sg and r["with_tail"] == wt)
            g = row["q0"]["g10_over_g00"]
            if g is None:
                his.append(0.0)
                infeas.append(idx)
            else:
                his.append(g[1])
        ax.bar(xs_u + dx, his, width=w2, color=col, edgecolor="black", lw=0.6, label=lbl)
        for idx in infeas:
            ax.text(xs_u[idx] + dx, 0.006, "INFEAS", ha="center", va="bottom", color="red", fontsize=7.5, fontweight="bold", rotation=90)
    ax.set_xticks(xs_u)
    ax.set_xticklabels([rf"$\sigma={s:.2f}$" for s in sigmas])
    ax.set_xlabel(r"Power-law exponent $\sigma$ in $J_{\max}(n) = \lfloor 2 + 2n^\sigma \rfloor$")
    ax.set_ylabel(r"Upper bound $(g_{10}/g_{00})_{\max}$ under $q \geq 0$")
    ax.set_ylim(0, 0.40)
    ax.set_title(r"(d) Sublinear Trajectories ($\sigma \leq 0.50$ Ruled Out Without Tail)")
    ax.legend(loc="upper left", frameon=True, fontsize=8)

    fig.suptitle(r"Front 4: Zero-KLT Multipositivity & Equilibrated Regge Loophole Crossing LP ($d_{\max} \leq 8$)", y=1.02)
    out = FIG_DIR / "fig4_front4_regge_lp_and_multipositivity.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    f1 = _load("front1_ist_results.json")
    w1 = _load("wave2_front1_deepening.json")
    f2 = _load("front2_nonperturbative_4d_results.json")
    w2 = _load("wave2_front2_deepening.json")
    f3 = _load("front3_spinning_nonsusy_results.json")
    f4 = _load("front4_multipositivity_nonultrasoft_results.json")

    outs: List[Path] = [
        make_fig1(f1, w1),
        make_fig2(f2, w2),
        make_fig3(f3),
        make_fig4(f4),
    ]
    for p in outs:
        sz = p.stat().st_size
        assert sz > 10_000, f"Figure too small: {p} ({sz} B)"
        print(f"Generated {p.name}: {sz:,} bytes")


if __name__ == "__main__":
    main()
