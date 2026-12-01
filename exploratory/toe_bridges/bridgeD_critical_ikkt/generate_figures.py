#!/usr/bin/env python3
"""Generate 4 300-dpi Arial figures (PNG, PDF, SVG) for Bridge D."""

from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np

from critical_ikkt_susy_branes import (
    SM_CHIRAL_SECTORS,
    assemble_6d_gw_dirac,
    build_fuzzy_s2_factor_gw,
)

OUT_DIR = Path(
    os.environ.get(
        "BRIDGE_D_OUT_DIR",
        "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01",
    )
)
FIG_DIR = OUT_DIR / "figures"
REPO_FIG_DIR = Path(__file__).resolve().parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
REPO_FIG_DIR.mkdir(parents=True, exist_ok=True)

MPL_TRUETYPE_FONTTYPE = 42

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "pdf.fonttype": MPL_TRUETYPE_FONTTYPE,
    "ps.fonttype": MPL_TRUETYPE_FONTTYPE,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "axes.unicode_minus": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#333333",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.0,
    "legend.fontsize": 7.3,
    "legend.frameon": True,
    "legend.framealpha": 0.96,
    "legend.edgecolor": "#CCCCCC",
})

C = {
    "black": "#111111",
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "gray": "#6E6E6E",
}


def save_all(fig: plt.Figure, stem: str) -> None:
    for d in (FIG_DIR, REPO_FIG_DIR):
        for ext in ("png", "pdf", "svg"):
            out = d / f"{stem}.{ext}"
            kw = {"dpi": 300} if ext == "png" else {}
            fig.savefig(out, bbox_inches="tight", **kw)
    plt.close(fig)


def plot_fig1(p1: dict) -> None:
    """Plot moving-probe v^2 vs v^4 scaling and D=10 static supertrace protection."""
    fig = plt.figure(figsize=(13.6, 4.9), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.05, 1.05])

    ax1 = fig.add_subplot(gs[0, 0])
    byD = p1["moving_probe_1loop"]["by_dimension"]
    lat = p1["moving_probe_1loop"]["lattice_determinant_cross_check"]
    v_plot = 0.2

    styles = [
        ("4", "D=4 (4Q): v^2/r^3 metric + v^4/r^7", C["vermilion"], "o", "-"),
        ("6", "D=6 (8Q): v^2/r^3 metric + v^4/r^7", C["orange"], "s", "--"),
        ("10", "D=10 (16Q): pure -15/16 v^4/r^7 graviton", C["blue"], "^", "-."),
    ]
    for D_s, lbl, col, mk, ls in styles:
        samps = [s for s in byD[D_s]["schwinger_samples"] if abs(s["v_E"] - v_plot) < 1e-9]
        bs = np.array([s["b"] for s in samps])
        gams = np.array([-s["Gamma_E_exact"] for s in samps])
        ax1.loglog(bs, gams, ls=ls, marker=mk, color=col, lw=2.0, ms=5.0, label=lbl)
        chk = lat[D_s]
        ax1.scatter([chk["b"]], [-chk["Gamma_E_spectral_det"]], color=C["black"], marker="*", s=95, zorder=8)

    rel_d10 = lat["10"]["rel_err"]
    ax1.scatter([], [], color=C["black"], marker="*", s=75, label=f"400k-mode spectral det (D=10 rel_err = {rel_d10:.1g})")
    ax1.text(4.6, 2.2e-2, "slope -2 (v^2/r^3 metric)", fontsize=7.5, color=C["vermilion"], fontweight="bold")
    ax1.text(4.6, 4.5e-6, "slope -6 (-15/16 v^4/r^7)", fontsize=7.5, color=C["blue"], fontweight="bold")
    ax1.set_xlabel("Impact Parameter b (at v_E = 0.2) [Log Scale]")
    ax1.set_ylabel("1-Loop Eikonal Action -Gamma_E(b, v_E) [Log Scale]")
    ax1.set_title("A. Moving-Probe 1-Loop Action: D=10 Uniquely Isolates v^4/r^7")
    ax1.legend(loc="lower left", fontsize=7.0)
    ax1.grid(True, which="both", alpha=0.22)

    ax2 = fig.add_subplot(gs[0, 1])
    stat = p1["static_su3_across_D"]
    for D_s, col, mk, ls in [
        ("4", C["vermilion"], "o", "-"),
        ("6", C["orange"], "s", "--"),
        ("10", C["blue"], "^", "-"),
    ]:
        rows = stat[D_s]["noncommuting_rows"]
        rs = np.array([r["r"] for r in rows])
        vals = np.array([abs(r["r3_E_SUSY"]) for r in rows])
        end_val = vals[-1]
        lbl = (
            f"D=10 SU(3) core: |r^3 E_SUSY| -> {end_val:.1e} (kills 1/r^3!)"
            if D_s == "10"
            else f"D={D_s} SU(3) core: |r^3 E_SUSY| -> {end_val:.2f}"
        )
        ax2.semilogy(rs, vals, ls=ls, marker=mk, color=col, lw=2.0, ms=5.0, label=lbl)

    st10 = p1["clifford_and_supertraces"]["10"]["moving_probe_supertraces"]
    y_r24_d10 = abs(stat["10"]["noncommuting_rows"][-1]["r3_E_SUSY"])
    ax2.annotate(
        f"16 supercharges cancel\nboth v^0 (1/r^3) & v^2 (1/r^3):\nSTr(M^4) = {st10['STr_M4']:.1e}\nSTr(M^6) = {st10['STr_M6']:+.1e}",
        xy=(24.0, y_r24_d10), xytext=(13.2, 2.5e-3),
        fontsize=7.3, color=C["blue"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C["blue"], lw=1.1),
    )
    ax2.set_ylim(1.0e-5, 16.0)
    ax2.set_xlabel("Block Separation r (SU(3) 2x2 + 1x1 Core-Probe)")
    ax2.set_ylabel("|r^3 E_SUSY(r)| [Log Scale]")
    ax2.set_title("B. Static Non-Commuting Core Attraction & D=10 Protection")
    ax2.legend(loc="center left", bbox_to_anchor=(0.02, 0.68), fontsize=7.0)
    ax2.grid(True, which="both", alpha=0.22)

    save_all(fig, "fig1_d4_d6_d10_moving_probe_and_supertraces")


def plot_fig2(p1: dict) -> None:
    """Plot 6D internal Dirac spectra on S^2^3 and chiral index summary with T^2^3."""
    fig = plt.figure(figsize=(13.6, 5.0), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.12, 1.0])
    ch = p1["chiral_6d_branes_sm"]
    s2_sec = ch["fuzzy_s2_cubed_dense_sectors"]

    ax1 = fig.add_subplot(gs[0, 0])
    specs = [
        ("AB_QL_LL", "AB (Q_L, L_L)", C["blue"], "o", "-"),
        ("AC_uR_dR_eR_nuR", "AC (u_R^c, d_R^c, e_R^c, nu_R^c)", C["vermilion"], "s", "--"),
        ("BC_Higgs_no_chiral", "BC (Higgs bidoublet)", C["green"], "^", "-."),
    ]
    n_modes = 28
    idx = np.arange(n_modes)
    for sec_key, short_name, col, mk, ls in specs:
        nA, nB, _ = SM_CHIRAL_SECTORS[sec_key]
        info = s2_sec[sec_key]
        lbl = f"{short_name}: Ind = {info['index_nL_minus_nR']:+d} (nL={info['n_L']}, nR={info['n_R']})"
        facs = [build_fuzzy_s2_factor_gw(nA[k], nB[k])[:2] for k in range(3)]
        D6, _ = assemble_6d_gw_dirac(facs)
        ev = np.sort(np.abs(np.linalg.eigvalsh(D6)))[:n_modes]
        ax1.plot(idx, ev, ls=ls, marker=mk, color=col, lw=1.7, ms=4.2, label=lbl)

    ax1.axhspan(-0.08, 0.12, color=C["sky"], alpha=0.18)
    raw_ind = ch["raw_6d_commutator_rank_nullity"]["raw_index_nL_minus_nR"]
    ax1.annotate(
        f"Exact chiral zero modes\n({s2_sec['AB_QL_LL']['n_zero_total']} in AB, "
        f"{s2_sec['AC_uR_dR_eR_nuR']['n_zero_total']} in AC, {s2_sec['BC_Higgs_no_chiral']['n_zero_total']} in BC)\n"
        f"vs Raw D_comm Ind = {raw_ind}",
        xy=(1.5, 0.0), xytext=(5.5, 0.30),
        fontsize=7.3, color=C["black"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C["black"], lw=1.0),
    )
    ax1.set_ylim(-0.10, 2.25)
    ax1.set_xlabel("Sorted Eigenmode Index n (6D Internal Dirac Operator)")
    ax1.set_ylabel("|Eigenvalue| |lambda_n| of D_int^(GW)")
    ax1.set_title("A. 6D Fuzzy-Sphere (S^2)^3 Dirac Spectrum & Chiral Zero Modes")
    ax1.legend(loc="lower right", fontsize=6.9)
    ax1.grid(True, alpha=0.22)

    ax2 = fig.add_subplot(gs[0, 1])
    sectors = [
        "Raw D_comm\n(Rank-Nullity)",
        "AB: Q_L, L_L\n(S^2^3)",
        "AB: Q_L, L_L\n(T^2^3)",
        "AC: R-sector\n(S^2^3)",
        "AC: R-sector\n(T^2^3)",
        "BC: Higgs\n(S^2^3 & T^2^3)",
    ]
    vals = [
        raw_ind,
        s2_sec["AB_QL_LL"]["index_nL_minus_nR"],
        ch["magnetized_torus_cubed_sectors"]["AB_QL_LL"]["exact_6D_index"],
        s2_sec["AC_uR_dR_eR_nuR"]["index_nL_minus_nR"],
        ch["magnetized_torus_cubed_sectors"]["AC_uR_dR_eR_nuR"]["exact_6D_index"],
        s2_sec["BC_Higgs_no_chiral"]["index_nL_minus_nR"],
    ]
    cols = [C["gray"], C["blue"], C["sky"], C["vermilion"], C["orange"], C["green"]]
    xs = np.arange(len(sectors))
    bars = ax2.bar(xs, vals, color=cols, width=0.62, edgecolor="#222222", linewidth=0.8)
    ax2.axhline(0.0, color="#222222", lw=0.9)
    for b_patch, v in zip(bars, vals):
        y_txt = v + 0.18 if v >= 0 else v - 0.35
        ax2.text(
            b_patch.get_x() + b_patch.get_width() / 2.0,
            y_txt,
            f"{v:+d}" if v != 0 else "0",
            ha="center",
            va="bottom" if v >= 0 else "top",
            fontsize=8.3,
            fontweight="bold",
            color=C["black"],
        )

    sm = ch["standard_model_anomaly_check"]
    max_anom = max(
        abs(sm["tr_Y_gravitational_anomaly"]),
        abs(sm["tr_SU3_sq_Y_anomaly"]),
        abs(sm["tr_SU2_sq_Y_anomaly"]),
        abs(sm["tr_Y_cubed_anomaly"]),
    )
    anom_txt = f"{max_anom:.1e}" if max_anom >= 1e-12 else "0.0"
    ax2.text(
        0.03, 0.96,
        f"Pati-Salam U(4)xU(2)_LxU(2)_R -> SU(3)_cxSU(2)_LxU(1)_Y:\n"
        f"  {sm['n_generations']} generations x 16 Weyl = {sm['total_weyl_fermions_incl_nuR']} chiral fermions\n"
        f"  Tr(Y) = Tr(SU3^2 Y) = Tr(SU2^2 Y) = Tr(Y^3) = {anom_txt}\n"
        f"  SU(2)_L doublets = {sm['n_su2_doublets_witten_even']} (even -> Witten anomaly free)",
        transform=ax2.transAxes, va="top", ha="left", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC"),
    )
    ax2.set_ylim(-4.2, 5.2)
    ax2.set_xticks(xs)
    ax2.set_xticklabels(sectors, fontsize=7.3)
    ax2.set_ylabel("Chiral Index Ind(D_int) = n_L - n_R")
    ax2.set_title("B. Flux-Driven 3-Generation Index & SM Anomaly Cancellation")
    ax2.grid(True, axis="y", alpha=0.22)

    save_all(fig, "fig2_6d_chiral_branes_sm_index")


def plot_fig3(prod: dict) -> None:
    """Plot SO(D) restoration, D=10 SO(3) x SO(6) split, KNT causal locality, and fermion phase decay."""
    fig = plt.figure(figsize=(15.0, 4.9), constrained_layout=True)
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.05, 1.05])
    runs0 = prod["runs_0d"]
    by_tag0 = {r["tag"]: r for r in runs0}

    ax1 = fig.add_subplot(gs[0, 0])
    dim_style = [(4, C["blue"], "o"), (6, C["green"], "s"), (10, C["vermilion"], "^")]
    for D_dim, col, mk in dim_style:
        bos = sorted([r for r in runs0 if r["tag"].startswith(f"iso_bos_D{D_dim}_")], key=lambda r: r["config"]["N"])
        invN = [1.0 / r["config"]["N"] for r in bos]
        rat = [r["observables"]["anisotropy_l1_over_lD"] for r in bos]
        ax1.semilogy(invN, rat, "-", marker=mk, color=col, lw=2.0, ms=5.0, label=f"Bosonic D={D_dim} (N=4..16)")

        if D_dim == 4:
            sus = sorted([r for r in runs0 if r["tag"].startswith("susy_exact_D4_") and r["tag"].endswith("_mu0.5")], key=lambda r: r["config"]["N"])
            lbl_s = "Exact SUSY D=4 (mu=0.5)"
        else:
            sus = sorted([r for r in runs0 if r["tag"].startswith(f"susy_pq_D{D_dim}_") and r["tag"].endswith("_mu0.5")], key=lambda r: r["config"]["N"])
            lbl_s = f"PQ-SUSY D={D_dim} (mu=0.5)"
        invNs = [1.0 / r["config"]["N"] for r in sus]
        rats = [r["observables"]["anisotropy_l1_over_lD"] for r in sus]
        ax1.semilogy(invNs, rats, "--", marker=mk, color=col, lw=1.6, ms=4.6, alpha=0.8, label=lbl_s)

    ax1.axhline(1.0, color=C["gray"], ls=":", lw=1.1, label="Isotropic SO(D) limit (l1/lD = 1)")
    ax1.set_xlim(0.03, 0.28)
    ax1.set_ylim(0.85, 160.0)
    ax1.set_xlabel("Inverse Matrix Size 1 / N")
    ax1.set_ylabel("Extent Anisotropy <l_1> / <l_D> [Log Scale]")
    ax1.set_title("A. SO(D) Restoration: Bosonic vs PQ-SUSY (mu=0.5)")
    ax1.legend(loc="upper left", fontsize=6.4, ncol=1)
    ax1.grid(True, which="both", alpha=0.22)

    ax2 = fig.add_subplot(gs[0, 1])
    k_idx = np.arange(1, 11)
    for tag, lbl, col, mk, ls in [
        ("iso_bos_D10_N8", "Bosonic Isotropic D=10, N=8", C["blue"], "o", "-"),
        ("knt_D10_N8_c1.00", "KNT Causal D=10, N=8 (l1=2.0 time)", C["green"], "s", "--"),
        ("susy_pq_D10_N8_mu0.5", "PQ-SUSY D=10, N=8 (mu=0.5)", C["purple"], "D", "-."),
        ("myers_D10_N8_at3.6", "Myers 3+1 Flux D=10, N=8 (at=3.6)", C["vermilion"], "^", "-"),
    ]:
        ev = [e["mean"] for e in by_tag0[tag]["observables"]["eigsD_desc"]]
        ax2.semilogy(k_idx, ev, ls=ls, marker=mk, color=col, lw=2.0, ms=4.8, label=lbl)

    l34_n8 = by_tag0["myers_D10_N8_at3.6"]["observables"]["anisotropy_l3_over_l4"]
    l34_n12 = by_tag0["myers_D10_N12_at3.6"]["observables"]["anisotropy_l3_over_l4"]
    ax2.axvline(3.5, color=C["vermilion"], ls=":", lw=1.2)
    ax2.annotate(
        f"SO(3) x SO(6) split:\nl3/l4 = {l34_n8:.1f} (N=8)\nl3/l4 = {l34_n12:.1f} (N=12)",
        xy=(3.5, 2.0), xytext=(4.3, 4.0),
        fontsize=7.2, color=C["vermilion"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C["vermilion"], lw=1.0),
    )
    ax2.set_xticks(k_idx)
    ax2.set_ylim(0.02, 24.0)
    ax2.set_xlabel("Ordered Moment-of-Inertia Index k (D = 10)")
    ax2.set_ylabel("Eigenvalue <l_k> of (1/N) Tr(X_mu X_nu) [Log]")
    ax2.set_title("B. D=10 Ordered Spectrum: SO(10) vs SO(3) x SO(6)")
    ax2.legend(loc="lower left", fontsize=6.6)
    ax2.grid(True, which="both", alpha=0.22)

    ax3 = fig.add_subplot(gs[0, 2])
    frac = np.arange(16) / 15.0
    for D_dim, col, mk in [(4, C["blue"], "o"), (6, C["green"], "s"), (10, C["vermilion"], "^")]:
        r1 = by_tag0[f"knt_D{D_dim}_N16_c1.00"]
        p1_prof = np.array(r1["knt_causal_profile"]["band_all_by_offset"])
        p1_norm = p1_prof / p1_prof[0]
        ax3.semilogy(frac, p1_norm, "-", marker=mk, color=col, lw=1.9, ms=4.2,
                     label=f"KNT D={D_dim}, c0=1.0 (edge={p1_norm[-1]:.3f})")
    r10w = by_tag0["knt_D10_N16_c0.25"]
    p10w = np.array(r10w["knt_causal_profile"]["band_all_by_offset"])
    ax3.semilogy(frac, p10w / p10w[0], "--^", color=C["gray"], lw=1.4, ms=3.5,
                 label=f"KNT D=10, c0=0.25 (edge={p10w[-1]/p10w[0]:.3f})")

    ax3.set_ylim(0.025, 22.0)
    ax3.set_xlabel("Normalized X_0 Slice Separation |a - b| / (N - 1)")
    ax3.set_ylabel("Spatial Band Profile <|X_i(a,b)|^2> / <|X_i(a,a)|^2>")
    ax3.set_title("C. KNT Causal Locality & Complex Phase Sign Problem")
    ax3.legend(loc="lower left", fontsize=6.4)
    ax3.grid(True, which="both", alpha=0.22)

    ax_in = ax3.inset_axes([0.46, 0.59, 0.50, 0.37], facecolor="white")
    ax_in.patch.set_alpha(0.95)
    Ns_p = [4, 6, 8]
    ph_d4 = [by_tag0[f"susy_exact_D4_N{n}_mu0.5"]["fermion_phase_diag"]["abs_avg_det_phase"] for n in Ns_p]
    ph_d6 = [by_tag0[f"susy_pq_D6_N{n}_mu0.5"]["fermion_phase_diag"]["abs_avg_det_phase"] for n in Ns_p]
    ph_d10 = [by_tag0[f"susy_pq_D10_N{n}_mu0.5"]["fermion_phase_diag"]["pfaffian_phase_diag"]["abs_avg_pfaffian_phase"] for n in Ns_p]
    se_d10 = [by_tag0[f"susy_pq_D10_N{n}_mu0.5"]["fermion_phase_diag"]["pfaffian_phase_diag"]["abs_avg_pfaffian_phase_se"] for n in Ns_p]
    ax_in.plot(Ns_p, ph_d4, "-o", color=C["blue"], lw=1.4, ms=3.8, label="D=4 det")
    ax_in.plot(Ns_p, ph_d6, "--s", color=C["green"], lw=1.4, ms=3.8, label="D=6 det")
    ax_in.errorbar(Ns_p, ph_d10, yerr=se_d10, fmt="-^", color=C["vermilion"], lw=1.6, ms=4.2, capsize=2.5, label="D=10 Pf")
    ax_in.set_title("|<exp(i Gamma_D)>| (mu=0.5)", fontsize=7.0, pad=2.0)
    ax_in.set_xticks(Ns_p)
    ax_in.set_ylim(-0.08, 1.15)
    ax_in.tick_params(labelsize=6.4)
    ax_in.legend(loc="upper right", fontsize=5.8)
    ax_in.grid(True, alpha=0.22)

    save_all(fig, "fig3_dimensional_sweep_soD_and_sign_problem")


def plot_fig4(prod: dict) -> None:
    """Plot 0D spin-2/spin-0 effective mass ratios and (0+1)D real spectral gaps across D=4,6,10."""
    fig = plt.figure(figsize=(13.6, 5.0), constrained_layout=True)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.05, 1.05])
    by_tag0 = {r["tag"]: r for r in prod["runs_0d"]}
    by_tag1 = {r["tag"]: r for r in prod["runs_1d"]}

    ax1 = fig.add_subplot(gs[0, 0])
    Ds = np.array([4, 6, 10])
    bos16 = [by_tag0[f"iso_bos_D{d}_N16"]["spin_susceptibilities"]["so_Dminus1"] for d in Ds]
    bos8 = [by_tag0[f"iso_bos_D{d}_N8"]["spin_susceptibilities"]["so_Dminus1"] for d in Ds]
    knt16 = [by_tag0[f"knt_D{d}_N16_c1.00"]["spin_susceptibilities"]["so_Dminus1"] for d in Ds]
    sus8 = [
        (by_tag0["susy_exact_D4_N8_mu0.5"] if d == 4 else by_tag0[f"susy_pq_D{d}_N8_mu0.5"])["spin_susceptibilities"]["so_Dminus1"]
        for d in Ds
    ]

    for arr, lbl, col, mk, ls in [
        (knt16, "0D KNT Causal (N=16, c0=1.0)", C["green"], "D", "-."),
        (bos8, "0D Isotropic Bosonic (N=8)", C["sky"], "s", "--"),
        (bos16, "0D Isotropic Bosonic (N=16)", C["blue"], "o", "-"),
        (sus8, "0D Exact/PQ-SUSY (N=8, mu=0.5)", C["vermilion"], "^", "-"),
    ]:
        ys = [a["m2_over_m0_eff"] for a in arr]
        es = [a["m2_over_m0_se"] for a in arr]
        ax1.errorbar(Ds, ys, yerr=es, fmt=f"{ls}{mk}", color=col, lw=2.0, ms=5.5, capsize=3.5, label=lbl)

    m20_susy_d10 = sus8[-1]["m2_over_m0_eff"]
    ax1.axhline(1.0, color=C["gray"], ls=":", lw=1.1, label="Free Gaussian baseline (m2/m0 = 1.0)")
    ax1.annotate(
        f"Mild softening toward D=10,\nyet strictly gapped (m2/m0 = {m20_susy_d10:.3f})\nwithout complex Pfaffian phase",
        xy=(10.0, m20_susy_d10), xytext=(5.1, 0.50),
        fontsize=7.3, color=C["vermilion"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C["vermilion"], lw=1.0),
    )
    ax1.set_xticks(Ds)
    ax1.set_xlim(3.3, 10.7)
    ax1.set_ylim(0.45, 1.15)
    ax1.set_xlabel("Spacetime Dimension D")
    ax1.set_ylabel("0D Effective Mass Ratio m_2 / m_0 = sqrt(chi_0_norm / chi_2_norm)")
    ax1.set_title("A. 0D Spin-2 / Spin-0 Mass Ratio vs Dimension D (SO(D-1))")
    ax1.legend(loc="upper right", fontsize=6.9)
    ax1.grid(True, alpha=0.22)

    ax2 = fig.add_subplot(gs[0, 1])
    for N, col_m2, col_m0, ls, lbl_prefix in [
        (4, C["blue"], C["vermilion"], "-", "N=4 (a=0)"),
        (8, C["sky"], C["orange"], "--", "N=8 (a=0)"),
    ]:
        m0s = [by_tag1[f"corr_1d_D{d}_N{N}_a0.0"]["correlators_and_gaps"]["J0_so_Dminus1"]["m_gap"] for d in Ds]
        e0s = [by_tag1[f"corr_1d_D{d}_N{N}_a0.0"]["correlators_and_gaps"]["J0_so_Dminus1"]["m_gap_se"] for d in Ds]
        m2s = [by_tag1[f"corr_1d_D{d}_N{N}_a0.0"]["correlators_and_gaps"]["J2_so_Dminus1"]["m_gap"] for d in Ds]
        e2s = [by_tag1[f"corr_1d_D{d}_N{N}_a0.0"]["correlators_and_gaps"]["J2_so_Dminus1"]["m_gap_se"] for d in Ds]
        ax2.errorbar(Ds, m0s, yerr=e0s, fmt=f"{ls}o", color=col_m0, lw=1.9, ms=5.0, capsize=3.0, label=f"{lbl_prefix}: J=0 Scalar m_0")
        ax2.errorbar(Ds, m2s, yerr=e2s, fmt=f"{ls}^", color=col_m2, lw=2.0, ms=5.4, capsize=3.0, label=f"{lbl_prefix}: J=2 Quadrupole m_2")

    cg4 = by_tag1["corr_1d_D4_N8_a0.0"]["correlators_and_gaps"]
    cg6 = by_tag1["corr_1d_D6_N8_a0.0"]["correlators_and_gaps"]
    cg10 = by_tag1["corr_1d_D10_N8_a0.0"]["correlators_and_gaps"]
    ax2.text(
        0.04, 0.96,
        f"(0+1)D N=8 Bosonic m_2 / m_0:\n"
        f"  D=4:  {cg4['ratio_m2_over_m0_sp']:.3f} (m_2 = {cg4['J2_so_Dminus1']['m_gap']:.2f})\n"
        f"  D=6:  {cg6['ratio_m2_over_m0_sp']:.3f} (m_2 = {cg6['J2_so_Dminus1']['m_gap']:.2f})\n"
        f"  D=10: {cg10['ratio_m2_over_m0_sp']:.3f} (m_2 = {cg10['J2_so_Dminus1']['m_gap']:.2f}, gapped!)",
        transform=ax2.transAxes, va="top", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC"),
    )
    ax2.set_xticks(Ds)
    ax2.set_xlim(3.3, 10.7)
    ax2.set_ylim(3.5, 10.6)
    ax2.set_xlabel("Spacetime Dimension D (mu = 1, g = 1, T = 0.5)")
    ax2.set_ylabel("Spectral Mass Gap m_J (Pedestal-Free dC Correlator)")
    ax2.set_title("B. (0+1)D Real Spectral Gaps Across D = 4, 6, 10")
    ax2.legend(loc="lower right", fontsize=6.8)
    ax2.grid(True, alpha=0.22)

    save_all(fig, "fig4_spin2_gap_ratio_d4_d6_d10")


def main() -> None:
    p1 = json.loads((OUT_DIR / "results_part1_susy_and_branes.json").read_text())
    prod = json.loads((OUT_DIR / "results_part2_modal_production.json").read_text())
    plot_fig1(p1)
    plot_fig2(p1)
    plot_fig3(prod)
    plot_fig4(prod)
    print(f"Generated 4 figures (PNG/PDF/SVG) in {FIG_DIR} and {REPO_FIG_DIR}")


if __name__ == "__main__":
    main()
