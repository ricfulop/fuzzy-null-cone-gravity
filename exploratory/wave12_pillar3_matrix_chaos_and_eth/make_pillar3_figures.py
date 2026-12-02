"""Generate publication-quality Arial-only Okabe-Ito figures for Wave 12 Pillar 3."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Dict

import matplotlib.pyplot as plt
import numpy as np

PILLAR3_DIR = Path(__file__).resolve().parent
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))

from common_pillar3 import (
    FIG_DIR,
    OKABE_ITO,
    append_decision,
    apply_arial_pub_style,
    load_json,
    save_figure_triplet,
)


def make_fig1_chaos_sff_otoc(m3a: Dict) -> Dict[str, str]:
    apply_arial_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # Panel (a): Level-spacing P(s) & <r>
    ax = axes[0]
    s_grid = np.linspace(0.0, 3.1, 200)
    p_goe = 0.5 * math.pi * s_grid * np.exp(-0.25 * math.pi * (s_grid ** 2))
    p_poi = np.exp(-s_grid)
    ax.plot(s_grid, p_goe, color=OKABE_ITO["black"], lw=2.0, label="Wigner-Dyson GOE (theory)")
    ax.plot(s_grid, p_poi, color=OKABE_ITO["grey"], lw=1.8, ls="--", label="Poisson integrable (theory)")

    r2m = m3a["su2_2mat_j12_0"]["runs"]["pure_ym_mu0_g1"]["rmt"]
    r3ym = m3a["su2_3mat_ym_parity_even"]["mu_0.0"]["rmt"]
    r3bmn = m3a["su2_3mat_bmn"]["bmn_mu1.0_a1.0"]["rmt"]
    rsep = m3a["controls"]["separable_integrable_3mat_g0"]["rmt"]

    ax.plot(r2m["ps_bin_centers"], r2m["ps_density"], "o-", ms=3.8, lw=1.3, color=OKABE_ITO["blue"],
            label=f"2-mat YM (J12=0): <r>={r2m['r_mean']:.3f}")
    ax.plot(r3ym["ps_bin_centers"], r3ym["ps_density"], "s-", ms=3.8, lw=1.3, color=OKABE_ITO["vermilion"],
            label=f"3-mat YM (J=0,P=+1): <r>={r3ym['r_mean']:.3f}")
    ax.plot(r3bmn["ps_bin_centers"], r3bmn["ps_density"], "^-", ms=3.8, lw=1.3, color=OKABE_ITO["bluish_green"],
            label=f"3-mat BMN (mu=1): <r>={r3bmn['r_mean']:.3f}")
    ax.plot(rsep["ps_bin_centers"], rsep["ps_density"], "d--", ms=3.6, lw=1.2, color=OKABE_ITO["orange"],
            label=f"g=0 Berry-Tabor: <r>={rsep['r_mean']:.3f}")

    ax.set_xlabel("Unfolded spacing s")
    ax.set_ylabel("Density P(s)")
    ax.set_title("(a) Level-Spacing Statistics (Poisson vs GOE)", fontweight="bold")
    ax.set_xlim(0.0, 3.1)
    ax.set_ylim(0.0, 1.12)
    ax.legend(frameon=False, loc="upper right", fontsize=7.6)

    # Panel (b): Spectral Form Factor g(t; beta)
    ax = axes[1]
    sff_bmn = m3a["su2_3mat_bmn"]["bmn_mu1.0_a1.0"]["sff"]
    sff_ym3 = m3a["su2_3mat_ym_parity_even"]["mu_0.0"]["sff"]
    sff_ym2 = m3a["su2_2mat_j12_0"]["runs"]["pure_ym_mu0_g1"]["sff"]
    sff_ctrl = m3a["controls"]["separable_integrable_3mat_g0"]["sff"]

    ax.loglog(sff_bmn["t_grid"], sff_bmn["g_smooth"], color=OKABE_ITO["bluish_green"], lw=2.0,
              label=f"3-mat BMN mu=1 (dip/plat={sff_bmn['g_dip_over_g_plateau']:.3f})")
    ax.loglog(sff_ym3["t_grid"], sff_ym3["g_smooth"], color=OKABE_ITO["vermilion"], lw=1.8,
              label=f"3-mat YM mu=0 (dip/plat={sff_ym3['g_dip_over_g_plateau']:.3f})")
    ax.loglog(sff_ym2["t_grid"], sff_ym2["g_smooth"], color=OKABE_ITO["blue"], lw=1.6,
              label=f"2-mat YM mu=0 (dip/plat={sff_ym2['g_dip_over_g_plateau']:.3f})")
    ax.loglog(sff_ctrl["t_grid"], sff_ctrl["g_smooth"], color=OKABE_ITO["orange"], lw=1.6, ls="--",
              label=f"g=0 Berry-Tabor (slope={sff_ctrl['ramp_loglog_slope']:.2f})")

    # Reference t^1 linear ramp guide
    t_ref = np.logspace(np.log10(max(0.4, sff_bmn["t_dip"])), np.log10(min(25.0, sff_bmn["t_H"])), 30)
    scale_ref = sff_bmn["g_dip"] * 1.35 / t_ref[0]
    ax.loglog(t_ref, scale_ref * t_ref, color=OKABE_ITO["black"], ls=":", lw=1.5, label="Linear ramp (slope +1)")
    ax.axhline(sff_bmn["g_plateau_exact"], color=OKABE_ITO["grey"], ls="-.", lw=1.1, label="BMN plateau")

    ax.set_xlabel("Time t")
    ax.set_ylabel("Spectral form factor g(t; beta)")
    ax.set_title("(b) SFF Dip-Ramp-Plateau Structure", fontweight="bold")
    ax.set_xlim(1e-2, 2e3)
    ax.set_ylim(1e-4, 2.5)
    ax.legend(frameon=False, loc="upper right", fontsize=7.4)

    # Panel (c): Quantum Thermal OTOC Rate vs MSS Chaos Bound 2*pi*T
    ax = axes[2]
    T_line = np.linspace(0.8, 12.5, 100)
    ax.plot(T_line, 2.0 * math.pi * T_line, color=OKABE_ITO["black"], lw=2.0, ls="--", label="MSS bound 2 pi T")

    axins = ax.inset_axes([0.50, 0.14, 0.47, 0.34])
    axins.set_facecolor("white")
    for key, lbl, col, mk in [
        ("mu_0.0", "3-mat Pure YM (P=+1)", OKABE_ITO["vermilion"], "s"),
        ("bmn_mu1.0_a1.0", "3-mat BMN (mu=1)", OKABE_ITO["bluish_green"], "^"),
        ("bmn_mu1.0_a2.0_fuzzy", "3-mat BMN (a=2 fuzzy)", OKABE_ITO["reddish_purple"], "D"),
        ("pure_ym_mu0_g1", "2-mat Pure YM (J12=0)", OKABE_ITO["blue"], "o"),
    ]:
        if key in m3a["su2_3mat_ym_parity_even"]:
            ot = m3a["su2_3mat_ym_parity_even"][key]["otoc"]
        elif key in m3a["su2_3mat_bmn"]:
            ot = m3a["su2_3mat_bmn"][key]["otoc"]
        else:
            ot = m3a["su2_2mat_j12_0"]["runs"][key]["otoc"]
        Ts = [r["T"] for r in ot]
        lams = [r["lambda_L_QM"] for r in ot]
        ax.plot(Ts, lams, marker=mk, ms=4.8, lw=1.6, color=col, label=lbl)
        axins.plot(Ts, lams, marker=mk, ms=4.0, lw=1.4, color=col)

    # g=0 control points
    ax.plot([1.0, 4.0], [0.0, 0.0], "x", ms=6.5, mew=1.8, color=OKABE_ITO["orange"], label="g=0 harmonic ctrl (lam=0)")
    axins.plot([1.0, 4.0], [0.0, 0.0], "x", ms=5.5, mew=1.5, color=OKABE_ITO["orange"])
    axins.set_xlim(0.5, 12.6)
    axins.set_ylim(-0.3, 4.2)
    axins.set_title("Sub-MSS detail", fontsize=8.0)
    axins.tick_params(labelsize=7.5)

    ax.set_xlabel("Temperature T")
    ax.set_ylabel("Quantum OTOC rate lambda_L^QM")
    ax.set_title("(c) Quantum OTOC Rate vs MSS Bound", fontweight="bold")
    ax.set_xlim(0.5, 12.6)
    ax.set_ylim(-2.5, 84.0)
    ax.legend(frameon=False, loc="upper left", fontsize=7.2)

    fig.tight_layout(w_pad=2.0)
    out = save_figure_triplet(fig, "fig1_rmt_sff_otoc_chaos", FIG_DIR)
    plt.close(fig)
    return out


def make_fig2_benettin_lyapunov(m3b: Dict) -> Dict[str, str]:
    apply_arial_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # Panel (a): N-convergence of lambda_max and full-positive h_KS/N^2
    ax = axes[0]
    r3 = m3b["n_convergence_g2N_1_eps_1"]["bmn_3mat"]
    r4 = m3b["n_convergence_g2N_1_eps_1"]["bfss_ikkt_4mat"]
    ns3 = [r["N"] for r in r3]
    l3 = [r["lambda_max"] for r in r3]
    ns4 = [r["N"] for r in r4]
    l4 = [r["lambda_max"] for r in r4]
    ns_full = [r["N"] for r in r3 if r.get("h_KS_full_exact", False)]
    hks_full = [r["h_KS_per_N2"] for r in r3 if r.get("h_KS_full_exact", False)]

    ax.plot(ns3, l3, "o-", ms=5.5, lw=1.9, color=OKABE_ITO["blue"], label="3-mat BMN lambda_max")
    ax.plot(ns4, l4, "s-", ms=5.5, lw=1.9, color=OKABE_ITO["vermilion"], label="4-mat BFSS/IKKT lambda_max")
    ax.plot(ns_full, hks_full, "^--", ms=5.5, lw=1.7, color=OKABE_ITO["bluish_green"], label="3-mat h_KS / N^2 (full N<=6)")
    ax.axhline(m3b["controls"]["free_oscillator_g0"]["lambda_max"], color=OKABE_ITO["grey"], ls=":", lw=1.4,
               label="g=0 & Cartan controls (~0)")

    ax.set_xlabel("Matrix rank N (g^2 N = 1, E/N^2 = 1)")
    ax.set_ylabel("Lyapunov rate / KS density")
    ax.set_title("(a) SU(N<=12) Convergence & KS Entropy", fontweight="bold")
    ax.set_xticks([2, 3, 4, 6, 8, 12])
    ax.set_ylim(-0.02, 0.55)
    ax.legend(frameon=False, loc="upper right", fontsize=7.6)

    # Panel (b): GAHS 1/4-power scaling
    ax = axes[1]
    for key, col, mk, lbl_tag in [
        ("N4", OKABE_ITO["blue"], "o", "N=4"),
        ("N6", OKABE_ITO["vermilion"], "s", "N=6"),
    ]:
        blk = m3b["gahs_quarter_power_scaling"][key]
        xs = np.array([r["eps_E_over_N2"] for r in blk["rows"]])
        ys = np.array([r["lambda_max"] for r in blk["rows"]])
        nu = blk["fitted_exponent_nu"]
        ax.loglog(xs, ys, marker=mk, ms=5.5, lw=1.8, color=col, label=f"{lbl_tag}: fit nu = {nu:.3f}")
    x_ref = np.logspace(np.log10(0.22), np.log10(4.5), 40)
    y_ref = m3b["gahs_quarter_power_scaling"]["N4"]["rows"][2]["lambda_max"] * (x_ref ** 0.25)
    ax.loglog(x_ref, y_ref, "k--", lw=1.6, label="GAHS slope 1/4 = 0.250")

    ax.set_xlabel("Energy density g^2 N (E / N^2)")
    ax.set_ylabel("Largest Lyapunov exponent lambda_max")
    ax.set_title("(b) Gur-Ari-Hanada-Shenker 1/4 Scaling", fontweight="bold")
    ax.legend(frameon=False, loc="upper left", fontsize=8.0)

    # Panel (c): Myers Fuzzy-Sphere Chaos Suppression
    ax = axes[2]
    for key, col, mk, lbl in [
        ("N4", OKABE_ITO["blue"], "o", "N=4 BMN fuzzy-sphere"),
        ("N6", OKABE_ITO["vermilion"], "s", "N=6 BMN fuzzy-sphere"),
    ]:
        rows = m3b["myers_fuzzy_sphere_suppression"][key]
        mus = [r["mu"] for r in rows]
        lams = [r["lambda_max"] for r in rows]
        ax.plot(mus, lams, marker=mk, ms=5.5, lw=2.0, color=col, label=lbl)

    ax.axvspan(1.0, 1.5, color=OKABE_ITO["sky_blue"], alpha=0.18, label="Myers trapping cliff")
    ax.set_xlabel("Myers mass mu (alpha = g mu, E/N^2 = 0.5)")
    ax.set_ylabel("Largest Lyapunov exponent lambda_max")
    ax.set_title("(c) Chaos Suppression via Myers Sphere", fontweight="bold")
    ax.set_xlim(-0.1, 4.15)
    ax.set_ylim(0.0, 0.40)
    ax.legend(frameon=False, loc="upper right", fontsize=7.8)

    fig.tight_layout(w_pad=2.0)
    out = save_figure_triplet(fig, "fig2_sun_benettin_lyapunov_myers", FIG_DIR)
    plt.close(fig)
    return out


def make_fig3_eth_scars_kms(m3c: Dict) -> Dict[str, str]:
    apply_arial_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # Panel (a): ETH band + fuzzy-sphere scar outliers at mu=4.5, alpha=4.5
    ax = axes[0]
    blk = m3c["eth_and_scars"]["bmn_mu4.5_a4.5_bps"]
    eth = blk["eth_states"]
    Es = np.array([r["E"] for r in eth])
    M3s = np.array([r["M3"] for r in eth])
    ovs = np.array([r["ov_fuzzy"] for r in eth])

    # Reconstruct bulk median +/- 3*MAD band (matching z_M3_bulk_mad)
    dE_win = max(6.0, 0.10 * (Es[-1] - Es[0]))
    med_bulk = np.empty_like(Es)
    mad_bulk = np.empty_like(Es)
    hi_ov = ovs > 0.005
    for idx in range(len(Es)):
        in_w = np.where((np.abs(Es - Es[idx]) <= dE_win) & (np.arange(len(Es)) != idx))[0]
        if len(in_w) < 12:
            lo, hi = max(0, idx - 12), min(len(Es), idx + 13)
            in_w = np.array([j for j in range(lo, hi) if j != idx])
        in_b = in_w[~hi_ov[in_w]]
        if len(in_b) < 10:
            in_b = in_w
        med_v = float(np.median(M3s[in_b]))
        med_bulk[idx] = med_v
        mad_bulk[idx] = 1.4826 * float(np.median(np.abs(M3s[in_b] - med_v)))

    mask_E = Es <= 115.0
    ax.fill_between(Es[mask_E], (med_bulk - 3.0 * mad_bulk)[mask_E], (med_bulk + 3.0 * mad_bulk)[mask_E],
                    color=OKABE_ITO["sky_blue"], alpha=0.22, label="Bulk ETH +/- 3 sigma (MAD)")
    ax.plot(Es[mask_E], med_bulk[mask_E], color=OKABE_ITO["blue"], lw=1.6, label="Bulk ETH median")

    bulk_m = mask_E & (ovs < 0.005)
    scar_m = mask_E & (ovs >= 0.005)
    ax.scatter(Es[bulk_m], M3s[bulk_m], s=14, color=OKABE_ITO["grey"], alpha=0.6, edgecolors="none", label="Bulk eigenstates")
    sc_sizes = 35.0 + 420.0 * ovs[scar_m]
    ax.scatter(Es[scar_m], M3s[scar_m], s=sc_sizes, color=OKABE_ITO["vermilion"], edgecolors=OKABE_ITO["black"],
               linewidths=0.7, zorder=5, label="Fuzzy-sphere scar tower")

    offsets = {1: (-4.5, -18.0), 12: (1.5, -24.0), 3: (2.0, 12.0), 16: (1.5, -16.0), 38: (2.5, -18.0)}
    for r in blk["top_scar_candidates"][:5]:
        if r["E"] <= 115.0:
            dx, dy = offsets.get(r["n"], (2.5, -12.0))
            ax.annotate(f"n={r['n']} ({r['z_M3_bulk_mad']:+.1f}s)",
                        xy=(r["E"], r["M3"]), xytext=(r["E"] + dx, r["M3"] + dy),
                        fontsize=7.3, color=OKABE_ITO["black"])

    ax.set_xlabel("Eigenstate energy E_n")
    ax.set_ylabel("<E_n | M_3 | E_n>")
    ax.set_title("(a) ETH & Fuzzy-Sphere Scars (BMN mu=4.5)", fontweight="bold")
    ax.set_xlim(18.0, 115.0)
    ax.set_ylim(-165.0, 50.0)
    ax.legend(frameon=False, loc="upper right", fontsize=7.4)

    # Panel (b): Long-lived quantum scar fidelity revivals vs matched trivial control
    ax = axes[1]
    t_g = np.array(blk["revival_t_grid"])
    F_f = np.array(blk["F_fuzzy_t"])
    F_t = np.array(blk["F_triv_t"])
    ax.plot(t_g, F_f, color=OKABE_ITO["vermilion"], lw=1.8,
            label=f"Fuzzy sphere (mu=4.5, max={blk['revival_max_t_ge_2']:.2f})")
    ax.plot(t_g, F_t, color=OKABE_ITO["blue"], lw=1.4, ls="--",
            label=f"Trivial p3=0 ctrl (mean={blk['control_triv_revival_mean_t_ge_5']:.2f})")

    blk1 = m3c["eth_and_scars"]["bmn_mu1.0_a2.0_fuzzy"]
    ax.plot(blk1["revival_t_grid"], blk1["F_fuzzy_t"], color=OKABE_ITO["bluish_green"], lw=1.3, alpha=0.85,
            label=f"Fuzzy sphere (mu=1,a=2, max={blk1['revival_max_t_ge_2']:.2f})")

    ax.set_xlabel("Evolution time t")
    ax.set_ylabel("Survival fidelity |<psi | exp(-iHt) | psi>|^2")
    ax.set_title("(b) Scar Tower Fidelity Revivals", fontweight="bold")
    ax.set_xlim(0.0, 35.0)
    ax.set_ylim(0.0, 1.03)
    ax.legend(frameon=False, loc="upper right", fontsize=7.5)

    # Panel (c): Certified Clarabel KMS SDP Enclosures vs Exact Full-J ED Thermal Averages
    ax = axes[2]
    for key, col, mk, lbl in [
        ("bmn_mu1.0_a2.0_fuzzy", OKABE_ITO["bluish_green"], "o", "BMN (mu=1, a=2)"),
        ("bmn_mu4.5_a4.5_bps", OKABE_ITO["vermilion"], "s", "BMN BPS (mu=4.5, a=4.5)"),
    ]:
        rows = m3c["kms_sdp_vs_ed"][key]
        Ts = np.array([r["T"] for r in rows])
        E_ed = np.array([r["ed_thermal"]["E"] for r in rows])
        H_min = np.array([r["kms_sdp"]["H"]["min"] for r in rows])
        H_max = np.array([r["kms_sdp"]["H"]["max"] for r in rows])
        ax.fill_between(Ts, H_min, H_max, color=col, alpha=0.16, label=f"{lbl} KMS SDP band")
        ax.plot(Ts, H_min, color=col, ls=":", lw=1.3)
        ax.plot(Ts, H_max, color=col, ls=":", lw=1.3)
        ax.plot(Ts, E_ed, marker=mk, ms=5.5, lw=1.8, color=col, label=f"{lbl} Exact ED <H>_T")

    fg = m3c["free_g0_kms_gate_T1"]
    e_fg = fg["ed_thermal"]["E"]
    ax.errorbar([1.0], [e_fg], yerr=[[e_fg - fg["kms_sdp"]["H"]["min"]],
                [fg["kms_sdp"]["H"]["max"] - e_fg]],
                fmt="D", ms=5.0, color=OKABE_ITO["black"], capsize=4.0, label="g=0 gate (T=1.0)")

    ax.set_xlabel("Temperature T")
    ax.set_ylabel("Energy <H>_T and Certified KMS Bounds")
    ax.set_title("(c) Certified Clarabel KMS SDP vs ED", fontweight="bold")
    ax.set_xlim(0.3, 6.2)
    ax.set_ylim(-25.0, 480.0)
    ax.legend(frameon=False, loc="upper right", fontsize=7.2)

    fig.tight_layout(w_pad=2.0)
    out = save_figure_triplet(fig, "fig3_eth_fuzzy_scars_vs_kms_sdp", FIG_DIR)
    plt.close(fig)
    return out


def make_fig4_scar_convergence_and_myers_cliff(m3d: Dict) -> Dict[str, str]:
    apply_arial_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.5))

    # Panel (a): Scar tower cutoff convergence across N_cut = 52..80
    ax = axes[0]
    sc = m3d["scar_cutoff_convergence"]
    ncuts = [r["N_cut"] for r in sc]
    sp01 = [r["breather_spacings"][0] / 18.0 for r in sc]
    sp12 = [r["breather_spacings"][1] / 18.0 for r in sc]
    revs = [r["revival_max_t_ge_2"] for r in sc]
    iprs = [r["ipr_fuzzy"] for r in sc]

    ax.axhline(1.0, color=OKABE_ITO["black"], ls="--", lw=1.2, label="Breather gap 4 mu = 18.0")
    ax.plot(ncuts, sp01, "o-", ms=5.5, lw=1.8, color=OKABE_ITO["blue"], label="(E_v1 - E_v0) / (4 mu)")
    ax.plot(ncuts, sp12, "s--", ms=5.2, lw=1.7, color=OKABE_ITO["sky_blue"], label="(E_v2 - E_v1) / (4 mu)")
    ax.plot(ncuts, revs, "^-", ms=5.8, lw=1.8, color=OKABE_ITO["vermilion"], label="Revival peak F_max (t>=2)")
    ax.plot(ncuts, iprs, "D-", ms=5.0, lw=1.6, color=OKABE_ITO["bluish_green"], label="Fuzzy IPR sum |ov|^2")

    for x, y, n_out in zip(ncuts, revs, [r["n_gt3sigma_bulk_high_ov"] for r in sc]):
        ax.annotate(f"{n_out}>3s", xy=(x, y), xytext=(x - 1.6, y + 0.032), fontsize=7.4, color=OKABE_ITO["vermilion"])

    ax.set_xticks(ncuts)
    ax.set_xlabel("Fock truncation cutoff N_cut (J=0)")
    ax.set_ylabel("Dimensionless ratio / overlap metric")
    ax.set_title("(a) Scar Tower Cutoff Convergence (mu=4.5)", fontweight="bold")
    ax.set_xlim(49, 83)
    ax.set_ylim(0.24, 1.15)
    ax.legend(frameon=False, loc=(0.43, 0.25), fontsize=7.3)

    # Panel (b): BPS (alpha=mu) vs Non-BPS (alpha=1.5*mu) phase switch-on
    ax = axes[1]
    bps = m3d["bps_vs_nonbps_phase_diagram"]["bps_a_eq_mu"]
    nbps = m3d["bps_vs_nonbps_phase_diagram"]["nonbps_a_eq_1.5mu"]
    mus_b = [r["mu"] for r in bps]
    rev_b = [r["revival_max_t_ge_2"] for r in bps]
    ipr_b = [r["ipr_fuzzy"] for r in bps]
    ctrl_b = [r["control_triv_revival_max_t_ge_2"] for r in bps]

    mus_n = [r["mu"] for r in nbps]
    rev_n = [r["revival_max_t_ge_2"] for r in nbps]
    dE0_n = [r["dE0_52_to_64"] for r in nbps]

    ax.plot(mus_b, rev_b, "o-", ms=6.0, lw=1.9, color=OKABE_ITO["vermilion"], label="BPS (a=mu): F_max")
    ax.plot(mus_b, ipr_b, "^--", ms=5.4, lw=1.6, color=OKABE_ITO["orange"], label="BPS (a=mu): Fuzzy IPR")
    ax.plot(mus_b, ctrl_b, "x:", ms=5.5, lw=1.3, color=OKABE_ITO["grey"], label="Trivial p3=0 ctrl F_max")

    # Non-BPS: plot converged (dE0 < 0.5) as filled squares, high-R2 cutoff-limited tail dashed hollow
    conv_idx = [i for i, de in enumerate(dE0_n) if de < 0.5]
    tail_idx = [i for i, de in enumerate(dE0_n) if de >= 0.5]
    ax.plot(mus_n, rev_n, "-", lw=1.5, color=OKABE_ITO["blue"], alpha=0.55)
    ax.plot([mus_n[i] for i in conv_idx], [rev_n[i] for i in conv_idx], "s", ms=5.8,
            color=OKABE_ITO["blue"], label="Non-BPS (a=1.5mu): F_max (conv)")
    ax.plot([mus_n[i] for i in tail_idx], [rev_n[i] for i in tail_idx], "s", ms=5.8,
            mfc="white", mec=OKABE_ITO["blue"], mew=1.5, label="Non-BPS: N_cut=64 edge (R2_cl>70)")

    ax.annotate("6 bulk scars\n(E_scar > E0)", xy=(4.5, 0.875), xytext=(3.68, 0.69),
                fontsize=7.3, color=OKABE_ITO["vermilion"])
    ax.annotate("Ground well\n(0 bulk scars)", xy=(1.5, 0.904), xytext=(1.42, 0.72),
                fontsize=7.3, color=OKABE_ITO["blue"])

    ax.set_xticks([1.5, 2.5, 3.5, 4.5])
    ax.set_xlabel("Myers mass parameter mu")
    ax.set_ylabel("Revival peak F_max / Fuzzy IPR")
    ax.set_title("(b) BPS vs Non-BPS Scar Switch-On", fontweight="bold")
    ax.set_xlim(1.25, 4.75)
    ax.set_ylim(0.0, 1.34)
    ax.legend(frameon=False, loc="upper left", ncol=2, fontsize=6.8)

    # Panel (c): Collapsed Fine-Grid Myers Cliff across N=4,6,8,12 and eps=0.25..1.00
    ax = axes[2]
    ax.axvspan(2.59, 2.96, color=OKABE_ITO["sky_blue"], alpha=0.22, label="Collapsed cliff (x_c = 2.59..2.96)")
    saddle_x = 128.0 ** 0.25
    ax.axvline(saddle_x, color=OKABE_ITO["black"], ls="--", lw=1.2, label="Saddle bound 128^(1/4)=3.36")

    curve_styles = [
        ("N4_eps0.25", "N=4, eps=0.25", OKABE_ITO["sky_blue"], "o", ":"),
        ("N4_eps0.50", "N=4, eps=0.50", OKABE_ITO["blue"], "o", "-"),
        ("N4_eps1.00", "N=4, eps=1.00", OKABE_ITO["blue"], "^", "--"),
        ("N6_eps0.25", "N=6, eps=0.25", OKABE_ITO["orange"], "s", ":"),
        ("N6_eps0.50", "N=6, eps=0.50", OKABE_ITO["vermilion"], "s", "-"),
        ("N6_eps1.00", "N=6, eps=1.00", OKABE_ITO["vermilion"], "D", "--"),
        ("N8_eps0.50", "N=8, eps=0.50", OKABE_ITO["bluish_green"], "v", "-"),
        ("N12_eps0.50", "N=12, eps=0.50", OKABE_ITO["reddish_purple"], "P", "-"),
    ]
    mf = m3d["myers_fine_cliff"]
    for skey, lbl, col, mk, ls in curve_styles:
        blk = mf[skey]
        N = blk["N"]
        eps = blk["eps"]
        factor = ((N * N - 1.0) ** 0.25) / (eps ** 0.25)
        xs = [r["mu"] * factor for r in blk["rows"]]
        ys = [r["lambda_max"] / blk["cliff"]["lambda_pre_cliff"] for r in blk["rows"]]
        ax.plot(xs, ys, marker=mk, ms=4.2, lw=1.4, ls=ls, color=col, label=lbl)

    ax.set_xlabel("Scaled mass mu * (N^2 - 1)^(1/4) / (g^2 N eps)^(1/4)")
    ax.set_ylabel("Normalized Lyapunov lambda_max / lambda_pre")
    ax.set_title("(c) Fine Myers Cliff Collapse (N<=12)", fontweight="bold")
    ax.set_xlim(1.25, 4.35)
    ax.set_ylim(0.05, 1.56)
    ax.legend(frameon=True, framealpha=0.90, edgecolor="#dddddd", loc="upper right", fontsize=6.4, ncol=2)

    fig.tight_layout(w_pad=2.0)
    out = save_figure_triplet(fig, "fig4_scar_cutoff_convergence_and_myers_cliff", FIG_DIR)
    plt.close(fig)
    return out


def generate_all_figures() -> Dict[str, Dict[str, str]]:
    m3a = load_json(PILLAR3_DIR / "module3a_results.json")
    m3b = load_json(PILLAR3_DIR / "module3b_results.json")
    m3c = load_json(PILLAR3_DIR / "module3c_results.json")
    m3d = load_json(PILLAR3_DIR / "module3d_results.json")

    out1 = make_fig1_chaos_sff_otoc(m3a)
    out2 = make_fig2_benettin_lyapunov(m3b)
    out3 = make_fig3_eth_scars_kms(m3c)
    out4 = make_fig4_scar_convergence_and_myers_cliff(m3d)

    append_decision(
        "figures",
        "generated 4 publication figure triplets (Stage 1 + Stage 2) with Okabe-Ito colors and Arial-only fonts",
        "satisfy pdffonts ArialMT/Arial-BoldMT and zero-mathtext standards",
        "exploratory/wave12_pillar3_matrix_chaos_and_eth/figures/",
        f"fig1={out1['pdf_fonts']}; fig2={out2['pdf_fonts']}; fig3={out3['pdf_fonts']}; fig4={out4['pdf_fonts']}",
    )
    return {"fig1": out1, "fig2": out2, "fig3": out3, "fig4": out4}


if __name__ == "__main__":
    outs = generate_all_figures()
    for k, v in outs.items():
        print(f"Generated {k}: {v['png']} | fonts={v['pdf_fonts']}")
