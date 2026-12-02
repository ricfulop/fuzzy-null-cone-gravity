#!/usr/bin/env python3
"""Generate Wave 12 Pillar 1 publication figures (300-dpi PNG, strictly Arial PDF, SVG).

Reads verified JSON results from Modules 1A, 1B, 1C, and 1D and writes four figures
under `figures/` with zero `$...$` mathtext so `pdffonts` embeds strictly ArialMT and Arial-BoldMT.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import common_pillar1 as cp  # noqa: E402


def make_figure1_interior_bounce(m1a: Dict[str, Any]) -> Dict[str, str]:
    """Figure 1: Mass-scaling of Kretschmann K_max (mu-bar vs AOS vs mu0) & 1D WdW bounce."""
    cp.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.45))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.84, bottom=0.14, wspace=0.25)

    # Panel A: K_max(M) across M/M_Pl in {10, 1e2, 1e4, 1e6, 1e10}
    mb = m1a["mubar_mass_sweep_k_inf"]
    aos = m1a["aos_mass_sweep_k_inf"]
    mu0 = m1a["mu0_fixed_param_control_sweep"]

    ms = np.array([r["mass_m"] for r in mb], dtype=float)
    k_mb = np.array([r["K_max"] for r in mb], dtype=float)
    k_aos = np.array([r["K_max"] for r in aos], dtype=float)
    k_mu0 = np.array([r["K_max"] for r in mu0], dtype=float)

    ax1.loglog(
        ms, k_aos,
        marker="s", markersize=5.8, linewidth=2.2, color=cp.OKABE_ITO["vermilion"],
        label="AOS scheme (r_min ~ M^1/3, K_max -> 3.48e4 l_P^-4)", zorder=4,
    )
    ax1.loglog(
        ms, k_mb,
        marker="o", markersize=5.8, linewidth=2.2, color=cp.OKABE_ITO["blue"],
        label=f"mu-bar scheme (Delta_q(inf), K_max -> {k_mb[-1]:.1f} l_P^-4)", zorder=4,
    )
    ax1.loglog(
        ms, k_mu0,
        marker="^", markersize=5.5, linewidth=1.9, linestyle="--", color=cp.OKABE_ITO["orange"],
        label=f"Fixed-mu0 control (K_max ~ M^{m1a['scaling_exponents_summary']['mu0_K_max_M_exponent']:.2f})", zorder=3,
    )

    k_cl_at_rmin = 48.0 * (ms ** 2) / (np.array([r["r_min"] for r in aos]) ** 6)
    ax1.loglog(
        ms, k_cl_at_rmin,
        linestyle=":", linewidth=1.4, color=cp.OKABE_ITO["grey"],
        label="Classical 48 M^2 / r_min(AOS)^6 baseline", zorder=2,
    )

    k4_row = [r for r in m1a["finite_k_sweep_M100"] if r["k_label"] == "4"][0]
    kinf_row = [r for r in m1a["finite_k_sweep_M100"] if r["k_label"] == "inf"][0]
    k4_boost_pct = 100.0 * (k4_row["mubar_Delta_q_K_max"] - kinf_row["mubar_Delta_q_K_max"]) / kinf_row["mubar_Delta_q_K_max"]
    ax1.scatter([100.0], [k4_row["mubar_Delta_q_K_max"]], color=cp.OKABE_ITO["bluish_green"], s=58, zorder=5,
                edgecolor=cp.OKABE_ITO["black"], linewidth=0.7)
    ax1.annotate(
        f"k=4 shift: +{k4_boost_pct:.1f}%\n(K_max = {k4_row['mubar_Delta_q_K_max']:.1f} l_P^-4)",
        xy=(100.0, k4_row["mubar_Delta_q_K_max"]),
        xytext=(15.0, 0.35),
        arrowprops=dict(arrowstyle="->", color=cp.OKABE_ITO["bluish_green"], lw=1.1),
        fontsize=8.3, color=cp.OKABE_ITO["bluish_green"], fontweight="bold",
    )
    ax1.annotate(
        "AOS: M_WH / M_BH -> 0.99999\n(horizon dev ~ M^-2/3)",
        xy=(1.0e6, k_aos[3]),
        xytext=(1.0e3, 4.0e5),
        arrowprops=dict(arrowstyle="->", color=cp.OKABE_ITO["vermilion"], lw=1.1),
        fontsize=8.2, color=cp.OKABE_ITO["vermilion"],
    )

    ax1.set_xlabel("Black Hole Mass Ratio M / M_Pl")
    ax1.set_ylabel("Maximum Kretschmann Scalar K_max (l_P^-4)")
    ax1.set_title("A. Interior Bounce Curvature Ceiling (mu-bar vs AOS vs mu0)", fontweight="bold", pad=10)
    ax1.set_ylim(1.0e-5, 3.0e15)
    ax1.grid(True, which="major", linestyle=":", linewidth=0.5, alpha=0.55)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    # Panel B: 1D Discrete Wheeler-DeWitt Unitary Wavepacket Reflection off r_min > 0
    wdw_inf = m1a["wdw_1d_unitary_lattice"]["k_inf"]
    wdw_k4 = m1a["wdw_1d_unitary_lattice"]["k_4"]
    steps = np.array(wdw_inf["trajectory_sample_steps"], dtype=float)
    taus = steps * float(wdw_inf["dt"])
    r_inf = np.array(wdw_inf["trajectory_sample_mean_r"], dtype=float)
    r_k4 = np.array(wdw_k4["trajectory_sample_mean_r"], dtype=float)

    # Keep clean window up to T_rel = 0.85 where wavepacket stays inside frame on outgoing branch
    keep = taus <= 0.85
    ax2.plot(
        taus[keep], r_inf[keep],
        linewidth=2.4, color=cp.OKABE_ITO["blue"],
        label=f"WdW lattice k=inf (r_min={wdw_inf['r_min_wall']:.3f}, norm err={wdw_inf['max_norm_drift']:.1e})",
        zorder=4,
    )
    ax2.plot(
        taus[keep], r_k4[keep],
        linewidth=2.0, linestyle="--", color=cp.OKABE_ITO["bluish_green"],
        label=f"WdW lattice k=4 (r_min={wdw_k4['r_min_wall']:.3f}, norm err={wdw_k4['max_norm_drift']:.1e})",
        zorder=4,
    )
    ax2.axhline(wdw_inf["r_min_wall"], color=cp.OKABE_ITO["vermilion"], linestyle="-.", linewidth=1.3,
                label=f"Polymer wall r_min = {wdw_inf['r_min_wall']:.3f} l_P")
    ax2.axhline(0.0, color=cp.OKABE_ITO["black"], linestyle=":", linewidth=1.0)

    t_turn = wdw_inf["turning_step"] * wdw_inf["dt"]
    r_turn = wdw_inf["r_turning_point_expectation"]
    ax2.scatter([t_turn], [r_turn], color=cp.OKABE_ITO["vermilion"], s=60, zorder=5,
                edgecolor=cp.OKABE_ITO["black"], linewidth=0.8)
    ax2.annotate(
        f"Unitary WdW bounce\n<r>_min = {r_turn:.2f} l_P > r_min",
        xy=(t_turn, r_turn),
        xytext=(0.14, 22.0),
        arrowprops=dict(arrowstyle="->", color=cp.OKABE_ITO["vermilion"], lw=1.2),
        fontsize=8.5, fontweight="bold", color=cp.OKABE_ITO["vermilion"],
    )
    sinh_ctrl = m1a["negative_controls"]["hyperbolic_sinh_sign_tamper"]
    ax2.text(
        0.03, 0.54,
        f"Negative controls:\n"
        f"- Delta_q -> 0: GR err = {m1a['negative_controls']['classical_Delta_q_to_zero']['K_rel_err_vs_classical']:.2e}\n"
        f"- sinh tamper: bounced={sinh_ctrl['bounced']} (r -> {sinh_ctrl['r_final']:.2f})",
        transform=ax2.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f0", ec=cp.OKABE_ITO["orange"], lw=0.9),
    )

    ax2.set_xlabel("Relational Wheeler-DeWitt Clock Time T_rel (l_P)")
    ax2.set_ylabel("Expectation Radius <r(T_rel)> (l_P)")
    ax2.set_title("B. 1D Unitary WdW Wavepacket Bounce (M = 10 M_Pl)", fontweight="bold", pad=10)
    ax2.set_xlim(-0.02, 0.86)
    ax2.set_ylim(-3.0, 86.0)
    ax2.grid(True, linestyle=":", linewidth=0.5, alpha=0.55)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    fig.suptitle(
        "Quantum Black Hole Interior Singularity Bounce: Kretschmann Ceiling & Unitary WdW Lattice",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    paths = cp.save_figure_triplet(fig, "fig1_interior_bounce_kretschmann_and_wdw", cp.FIG_DIR)
    plt.close(fig)
    return paths


def make_figure2_echoes_and_snr(m1b: Dict[str, Any]) -> Dict[str, str]:
    """Figure 2: Reflectivity comb washout E_echo/E_QNM & LIGO/ET/LISA SNR phase diagram."""
    cp.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.7, 5.45))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.84, bottom=0.14, wspace=0.26)

    # Panel A: E_echo / E_QNM and V_comb vs eta_broad
    rl = m1b["reflectivity_law_comparison"]
    sweep = rl["Uq_comb_eta_sweep_R085"]
    etas = np.array([r["eta_broad"] for r in sweep], dtype=float)
    e_cfk = np.array([r["cfk_E_echo_over_E_QNM"] for r in sweep], dtype=float)
    e_res = np.array([r["airy_res_E_echo_over_E_QNM"] for r in sweep], dtype=float)
    v_comb = np.array([r["V_comb_analytic"] for r in sweep], dtype=float)
    e_boltz = float(rl["OWA_Boltzmann_Schwarzschild"]["E_echo_over_E_QNM"])

    ax1.loglog(
        etas, e_cfk,
        marker="o", markersize=5.2, linewidth=2.3, color=cp.OKABE_ITO["blue"],
        label="U_q comb (CFK discrete absorption, R_0=0.85)", zorder=4,
    )
    ax1.loglog(
        etas, e_res,
        marker="s", markersize=4.6, linewidth=1.8, linestyle="--", color=cp.OKABE_ITO["sky_blue"],
        label="U_q comb (Airy resonant peaks, R_0=0.85)", zorder=3,
    )
    ax1.loglog(
        etas, v_comb,
        linewidth=2.0, linestyle="-.", color=cp.OKABE_ITO["bluish_green"],
        label="Comb visibility V_comb = sech(pi eta_broad)", zorder=3,
    )
    ax1.axhline(
        e_boltz, color=cp.OKABE_ITO["vermilion"], linestyle=":", linewidth=2.0,
        label=f"OWA Boltzmann (Schwarzschild, E_echo/E_QNM = {e_boltz:.2e})", zorder=3,
    )

    # Place vertical benchmark labels cleanly in the open middle-upper/right space above the legend
    for val, lbl, xy_txt, col in (
        (0.3353, "Hawking T_H\n(0.335)", (0.19, 8.0e-4), cp.OKABE_ITO["black"]),
        (0.7496, "QNM |w_I|\n(0.750)", (0.43, 1.5e-6), cp.OKABE_ITO["grey"]),
        (2.1066, "Lyapunov k_H\n(2.11)", (2.25, 2.0e-3), cp.OKABE_ITO["orange"]),
    ):
        ax1.axvline(val, color=col, linestyle=":", linewidth=1.1, alpha=0.85)
        ax1.text(xy_txt[0], xy_txt[1], lbl, fontsize=7.9, color=col, fontweight="bold")

    ax1.set_xlabel("Dimensionless Line Broadening Ratio eta_broad = Gamma / Delta_omega")
    ax1.set_ylabel("Energy Ratio E_echo / E_QNM or Visibility V_comb")
    ax1.set_title("A. U_q(sl_2)_k Comb Broadening Washout vs Boltzmann Floor", fontweight="bold", pad=10)
    ax1.set_xlim(0.018, 5.5)
    ax1.set_ylim(1.0e-13, 2.5)
    ax1.grid(True, which="major", linestyle=":", linewidth=0.5, alpha=0.55)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc")

    # Panel B: Detector SNR Phase Diagram (R_0, eta_broad) showing critical SNR=5 washout thresholds
    benches = m1b["detector_snr_phase_diagram"]
    et100 = [b for b in benches if b["detector"] == "ET" and abs(b["mass_Msun"] - 100.0) < 1.0][0]
    r0_grid = np.array(et100["R0_grid"], dtype=float)
    eta_grid = np.array(et100["eta_grid"], dtype=float)
    snr_mat = np.log10(np.maximum(np.array(et100["SNR_matrix_R0_by_eta"], dtype=float), 1.0e-4))

    pcm = ax2.pcolormesh(
        eta_grid, r0_grid, snr_mat,
        shading="gouraud", cmap="cividis", vmin=-1.5, vmax=2.6, alpha=0.90, zorder=1,
    )
    cbar = fig.colorbar(pcm, ax=ax2, pad=0.02)
    cbar.set_label("ET (100 M_sun) log10(Echo SNR)", fontsize=9.2)

    styles = [
        ("LIGO_O5", 30.0, 100.0, "LIGO O5 (30 M_sun @ 100 Mpc)", cp.OKABE_ITO["yellow"], "-"),
        ("LIGO_O5", 100.0, 400.0, "LIGO O5 (100 M_sun @ 400 Mpc)", cp.OKABE_ITO["orange"], "--"),
        ("ET", 30.0, 400.0, "ET (30 M_sun @ 400 Mpc)", cp.OKABE_ITO["sky_blue"], "-."),
        ("LISA", 1.0e6, 6700.0, "LISA (M_det = 1e6 M_sun @ 6700 Mpc)", "#ffffff", "-"),
        ("ET", 100.0, 400.0, "ET (100 M_sun @ 400 Mpc)", cp.OKABE_ITO["vermilion"], "-"),
    ]
    for det, m_val, dl_val, lbl, col, ls in styles:
        match = [
            b for b in benches
            if b["detector"] == det and abs(b["mass_Msun"] - m_val) < 1.0 and abs(b["d_L_Mpc"] - dl_val) < 1.0
        ][0]
        eta_cs = np.array([match["critical_washout_eta_c"][f"R0_{r0:.2f}"] for r0 in r0_grid], dtype=float)
        mask = eta_cs > 0.0
        if np.any(mask):
            ax2.plot(
                eta_cs[mask], r0_grid[mask],
                linestyle=ls, marker="o", markersize=3.8, linewidth=2.2, color=col, label=lbl, zorder=4,
            )

    ax2.set_xscale("log")
    ax2.set_xlim(0.02, 4.5)
    ax2.set_ylim(0.08, 0.98)
    ax2.set_xlabel("Critical Broadening Threshold eta_c = Gamma / Delta_omega")
    ax2.set_ylabel("Core Horizon Reflectivity Ceiling R_0")
    ax2.set_title("B. Echo SNR = 5 Detectability Phase Diagram (Detectable Left of Curves)", fontweight="bold", pad=10)
    # Upper-left region (eta < 0.18) has zero contour lines, keeping all 5 curves unobstructed
    ax2.legend(loc="upper left", frameon=True, framealpha=0.88, facecolor="#1d2430", labelcolor="white", edgecolor="#888888")

    fig.suptitle(
        "Regge-Wheeler/Zerilli Horizon Echo Microphysics: Broadening Washout & Detector Reach",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    paths = cp.save_figure_triplet(fig, "fig2_rwz_echo_comb_and_snr_phase_diagram", cp.FIG_DIR)
    plt.close(fig)
    return paths


def make_figure3_page_remnant(m1c: Dict[str, Any]) -> Dict[str, str]:
    """Figure 3: 14-qubit unitary Page curves & Planck-area bounce Bekenstein obstruction."""
    cp.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.45))
    fig.subplots_adjust(left=0.07, right=0.975, top=0.84, bottom=0.14, wspace=0.25)

    # Panel A: 14-qubit Page curve S_rad(t) for n_core in {0, 2, 4, 6} + trapped plateau extensions
    runs = m1c["circuit_runs"]
    colors = {
        0: cp.OKABE_ITO["blue"],
        2: cp.OKABE_ITO["bluish_green"],
        4: cp.OKABE_ITO["orange"],
        6: cp.OKABE_ITO["vermilion"],
    }

    tr0 = runs["n_core_0"]["trajectory"]
    steps0 = [p["step"] for p in tr0]
    page_ex = [p["S_page_exact_nats"] for p in tr0]
    ax1.plot(steps0, page_ex, color=cp.OKABE_ITO["black"], linewidth=1.3, linestyle="-", alpha=0.45,
             label="Haar Page formula (14 qubits)", zorder=2)

    for nc in (0, 2, 4, 6):
        r = runs[f"n_core_{nc}"]
        tr = r["trajectory"]
        xs = [p["step"] for p in tr]
        ys = [p["S_rad_nats"] for p in tr]
        lbl = f"n_core = {nc} (final S = {r['final_S_rad_nats']:.3f} nats)" if nc > 0 else "n_core = 0 (purifies: S_rad = 0.000)"
        ax1.plot(
            xs, ys,
            marker="o", markersize=4.0, linewidth=2.1, linestyle="-", color=colors[nc],
            label=lbl, zorder=4 - nc // 2,
        )
        if nc > 0:
            # Show trapped core plateau S_rad(t >= 14 - n_core) = S_core out to t = 14
            ax1.plot(
                [xs[-1], 14], [ys[-1], ys[-1]],
                linestyle="--", linewidth=1.9, color=colors[nc], zorder=4,
            )
            ax1.scatter([xs[-1]], [ys[-1]], marker="D", s=46, color=colors[nc], edgecolor=cp.OKABE_ITO["black"], zorder=5)

    ctrl = m1c["negative_control_unscrambled"]["trajectory"]
    ax1.plot(
        [p["step"] for p in ctrl], [p["S_rad_nats"] for p in ctrl],
        linewidth=1.5, linestyle=":", color=cp.OKABE_ITO["grey"],
        label="Unscrambled control (S_rad = 0)", zorder=2,
    )

    ax1.set_xlabel("Emitted Hawking Qubits t = N_rad (out of N = 14)")
    ax1.set_ylabel("Radiation von Neumann Entropy S_rad (nats)")
    ax1.set_title("A. 14-Qubit (d = 16,384) Unitary Page Curve vs Core Size", fontweight="bold", pad=10)
    ax1.set_xlim(-0.3, 14.4)
    ax1.set_ylim(-0.2, 4.9)
    ax1.grid(True, linestyle=":", linewidth=0.5, alpha=0.55)
    # Place legend cleanly inside the open Page arch at lower center
    ax1.legend(loc="lower center", bbox_to_anchor=(0.50, 0.04), frameon=True, framealpha=0.94, edgecolor="#cccccc", fontsize=8.1)

    # Panel B: Bekenstein Bound Audit (S_core vs A_min/(4G)) + Pre-Bounce Release Requirement
    bek_rows = m1c["bekenstein_bound_audit_by_k"]
    b_inf = [b for b in bek_rows if b["k_label"] == "inf"][0]
    b_k4 = [b for b in bek_rows if b["k_label"] == "4"][0]

    nc_vals = np.array([t["n_core"] for t in b_inf["core_tests"]], dtype=float)
    s_core_vals = np.array([t["S_core_measured_nats"] for t in b_inf["core_tests"]], dtype=float)
    s_cap_vals = np.array([t["S_core_cap_nats"] for t in b_inf["core_tests"]], dtype=float)

    x_pos = np.arange(len(nc_vals))
    bars = ax2.bar(
        x_pos - 0.16, s_core_vals, width=0.30,
        color=[colors[int(n)] for n in nc_vals], alpha=0.88, edgecolor=cp.OKABE_ITO["black"], linewidth=0.7,
        label="Circuit trapped entropy S_core (nats)", zorder=3,
    )
    ax2.bar(
        x_pos + 0.16, s_cap_vals, width=0.30,
        color="#d8dce3", alpha=0.9, edgecolor=cp.OKABE_ITO["grey"], linewidth=0.7, hatch="//",
        label="Max Hilbert bound n_core ln 2", zorder=3,
    )

    s_bek_dq_inf = b_inf["S_Bek_Delta_q_nats"]
    s_bek_dq_k4 = b_k4["S_Bek_Delta_q_nats"]
    s_bek_sing_inf = b_inf["S_Bek_singlet_nats"]

    ax2.axhline(s_bek_dq_inf, color=cp.OKABE_ITO["vermilion"], linestyle="--", linewidth=1.9,
                label=f"Bekenstein ceiling Delta_q(inf)/(4G) = {s_bek_dq_inf:.3f} nats", zorder=4)
    ax2.axhline(s_bek_dq_k4, color=cp.OKABE_ITO["orange"], linestyle=":", linewidth=1.7,
                label=f"Finite-k=4 ceiling Delta_q(4)/(4G) = {s_bek_dq_k4:.3f} nats", zorder=4)
    ax2.axhline(s_bek_sing_inf, color=cp.OKABE_ITO["blue"], linestyle="-.", linewidth=1.8,
                label=f"Singlet pair 2 a_1/2(inf)/(4G) = {s_bek_sing_inf:.3f} nats", zorder=4)

    for b_rect, val in zip(bars, s_core_vals):
        if val > 0.01:
            ax2.text(
                b_rect.get_x() + b_rect.get_width() * 0.5, val - 0.30,
                f"{val:.2f}", ha="center", va="center", fontsize=8.4, fontweight="bold", color="white", zorder=5,
            )

    ax2.text(
        0.03, 0.42,
        f"Minimum pre-bounce release fraction:\n"
        f"- 14-qubit circuit: >= {100.0 * b_inf['f_rel_min_circuit_Delta_q']:.2f}%\n"
        f"- 10 M_sun BH (Planck core): 1 - 1.4e-79\n"
        f"- 10 M_sun BH (AOS throat): 1 - O(M^-4/3)",
        transform=ax2.transAxes,
        fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f7f9fc", ec=cp.OKABE_ITO["blue"], lw=0.9),
    )

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([f"n_core = {int(n)}" for n in nc_vals])
    ax2.set_ylabel("Remnant Entropy / Bekenstein Ceiling (nats)")
    ax2.set_title("B. Planck-Area Bounce Core Bekenstein Bound Audit", fontweight="bold", pad=10)
    ax2.set_ylim(0.0, 5.2)
    ax2.grid(True, axis="y", linestyle=":", linewidth=0.5, alpha=0.55)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    fig.suptitle(
        "Unitary Page Purification vs Trapped Remnant Core: Bekenstein Bound & Release Bottleneck",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    paths = cp.save_figure_triplet(fig, "fig3_page_curve_remnant_and_bekenstein_audit", cp.FIG_DIR)
    plt.close(fig)
    return paths


def make_figure4_kerr_and_td_echoes(m1d: Dict[str, Any]) -> Dict[str, str]:
    """Figure 4: Kerr superradiant echo SNR/washout phase diagram & live (1+1)D TD multi-echo waveforms."""
    cp.apply_arial_pub_style()
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(13.8, 9.6))
    fig.subplots_adjust(left=0.068, right=0.955, top=0.90, bottom=0.072, hspace=0.33, wspace=0.25)

    sw = m1d["kerr_spin_sweep"]
    chis = np.array([r["chi"] for r in sw], dtype=float)
    snr_mat = m1d["detector_snr_matrix"]
    crit = m1d["critical_spins_and_thresholds"]

    # Panel A: Kerr Spin-Boosted Echo SNR vs Spin chi
    det_styles = [
        ("LISA_1e6Msun_z1", "LISA (M_src = 1e6 M_sun, z = 1; M_det = 2e6)", cp.OKABE_ITO["blue"], "o", "-"),
        ("ET_100Msun_400Mpc", "ET (100 M_sun @ 400 Mpc)", cp.OKABE_ITO["vermilion"], "s", "-"),
        ("LIGO_O5_100Msun_400Mpc", "LIGO O5 (100 M_sun @ 400 Mpc)", cp.OKABE_ITO["orange"], "^", "-"),
        ("ET_30Msun_400Mpc", "ET (30 M_sun @ 400 Mpc)", cp.OKABE_ITO["bluish_green"], "D", "-"),
        ("LIGO_O5_30Msun_100Mpc", "LIGO O5 (30 M_sun @ 100 Mpc)", cp.OKABE_ITO["reddish_purple"], "v", "-"),
    ]
    for sc_key, label, col, mk, ls in det_styles:
        rows = snr_mat[sc_key]
        snrs_b = np.array([r["SNR_echo_Boltzmann"] for r in rows], dtype=float)
        ax1.semilogy(chis, snrs_b, color=col, marker=mk, linestyle=ls, linewidth=2.0, markersize=5.2, label=label, zorder=3)
        if sc_key in ("LIGO_O5_100Msun_400Mpc", "ET_100Msun_400Mpc"):
            snrs_h = np.array([r["SNR_echo_etaH"] for r in rows], dtype=float)
            ax1.semilogy(chis, snrs_h, color=col, linestyle="--", linewidth=1.3, alpha=0.85, zorder=2)

    ax1.axhline(5.0, color=cp.OKABE_ITO["black"], linestyle=":", linewidth=1.6, label="SNR = 5 discovery threshold", zorder=4)
    ax1.axvline(0.68, color=cp.OKABE_ITO["grey"], linestyle="-.", linewidth=1.1, zorder=1)
    ax1.text(0.665, 0.42, "GW150914\nchi = 0.68", fontsize=8.0, color=cp.OKABE_ITO["grey"], ha="right", va="bottom")

    chi_c_o5 = crit["LIGO_O5_100Msun_400Mpc"]["chi_c_Boltzmann_SNR5"]
    chi_c_et = crit["ET_100Msun_400Mpc"]["chi_c_Boltzmann_SNR5"]
    ax1.scatter([chi_c_o5, chi_c_et], [5.0, 5.0], s=48, color=[cp.OKABE_ITO["orange"], cp.OKABE_ITO["vermilion"]], edgecolor="black", zorder=5)
    ax1.annotate(f"O5 chi_c = {chi_c_o5:.2f}", xy=(chi_c_o5, 5.0), xytext=(0.76, 11.0),
                 arrowprops=dict(arrowstyle="->", color=cp.OKABE_ITO["orange"], lw=1.1),
                 fontsize=8.2, fontweight="bold", color=cp.OKABE_ITO["orange"])
    ax1.annotate(f"ET chi_c = {chi_c_et:.2f}", xy=(chi_c_et, 5.0), xytext=(0.17, 1.30),
                 arrowprops=dict(arrowstyle="->", color=cp.OKABE_ITO["vermilion"], lw=1.1),
                 fontsize=8.2, fontweight="bold", color=cp.OKABE_ITO["vermilion"])
    ax1.text(
        0.98,
        0.04,
        "Dashed: broadened U_q comb (eta_H = 0.335)",
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.6,
        color="#333333",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ffffff", ec="#cccccc", alpha=0.92),
    )

    ax1.set_xlabel("Dimensionless Kerr Spin chi = a / M")
    ax1.set_ylabel("Matched-Filter Echo SNR (log scale)")
    ax1.set_title("A. Superradiant Boltzmann Echo SNR vs Kerr Spin", fontweight="bold", pad=8)
    ax1.set_xlim(-0.02, 1.01)
    ax1.set_ylim(0.18, 220.0)
    ax1.grid(True, which="both", linestyle=":", linewidth=0.45, alpha=0.55)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93, edgecolor="#cccccc", fontsize=7.6)

    # Panel B: Critical Washout eta_c(chi) & Ergoregion Gain vs Stability
    eta_h = m1d["physical_invariants"]["eta_H_spin_invariant"]
    eta_lyap = m1d["physical_invariants"]["eta_Lyap_spin_invariant"]
    for sc_key, label, col, mk in [
        ("LISA_1e6Msun_z1", "LISA (z=1) eta_c(SNR=5)", cp.OKABE_ITO["blue"], "o"),
        ("ET_100Msun_400Mpc", "ET (100 M_sun) eta_c(SNR=5)", cp.OKABE_ITO["vermilion"], "s"),
        ("LIGO_O5_100Msun_400Mpc", "LIGO O5 (100 M_sun) eta_c(SNR=5)", cp.OKABE_ITO["orange"], "^"),
    ]:
        xs_c = [r["chi"] for r in snr_mat[sc_key] if r["eta_c_SNR5"] is not None]
        ys_c = [r["eta_c_SNR5"] for r in snr_mat[sc_key] if r["eta_c_SNR5"] is not None]
        ax2.plot(xs_c, ys_c, color=col, marker=mk, linewidth=2.0, markersize=5.2, label=label, zorder=4)

    ax2.axhline(eta_h, color=cp.OKABE_ITO["bluish_green"], linestyle="--", linewidth=1.7,
                label=f"Hawking thermal width eta_H = {eta_h:.3f} (spin-invariant)", zorder=2)
    ax2.axhline(eta_lyap, color=cp.OKABE_ITO["grey"], linestyle=":", linewidth=1.7,
                label=f"Lyapunov horizon width eta_Lyap = {eta_lyap:.3f} (spin-invariant)", zorder=2)

    ax2_r = ax2.twinx()
    sr_gain = np.array([r["max_R_BH_sq_superradiant"] for r in sw], dtype=float)
    loop_b = np.array([r["max_loop_gain_Boltzmann"] for r in sw], dtype=float)
    ax2_r.plot(chis, sr_gain, color=cp.OKABE_ITO["black"], linestyle="-.", linewidth=1.6, marker="x", markersize=4.5,
               label="Barrier max |R_BH|^2 (right axis)")
    ax2_r.plot(chis, loop_b, color=cp.OKABE_ITO["sky_blue"], linestyle="-", linewidth=1.5,
               label="Round-trip max |R_BH * R_B| < 1 (right)")
    ax2_r.axhline(1.0, color="#666666", linestyle=":", linewidth=1.0)
    ax2_r.set_ylabel("Scattering Gain & Stability Ratio |R_eff|", fontsize=9.2)
    ax2_r.set_ylim(0.50, 2.45)
    ax2_r.spines["top"].set_visible(False)

    ax2.set_xlabel("Dimensionless Kerr Spin chi = a / M")
    ax2.set_ylabel("Critical Broadening Threshold eta_c (SNR = 5)")
    ax2.set_title("B. Washout Threshold eta_c(chi) & Ergoregion Stability", fontweight="bold", pad=8)
    ax2.set_xlim(-0.02, 1.01)
    ax2.set_ylim(-0.05, 2.85)
    ax2.grid(True, linestyle=":", linewidth=0.45, alpha=0.55)
    lines_l, labels_l = ax2.get_legend_handles_labels()
    lines_r, labels_r = ax2_r.get_legend_handles_labels()
    ax2.legend(lines_l + lines_r, labels_l + labels_r, loc="upper left", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.2)

    # Panel C: Live (1+1)D Regge-Wheeler PDE Multi-Echo Waveforms
    td = m1d["td_multiecho_verification"]
    t_arr = np.array(td["times_ds_M"], dtype=float)
    cases = td["cases"]
    mask_t = (t_arr >= 60.0) & (t_arr <= 540.0)
    t_plt = t_arr[mask_t]

    # Plot GR primary QNM normalized + 4 echo differences (y - y_GR) stacked vertically
    y_gr = np.array(cases["GR_R0"]["psi_obs_ds"], dtype=float)[mask_t]
    ax3.plot(t_plt, y_gr / 0.48 + 1.75, color=cp.OKABE_ITO["black"], linewidth=1.25, label="GR (R = 0): Primary QNM")

    stack_specs = [
        ("Mirror_R0_0p90", "Mirror (eta = 0, R0 = 0.90)  E_tot/Eq = 0.670", cp.OKABE_ITO["blue"], 0.72),
        ("Uq_comb_coherent_eta0p05", "U_q Comb (eta = 0.05)  E_tot/Eq = 0.604", cp.OKABE_ITO["vermilion"], -0.25),
        ("Uq_comb_Hawking_eta0p335", "Hawking Width (eta = 0.335)  E_tot/Eq = 0.336", cp.OKABE_ITO["orange"], -1.15),
        ("Uq_comb_Lyapunov_eta2p11", "Lyapunov Washout (eta = 2.11)  E_tot/Eq = 0.0017", cp.OKABE_ITO["grey"], -1.92),
    ]
    for key, lbl, col, offset in stack_specs:
        y_e = np.array(cases[key]["psi_echo_ds"], dtype=float)[mask_t]
        ax3.plot(t_plt, (3.2 * y_e) + offset, color=col, linewidth=1.25, label=lbl)

    tp1 = cases["Mirror_R0_0p90"]["t_pk1_M"]
    tp2 = cases["Mirror_R0_0p90"]["t_pk2_M"]
    tp3 = cases["Mirror_R0_0p90"]["t_pk3_M"]
    for t_mk, lbl_mk in [(td["t_QNM_peak_M"], "QNM"), (tp1, "Echo 1"), (tp2, "Echo 2"), (tp3, "Echo 3")]:
        ax3.axvline(t_mk, color="#bbbbbb", linestyle="--", linewidth=0.9, zorder=0)
        y_txt = 2.68 if lbl_mk in ("QNM", "Echo 1") else -2.18
        va_txt = "top" if lbl_mk in ("QNM", "Echo 1") else "bottom"
        ax3.text(t_mk + 3.0, y_txt, lbl_mk, fontsize=8.0, fontweight="bold", color="#444444", va=va_txt)

    ax3.set_xlabel("Coordinate Time t / M (wall at r* = -50 M, observer at r* = +90 M)")
    ax3.set_ylabel("Stacked Waveform Amplitude (offset; echoes 3.2x)")
    ax3.set_title("C. Live (1+1)D Regge-Wheeler PDE Multi-Echo Trains", fontweight="bold", pad=8)
    ax3.set_xlim(60.0, 542.0)
    ax3.set_ylim(-2.30, 2.82)
    ax3.set_yticks([])
    ax3.grid(True, axis="x", linestyle=":", linewidth=0.45, alpha=0.55)
    ax3.legend(loc="upper right", bbox_to_anchor=(0.99, 0.99), frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.5)

    # Panel D: Integrated Echo Energy E_tot, E1, E2, E3 / E_QNM (TD PDE vs Parseval FD)
    case_keys = [
        ("Mirror_R0_0p90", "Mirror\n(eta=0)"),
        ("Uq_comb_coherent_eta0p05", "U_q Comb\n(eta=0.05)"),
        ("Uq_comb_Hawking_eta0p335", "Hawking\n(eta=0.335)"),
        ("Uq_comb_Lyapunov_eta2p11", "Lyapunov\n(eta=2.11)"),
    ]
    x_idx = np.arange(len(case_keys))
    w_bar = 0.18
    etot_td = [max(cases[k]["E_tot_over_E_QNM_TD"], 1e-6) for k, _ in case_keys]
    etot_fd = [max(cases[k]["E_tot_over_E_QNM_FD"], 1e-6) for k, _ in case_keys]
    e1_td = [max(cases[k]["E1_over_E_QNM_TD"], 1e-6) for k, _ in case_keys]
    e2_td = [max(cases[k]["E2_over_E_QNM_TD"], 1e-6) for k, _ in case_keys]
    e3_td = [max(cases[k]["E3_over_E_QNM_TD"], 1e-6) for k, _ in case_keys]

    ax4.bar(x_idx - 1.5 * w_bar, etot_td, width=w_bar, color=cp.OKABE_ITO["black"], alpha=0.86, label="E_tot / E_QNM (TD PDE)")
    ax4.scatter(x_idx - 1.5 * w_bar, etot_fd, s=46, marker="D", color="#ffdd44", edgecolor="black", zorder=6, label="E_tot / E_QNM (Parseval FD)")
    ax4.bar(x_idx - 0.5 * w_bar, e1_td, width=w_bar, color=cp.OKABE_ITO["blue"], alpha=0.88, label="Echo 1 (TD window)")
    ax4.bar(x_idx + 0.5 * w_bar, e2_td, width=w_bar, color=cp.OKABE_ITO["vermilion"], alpha=0.88, label="Echo 2 (TD window)")
    ax4.bar(x_idx + 1.5 * w_bar, e3_td, width=w_bar, color=cp.OKABE_ITO["bluish_green"], alpha=0.88, label="Echo 3 (TD window)")

    for i_c, (k, _) in enumerate(case_keys):
        diff_pct = cases[k]["td_vs_fd_rel_diff_pct"]
        ax4.text(x_idx[i_c] - 1.5 * w_bar, etot_td[i_c] * 1.35, f"{diff_pct:.1f}%", ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    ax4.set_yscale("log")
    ax4.set_xticks(x_idx)
    ax4.set_xticklabels([lbl for _, lbl in case_keys])
    ax4.set_ylabel("Normalized Energy Ratio E_echo / E_QNM (log scale)")
    ax4.set_title("D. Echo-Train Energy & Parseval TD-vs-FD Match (< 3%)", fontweight="bold", pad=8)
    ax4.set_ylim(3.0e-6, 3.2)
    ax4.grid(True, which="both", axis="y", linestyle=":", linewidth=0.45, alpha=0.55)
    ax4.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cccccc", fontsize=7.6)

    fig.suptitle(
        "Kerr Superradiant Echo Phase Diagram, U_q(sl_2)_k Comb Washout & (1+1)D Multi-Echo Waveforms",
        fontsize=12.6, fontweight="bold", y=0.962,
    )
    paths = cp.save_figure_triplet(fig, "fig4_kerr_superradiant_echo_and_td_waveforms", cp.FIG_DIR)
    plt.close(fig)
    return paths


def main() -> None:
    m1a = cp.load_json(cp.PILLAR1_DIR / "module1a_results.json")
    m1b = cp.load_json(cp.PILLAR1_DIR / "module1b_results.json")
    m1c = cp.load_json(cp.PILLAR1_DIR / "module1c_results.json")
    m1d = cp.load_json(cp.PILLAR1_DIR / "module1d_results.json")

    p1 = make_figure1_interior_bounce(m1a)
    p2 = make_figure2_echoes_and_snr(m1b)
    p3 = make_figure3_page_remnant(m1c)
    p4 = make_figure4_kerr_and_td_echoes(m1d)

    for stem, info in [("fig1", p1), ("fig2", p2), ("fig3", p3), ("fig4", p4)]:
        print(f"[{stem}] pdf_fonts={info['pdf_fonts']} | png={info['png']}")


if __name__ == "__main__":
    main()
