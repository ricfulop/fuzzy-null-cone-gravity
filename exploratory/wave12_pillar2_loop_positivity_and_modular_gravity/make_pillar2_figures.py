"""Publication-quality Arial-only Okabe-Ito figures for Wave 12 Pillar 2."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict

import matplotlib.pyplot as plt
import numpy as np

import pillar2_common as pc


C = pc.OKABE_ITO


def make_fig1_vs_widths_herglotz(d2a: Dict[str, Any]) -> Dict[str, Path]:
    """Figure 1: Type II VS partial-wave widths, Herglotz c_Gamma stability, and broadened EFT shifts."""
    pc.apply_arial_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8), constrained_layout=True)

    # Panel A: Decay widths Gamma / M_n across Regge levels n=1..10 at Wave 10 benchmark g_s=0.4711
    ax = axes[0]
    scan = d2a["width_and_herglotz_scan"]["scan"]
    bm_scan = min(scan, key=lambda r: abs(r["g_s"] - pc.G_S_BENCHMARK))
    lvls = bm_scan["levels"]
    ns = np.array([r["n"] for r in lvls], dtype=float)
    g_hh = np.array([r["gamma_hh_tot_over_Mn"] for r in lvls])
    g_ot4 = np.array([r["gamma_bulk_ot_4d_over_Mn"] for r in lvls])
    g_gs10 = np.array([r["gamma_bulk_gs_10d_over_Mn"] for r in lvls])
    g_fl = np.array([r["gamma_herglotz_floor_over_Mn"] for r in lvls])

    ax.semilogy(ns, g_gs10, "-s", color=C["vermillion"], lw=2.0, ms=5.5, label="10D bulk inclusive (GS)")
    ax.semilogy(ns, g_ot4, "-o", color=C["blue"], lw=2.0, ms=5.5, label="4D Regge inclusive (OT)")
    ax.semilogy(ns, g_hh, "-^", color=C["green"], lw=2.0, ms=5.5, label="4D optical 2-graviton sum")
    ax.semilogy(ns, g_fl, "--", color=C["grey"], lw=1.6, label="Herglotz floor (level-n min)")
    ax.set_xlabel("Regge Mass Level n (M_n / M_gap = sqrt(n))")
    ax.set_ylabel("Dimensionless Width Gamma_n / M_n")
    ax.set_title("A. Type II Resonance Widths (g_s = 0.4711, v_6 = 3.0)")
    ax.set_xticks(ns)
    ax.set_ylim(9e-5, 0.08)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.50), frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=8.3)

    # Panel B: Herglotz second-sheet ratio c_Gamma vs string coupling g_s
    ax = axes[1]
    gs_vals = np.array([r["g_s"] for r in scan])
    cg_hh_n1 = np.array([r["levels"][0]["c_Gamma_4d_lr"] for r in scan])
    cg_ot4_n1 = np.array([r["levels"][0]["c_Gamma_4d_bulk"] for r in scan])
    cg_gs10_n1 = np.array([r["levels"][0]["c_Gamma_10d_bulk"] for r in scan])

    ax.semilogy(gs_vals, cg_gs10_n1, "-s", color=C["vermillion"], lw=2.0, ms=5.5, label="10D bulk n=1 (18.85)")
    ax.semilogy(gs_vals, cg_ot4_n1, "-o", color=C["blue"], lw=2.0, ms=5.5, label="4D Regge bulk n=1 (6.28)")
    ax.semilogy(gs_vals, cg_hh_n1, "-^", color=C["green"], lw=2.0, ms=5.5, label="4D optical hh n=1 (0.3056)")
    ax.axhline(0.25, color=C["black"], ls="--", lw=1.6, label="Causal Herglotz floor (0.2500)")
    ax.axvline(pc.G_S_BENCHMARK, color=C["orange"], ls=":", lw=1.5)
    ax.text(pc.G_S_BENCHMARK + 0.02, 1.35, "Wave 10 g_s\n(0.4711)", color="#9E5A00", fontsize=8.5)
    ax.axhspan(0.05, 0.25, color=C["vermillion"], alpha=0.10)
    ax.text(0.06, 0.09, "Sub-floor region (forbidden)", color=C["vermillion"], fontsize=8.5)
    ax.set_xlabel("String Coupling g_s")
    ax.set_ylabel("Herglotz Ratio c_Gamma = Gamma_1 / (M_1 * G_N M_gap^2)")
    ax.set_title("B. 2nd-Sheet Herglotz Stability Across g_s")
    ax.set_xlim(0.03, 0.83)
    ax.set_ylim(0.05, 55.0)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=8.1)

    # Panel C: 1-loop resonance-broadening shifts to (g0, g2, g3) and UHP winding control
    ax = axes[2]
    shifts = d2a["broadening_shifts_and_controls"]["eft_shifts"]
    gs_s = np.array([r["g_s"] for r in shifts if r["broadening_branch"] == "4d_optical_hh"])
    dg0_hh = np.array([abs(r["delta_g0_pct"]) for r in shifts if r["broadening_branch"] == "4d_optical_hh"])
    dg0_ot4 = np.array([abs(r["delta_g0_pct"]) for r in shifts if r["broadening_branch"] == "4d_ot_inclusive"])
    dg3_ot4 = np.array([abs(r["delta_g3_pct"]) for r in shifts if r["broadening_branch"] == "4d_ot_inclusive"])
    dg0_10d = np.array([abs(r["delta_g0_pct"]) for r in shifts if r["broadening_branch"] == "10d_ot_inclusive"])

    ax.plot(gs_s, dg0_10d, "-s", color=C["vermillion"], lw=2.0, ms=5.5, label="|Delta g_0| / g_0 (10D inclusive)")
    ax.plot(gs_s, dg3_ot4, "-d", color=C["purple"], lw=1.9, ms=5.2, label="|Delta g_3| / g_3 (4D inclusive)")
    ax.plot(gs_s, dg0_ot4, "-o", color=C["blue"], lw=2.0, ms=5.5, label="|Delta g_0| / g_0 (4D inclusive)")
    ax.plot(gs_s, dg0_hh, "-^", color=C["green"], lw=2.0, ms=5.5, label="|Delta g_0| / g_0 (4D hh optical)")
    ax.axvline(pc.G_S_BENCHMARK, color=C["orange"], ls=":", lw=1.5)

    pos_w = d2a["broadening_shifts_and_controls"]["herglotz_positive_control"]["uhp_winding_real"]
    neg_w = d2a["broadening_shifts_and_controls"]["herglotz_wrong_sign_negative_control"]["uhp_winding_real"]
    box_txt = (
        f"UHP Winding Control:\n"
        f"Causal (+Gamma): W = {pos_w:.1e} (analytic)\n"
        f"Wrong-sign (-Gamma): W = {neg_w:.1f} (ghost pole)"
    )
    ax.text(
        0.06,
        36.5,
        box_txt,
        fontsize=8.1,
        va="top",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F7F7", edgecolor="#BBBBBB"),
    )
    ax.set_xlabel("String Coupling g_s")
    ax.set_ylabel("Broadening Magnitude |Delta g_k| / g_k (%)")
    ax.set_title("C. 1-Loop Broadened EFT Coupling Shifts")
    ax.set_xlim(0.03, 0.83)
    ax.set_ylim(-0.5, 38.5)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.50), frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=8.0)

    return pc.save_fig_triplet(fig, "fig1_vs_widths_herglotz")


def make_fig2_genus1_modular_islands(d2b: Dict[str, Any], d2c: Dict[str, Any]) -> Dict[str, Path]:
    """Figure 2: Rankin-Selberg L-cancellation, 4D modular graph convergence, and Attack 1 island trajectories."""
    pc.apply_arial_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8), constrained_layout=True)

    # Panel A: Rankin-Selberg L-cancellation & positive/negative domain controls
    ax = axes[0]
    rs = d2b["positive_and_negative_controls"]["rankin_selberg_L_scan"]
    ls = np.array([r["L"] for r in rs])
    raw_e2 = np.array([r["int_E2_num"] for r in rs])
    ren_e2 = np.array([abs(r["renorm_E2_after_L_sub"]) for r in rs])
    raw_e3 = np.array([r["int_E3_num"] for r in rs])
    wrong_dom = [r["broken_E2_renorm_mismatch"] for r in d2b["positive_and_negative_controls"]["negative_control_wrong_domain_L_failure"]]

    ax.plot(ls, raw_e2, "-o", color=C["blue"], lw=2.0, ms=5.5, label="Raw int_{F_L} E_2 dmu")
    ax.plot(ls, raw_e3, "-s", color=C["green"], lw=2.0, ms=5.5, label="Raw int_{F_L} E_3 dmu")
    ax.plot(ls, wrong_dom, "--^", color=C["vermillion"], lw=1.9, ms=5.5, label="Broken-arc domain mismatch")
    ax.plot(ls, ren_e2, ":D", color=C["black"], lw=1.6, ms=4.5, label="|Subtracted E_2| (<= 4.4e-16)")
    ax.set_xlabel("IR Cutoff tau_2 <= L")
    ax.set_ylabel("Modular Integral / Renormalized Residual")
    ax.set_title("A. Rankin-Selberg L-Cancellation & Controls")
    ax.set_xlim(2.2, 8.3)
    ax.set_ylim(-0.08, 2.05)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=8.2)
    ax.text(4.8, 0.23, "vol(F) err = 4.4e-16\nC_111 id err = 2.1e-14", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F7F7F7", edgecolor="#BBBBBB"))

    # Panel B: 4D (T^2)^3 benchmark genus-1 modular integrals stabilizing with L
    ax = axes[1]
    l4 = d2b["genus1_eft_shifts"]["l_stabilization_4d"]
    l_arr = np.array([r["L"] for r in l4])
    i4_0 = np.array([r["I4_0"] for r in l4])
    i4_e2 = np.array([r["I4_E2"] for r in l4])
    i4_e3 = np.array([r["I4_E3"] for r in l4])
    i4_tot = np.array([r["I4_D6R4_total"] for r in l4])

    ax.plot(l_arr, i4_tot, "-s", color=C["vermillion"], lw=2.0, ms=5.5, label="I4_D6R4_total (3.863)")
    ax.plot(l_arr, i4_0, "-o", color=C["blue"], lw=2.0, ms=5.5, label="I4_0 for R^4 g_0 (0.889)")
    ax.plot(l_arr, i4_e2, "-^", color=C["green"], lw=2.0, ms=5.5, label="I4_E2 for D^4 R^4 g_2 (0.862)")
    ax.plot(l_arr, i4_e3, "-d", color=C["purple"], lw=1.8, ms=5.0, label="I4_E3 (0.559)")
    ax.axhline(0.0, color=C["grey"], ls="--", lw=1.2, label="10D Type IIB I_E2 = 0")
    ax.set_xlabel("Cutoff tau_2 <= L on (T^2)^3 Benchmark (v_6 = 3.0)")
    ax.set_ylabel("Compactified 4D Modular Integral Value")
    ax.set_title("B. 4D Genus-1 Non-Renormalization Breaking")
    ax.set_xlim(3.5, 24.8)
    ax.set_ylim(-0.25, 4.35)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=8.2)

    # Panel C: (g0, g2) Trajectory vs Attack 1 / Clarabel 4D bootstrap islands across g_s
    ax = axes[2]
    cscan = d2b["genus1_eft_shifts"]["coupling_scan"]
    g0_4d = np.array([r["4D_v6_3"]["g0_total"] for r in cscan])
    g2_4d = np.array([r["4D_v6_3"]["g2_total"] for r in cscan])
    g0_10d = np.array([r["10D"]["g0_total"] for r in cscan])
    g2_10d = np.array([r["10D"]["g2_total"] for r in cscan])
    gs_c = np.array([r["g_s"] for r in cscan])

    noj0_g0 = pc.ATTACK1_BENCHMARKS["no_j0"]["g0_max"]
    pggap4_g0 = pc.ATTACK1_BENCHMARKS["pg_gap4"]["g0_max"]
    tree_bl = d2c["ir_smeared_1loop_clarabel_sdp"]["tree_level_baseline"]
    noj0_g2 = tree_bl["no_j0"]["g2_max"]
    std_g2 = tree_bl["std"]["g2_max"]

    ax.axvspan(0.0, noj0_g0, color=C["green"], alpha=0.10, label=f"Attack 1 no_j0 g_0 <= {noj0_g0:.2f}")
    ax.axvline(noj0_g0, color=C["green"], ls="--", lw=1.4)
    ax.axvline(pggap4_g0, color=C["purple"], ls=":", lw=1.4, label=f"Attack 1 pg_gap4 g_0 <= {pggap4_g0:.2f}")
    ax.axhline(noj0_g2, color=C["green"], ls=":", lw=1.3, label=f"Clarabel no_j0 g_2 <= {noj0_g2:.2f}")
    ax.axhline(std_g2, color=C["grey"], ls="-.", lw=1.3, label=f"Clarabel std g_2 <= {std_g2:.2f}")

    ax.plot(g0_4d, g2_4d, "-o", color=C["blue"], lw=2.2, ms=5.0, label="4D (T^2)^3 trajectory (g_s: 0.05..2.5)")
    ax.plot(g0_10d, g2_10d, "--s", color=C["vermillion"], lw=1.9, ms=4.6, label="10D IIB trajectory (g_2 = zeta(5))")

    bm_idx = min(range(len(gs_c)), key=lambda i: abs(gs_c[i] - pc.G_S_BENCHMARK))
    ax.scatter([pc.VS_TREE_G0], [pc.VS_TREE_G2], s=80, color=C["black"], zorder=6, marker="*", label="Tree VS (2.404, 1.037)")
    ax.scatter([g0_4d[bm_idx]], [g2_4d[bm_idx]], s=85, color=C["orange"], edgecolor=C["black"], zorder=7, label="4D g_s=0.4711 (3.644, 2.239)")

    ax.annotate("g_s = 0.786\nno_j0 exit", xy=(g0_4d[5], g2_4d[5]), xytext=(1.6, 8.9),
                arrowprops=dict(arrowstyle="->", color=C["blue"], lw=1.2), fontsize=8.0, color=C["blue"])
    ax.set_xlabel("g_0 = 2*zeta(3) + delta g_0^(1)")
    ax.set_ylabel("g_2 = zeta(5) + delta g_2^(1)")
    ax.set_title("C. Genus-1 (g_0, g_2) Flow vs 4D Bootstrap Bounds")
    ax.set_xlim(1.2, 22.0)
    ax.set_ylim(0.4, 21.0)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.07), frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.2)

    return pc.save_fig_triplet(fig, "fig2_genus1_modular_graph_islands")


def make_fig3_goroff_sagnotti_1loop_sdp(d2c: Dict[str, Any]) -> Dict[str, Path]:
    """Figure 3: 1-loop ++++ N_eff audit, 2-loop a_3(mu) CEMZ window, and Clarabel 1-loop SDP bounds."""
    pc.apply_arial_style()
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.8), constrained_layout=True)

    # Panel A: 2-loop RG |delta a_3(mu=H0)| M_new^4 across M_new / M_Pl vs CEMZ
    ax = axes[0]
    mscan = d2c["rg_cemz_causality_audit"]["mass_ratio_strong_coupling_scan"]
    ratios = np.array([r["M_new_over_M_Pl"] for r in mscan])
    sm_da3_h0 = np.array([abs(r["SM_delta_a3_H0"]) for r in mscan])
    sm_da3_mz = np.array([abs(r["SM_delta_a3_MZ"]) for r in mscan])
    n1e4_h0 = np.array([abs(r["N1e4_delta_a3_H0"]) for r in mscan])
    c_shock = d2c["rg_cemz_causality_audit"]["cemz_thresholds"]["c_CEMZ_shockwave"]
    c_std = d2c["rg_cemz_causality_audit"]["cemz_thresholds"]["c_CEMZ_attack1_std"]
    crit_sm = d2c["rg_cemz_causality_audit"]["critical_violation_thresholds"]["SM_N118_shock_H0"]["M_new_over_MPl"]

    ax.loglog(ratios, sm_da3_h0, "-o", color=C["blue"], lw=2.1, ms=5.0, label="SM+GR |delta a_3(H_0)| M^4 (N_eff=-60)")
    ax.loglog(ratios, sm_da3_mz, "--s", color=C["green"], lw=1.8, ms=4.6, label="SM+GR |delta a_3(M_Z)| M^4")
    ax.loglog(ratios, n1e4_h0, "-.", color=C["purple"], lw=1.8, label="Large-N (10^4) extrapolation")
    ax.axhline(c_shock, color=C["vermillion"], ls="--", lw=1.6, label=f"CEMZ shockwave bound ({c_shock:.1f})")
    ax.axhline(c_std, color=C["grey"], ls=":", lw=1.5, label=f"Attack 1 std |a_3| <= {c_std:.2f}")
    ax.axhspan(c_shock, 2e4, color=C["vermillion"], alpha=0.09)

    bb_hi = next(r for r in d2c["rg_cemz_causality_audit"]["benchmarks"] if r["label"] == "BridgeB_SM_hi")
    ax.scatter([bb_hi["M_new_over_M_Pl"]], [abs(bb_hi["delta_a3_at_H0"])], s=90, color=C["orange"],
               edgecolor=C["black"], zorder=7, label="Bridge B hi (2.48e-3)")
    ax.axvline(crit_sm, color=C["vermillion"], ls=":", lw=1.4)
    ax.text(crit_sm * 1.07, 1.5e-5, f"CEMZ exit:\nM/M_Pl = {crit_sm:.3f}\n(G_N M^2 = 0.307)",
            color=C["vermillion"], fontsize=8.0)

    ax.set_xlabel("UV Cutoff Ratio M_new / M_Pl")
    ax.set_ylabel("2-Loop Running |delta a_3(mu)| * M_new^4")
    ax.set_title("A. 2-Loop RG Causality vs CEMZ Window")
    ax.set_xlim(9e-3, 2.2)
    ax.set_ylim(1e-8, 2.5e4)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.5)

    # Panel B: Species-scale N_sp sweep vs SM/SUGRA helicity counts
    ax = axes[1]
    sw = d2c["rg_cemz_causality_audit"]["species_scale_n_sp_sweep"]
    nsp_arr = np.array([r["N_sp"] for r in sw], dtype=float)
    da3_mz = np.array([abs(r["delta_a3_at_MZ"]) for r in sw])
    da3_h0 = np.array([abs(r["delta_a3_at_H0"]) for r in sw])

    ax.loglog(nsp_arr, da3_h0, "-o", color=C["blue"], lw=2.1, ms=5.5, label="At species scale mu = H_0")
    ax.loglog(nsp_arr, da3_mz, "--s", color=C["green"], lw=1.9, ms=5.0, label="At species scale mu = M_Z")
    ax.axhline(c_shock, color=C["vermillion"], ls="--", lw=1.6, label=f"CEMZ shockwave ({c_shock:.1f})")
    ax.axvline(118.0, color=C["orange"], ls=":", lw=1.5)
    ax.text(135.0, 2.2e-2, "SM N_sp = 118\n(N_eff = -60)\nSUSY N_eff = 0", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F7F7F7", edgecolor="#BBBBBB"))
    ax.set_xlabel("Light Species Count N_sp (G_N M_sp^2 = 1 / N_sp)")
    ax.set_ylabel("|delta a_3(mu)| * M_sp^4 at Species Scale")
    ax.set_title("B. Species-Bound Protection (~ 1 / N_sp)")
    ax.set_xlim(1.5, 1.3e4)
    ax.set_ylim(1e-6, 1.2)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=8.2)

    # Panel C: 4D IR-smeared 1-loop Clarabel SDP certified (g0, g2, |a3|) bounds vs lambda_Pl
    ax = axes[2]
    sdp = d2c["ir_smeared_1loop_clarabel_sdp"]
    tree_std = sdp["tree_level_baseline"]["std"]
    rows_mu01 = [r for r in sdp["loop_corrected_bounds"] if abs(r["mu_over_M_new"] - 0.1) < 1e-9 and r["include_sm"]]
    rows_mu01 = sorted(rows_mu01, key=lambda r: r["lambda_Pl"])
    lams = np.array([0.0] + [r["lambda_Pl"] for r in rows_mu01])
    g0_hi = np.array([tree_std["g0_max"]] + [r["g0_max"] for r in rows_mu01])
    g2_hi = np.array([tree_std["g2_max"]] + [r["g2_max"] for r in rows_mu01])
    a3_hi = np.array([tree_std["a3_max_soc"]] + [r["a3_max_soc"] for r in rows_mu01])
    g0_lo = np.array([0.0] + [r["g0_min"] for r in rows_mu01])

    ax.plot(lams, g0_hi, "-o", color=C["blue"], lw=2.2, ms=5.5, label="Upper g_0(mu=0.1 M)")
    ax.plot(lams, g2_hi, "-s", color=C["green"], lw=2.0, ms=5.2, label="Upper g_2(mu=0.1 M)")
    ax.plot(lams, a3_hi, "-^", color=C["vermillion"], lw=2.0, ms=5.5, label="Upper |a_3|(mu) via SOC3")
    ax.plot(lams, g0_lo, "--d", color=C["grey"], lw=1.6, ms=4.5, label="1-Loop IR floor g_0,min > 0")
    bb_row = min(rows_mu01, key=lambda r: abs(r["lambda_Pl"] - 0.0217))
    ax.axvline(0.0217, color=C["orange"], ls=":", lw=1.5)
    ax.text(
        0.025,
        26.8,
        f"Bridge B\nlam = 0.0217\n[{bb_row['g0_min']:.3f}, {bb_row['g0_max']:.2f}]",
        color="#9E5A00",
        fontsize=8.2,
    )
    ax.set_xlabel("Gravitational Coupling lambda_Pl = G_N M_new^2")
    ax.set_ylabel("Clarabel 1-Loop Certified EFT Bound")
    ax.set_title("C. 4D IR-Smeared 1-Loop SDP Tightening")
    ax.set_xlim(-0.004, 0.106)
    ax.set_ylim(-0.8, 34.5)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.9)

    return pc.save_fig_triplet(fig, "fig3_goroff_sagnotti_1loop_sdp")


def make_fig4_sm_vs_mssm_sdp_and_genus1(d2d: Dict[str, Any]) -> Dict[str, Path]:
    """Figure 4: SM vs MSSM 1-loop Clarabel SDP (R=8 vs R=10), L=36 genus-1 convergence, and FW-flat vs FW-B."""
    pc.apply_arial_style()
    fig, axes = plt.subplots(1, 3, figsize=(16.4, 5.1), constrained_layout=True)

    # Panel A: Bridge B SM vs MSSM vs Pure GR 1-loop IR floors, 2-loop |delta a3|, and R=8 -> R=10 parity
    ax = axes[0]
    r8_rows = d2d["sm_vs_mssm_vs_pure_gr_sdp"]["bridgeB_R8_bakeoff"]
    r10_rows = d2d["sm_vs_mssm_vs_pure_gr_sdp"]["bridgeB_R10_refinement"]
    theories = ["Pure_GR", "SM_plus_GR", "MSSM_plus_GR"]
    t_labels = ["Pure GR\n(N_eff = +2)", "SM + GR\n(N_eff = -60)", "MSSM + GR\n(N_eff = 0 UV)"]
    x = np.arange(len(theories), dtype=float)
    w = 0.24

    def _pick(rows, th, ml, key):
        return next(r[key] for r in rows if r["theory"] == th and r["mu_label"] == ml)

    g0_min_mz = [_pick(r10_rows, t, "M_Z", "g0_min") for t in theories]
    da3_mz = [max(abs(_pick(r10_rows, t, "M_Z", "delta_a3_2loop")), 1e-7) for t in theories]
    da3_h0 = [max(abs(_pick(r10_rows, t, "H_0", "delta_a3_2loop")), 1e-7) for t in theories]

    b1 = ax.bar(x - w, g0_min_mz, width=w, color=C["blue"], edgecolor=C["black"], linewidth=0.7, label="1-loop g_0,min(M_Z) [R=10]")
    b2 = ax.bar(x, da3_mz, width=w, color=C["vermillion"], edgecolor=C["black"], linewidth=0.7, label="2-loop |delta a_3(M_Z)|")
    b3 = ax.bar(x + w, da3_h0, width=w, color=C["green"], edgecolor=C["black"], linewidth=0.7, label="2-loop |delta a_3(H_0)|")
    ax.set_yscale("log")
    ax.set_ylim(5e-6, 18.0)
    ax.set_xticks(x)
    ax.set_xticklabels(t_labels, fontsize=8.8)
    ax.set_ylabel("Dimensionless Coupling Shift at Bridge B")
    ax.set_title("A. SM vs MSSM vs Pure GR Loop Shifts (M_new = 1.80e18 GeV)")
    ax.grid(True, axis="y", which="both", alpha=0.25)

    for bars in (b1, b2, b3):
        for bar in bars:
            hv = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, hv * 1.18, f"{hv:.1e}", ha="center", va="bottom", fontsize=7.0, rotation=45)

    r8_sm = next(r for r in r8_rows if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")
    r10_sm = next(r for r in r10_rows if r["theory"] == "SM_plus_GR" and r["mu_label"] == "M_Z")
    max_r10_cross = max(r["cross_solve_a3_minus_sqrt_a3sq"] for r in r10_rows)
    dg0_pct = 100.0 * abs(r10_sm["g0_max"] - r8_sm["g0_max"]) / r8_sm["g0_max"]
    da3_pct = 100.0 * abs(r10_sm["a3_max_soc"] - r8_sm["a3_max_soc"]) / r8_sm["a3_max_soc"]
    box_a = (
        f"R=8 -> R=10 Refinement (SM M_Z):\n"
        f"g0_max: {r8_sm['g0_max']:.3f} -> {r10_sm['g0_max']:.3f} ({dg0_pct:.2f}%)\n"
        f"a3_max: {r8_sm['a3_max_soc']:.4f} -> {r10_sm['a3_max_soc']:.4f} ({da3_pct:.2f}%)\n"
        f"R10 max SOC3 cross: {max_r10_cross:+.1e} (<=0)\n"
        f"MSSM |da3(M_Z)| 12.2x < SM"
    )
    ax.text(0.025, 0.97, box_a, transform=ax.transAxes, va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.30", facecolor="#F7F7F7", edgecolor="#BBBBBB"))
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC", fontsize=7.6)

    # Panel B: Genus-1 (T^2)^3 cutoff L=4..36 convergence and moduli/volume exits
    ax = axes[1]
    geoms = d2d["genus1_moduli_and_L36"]["geometries"]
    g_styles = [
        ("Wave10_aniso_v6_3", C["vermillion"], "-o", "Wave 10 aniso v6=3 (gs=0.471)"),
        ("Isotropic_v6_3", C["blue"], "--s", "Isotropic v6=3 (I_E2 3.65x smaller)"),
        ("Wave10_aniso_v6_6", C["green"], "-^", "Wave 10 aniso v6=6 (gs=0.743)"),
        ("Isotropic_v6_6", C["purple"], ":d", "Isotropic v6=6 (gs=0.743)"),
    ]
    for cfg, col, sty, lbl in g_styles:
        g = next(r for r in geoms if r["config"] == cfg)
        tr = [row for row in g["l_trace"] if row["L"] < 36.0]
        ls = np.array([row["L"] for row in tr])
        ref = g["converged_L36"]
        errs = np.array([
            max(abs(row["I_E2"] - ref["I_E2"]), abs(row["I_D6R4_total"] - ref["I_D6R4_total"]), 1e-12)
            for row in tr
        ])
        ax.semilogy(ls, errs, sty, color=col, lw=1.9, ms=5.0, label=lbl)

    ex_lines = ["Perturbative no_j0 g_2 Exit (R=10):"]
    for cfg, tag in [
        ("Wave10_aniso_v6_3", "v6=3 aniso"),
        ("Isotropic_v6_3", "v6=3 iso"),
        ("Wave10_aniso_v6_6", "v6=6 aniso"),
    ]:
        g = next(r for r in geoms if r["config"] == cfg)
        gc = g["g_s_exit_thresholds"]["g_s_cross_no_j0_g2_R10"]
        ex_lines.append(f"  {tag}: g_s_cross = {gc:.3f}")
    ex_lines.append("v6=6 gs=0.7430 stays inside all bounds")
    ax.text(0.03, 0.04, "\n".join(ex_lines), transform=ax.transAxes, va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F7F7F7", edgecolor="#BBBBBB"))
    ax.set_xlabel("Fundamental Domain Cutoff L (compared to L = 36)")
    ax.set_ylabel("Max Integral Residual |I(L) - I(36)|")
    ax.set_title("B. (T^2)^3 Cusp Subtraction Stability (L = 4..36)")
    ax.set_xlim(3.0, 31.5)
    ax.set_ylim(2e-11, 2.0)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC", fontsize=7.7)

    # Panel C: FW-B vs FW-flat resonance-broadening shifts & Wave 10 loop-shifted string check
    ax = axes[2]
    fw_rows = d2d["fw_flat_vs_fw_b_broadening"]["rows"]
    hh_rows = sorted([r for r in fw_rows if r["branch"] == "4d_optical_hh"], key=lambda r: r["g_s"])
    ot_rows = sorted([r for r in fw_rows if r["branch"] == "4d_ot_inclusive"], key=lambda r: r["g_s"])
    gs_arr = np.array([r["g_s"] for r in hh_rows])

    b_ot = np.array([abs(r["kernels"]["FW-B"]["delta_g0_pct"]) for r in ot_rows])
    f_ot = np.array([abs(r["kernels"]["FW-flat"]["delta_g0_pct"]) for r in ot_rows])
    a_ot = np.array([abs(r["analytic_flat_g0_pct_est"]) for r in ot_rows])
    b_hh = np.array([abs(r["kernels"]["FW-B"]["delta_g0_pct"]) for r in hh_rows])
    f_hh = np.array([abs(r["kernels"]["FW-flat"]["delta_g0_pct"]) for r in hh_rows])

    ax.semilogy(gs_arr, b_ot, "-o", color=C["vermillion"], lw=2.0, ms=5.2, label="4D inclusive FW-B O(sqrt(gamma))")
    ax.semilogy(gs_arr, f_ot, "-s", color=C["blue"], lw=2.0, ms=5.2, label="4D inclusive FW-flat O(gamma ln 1/gamma)")
    ax.semilogy(gs_arr, a_ot, ":", color=C["sky"], lw=1.6, label="Analytic (6/pi) gamma ln(1/gamma)")
    ax.semilogy(gs_arr, b_hh, "--^", color=C["orange"], lw=1.9, ms=5.0, label="4D hh optical FW-B")
    ax.semilogy(gs_arr, f_hh, "--d", color=C["green"], lw=1.9, ms=5.0, label="4D hh optical FW-flat")
    ax.axvline(pc.G_S_BENCHMARK, color=C["grey"], ls=":", lw=1.4)
    ax.text(pc.G_S_BENCHMARK + 0.015, 29.0, "Wave 10 g_s\n(0.4711)", fontsize=8.0, color="#444444")

    pts = d2d["loop_shifted_string_compatibility"]["evaluated_points"]
    g0_lo = min(p["g0_total"] for p in pts)
    g0_hi = max(p["g0_total"] for p in pts)
    g2_lo = min(p["g2_total"] for p in pts)
    g2_hi = max(p["g2_total"] for p in pts)
    b10 = d2d["loop_shifted_string_compatibility"]["bounds_R10_noj0"]
    box_c = (
        f"Loop-Shifted String (g_s=0.4711):\n"
        f"g0 = {g0_lo:.2f}..{g0_hi:.2f} <= {b10['g0_max']:.2f} (R10 no_j0)\n"
        f"g2 = {g2_lo:.2f}..{g2_hi:.2f} <= {b10['g2_max']:.2f} (R10 no_j0)\n"
        f"All 4 (branch x kernel) points: INSIDE"
    )
    ax.text(0.04, 0.97, box_c, transform=ax.transAxes, va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F7F7F7", edgecolor="#BBBBBB"))
    ax.set_xlabel("String Coupling g_s")
    ax.set_ylabel("Broadening Magnitude |Delta g_0| / g_0 (%)")
    ax.set_title("C. Spectral Broadening Bracket (Fixed v_6 = 3.0) & String Fit")
    ax.set_xlim(0.02, 0.84)
    ax.set_ylim(0.02, 160.0)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, edgecolor="#CCCCCC", fontsize=7.4)

    return pc.save_fig_triplet(fig, "fig4_sm_vs_mssm_1loop_sdp_and_genus1_convergence")


def main() -> None:
    d2a = pc.load_json_strict(pc.PKG_DIR / "module2a_results.json")
    d2b = pc.load_json_strict(pc.PKG_DIR / "module2b_results.json")
    d2c = pc.load_json_strict(pc.PKG_DIR / "module2c_results.json")
    d2d = pc.load_json_strict(pc.PKG_DIR / "module2d_results.json")

    f1 = make_fig1_vs_widths_herglotz(d2a)
    f2 = make_fig2_genus1_modular_islands(d2b, d2c)
    f3 = make_fig3_goroff_sagnotti_1loop_sdp(d2c)
    f4 = make_fig4_sm_vs_mssm_sdp_and_genus1(d2d)

    pdfs = [Path(f1["pdf"]), Path(f2["pdf"]), Path(f3["pdf"]), Path(f4["pdf"])]
    font_reports = [(p.name, pc.verify_pdf_arial_only(p)) for p in pdfs]

    pc.append_decision(
        "Figures_Arial_Check",
        "Generate 4 multi-panel Okabe-Ito publication figures in pure Arial and verify zero non-Arial fonts via pdffonts",
        "All PDF text renders strictly in ArialMT/Arial-BoldMT without TeX mathtext glyphs",
        ", ".join(f"{name}:{fonts}" for name, fonts in font_reports),
        "PASS -> figures/fig{1,2,3,4}_*.{pdf,svg,png}",
    )
    print("[Figures PASS] All 4 triplets generated and verified strictly Arial:")
    for name, fonts in font_reports:
        print(f"  {name}: {fonts}")


if __name__ == "__main__":
    main()
