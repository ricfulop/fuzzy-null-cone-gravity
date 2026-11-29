"""Generate the 3 audited Phase 8 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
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


def make_fig23(p8a: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 44-col extended KLT SVD & monodromy/spectator obstructions
    p1a = p8a["part1A_monodromy_rigidity"]
    prog = p1a["svd_progression"]
    for key, col, mk, lbl in (
        ("full_44_with_shifted_exp", PALETTE["blue"], "o-", "44-col ext+shift ($\\mathrm{rk}=10$)"),
        ("poly_trig_rat_40", PALETTE["cyan"], "^--", "40-col poly+trig+rat ($\\mathrm{rk}=9$)"),
        ("poly16", PALETTE["green"], "s-.", "16-col poly ($\\mathrm{rk}=4$)"),
        ("base4", PALETTE["orange"], "D:", "4-col bare ($\\mathrm{rk}=1$)"),
    ):
        sv = np.maximum(np.array(prog[key]["svals_top8"], dtype=float), 1e-16)
        sv /= sv[0]
        ax_a.semilogy(np.arange(1, len(sv) + 1), sv, mk, color=col, ms=3.2, lw=1.25, label=lbl)

    fvs_res = max(1e-16, float(prog["full_44_with_shifted_exp"]["F_VS_rel_res"]))
    min_sp = float(prog["full_44_with_shifted_exp"]["min_unit_sphere_3param_res"])
    ax_a.axhline(fvs_res, color=PALETTE["black"], ls="-", lw=1.0, label=f"$F_{{\\mathrm{{VS}}}}$ orth $= {fvs_res:.1e}$")
    ax_a.axhline(min_sp, color=PALETTE["red"], ls="--", lw=1.2, label=f"3-param min resid $= {min_sp:.2e}$")
    sl = p1a["spectator_leakage"]
    ax_a.text(
        1.05, 1.5e-12,
        f"Spectator leak: VS={sl['diag_PT2_M5_VS']:.1e} vs K1={sl['K1_tach_free']:.3f}\n"
        f"Plahte exact={p1a['bcj_monodromy_exact_err']:.1e} vs def={p1a['bcj_monodromy_rational_deformed_err']:.3f}",
        fontsize=5.0, color=BASELINE,
    )
    ax_a.set_xlim(0.8, 8.3)
    ax_a.set_ylim(2e-17, 5000.0)
    ax_a.set_xlabel("Singular-value index $k$ (top 8 modes)")
    ax_a.set_ylabel("Normalized $\\sigma_k/\\sigma_1$ & orth. residual")
    ax_a.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2)

    # Panel (b): Equivariant SU(2) Gram & Askey-Gasper connection weights P_k -> P^{(0,8)}_n
    p1b = p8a["part1B_gram_efthedron_ir_log"]
    gram = p1b["equivariant_gram_certificate"]
    ag = gram["askey_gasper_sample_expansions"]
    for k_str, col, mk in (("2", PALETTE["green"], "^:"), ("4", PALETTE["orange"], "s--"), ("8", PALETTE["blue"], "o-")):
        cs = np.array(ag[k_str], dtype=float)
        ax_b.plot(np.arange(len(cs)), cs, mk, color=col, ms=3.4, lw=1.3, label=f"$P_{{{k_str}}}(x) = \\sum_n c_{{{k_str},n}} P_n^{{(0,8)}}(x)$")
    ax_b.axhline(0.0, color=BASELINE, ls=":", lw=0.85)
    ax_b.text(
        0.15, 0.56,
        f"SU(2) Wigner-$d$: $m=0$ err ${gram['max_wigner_m0_err']:.1e}$, $m=4$ ${gram['max_wigner_m4_err']:.1e}$\n"
        f"$\\lambda_{{\\min}}(\\mathrm{{Tr}}\\,P_a P_b)\\geq {min(gram['min_gram_TrPP_m0_eig'], gram['min_gram_TrPP_m4_eig']):.1e}$\n"
        f"Askey-Gasper $\\min_{{k\\leq 24}} c_{{k,n}} = {gram['askey_gasper_min_coeff_k_le_24']:.1e} \\geq 0$",
        fontsize=5.0, color=BASELINE,
    )
    ax_b.set_xlim(-0.2, 8.3)
    ax_b.set_ylim(-0.03, 0.74)
    ax_b.set_xlabel("Jacobi $P_n^{(0,8)}$ partial-wave index $n$")
    ax_b.set_ylabel("Non-negative connection weight $c_{k,n}$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (c): Joint Legendre+Jacobi vs Legendre-only 4D 1/t Graviton EFT-hedron (p_ir=0.01)
    for key, col, ls, lbl in (
        ("poly_g0_g2_leg_only", PALETTE["green"], "--", "Legendre only ($g_0\\leq 37.72$)"),
        ("poly_g0_g2_joint_jac08", PALETTE["blue"], "-", "Joint Leg + $P_{J-4}^{(0,8)}$ ($g_0\\leq 41.06$)"),
    ):
        v = np.array(p1b[key]["polygon_vertices"], dtype=float)
        poly = np.vstack([v, v[0]])
        ax_c.fill(poly[:, 0], poly[:, 1], color=col, alpha=0.14)
        ax_c.plot(poly[:, 0], poly[:, 1], ls, color=col, lw=1.4, label=lbl)
    vs_g0 = 2.4041138063191885
    vs_g2 = 2.0738555102867398
    ax_c.plot([vs_g0], [vs_g2], "*", color=PALETTE["black"], ms=7.2, zorder=7, label="Type II VS $(2.404,\\,2.074)$")
    f380 = p1b["family380_active_support_audit"]
    ax_c.text(
        1.5, 310.0,
        f"Family-380 ($p_{{\\mathrm{{ir}}}}=0.01$):\n"
        f"{f380['n_active_constraints']} active, gap={f380['duality_gap']:.2e}\n"
        f"$\\lambda_{{\\min}}(Q)={f380['Q_min_eig']:.2e}$",
        fontsize=5.0, color=BASELINE,
    )
    ax_c.set_xlim(-2.0, 44.5)
    ax_c.set_ylim(-25.0, 690.0)
    ax_c.set_xlabel("4D Graviton coupling $g_0$ ($\\mathcal{R}^4$)")
    ax_c.set_ylabel("4D Graviton coupling $g_2$ ($D^4\\mathcal{R}^4$)")
    ax_c.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (d): 4D IR-log running g0_max(p_ir) vs Paper II Sec. 5 1-loop pure-GR scale
    scan = p1b["ir_log_scan"]
    fits = p1b["ir_log_fits"]
    p2c = p1b["paper2_1loop_comparison"]
    x_ln = np.array([r["ln_1_over_pir"] for r in scan], dtype=float)
    y_leg = np.array([r["g0_max_leg_only"] for r in scan], dtype=float)
    y_jac = np.array([r["g0_max_joint_jac08"] for r in scan], dtype=float)

    sl_l = fits["legendre_only"]["slope_S_disp"]
    in_l = fits["legendre_only"]["intercept"]
    sl_j = fits["joint_legendre_jac08"]["slope_S_disp"]
    in_j = fits["joint_legendre_jac08"]["intercept"]

    x_fit = np.linspace(3.4, 7.0, 40)
    ax_d.plot(x_ln, y_jac, "o", color=PALETTE["blue"], ms=3.8, label=f"Joint $g_{{0,\\max}}$ (slope ${sl_j:.2f}$)")
    ax_d.plot(x_fit, sl_j * x_fit + in_j, "-", color=PALETTE["blue"], lw=1.2)
    ax_d.plot(x_ln, y_leg, "s", color=PALETTE["green"], ms=3.4, label=f"Leg-only $g_{{0,\\max}}$ (slope ${sl_l:.2f}$)")
    ax_d.plot(x_fit, sl_l * x_fit + in_l, "--", color=PALETTE["green"], lw=1.2)
    ax_d.text(
        3.48, 60.0,
        f"Joint $R^2={fits['joint_legendre_jac08']['R2']:.5f}$, Leg $R^2={fits['legendre_only']['R2']:.5f}$\n"
        f"Paper II Sec. 5 1-loop pure-GR benchmarks:\n"
        f"$c_{{\\mathrm{{GB}}}}=53/45$, $c_{{++++}}=1/120$, Newton $41/(10\\pi)$\n"
        f"Loop ratio $\\propto G_N M_{{\\mathrm{{gap}}}}^2/(2\\pi) \\ll 1$",
        fontsize=5.0, color=BASELINE,
    )
    ax_d.set_xlim(3.35, 7.10)
    ax_d.set_ylim(20.0, 82.0)
    ax_d.set_xlabel("IR cutoff logarithm $\\ln(M_{\\mathrm{gap}} / p_{\\mathrm{ir}})$")
    ax_d.set_ylabel("Certified 4D upper bound $g_{0,\\max}(p_{\\mathrm{ir}})$")
    ax_d.legend(loc="lower right", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig23_phase8a_monodromy_gram_eft"))


def make_fig24(p8b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Higher-Order Pauli-Villars R=5 Binomial Vandermonde Witness & Lean 4 Proof Scope
    c_bin = np.array([1, -5, 10, -10, 5, -1], dtype=float)
    r_vals = np.arange(6, dtype=float)
    ps = np.arange(6)
    rel_moments = []
    raw_moments = []
    for p in ps:
        terms = np.abs(c_bin * (r_vals ** p))
        mom = float(np.sum(c_bin * (r_vals ** p)))
        raw_moments.append(mom)
        rel_moments.append(max(1e-16, abs(mom) / max(1.0, float(np.max(terms)))))
    cols_bar = [PALETTE["green"]] * 5 + [PALETTE["red"]]
    ax_a.semilogy(ps, rel_moments, "o", color=PALETTE["black"], ms=5.0, zorder=5)
    for p, val, col in zip(ps, rel_moments, cols_bar):
        ax_a.vlines(p, 1e-16, val, color=col, lw=3.2, alpha=0.85)
    ax_a.text(
        0.15, 2e-5,
        "Lean 4 (Init only, 33 thms, 0 sorry, rc=0):\n"
        "  • pv_finite_rank_tail_cancellation ($p=0..4$)\n"
        "  • pv_order4_vandermonde_witness: $\\Sigma c_r r^p=0$ ($p\\leq 4$)\n"
        "    sharpness at $p=5$: $\\Sigma c_r r^5 = -120$\n"
        "  • type_ii1_generalized_entropy_additivity\n"
        "  • type_ii1_jlms_wedge_reconstruction ($S_{\\mathrm{rel}}$ exact)",
        fontsize=5.0, color=BASELINE,
    )
    ax_a.set_xlim(-0.4, 5.4)
    ax_a.set_ylim(2e-17, 4.0)
    ax_a.set_xticks(ps)
    ax_a.set_xlabel("Polynomial cutoff moment degree $p$ in $(M_r^2)^p$")
    ax_a.set_ylabel("Normalized Vandermonde residual $|\\sum c_r r^p|/\\max|c_r r^p|$")

    # Panel (b): q=4 SYK Two-Sided GJW Signal |C_LR(t; g)| Sign-Selectivity (beta=6, t0=4)
    tw = p8b["traversable_wormhole"]
    ts = np.array(tw["ts_grid"], dtype=float)
    styles = (("12", PALETTE["orange"]), ("14", PALETTE["green"]), ("16", PALETTE["blue"]))
    for N_str, col in styles:
        c4 = tw["by_N"][N_str]["by_beta"]["6.0"]["clr_by_t0"]["4.0"]
        y_pos = np.abs(np.array(c4["4.0"]["mean"], dtype=float))
        y_neg = np.abs(np.array(c4["-4.0"]["mean"], dtype=float))
        r4 = tw["by_N"][N_str]["by_beta"]["6.0"]["sign_selectivity_ratios"]["4.0"]["ratio_g4"]
        ax_b.plot(ts, y_pos, "-", color=col, lw=1.4, label=f"$N={N_str}, g=+4$ (${r4:.2f}\\times$)")
        ax_b.plot(ts, y_neg, "--", color=col, lw=1.1, alpha=0.85, label=f"$N={N_str}, g=-4$" if N_str == "16" else None)
    y_zero = np.abs(np.array(tw["by_N"]["12"]["by_beta"]["6.0"]["clr_by_t0"]["4.0"]["0.0"]["mean"], dtype=float))
    ax_b.plot(ts, y_zero, ":", color=BASELINE, lw=1.0, label="$g=0$ (exact $0$)")
    ax_b.axvline(4.0, color=BASELINE, ls=":", lw=0.85)
    ax_b.text(0.4, 0.56, "Dashed: $g=-4$\nSolid: $g=+4$ ($t_0=4$)", fontsize=5.0, color=BASELINE)
    ax_b.set_xlim(0.0, 12.0)
    ax_b.set_ylim(-0.02, 0.74)
    ax_b.set_xlabel("Right probe time $t$ (fixed $t_0=4,\\,\\beta=6$)")
    ax_b.set_ylabel("Causal signal amplitude $|C_{LR}(t, -t_0; g)|$")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (c): Time-Smeared Throat ANEC <Delta E_R(g)> vs g (beta=6)
    gs = np.array(tw["g_list"], dtype=float)
    for N_str, col, mk in (("12", PALETTE["orange"], "o-"), ("14", PALETTE["green"], "s-"), ("16", PALETTE["blue"], "^-")):
        an = tw["by_N"][N_str]["by_beta"]["6.0"]["anec_smeared_pulse"]
        ys = np.array([an[str(g)]["mean"] for g in gs], dtype=float)
        es = np.array([an[str(g)]["se"] for g in gs], dtype=float)
        ax_c.errorbar(gs, ys, yerr=es, fmt=mk, color=col, ms=3.2, lw=1.3, capsize=2, label=f"$N={N_str}$ ($g=+2$: ${an['2.0']['mean']:+.4f}$)")
    ax_c.axhline(0.0, color=BASELINE, ls="--", lw=0.85)
    ax_c.axvline(0.0, color=BASELINE, ls=":", lw=0.85)
    ax_c.axvspan(0.0, 2.8, color=PALETTE["green"], alpha=0.08)
    ax_c.text(-5.6, -0.055, "ANEC $<0$ window\nfor $g>0$ opens throat", fontsize=5.0, color=PALETTE["green"])
    ax_c.set_xlim(-6.2, 6.2)
    ax_c.set_ylim(-0.08, 0.54)
    ax_c.set_xlabel("Double-trace coupling $g$")
    ax_c.set_ylabel("Smeared throat energy $\\langle \\Delta E_R(g) \\rangle$")
    ax_c.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (d): Dynamic Petz Bulk-Qubit Fidelity F_1(t_0) vs Scrambling Time (beta=4)
    t0_p = np.array(tw["t0_petz_grid"], dtype=float)
    for N_str, col in (("12", PALETTE["orange"]), ("14", PALETTE["green"]), ("16", PALETTE["blue"])):
        pz = tw["by_N"][N_str]["by_beta"]["4.0"]["petz_decoding_vs_t0"]
        f_p4 = np.array([r["F1_mean"] for r in pz["4.0"]], dtype=float)
        f_m4 = np.array([r["F1_mean"] for r in pz["-4.0"]], dtype=float)
        ax_d.plot(t0_p, f_p4, "o-", color=col, ms=3.0, lw=1.3, label=f"$N={N_str}, g=+4$")
        ax_d.plot(t0_p, f_m4, "s--", color=col, mfc="none", ms=2.8, lw=1.05, label=f"$N={N_str}, g=-4$" if N_str == "16" else None)
    f_0_14 = np.array([r["F1_mean"] for r in tw["by_N"]["14"]["by_beta"]["4.0"]["petz_decoding_vs_t0"]["0.0"]], dtype=float)
    ax_d.plot(t0_p, f_0_14, ":", color=PALETTE["black"], lw=1.2, label="$g=0$ static ($N=14$)")
    f_odd = p8b["unit_test_8B_2"]["odd_majorana_superselection_F_k1"]
    ax_d.text(3.3, 0.73, f"Parity-even qubit $Z_0^L$ transfers via throat;\nodd $\\psi_0^L$ ceiling $F={f_odd:.3f}$", fontsize=5.0, color=BASELINE)
    ax_d.set_xlim(0.2, 8.3)
    ax_d.set_ylim(0.22, 0.99)
    ax_d.set_xlabel("Insertion scrambling time $t_0$ ($\\beta=4, t_{\\mathrm{read}}=t_0+1.5$)")
    ax_d.set_ylabel("Petz bulk-qubit fidelity $F_1(t_0)$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig24_phase8b_syk_wormhole_traversability"))


def make_fig25(p8c: dict) -> None:
    use_style("sans")
    fig = plt.figure(figsize=(WIDE, WIDE * 0.86), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    sub_gs = gs[1, 1].subgridspec(2, 1, height_ratios=[1.25, 1.0])
    ax_d1 = fig.add_subplot(sub_gs[0])
    ax_d2 = fig.add_subplot(sub_gs[1])

    # Panel (a): Higher-Degree SU(2) Singlet KMS Tightening & SU(3) Singlet vs Ungauged + O(8) Control
    s2 = p8c["part3a_su2_deg4_kms"]["g=1"]["rows"]
    Ts2 = np.array([r["T"] for r in s2], dtype=float)
    ax_a.fill_between(Ts2, [r["E_deg4_min"] for r in s2], [r["E_deg4_max"] for r in s2], color=PALETTE["blue"], alpha=0.16, label="SU(2) deg-4 ($g=1$)")
    ax_a.semilogy(Ts2, [r["E_deg4_max"] for r in s2], "-", color=PALETTE["blue"], lw=1.35)
    ax_a.semilogy(Ts2, [r["E_deg4_min"] for r in s2], "-", color=PALETTE["blue"], lw=1.35)
    ax_a.semilogy(Ts2, [r["phase7c_max"] for r in s2], "--", color=PALETTE["cyan"], lw=1.2, label="Phase 7C $E_{\\max}$")
    ax_a.semilogy(Ts2, [r["E_SU2_ED"] for r in s2], "D-", color=PALETTE["blue"], ms=3.2, lw=1.2, label="SU(2) ED ($g=1$)")

    s3 = p8c["part3a_su3_kms_and_test8c0"]["su3_kms_rows"]
    Ts3 = np.array([r["T"] for r in s3], dtype=float)
    ax_a.fill_between(Ts3, [r["g1_ungauged"]["min"] for r in s3], [r["g1_ungauged"]["max"] for r in s3], color=PALETTE["red"], alpha=0.14, label="SU(3) ungauged ($g=1$)")
    ax_a.semilogy(Ts3, [r["g1_ungauged"]["min"] for r in s3], "--", color=PALETTE["red"], lw=1.15)
    ax_a.semilogy(Ts3, [r["g1_ungauged"]["max"] for r in s3], "--", color=PALETTE["red"], lw=1.15)
    ax_a.errorbar(Ts3, [r["E_SU3_HMC_g1"] for r in s3], yerr=[r["E_SU3_HMC_g1_err"] for r in s3], fmt="o-", color=PALETTE["black"], ms=3.6, lw=1.35, capsize=2, label="SU(3) HMC ($g=1$)")
    ax_a.semilogy(Ts3, [r["g1_gauged_SU3"]["min"] for r in s3], "^:", color=PALETTE["green"], ms=3.2, lw=1.25, label="SU(3) $E_{\\min}=8$")

    o8_T4 = s3[-1]["g0_O8_howe_control"]["max"]
    h3_T4 = s3[-1]["E_SU3_free_haar"]
    ax_a.text(
        0.25, 70.0,
        f"Ungauged excludes $N=3$ HMC;\n$O(8)/SU(3)$ coset leaves $E_{{\\max}}$ open\n($O(8)$ ctrl $g=0, T=4$: ${o8_T4:.2f} < {h3_T4:.2f}$ Haar)",
        fontsize=5.0, color=PALETTE["red"],
    )
    ax_a.set_xlim(0.18, 4.15)
    ax_a.set_ylim(2.1, 1150.0)
    ax_a.set_xlabel("Temperature $T$")
    ax_a.set_ylabel("Energy $E(T)$ (SU(2) & SU(3) KMS)")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.0, ncol=2)

    # Panel (b): 3-Matrix BMN Fuzzy-S^2_N 1-Loop Bosonic ZPE & Paper I B_2^{(N)} Mode Scaling
    bridge = p8c["part3b_bmn_fuzzy_and_paper1_bridge"]["paper1_fuzzy_s2_structural_bridge"]
    Ns = np.array([r["N"] for r in bridge], dtype=float)
    zpe_fuz = np.array([r["bmn_E0_1loop_over_mut"] for r in bridge], dtype=float)
    zpe_triv = 1.5 * (Ns ** 2 - 1.0)
    ax_b.loglog(Ns, zpe_fuz, "o-", color=PALETTE["red"], ms=3.8, lw=1.4, label="BMN $S_N^2$ $E_0^{\\mathrm{1-loop}}/\\mu_t \\sim \\frac{2}{3}N^3$")
    ax_b.loglog(Ns, zpe_triv, "s--", color=PALETTE["blue"], ms=3.6, lw=1.35, label="Trivial $X=0$ $E_0/\\mu_t = \\frac{3}{2}(N^2-1)$")
    ax_b.loglog(Ns, [r["bmn_phys_transverse_modes"] for r in bridge], "^-.", color=PALETTE["green"], ms=3.4, lw=1.2, label="BMN physical modes $2(N^2-1)$")
    Ns_p1 = Ns[Ns >= 3]
    b2_p1 = np.array([r["paper1_dim_B2_spin2"] for r in bridge if r["N"] >= 3], dtype=float)
    ax_b.loglog(Ns_p1, b2_p1, "D:", color=PALETTE["purple"], ms=3.4, lw=1.25, label="Paper I $\\dim\\mathcal{B}_2^{(N)} = N^2-4$")
    ax_b.text(2.05, 420.0, "Strict dynamical separation:\nBMN $V_{\\mathrm{BMN}} \\neq$ Paper I $S_{\\mathrm{FSG}}$\n(shared fuzzy-$S_N^2$ cutoff $J_{\\max}=N-1$)", fontsize=5.0, color=BASELINE)
    ax_b.set_xlim(1.85, 13.5)
    ax_b.set_ylim(2.5, 2400.0)
    ax_b.set_xticks([2, 3, 4, 6, 8, 12])
    ax_b.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax_b.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_b.set_xlabel("Matrix rank $N$ (fuzzy $S_N^2$ cutoff $J_{\\max}=N-1$)")
    ax_b.set_ylabel("Mode count & 1-loop ZPE $E_0 / \\mu_t$")
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.0)

    # Panel (c): Large-N BMN Hawking-Page T_HP(mu_t) & Finite-N HMC Fuzzy vs Trivial Metastability
    ln_curves = p8c["part3b_bmn_fuzzy_and_paper1_bridge"]["largeN_holonomy_bmn_hp"]
    mu_vals = np.array([r["mu_t"] for r in ln_curves], dtype=float)
    T_dec = np.array([r["T_deconf_onset"] for r in ln_curves], dtype=float)
    T_gww = np.array([r["T_GWW_gap_opening"] for r in ln_curves], dtype=float)
    ax_c.plot(mu_vals, T_dec, "o-", color=PALETTE["blue"], ms=3.6, lw=1.4, label="Large-$N$ $T_{\\mathrm{deconf}}$")
    ax_c.plot(mu_vals, T_gww, "s--", color=PALETTE["green"], ms=3.2, lw=1.2, label="Large-$N$ $T_{\\mathrm{GWW}}$")
    mu_pos = mu_vals[mu_vals > 0]
    ax_c.plot(mu_pos, mu_pos / math.log(3.0), ":", color=PALETTE["black"], lw=1.2, label="Asymp. $\\mu_t / \\ln 3$")

    ax_c_r = ax_c.twinx()
    hmc = p8c["part3b_bmn_fuzzy_and_paper1_bridge"]["finiteN_bmn_hmc"]
    for init_m, col, mk, lbl in (
        ("fuzzy", PALETTE["red"], "^-", "$N=4$ fuzzy $R^2/R_f^2$"),
        ("trivial", PALETTE["orange"], "v--", "$N=4$ trivial ($T=0.5$)"),
    ):
        pts = sorted([r for r in hmc if r["N"] == 4 and abs(r["T"] - 0.5) < 1e-6 and r["mu_t"] > 0 and r["init_mode"] == init_m], key=lambda r: r["mu_t"])
        if pts:
            ax_c_r.plot([r["mu_t"] for r in pts], [r["R2_over_fuzzy"] for r in pts], mk, color=col, ms=3.5, lw=1.3, label=lbl)
    ax_c_r.axhline(1.0, color=BASELINE, ls=":", lw=0.8)
    ax_c_r.set_ylabel("Fuzzy persistence $\\langle R^2 \\rangle / R_{\\mathrm{fuzzy}}^2$", color=PALETTE["red"])
    ax_c_r.tick_params(axis="y", colors=PALETTE["red"])
    ax_c_r.spines["top"].set_visible(False)
    ax_c_r.set_ylim(-0.08, 1.65)
    ax_c.set_xlim(-0.12, 3.15)
    ax_c.set_ylim(0.35, 4.95)
    ax_c.set_xlabel("BMN mass deformation $\\mu_t$ ($\\mu_{\\mathrm{BMN}} = 3\\mu_t$)")
    ax_c.set_ylabel("Deconfinement temperature $T_{\\mathrm{HP}}(\\mu_t)$")
    hl, ll = ax_c.get_legend_handles_labels()
    hr, lr = ax_c_r.get_legend_handles_labels()
    ax_c.legend(hl + hr, ll + lr, loc="upper left", frameon=False, fontsize=5.0, ncol=2)

    # Panel (d): Stacked subpanels for Exact SU(2) Singlet Lorentzian C_osc(t; T) and QNM Damping Rates
    qnm = p8c["part3c_su2_lorentzian_qnm"]
    tg = np.array(qnm["t_grid_sub"], dtype=float)
    mask_t = tg <= 16.0
    sc = qnm["sample_curves"]
    ax_d1.plot(tg[mask_t], np.array(qnm["g0_control_curve"], dtype=float)[mask_t], ":", color=BASELINE, lw=1.0, label="$g=0$ ($\\Gamma=0$)")
    for tk, col, ls in (("T=0.4", PALETTE["green"], "-"), ("T=1.5", PALETTE["orange"], "-"), ("T=4.0", PALETTE["red"], "-")):
        ax_d1.plot(tg[mask_t], np.array(sc[tk]["C_osc_t"], dtype=float)[mask_t], ls, color=col, lw=1.25, label=f"$g=1, {tk}$")
    ax_d1.set_xlim(0.0, 16.0)
    ax_d1.set_ylim(-1.12, 1.62)
    ax_d1.set_xlabel("Real Lorentzian time $t$ (exact $SU(2)$ ED)")
    ax_d1.set_ylabel("$C_{\\mathrm{osc}}(t; T)$")
    ax_d1.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2)

    q_scan = qnm["qnm_scan"]
    Tq = np.array([r["T"] for r in q_scan], dtype=float)
    ax_d2.plot(Tq, [r["Gamma_QNM"] for r in q_scan], "o-", color=PALETTE["blue"], ms=3.0, lw=1.2, label="$\\Gamma_{\\mathrm{QNM}}(T)$")
    ax_d2.plot(Tq, [r["spectral_HWHM"] for r in q_scan], "s--", color=PALETTE["purple"], ms=2.8, lw=1.1, label="Spectral HWHM")
    ax_d2.set_xlim(0.15, 4.15)
    ax_d2.set_xticks([0.5, 1.0, 1.5, 2.0, 3.0, 4.0])
    ax_d2.set_ylim(-0.01, 0.24)
    ax_d2.set_xlabel("Temperature $T$")
    ax_d2.set_ylabel("Damping rate")
    ax_d2.legend(loc="upper left", frameon=False, fontsize=5.0, ncol=2)

    panel_labels([ax_a, ax_b, ax_c, ax_d1])
    save(fig, str(ARTIFACTS_DIR / "fig25_phase8c_su3_bmn_fuzzy_qnm"))


def main() -> None:
    p8a = json.loads((ARTIFACTS_DIR / "phase8a_monodromy_gram_eft_results.json").read_text())
    p8b = json.loads((ARTIFACTS_DIR / "phase8b_pv_syk_wormhole_results.json").read_text())
    p8c = json.loads((ARTIFACTS_DIR / "phase8c_su3_bmn_qnm_results.json").read_text())

    make_fig23(p8a)
    make_fig24(p8b)
    make_fig25(p8c)
    print("All 3 Phase 8 figures generated.")


if __name__ == "__main__":
    main()
