"""Generate the 3 audited Phase 7 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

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


def _hull_closed(pts: np.ndarray) -> np.ndarray:
    hull = ConvexHull(pts)
    hv = pts[hull.vertices]
    return np.vstack([hv, hv[0]])


def make_fig20(p7a: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): 3-param extended KLT sphere SVD & tachyon-pole rigidity
    p1 = p7a["part1_3param_rigidity"]
    sv16 = np.maximum(np.array(p1["svd_poly16"]["singular_values"], dtype=float), 1e-16)
    sv20 = np.maximum(np.array(p1["svd_ext20"]["singular_values"], dtype=float), 1e-16)
    sv16 /= sv16[0]
    sv20 /= sv20[0]

    ax_a.semilogy(np.arange(1, len(sv20) + 1), sv20, "o-", color=PALETTE["blue"], ms=3.4, lw=1.3, label="20-col ext. KLT ($\\mathrm{rk}=5$)")
    ax_a.semilogy(np.arange(1, len(sv16) + 1), sv16, "s--", color=PALETTE["green"], ms=3.0, lw=1.1, label="16-col poly KLT ($\\mathrm{rk}=4$)")
    ax_a.axvline(5.5, color=BASELINE, ls="--", lw=0.85)
    fvs_res = max(1e-16, float(p1["svd_ext20"]["orth_resid_FVS"]))
    min_sp = float(p1["svd_ext20"]["min_sphere_3param_resid"])
    b23 = float(p1["svd_ext20"]["orth_resid_B23"])
    ax_a.axhline(fvs_res, color=PALETTE["black"], ls="-", lw=1.0, label=f"Pure VS orth $= {fvs_res:.1e}$")
    ax_a.axhline(min_sp, color=PALETTE["orange"], ls="-.", lw=1.2, label=f"3-param min resid $= {min_sp:.2e}$")
    ax_a.axhline(b23, color=PALETTE["red"], ls=":", lw=1.3, label=f"$B_{{2,3}}$ resid $= {b23:.3f}$")
    m5_min = p1["tachyon_non_cancellation"]["M5_avg_s34_neg1_min"]
    ax_a.text(7.0, 2e-7, f"Rank 5 collapse; no 3-param tuning\ncancels $s_{{34}}=-1$ ($|M_5|\\geq {m5_min:.0f}$)", fontsize=5.1, color=BASELINE)
    ax_a.set_xlim(0.5, 20.5)
    ax_a.set_ylim(2e-17, 45.0)
    ax_a.set_xlabel("Singular-value index $k$ (5-pt KLT sphere basis)")
    ax_a.set_ylabel("Normalized $\\sigma_k/\\sigma_1$ & orth. residual")
    ax_a.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (b): Regge crossing-unitarity wall min_L1 vs power exponent alpha
    p2 = p7a["part2_regge_bootstrap"]
    for d_str, col, mk, lbl in (
        ("4", PALETTE["blue"], "o-", "$D=4$ ($c_1\\geq 0.4$)"),
        ("10", PALETTE["red"], "s--", "$D=10$ ($c_1\\geq 0.4$)"),
    ):
        rows = [r for r in p2["power_alpha_scans"][d_str]["c1_040"] if r["min_l1_null"] is not None]
        al = np.array([r["alpha"] for r in rows], dtype=float)
        l1 = np.maximum(np.array([r["min_l1_null"] for r in rows], dtype=float), 2e-6)
        ax_b.semilogy(al, l1, mk, color=col, ms=3.4, lw=1.35, label=lbl)
    rows_fs = [r for r in p2["fixed_slope_alpha_scans"]["4"] if r["min_l1_null"] is not None]
    ax_b.semilogy([r["alpha"] for r in rows_fs], np.maximum([r["min_l1_null"] for r in rows_fs], 2e-6), "^:", color=PALETTE["green"], ms=3.0, lw=1.1, label="$D=4$ fixed Regge slope")
    s05 = next(r for r in p2["spin_ceiling_scans"]["4"] if abs(r["sigma"] - 0.5) < 1e-9)["min_l1_null"]
    ads025 = next(r for r in p2["ads_delta_scans"]["4"] if abs(r["delta"] - 0.025) < 1e-9)["min_l1_null"]
    ax_b.plot([1.0], [s05], "D", color=PALETTE["purple"], ms=5.0, zorder=6, label=f"Spin $\\sigma=0.5$ ($L_1={s05:.2f}$)")
    ax_b.plot([1.0], [ads025], "*", color=PALETTE["orange"], ms=6.2, zorder=6, label=f"AdS $\\delta=0.025$ ($L_1={ads025:.3f}$)")
    ax_b.axvline(1.0, color=BASELINE, ls="--", lw=0.85)
    ax_b.text(1.04, 1.4e-4, "Linear Regge wall\n($\\alpha=1$: $L_1=9.0\\times 10^{-4}$)", fontsize=5.1, color=BASELINE)
    ax_b.set_xlim(0.45, 2.05)
    ax_b.set_ylim(3e-6, 4.0)
    ax_b.set_xlabel("Regge trajectory exponent $\\alpha$ ($m_n^2 = n^\\alpha$)")
    ax_b.set_ylabel("Minimum null-constraint $\\|\\mathcal{N}\\|_1$")
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.0)

    # Panel (c): Certified linear-Regge crossing islands (D=4 & D=10) vs 3-param cone & VS
    pts_3d4 = np.array([[r["r10"], r["r01"]] for r in p1["cone_3d"]["4"]["wilson_boundary_cloud"]], dtype=float)
    hull_cone = _hull_closed(pts_3d4)
    ax_c.plot(hull_cone[:, 0], hull_cone[:, 1], ":", color=PALETTE["orange"], lw=1.2, label="$D=4$ 3-param cone ($B_{1,2,3}$)")
    for d_str, col, lbl in (
        ("4", PALETTE["blue"], "$D=4$ Regge LP island"),
        ("10", PALETTE["red"], "$D=10$ Regge LP island"),
    ):
        pts_i = np.array([[r["r10"], r["r01"]] for r in p2["linear_regge_islands"][d_str]["hull"]], dtype=float)
        hc = _hull_closed(pts_i)
        ax_c.fill(hc[:, 0], hc[:, 1], color=col, alpha=0.16)
        ax_c.plot(hc[:, 0], hc[:, 1], "-", color=col, lw=1.45, label=lbl)
    ax_c.plot([0.862628], [1.202057], "*", color=PALETTE["black"], ms=7.2, zorder=7, label="Pure VS $(0.863,\\,1.202)$")
    ax_c.set_xlim(-0.04, 1.06)
    ax_c.set_ylim(-0.08, 1.56)
    ax_c.set_xlabel("Normalized Wilson ratio $r_{10} = g_{10}/g_{00}$")
    ax_c.set_ylabel("Normalized Wilson ratio $r_{01} = g_{01}/g_{00}$")
    ax_c.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (d): Certified 4D Smeared Graviton EFT-hedron (g0, g2) vs VS / Heterotic benchmarks
    p3 = p7a["part3_smeared_4d_efthedron"]
    for key, col, ls, lbl in (
        ("poly_g0_g2_pir_001", PALETTE["blue"], "-", "$p_{\\mathrm{ir}}=0.01$ ($g_0\\leq 37.7$)"),
        ("poly_g0_g2_pir_003", PALETTE["green"], "--", "$p_{\\mathrm{ir}}=0.03$ ($g_0\\leq 25.9$)"),
    ):
        v = np.array(p3[key]["polygon_vertices"], dtype=float)
        hc = _hull_closed(v)
        ax_d.fill(hc[:, 0], hc[:, 1], color=col, alpha=0.15)
        ax_d.plot(hc[:, 0], hc[:, 1], ls, color=col, lw=1.4, label=lbl)
    vs_b = p3["benchmarks"]["VS_TypeII"]
    het_b = p3["benchmarks"]["Heterotic_MHV"]
    ax_d.plot([vs_b["g0"]], [vs_b["g2"]], "*", color=PALETTE["black"], ms=7.0, zorder=7, label=f"VS Type II $({vs_b['g0']:.2f},\\,{vs_b['g2']:.2f})$")
    ax_d.axvline(het_b["g0_reg"], color=PALETTE["red"], ls=":", lw=1.1, label=f"Heterotic $g_0^{{\\mathrm{{reg}}}}={het_b['g0_reg']:.2f}$")
    ir_vals = p3["g0_upper_ir_log_scan"]
    ax_d.text(10.5, 42.0, f"$g_{{0,\\max}}(p_{{\\mathrm{{ir}}}})$ log scan:\n$0.03\\to 0.003$: {ir_vals[0]['g00_F_upper']:.1f}$\\to${ir_vals[-1]['g00_F_upper']:.1f}\n$g_3\\in[-34.8,\\,2840]$", fontsize=5.0, color=BASELINE)
    ax_d.set_xlim(-1.5, 41.0)
    ax_d.set_ylim(-10.0, 270.0)
    ax_d.set_xlabel("4D Graviton coupling $g_0$ ($\\mathcal{R}^4$)")
    ax_d.set_ylabel("4D Graviton coupling $g_2$ ($D^4\\mathcal{R}^4$)")
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig20_5pt_rigidity_and_regge_bootstrap"))


def make_fig21(p7b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): PSSY Replica Wormholes - Microcanonical MP & Canonical JT Page Deficits
    e1 = p7b["exp1_pssy_resolvent"]
    mp256 = next(m for m in e1["microcanonical"] if m["d"] == 256)
    xk_mp = np.array([r["k_over_d"] for r in mp256["rows"]], dtype=float)
    def_mp = np.array([r["S_semiclassical"] - r["S_marchenko_pastur"] for r in mp256["rows"]], dtype=float)
    ax_a.semilogx(xk_mp, def_mp, "o--", color=PALETTE["black"], ms=3.0, lw=1.2, label="Microcanonical MP $d=256$ (cusp $0.500$)")

    jt_styles = [
        (20.0, 4.0, PALETTE["blue"], "s-", "$\\beta=4,\\,e^{S_0}=20$"),
        (100.0, 2.0, PALETTE["green"], "^-", "$\\beta=2,\\,e^{S_0}=100$"),
        (100.0, 1.0, PALETTE["red"], "D-", "$\\beta=1,\\,e^{S_0}=100$"),
    ]
    for eS0, beta, col, mk, lbl in jt_styles:
        jt = next(j for j in e1["canonical_jt"]["jt_curves"] if abs(j["eS0"] - eS0) < 1e-6 and abs(j["beta"] - beta) < 1e-6)
        xr = np.array([r["k_over_eSBH"] for r in jt["curve"]], dtype=float)
        df = np.array([r["deficit_at_pt"] for r in jt["curve"]], dtype=float)
        ax_a.semilogx(xr, df, mk, color=col, ms=3.2, lw=1.35, label=f"JT {lbl} ($\\Delta S_{{\\mathrm{{pt}}}}={jt['deficit_at_k_eq_eSBH']:.2f}$)")
    ax_a.axvline(1.0, color=BASELINE, ls=":", lw=0.85)
    ax_a.text(0.055, 1.50, "Broadens as $\\sim\\sqrt{2\\pi/\\beta}$;\nMP peak locked at $1/2$ nat", fontsize=5.0, color=BASELINE)
    ax_a.set_xlim(0.04, 12.0)
    ax_a.set_ylim(-0.02, 2.55)
    ax_a.set_xlabel("Dimensionless Hawking-radiation size $k / e^{S_{\\mathrm{BH}}}$")
    ax_a.set_ylabel("Replica-wormhole Page deficit $S_{\\mathrm{semi}} - S_R$")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (b): Microscopic Petz Complementary Decoding Crossover vs k / d_BH
    e2 = p7b["exp2_petz_decoding"]
    for ens, col, mk in zip(e2["ensembles"], (PALETTE["blue"], PALETTE["green"], PALETTE["red"]), ("o", "s", "^")):
        d_bh = ens["d_BH"]
        rows = ens["rows"]
        x = np.array([r["k_over_dBH"] for r in rows], dtype=float)
        fr = np.array([r["F_R_mean"] for r in rows], dtype=float)
        fb = np.array([r["F_B_mean"] for r in rows], dtype=float)
        ax_b.semilogx(x, fr, f"{mk}-", color=col, ms=3.4, lw=1.35, label=f"$d_{{\\mathrm{{BH}}}}={d_bh}$ rad. $F_R$")
        ax_b.semilogx(x, fb, f"{mk}--", color=col, mfc="none", ms=3.2, lw=1.05, alpha=0.85, label=f"$d_{{\\mathrm{{BH}}}}={d_bh}$ BH $F_B$" if d_bh == 16 else None)
    x_th = np.geomspace(1.4, 8.5, 40)
    ax_b.semilogx(x_th, 1.0 - 0.375 / x_th, ":", color=PALETTE["black"], lw=1.2, label="Theory $1 - \\frac{3}{8}(d_{\\mathrm{BH}}/k)$")
    ax_b.axvline(1.0, color=BASELINE, ls=":", lw=0.85)
    ax_b.text(0.13, 0.56, "QEC transfer at $k=d_{\\mathrm{BH}}$;\ndashed $= F_B$ interior", fontsize=5.0, color=BASELINE)
    ax_b.set_xlim(0.11, 10.0)
    ax_b.set_ylim(0.20, 1.05)
    ax_b.set_xlabel("Radiation-to-black-hole dimension ratio $k / d_{\\mathrm{BH}}$")
    ax_b.set_ylabel("Petz entanglement fidelity $F_e$")
    ax_b.legend(loc="center right", frameon=False, fontsize=5.0)

    # Panel (c): q=4 SYK Bott Periodicity & Dip-Ramp-Plateau Spectral Form Factor
    e3 = p7b["exp3_syk_ed_chaos"]
    t_sff = np.array(e3["t_sff"], dtype=float)
    for N_str, col, ls in (("12", PALETTE["orange"], ":"), ("14", PALETTE["green"], "-."), ("16", PALETTE["blue"], "--"), ("18", PALETTE["red"], "-")):
        dN = e3["by_N"][N_str]
        gt = np.array(dN["sff_by_beta"]["0.0"]["g_tot"], dtype=float)
        ax_c.loglog(t_sff, gt, ls, color=col, lw=1.3, label=f"$N={N_str}$ {dN['rmt_class']} ($\\langle r\\rangle={dN['r_mean']:.3f}$)")
    ax_c.set_xlim(0.1, 3000.0)
    ax_c.set_ylim(4e-4, 2.0)
    ax_c.set_xlabel("Real time $t$ (SYK $q=4$, $\\beta=0$)")
    ax_c.set_ylabel("Spectral form factor $g(t) = \\langle|Z(it)|^2\\rangle/Z(0)^2$")
    ax_c.legend(loc="lower left", frameon=False, fontsize=5.0)

    # Panel (d): Thermal SYK OTOC Scrambling F(t)/F(0) & N=14 Dynamic SYK Petz Decoding
    t_ot = np.array(e3["t_otoc"], dtype=float)
    n18_ot = e3["by_N"]["18"]["otoc_by_beta"]
    for b_str, col, ls in (("1.0", PALETTE["cyan"], ":"), ("4.0", PALETTE["blue"], "--"), ("8.0", PALETTE["purple"], "-")):
        f_arr = np.array(n18_ot[b_str]["F_t"], dtype=float)
        rat = n18_ot[b_str]["lambda_over_mss"]
        ax_d.plot(t_ot, f_arr / f_arr[0], ls, color=col, lw=1.25, label=f"OTOC $\\beta={b_str[:-2]}$ ($\\lambda_L/2\\pi T={rat:.2f}$)")

    dyn = e3["dynamic_syk14_petz"]
    t_dyn = np.array(dyn["t_grid"], dtype=float)
    for mR_str, col, mk in (("3", PALETTE["orange"], "^-"), ("4", PALETTE["green"], "s-"), ("5", PALETTE["red"], "o-")):
        ax_d.plot(t_dyn, dyn["curves_by_mR"][mR_str], mk, color=col, ms=2.6, lw=1.2, label=f"SYK$_{{14}}$ Petz $m_R={mR_str}$")
    ax_d.set_xlim(0.0, 28.0)
    ax_d.set_ylim(-0.04, 1.32)
    ax_d.set_xlabel("Scrambling time $t$")
    ax_d.set_ylabel("Normalized OTOC $F(t)/F(0)$ & Petz $F_R(t)$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2, columnspacing=0.8, handlelength=1.3)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig21_qec_petz_wormholes_and_syk_chaos"))


def make_fig22(p7c: dict, p6c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Adjoint KMS Obstruction Theorem vs Gauge-Invariant KMS Satisfaction
    p1 = p7c["part1_adjoint_obstruction"]
    su2_rows = p1["su2_exact_singlet_audit"]
    for gv, col, mk, lbl in ((0.0, PALETTE["blue"], "o-", "$SU(2)$ $g=0$ adjoint $\\Delta_{\\mathrm{adj}}$"), (1.0, PALETTE["red"], "s-", "$SU(2)$ $g=1$ adjoint $\\Delta_{\\mathrm{adj}}$")):
        rs = [r for r in su2_rows if abs(r["g"] - gv) < 1e-6]
        ax_a.semilogy([r["T"] for r in rs], [r["delta_adj_violation"] for r in rs], mk, color=col, ms=3.5, lw=1.35, label=lbl)
    inv_vals = np.maximum(np.array([abs(r["delta_inv_violation"]) for r in su2_rows if abs(r["g"] - 1.0) < 1e-6], dtype=float), 1e-16)
    ax_a.semilogy([r["T"] for r in su2_rows if abs(r["g"] - 1.0) < 1e-6], inv_vals, "^:", color=PALETTE["green"], ms=3.4, lw=1.2, label="Invariant $\\mathrm{SO}(3)$ KMS $|\\Delta_{\\mathrm{inv}}|$")
    free_d2 = [r for r in p1["analytic_large_N_free_obstruction"] if r["d"] == 2 and not r["diverges_pos_inf"]]
    ax_a.semilogy([r["T"] for r in free_d2], [r["delta_adj"] for r in free_d2], "D--", color=PALETTE["purple"], ms=3.2, lw=1.15, label="Large-$N$ $d=2$ ($T>T_H=1/\\ln 2$)")
    ax_a.text(0.42, 3e-13, "Machine-precision KMS exactness\non gauge-invariant singlet algebra", fontsize=5.0, color=PALETTE["green"])
    ax_a.set_xlim(0.1, 4.2)
    ax_a.set_ylim(1e-17, 20.0)
    ax_a.set_xlabel("Temperature $T$")
    ax_a.set_ylabel("KMS violation $\\lambda_{\\max}(D_{\\mathrm{op}} - \\beta C)$")
    ax_a.legend(loc="center right", frameon=False, fontsize=5.0)

    # Panel (b): First Exact Clarabel SU(2) Gauge-Invariant Singlet KMS SDP vs Ungauged
    p2 = p7c["part2_su2_singlet_kms_sdp"]
    rows_g1 = p2["g=1"]["rows"]
    Ts = np.array([r["T"] for r in rows_g1], dtype=float)
    g_lo = np.array([r["E_gauged_SDP_min"] for r in rows_g1], dtype=float)
    g_hi = np.array([r["E_gauged_SDP_max"] for r in rows_g1], dtype=float)
    u_lo = np.array([r["E_ungauged_SDP_min"] for r in rows_g1], dtype=float)
    u_hi = np.array([r["E_ungauged_SDP_max"] for r in rows_g1], dtype=float)
    ed1 = np.array([r["E_SU2_ED_gauged"] for r in rows_g1], dtype=float)

    ax_b.fill_between(Ts, g_lo, g_hi, color=PALETTE["blue"], alpha=0.16, label="Gauged $L^2=0$ KMS SDP ($g=1$)")
    ax_b.semilogy(Ts, g_lo, "-", color=PALETTE["blue"], lw=1.1)
    ax_b.semilogy(Ts, g_hi, "-", color=PALETTE["blue"], lw=1.1)
    ax_b.fill_between(Ts, u_lo, u_hi, color=PALETTE["red"], alpha=0.14, label="Ungauged KMS SDP ($g=1$)")
    ax_b.semilogy(Ts, u_lo, "--", color=PALETTE["red"], lw=1.2)
    ax_b.semilogy(Ts, ed1, "D-", color=PALETTE["black"], ms=4.0, lw=1.4, label="Exact $SU(2)$ ED ($g=1$)")
    rows_g0 = p2["g=0"]["rows"]
    ax_b.semilogy([r["T"] for r in rows_g0], [r["E_SU2_ED_gauged"] for r in rows_g0], "o:", color=PALETTE["green"], ms=3.2, lw=1.1, label="Exact $SU(2)$ $g=0$ ($3\\coth(1/T)$)")
    ax_b.text(0.45, 58.0, "Ungauged KMS excludes exact\n$SU(2)$ ED at all $T\\geq 0.5$", fontsize=5.0, color=PALETTE["red"])
    ax_b.set_xlim(0.1, 4.15)
    ax_b.set_ylim(2.0, 165.0)
    ax_b.set_xlabel("Temperature $T$")
    ax_b.set_ylabel("SU(2) energy $E(T)$ (Clarabel SDP brackets)")
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.0)

    # Panel (c): Large-N Planar Holonomy Hawking-Page E/N^2 vs Phase 6C Finite-N HMC
    models = p7c["part3_largeN_holonomy_hp"]["models"]
    for key, col, ls, lbl in (
        ("2mat_m1", PALETTE["blue"], "-", "2-Mat $m=1$ holonomy ($T_c=1.77$)"),
        ("3mat_m1", PALETTE["red"], "-", "3-Mat $m=1$ holonomy ($T_c=1.23$)"),
        ("3mat_m0_bfss", PALETTE["purple"], "--", "3-Mat $m=0$ BFSS ($T_c=1.00$)"),
    ):
        rs = models[key]["rows"]
        ax_c.plot([r["T"] for r in rs], [r["E_per_N2"] for r in rs], ls, color=col, lw=1.4, label=lbl)
    for k6, col, mk, lbl in (("2mat", PALETTE["blue"], "o", "Phase 6C HMC 2-Mat $N\\to\\infty$"), ("3mat", PALETTE["red"], "s", "Phase 6C HMC 3-Mat $N\\to\\infty$")):
        hmc_rows = p6c["sweep1_1overN2"][k6]
        ax_c.plot([r["T"] for r in hmc_rows], [r["fit_E_over_N2"]["quad_all"]["e0"] for r in hmc_rows], mk, color=col, ms=4.2, mfc="none", mew=1.2, label=lbl)
    ax_c_r = ax_c.twinx()
    p_2m = [r["polyakov_P"] for r in models["2mat_m1"]["rows"]]
    p_3m = [r["polyakov_P"] for r in models["3mat_m1"]["rows"]]
    Ts_hp = [r["T"] for r in models["2mat_m1"]["rows"]]
    ax_c_r.plot(Ts_hp, p_2m, ":", color=PALETTE["cyan"], lw=1.2, label="$|P|(T)$ 2-Mat")
    ax_c_r.plot(Ts_hp, p_3m, "-.", color=PALETTE["orange"], lw=1.2, label="$|P|(T)$ 3-Mat")
    ax_c_r.set_ylabel("Polyakov loop $|P|(T)$", color=PALETTE["orange"])
    ax_c_r.tick_params(axis="y", colors=PALETTE["orange"])
    ax_c_r.set_ylim(-0.04, 1.15)
    ax_c_r.spines["top"].set_visible(False)
    ax_c.set_xlim(0.2, 4.1)
    ax_c.set_ylim(0.5, 9.6)
    ax_c.set_xlabel("Temperature $T$")
    ax_c.set_ylabel("Planar holonomy energy $E(T) / N^2$")
    hl, ll = ax_c.get_legend_handles_labels()
    hr, lr = ax_c_r.get_legend_handles_labels()
    ax_c.legend(hl + hr, ll + lr, loc="upper left", frameon=False, fontsize=5.0, ncol=1)

    # Panel (d): Holonomy Eigenvalue Density rho(alpha) GWW Gap Opening vs Phase 6C N=12 HMC
    rows_2m = models["2mat_m1"]["rows"]
    for t_targ, col, ls in ((1.0, PALETTE["blue"], "-"), (1.89, PALETTE["orange"], "--"), (3.0, PALETTE["red"], "-")):
        row = min(rows_2m, key=lambda r: abs(r["T"] - t_targ))
        al = np.array(row["alphas_32"], dtype=float)
        rh = np.array(row["rho_profile"], dtype=float)
        ax_d.plot(al, rh, ls, color=col, lw=1.45, label=f"2PI $T={row['T']:.2f}$ ($P={row['polyakov_P']:.2f}$, $\\rho_\\pi={row['rho_pi']:.3f}$)")
    # Overlay Phase 6C finite-N N=12 HMC aligned density folded onto [0, pi]
    c12_map = {round(float(r["T"]), 2): r for r in p6c["sweep2_hawking_page"]["2mat"]["N=12"]["curve"]}
    bins = np.linspace(-math.pi, math.pi, 33)
    centers = 0.5 * (bins[:-1] + bins[1:])
    pos_mask = centers > 0
    for tv, col, mk in ((1.0, PALETTE["blue"], "o"), (3.0, PALETTE["red"], "^")):
        row6 = c12_map[tv]
        rh6 = np.array(row6["rho_hist"], dtype=float)
        rh_fold = 0.5 * (rh6[pos_mask] + rh6[~pos_mask][::-1])
        ax_d.plot(centers[pos_mask], rh_fold, mk, color=col, mfc="none", ms=3.4, label=f"HMC $N=12, T={tv:.1f}$")
    ax_d.axhline(1.0 / (2.0 * math.pi), color=BASELINE, ls=":", lw=0.85, label="Confined $1/(2\\pi)=0.159$")
    ax_d.set_xlim(0.0, math.pi)
    ax_d.set_ylim(-0.04, 1.35)
    ax_d.set_xlabel("Holonomy angle $\\alpha\\in[0,\\,\\pi]$ [rad]")
    ax_d.set_ylabel("Eigenvalue density $\\rho(\\alpha)$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig22_gauged_singlet_kms_and_holonomy_hp"))


def main() -> None:
    p7a = json.loads((ARTIFACTS_DIR / "phase7a_rigidity_regge_results.json").read_text())
    p7b = json.loads((ARTIFACTS_DIR / "phase7b_qec_petz_syk_results.json").read_text())
    p7c = json.loads((ARTIFACTS_DIR / "phase7c_gauged_kms_holonomy_results.json").read_text())
    p6c = json.loads((ARTIFACTS_DIR / "phase6c_finiteN_hmc_results.json").read_text())

    make_fig20(p7a)
    make_fig21(p7b)
    make_fig22(p7c, p6c)
    print("All 3 Phase 7 figures generated.")


if __name__ == "__main__":
    main()
