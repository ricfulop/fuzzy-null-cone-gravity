"""Generate the 3 audited Phase 6 publication-style vector figures (PDF + SVG)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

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


def make_fig17(p6a: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.78)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    p1 = p6a["part1_satellite_n120"]
    c1_rows = p1["c1_vs_n"]
    ns = np.array([r["n"] for r in c1_rows], dtype=float)
    c1_min = np.array([r["D4_min"] for r in c1_rows], dtype=float)
    ns2 = ns[ns >= 2]
    d4_max = np.array([r["D4_max"] for r in c1_rows if r["n"] >= 2], dtype=float)
    d8_max = np.array([r["D8_max"] for r in c1_rows if r["n"] >= 2], dtype=float)
    d10_max = np.array([r["D10_max"] for r in c1_rows if r["n"] >= 2], dtype=float)

    # Panel (a): Running c1(n, D) bounds + cumulative global envelope
    ax_a.plot(ns, c1_min, "-", color=PALETTE["black"], lw=1.4, label="Exact min $-1 - 1/n$ (at $J=2n-2$)")
    ax_a.plot(ns2, d4_max, "--", color=PALETTE["blue"], lw=1.3, label="$D=4$ level-$n$ max")
    ax_a.plot(ns2, d8_max, "-.", color=PALETTE["green"], lw=1.3, label="$D=8$ level-$n$ max")
    ax_a.plot(ns2, d10_max, ":", color=PALETTE["red"], lw=1.4, label="$D=10$ level-$n$ max")
    ax_a.axhline(0.75, color=PALETTE["blue"], ls=":", lw=0.8, alpha=0.8)
    ax_a.axhline(0.1875, color=PALETTE["red"], ls=":", lw=0.8, alpha=0.8)
    ax_a.axhline(0.0, color=BASELINE, ls=":", lw=0.7)
    ax_a.text(46, 3.8, "Cumulative $c_1\\leq \\frac{3}{2(D-2)}$\n($D=4:\\,0.750,\\;D=10:\\,0.1875$)", fontsize=5.1, color=BASELINE)
    ax_a.set_xlim(0, 122)
    ax_a.set_ylim(-2.2, 10.4)
    ax_a.set_xlabel("Massive KK/string level $n$ ($n\\leq 120$)")
    ax_a.set_ylabel("Allowed $B_{1,2}$ coupling $c_1$")
    ax_a.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (b): 2D (c1, c2) positive partial-wave cone (n<=60) for D=4 and D=10
    cone = p1["cone_2d"]
    for d_str, col, lbl in (
        ("4", PALETTE["blue"], "$D=4$ cone ($c_1\\in[-1.494, 1.000]$)"),
        ("10", PALETTE["red"], "$D=10$ cone ($c_1\\in[-1.033, 0.219]$)"),
    ):
        pts = np.array([[r["c1"], r["c2"]] for r in cone[d_str]["polygon"]], dtype=float)
        hull = ConvexHull(pts)
        hv = pts[hull.vertices]
        hv_closed = np.vstack([hv, hv[0]])
        ax_b.fill(hv_closed[:, 0], hv_closed[:, 1], color=col, alpha=0.18)
        ax_b.plot(hv_closed[:, 0], hv_closed[:, 1], "-", color=col, lw=1.5, label=lbl)
    ax_b.plot([0.0], [0.0], "*", color=PALETTE["black"], ms=7.0, zorder=6, label="Pure VS $(0, 0)$")
    ax_b.set_xlim(-1.62, 1.15)
    ax_b.set_ylim(-0.128, 0.068)
    ax_b.set_xlabel("First satellite coupling $c_1$ ($B_{1,2}$)")
    ax_b.set_ylabel("Second satellite coupling $c_2$ ($B_{2,3}$)")
    ax_b.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (c): 5-pt tachyon-zero destruction at s34 = -1
    p2 = p6a["part2_5pt_klt_obstruction"]
    t3 = p2["test_6A_3_tachyon_destruction"]
    scan_avg = t3["M5_avg_s01_scan_at_s34_neg1"]
    s01_v = np.array([r["s01"] for r in scan_avg], dtype=float)
    m5_v = np.array([r["abs_M5_avg_at_s34_neg1"] for r in scan_avg], dtype=float)
    pinch = t3["M5_II_pinch_scan_at_s34_neg1"]
    eps_v = np.array([r["eps"] for r in pinch], dtype=float)
    rat_v = np.array([r["ratio"] for r in pinch], dtype=float)

    h1, = ax_c.loglog(s01_v, m5_v, "o-", color=PALETTE["red"], ms=3.8, lw=1.4, label="$|M_5^{\\mathrm{avg}}(s_{34}=-1)|$ (non-zero $\\geq 35.53$)")
    ax_c_r = ax_c.twinx()
    h2, = ax_c_r.loglog(eps_v, rat_v, "s--", color=PALETTE["blue"], ms=3.6, lw=1.3, label="$|M_5^{\\mathrm{II}}/M_5^{\\mathrm{GR}}|$ pinch $\\propto\\varepsilon$")
    ax_c_r.set_ylabel("Spinning ratio $|M_5^{\\mathrm{II}}/M_5^{\\mathrm{GR}}|$", color=PALETTE["blue"])
    ax_c_r.tick_params(axis="y", colors=PALETTE["blue"])
    ax_c_r.set_ylim(3e-4, 2.5)
    ax_c_r.spines["top"].set_visible(False)
    ax_c.set_ylim(10.0, 350.0)
    ax_c.invert_xaxis()
    ax_c.text(0.14, 15.0, "4-pt zero $|F_{\\mathrm{VS}}(-1,T)|=8.3\\times 10^{-35}$\nis destroyed at 5 points", fontsize=5.1, color=PALETTE["red"])
    ax_c.set_xlabel("Kinematic scale $s_{01}$ or pinch parameter $\\varepsilon$ (at $s_{34}=-1$)")
    ax_c.set_ylabel("5-pt tachyon magnitude $|M_5^{\\mathrm{avg}}|$")
    ax_c.legend([h1, h2], [h1.get_label(), h2.get_label()], loc="upper left", frameon=False, fontsize=5.0)

    # Panel (d): 16-col shifted-KLT sphere basis SVD + orthogonal residuals
    t4 = p2["test_6A_4_shifted_klt_svd"]
    svs = np.array(t4["singular_values_full"], dtype=float)
    svs_plot = np.maximum(svs, 1e-17)
    idx = np.arange(1, len(svs_plot) + 1)
    ax_d.semilogy(idx, svs_plot, "o-", color=PALETTE["blue"], ms=3.6, lw=1.3, label="5-pt KLT sphere basis $\\sigma_k$")
    ax_d.axvline(4.5, color=BASELINE, ls="--", lw=0.9)
    ax_d.axhline(t4["orth_resid_FVS"], color=PALETTE["green"], ls="-", lw=1.1, label=f"VS orth resid = {t4['orth_resid_FVS']:.1e}")
    ax_d.axhline(t4["orth_resid_B12_poly"], color=PALETTE["orange"], ls="--", lw=1.3, label=f"$B_{{1,2}}$ poly resid = {t4['orth_resid_B12_poly']:.4f}")
    ax_d.axhline(t4["orth_resid_B12_bare"], color=PALETTE["red"], ls="-.", lw=1.3, label=f"$B_{{1,2}}$ bare resid = {t4['orth_resid_B12_bare']:.3f}")
    ax_d.text(5.1, 1.5e-5, "Exact rank-4 collapse\n(3 off-diag orbits cancel\nidentically on $s_{01}=0$)", fontsize=5.0, color=BASELINE)
    ax_d.set_xlim(0.5, 16.5)
    ax_d.set_ylim(1e-17, 3e3)
    ax_d.set_xlabel("Singular-value index $k$ (16-col basis)")
    ax_d.set_ylabel("Singular value / orth. residual")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig17_satellite_cone_and_5pt_klt"))


def make_fig18(p6b: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.78)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Microscopic NS free-fermion ring (N=192) First Law & S_rel/eps^2 plateau
    e1 = p6b["exp1_microscopic_cft"]["eps_curves"]
    eps_arr = np.array([r["eps"] for r in e1], dtype=float)
    fl_err = np.array([r["ell32_first_law_rel_err"] for r in e1], dtype=float)
    srel_e2 = np.array([r["ell32_S_rel_over_eps2"] for r in e1], dtype=float)
    cft_diff = np.array([r["ell32_cft_vs_dS_rel_diff"] for r in e1], dtype=float)

    h1, = ax_a.loglog(eps_arr, fl_err, "o-", color=PALETTE["blue"], ms=3.8, lw=1.3, label="First law $|\\delta S - \\langle\\delta K\\rangle|/\\langle\\delta K\\rangle$")
    h2, = ax_a.loglog(eps_arr, cft_diff, "s--", color=PALETTE["green"], ms=3.5, lw=1.2, label="Lattice vs CFT kernel diff")
    ax_a_r = ax_a.twinx()
    h3, = ax_a_r.semilogx(eps_arr, srel_e2, "^:", color=PALETTE["red"], ms=4.0, lw=1.4, label="$S_{\\mathrm{rel}}/\\varepsilon^2$ plateau ($0.082\\to 0.085$)")
    ax_a_r.set_ylabel("$S_{\\mathrm{rel}}(\\rho\\|\\rho_0) / \\varepsilon^2$", color=PALETTE["red"])
    ax_a_r.tick_params(axis="y", colors=PALETTE["red"])
    ax_a_r.set_ylim(0.05, 0.30)
    ax_a_r.spines["top"].set_visible(False)
    ax_a.text(1.3e-3, 3e-2, "$N=192$, $c_{\\mathrm{fit}}=1.00023$\nPos/mono violations: $0/16$", fontsize=5.1, color=BASELINE)
    ax_a.set_ylim(1e-4, 0.45)
    ax_a.set_xlabel("Perturbation amplitude $\\varepsilon$ ($\\ell=32$)")
    ax_a.set_ylabel("First law & kernel rel. error")
    ax_a.legend([h1, h2, h3], [h1.get_label(), h2.get_label(), h3.get_label()], loc="lower right", frameon=False, fontsize=5.0)

    # Panel (b): Hollands-Wald canonical energy vs nonlinear RT geodesic & JLMS bulk-matter excess
    cA = p6b["exp2_ads3_bulk_einstein"]["case_A_vacuum"]
    btz12 = cA["canonical_energy_btz"]["T_0.012"]["rows"]
    btz06 = cA["canonical_energy_btz"]["T_0.006"]["rows"]
    pulse = cA["canonical_energy_pulse"]
    dimer = cA["canonical_energy_bulk_matter"]

    Rs = np.array([r["R"] for r in btz12], dtype=float)
    ax_b.loglog(Rs, [r["S_rel_micro"] for r in btz12], "o", color=PALETTE["blue"], ms=4.2, label="BTZ $T=0.012$ micro $S_{\\mathrm{rel}}$")
    ax_b.loglog(Rs, [r["S_rel_bulk_nl"] for r in btz12], "-", color=PALETTE["blue"], lw=1.4, label="BTZ $T=0.012$ NL geodesic ($0.987\\text{--}1.001$)")
    ax_b.loglog(Rs, [r["S_rel_micro"] for r in btz06], "s", color=PALETTE["green"], ms=3.8, label="BTZ $T=0.006$ micro ($\\mathcal{E}_{\\mathrm{can}}$ ratio $0.95\\text{--}0.99$)")
    ax_b.loglog(Rs, [r["E_can_bulk"] for r in btz06], "--", color=PALETTE["green"], lw=1.2)
    ax_b.loglog(Rs, [r["S_rel_micro"] for r in pulse], "^", color=PALETTE["orange"], ms=3.8, label="Stress pulse ($S_{\\mathrm{rel}}/\\mathcal{E}_{\\mathrm{can}}=0.964\\text{--}0.995$)")
    ax_b.loglog(Rs, [r["E_can_bulk"] for r in pulse], ":", color=PALETTE["orange"], lw=1.3)
    ax_b.loglog(Rs, [r["S_rel_micro"] for r in dimer], "D-", color=PALETTE["red"], ms=3.8, lw=1.3, label="$2k_F$ dimer micro ($>\\mathcal{E}_{\\mathrm{can}}$ $10.8\\times\\text{--}292\\times$)")
    ax_b.loglog(Rs, [r["E_can_bulk"] for r in dimer], "D:", color=PALETTE["red"], ms=3.0, mfc="none", lw=1.0, label="$2k_F$ dimer grav. $\\mathcal{E}_{\\mathrm{can}}$")
    ax_b.set_xlim(5.2, 26.5)
    ax_b.set_xticks([6, 8, 12, 16, 20, 24])
    ax_b.set_xticklabels(["6", "8", "12", "16", "20", "24"])
    ax_b.xaxis.set_minor_formatter(lambda x, pos: "")
    ax_b.set_ylim(2e-6, 1.8)
    ax_b.set_xlabel("Boundary interval half-width $R$")
    ax_b.set_ylabel("Relative entropy / $\\mathcal{E}_{\\mathrm{can}}$")
    ax_b.legend(loc="upper left", frameon=False, fontsize=5.0)

    # Panel (c): Case B Bulk Star Sourced Linearized Einstein Tomography
    cB = p6b["exp2_ads3_bulk_einstein"]["case_B_bulk_star"]
    zs = np.array(cB["z_slice"], dtype=float)
    ax_c.plot(zs, np.array(cB["center_profile_T_true"]) * 1e3, "-", color=PALETTE["black"], lw=1.6, label="True bulk star $T_{tt}(z)$")
    ax_c.plot(zs, np.array(cB["center_profile_T_rec"]) * 1e3, "o--", color=PALETTE["blue"], ms=2.6, lw=1.2, label=f"Clean rec (corr={cB['einstein_source_corr']:.4f}, rms={cB['einstein_source_rel_rms']:.1%})")
    ax_c.plot(zs, np.array(cB["center_profile_T_rec_noisy"]) * 1e3, "^:", color=PALETTE["orange"], ms=2.6, lw=1.2, label=f"0.5% noise (corr={cB['einstein_source_corr_noisy_05pct']:.4f}, rms={cB['einstein_source_rel_rms_noisy_05pct']:.1%})")
    ax_c.text(2.2, 6.2, f"FD Einstein peak check:\nrel err = ${cB['einstein_peak_fd_rel_err']:.2e}$", fontsize=5.1, color=BASELINE)
    ax_c.set_xlim(1.8, 14.2)
    ax_c.set_ylim(-0.3, 10.9)
    ax_c.set_xlabel("Poincare radial depth $z$")
    ax_c.set_ylabel("Bulk energy density $10^3\\,T_{tt}^{\\mathrm{bulk}}(x_\\star, z)$")
    ax_c.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (d): AdS5 Gauss-Bonnet / CEMZ causality window
    e3 = p6b["exp3_ads5_cemz_bridge"]
    rows = e3["grid_rows"]
    lam = np.array([r["lambda_gb"] for r in rows], dtype=float)
    ft = np.array([r["flux_tensor"] for r in rows], dtype=float)
    fs = np.array([r["flux_scalar"] for r in rows], dtype=float)
    sw = np.array([r["S_wald_univ_norm"] for r in rows], dtype=float)

    # Exact scalar+tensor window [-13/144, +9/100]; weaker helicity-2/vector lower edge -7/36
    ax_d.axvspan(-13.0 / 144.0, 0.09, color=PALETTE["green"], alpha=0.16, label="Scalar+tensor causal $[-13/144, +9/100]$")
    ax_d.axvline(-7.0 / 36.0, color=BASELINE, ls="--", lw=0.9, label="Spin-2/vec bound $-7/36$")
    ax_d.axhline(0.0, color=BASELINE, ls=":", lw=0.8)
    ax_d.plot(lam, ft, "-", color=PALETTE["blue"], lw=1.4, label="Tensor flux $1 - 10x \\geq 0$")
    ax_d.plot(lam, fs, "--", color=PALETTE["red"], lw=1.4, label="Scalar flux $1 + 12x \\geq 0$")
    ax_d.plot(lam, sw, "-.", color=PALETTE["purple"], lw=1.3, label="$S_{\\mathrm{Wald}}/S_{\\mathrm{BH}}$")
    ax_d.text(-0.082, -1.35, "$a/c\\in[0.500,\\,9/7]$", fontsize=5.1, color=PALETTE["green"])
    ax_d.set_xlim(-0.265, 0.205)
    ax_d.set_ylim(-1.9, 4.5)
    ax_d.set_xlabel("Gauss-Bonnet coupling $\\lambda_{\\mathrm{GB}}$")
    ax_d.set_ylabel("CEMZ energy flux / normalized $S_{\\mathrm{Wald}}$")
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.0)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig18_entanglement_einstein_canonical_energy"))


def make_fig19(p6c: dict, p5c: dict) -> None:
    use_style("sans")
    fig, axes = figure_grid(2, 2, width=WIDE, ratio=0.80)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # Panel (a): Dual 1/N^2 scaling (Gauged Singlet vs Ungauged SU(N)-Sym vs Phase 4C/5C Planar KMS)
    s1 = p6c["sweep1_1overN2"]
    s1b = p6c.get("sweep1b_ungauged_vs_kms", {})
    colors = {("2mat", 2.0): PALETTE["blue"], ("2mat", 4.0): PALETTE["green"], ("3mat", 2.0): PALETTE["red"], ("3mat", 4.0): PALETTE["purple"]}
    for dim_lbl, lbl_pref in (("2mat", "2-Mat"), ("3mat", "3-Mat")):
        for Tv in (2.0, 4.0):
            row = next(r for r in s1[dim_lbl] if abs(r["T"] - Tv) < 1e-6)
            pts = row["points"]
            invN2 = np.array([1.0 / (p["N"] * p["N"]) for p in pts], dtype=float)
            ys = np.array([p["E_UN_per_N2"] for p in pts], dtype=float)
            yerr = np.array([p["E_UN_err_per_N2"] for p in pts], dtype=float)
            col = colors[(dim_lbl, Tv)]
            mk = "o" if dim_lbl == "2mat" else "s"
            ax_a.errorbar(invN2, ys, yerr=yerr, fmt=mk, color=col, capsize=2.0, ms=3.2, label=f"{lbl_pref} $T={Tv:.0f}$ gauged")
            fit = row["fit_E_over_N2"]["quad_all"]
            xg = np.linspace(0.0, 0.25, 40)
            ax_a.plot(xg, fit["e0"] + fit["e1"] * xg + fit["e2"] * xg * xg, "--", color=col, lw=1.0)
            eb = row["planar_KMS_E_bounds"]
            ax_a.errorbar([0.0], [0.5 * (eb[0] + eb[1])], yerr=[[0.5 * (eb[1] - eb[0])], [0.5 * (eb[1] - eb[0])]], fmt="*", color=col, mfc="none", capsize=3.5, ms=5.5)

            if dim_lbl in s1b:
                urow = next((r for r in s1b[dim_lbl] if abs(r["T"] - Tv) < 1e-6), None)
                if urow is not None:
                    upts = urow["points"]
                    u_invN2 = np.array([1.0 / (p["N"] * p["N"]) for p in upts], dtype=float)
                    u_ys = np.array([p["E_UN_per_N2"] for p in upts], dtype=float)
                    u_err = np.array([p["E_UN_err_per_N2"] for p in upts], dtype=float)
                    ax_a.errorbar(u_invN2, u_ys, yerr=u_err, fmt=mk, mfc="none", color=col, capsize=2.0, ms=3.5, alpha=0.85, label=f"{lbl_pref} $T={Tv:.0f}$ un-g." if Tv == 4.0 else None)
                    ufit = urow["fit_E_over_N2"]["quad_all"]
                    ax_a.plot(xg, ufit["e0"] + ufit["e1"] * xg + ufit["e2"] * xg * xg, ":", color=col, lw=1.1)

    ax_a.text(0.032, 8.85, "Open + stars: ungauged $\\to$ planar KMS\nFilled + dashed: gauged $(d-1)/d$ singlet", fontsize=5.0, color=BASELINE)
    ax_a.set_xlim(-0.018, 0.275)
    ax_a.set_ylim(1.2, 16.4)
    ax_a.set_xlabel("$1 / N^2$ (Quantum-gravity loop expansion)")
    ax_a.set_ylabel("Normalized energy $E(T) / N^2$")
    ax_a.legend(loc="upper right", frameon=False, fontsize=5.0, ncol=2, handlelength=1.4, columnspacing=0.8)

    # Panel (b): Hawking-Page / GWW Polyakov loop |P|(T) and susceptibility chi_P(T)
    s2 = p6c["sweep2_hawking_page"]
    for key, col, mk, lbl in (
        ("2mat/N=6", PALETTE["cyan"], "o", "2-Mat $N=6$"),
        ("2mat/N=8", PALETTE["green"], "s", "2-Mat $N=8$"),
        ("2mat/N=12", PALETTE["blue"], "^", "2-Mat $N=12$"),
        ("3mat/N=8", PALETTE["red"], "D", "3-Mat $N=8$"),
    ):
        d_l, n_l = key.split("/")
        curve = s2[d_l][n_l]["curve"]
        Ts = np.array([r["T"] for r in curve], dtype=float)
        Ps = np.array([r["P_abs"] for r in curve], dtype=float)
        Perr = np.array([r["P_err"] for r in curve], dtype=float)
        ax_b.errorbar(Ts, Ps, yerr=Perr, fmt=f"{mk}-", color=col, ms=3.4, lw=1.2, capsize=2.0, label=f"{lbl} $|P|$ ($T_c={s2[d_l][n_l]['Tc_peak_chiP']:.2f}$)")
    ax_b_r = ax_b.twinx()
    c12 = s2["2mat"]["N=12"]["curve"]
    chi_v = np.array([r["chi_P"] for r in c12], dtype=float)
    ax_b_r.plot([r["T"] for r in c12], chi_v, "^:", color=PALETTE["purple"], lw=1.2, ms=3.2, label="2-Mat $N=12$ $\\chi_P(T)$")
    ax_b_r.set_ylabel("Susceptibility $\\chi_P = N^2(\\langle|P|^2\\rangle - \\langle|P|\\rangle^2)$", color=PALETTE["purple"])
    ax_b_r.tick_params(axis="y", colors=PALETTE["purple"])
    ax_b_r.set_ylim(-0.05, max(2.2, float(np.max(chi_v)) * 1.15))
    ax_b_r.spines["top"].set_visible(False)
    ax_b.set_xlim(0.15, 3.15)
    ax_b.set_ylim(0.02, 1.02)
    ax_b.set_xlabel("Temperature $T$")
    ax_b.set_ylabel("Polyakov loop $\\langle|P|\\rangle$")
    h_l, l_l = ax_b.get_legend_handles_labels()
    h_r, l_r = ax_b_r.get_legend_handles_labels()
    ax_b.legend(h_l + h_r, l_l + l_r, loc="upper left", frameon=False, fontsize=5.0)

    # Panel (c): Aligned Polyakov eigenvalue density rho(alpha) across T for 2-Mat N=12
    c12_map = {round(float(r["T"]), 2): r for r in c12}
    bins = np.linspace(-math.pi, math.pi, 33)
    centers = 0.5 * (bins[:-1] + bins[1:])
    max_rho = 0.7
    for Tv, col, ls in ((0.25, PALETTE["blue"], "-"), (0.70, PALETTE["orange"], "--"), (1.00, PALETTE["green"], "-."), (3.00, PALETTE["red"], "-")):
        row = c12_map[Tv]
        rh = np.array(row["rho_hist"], dtype=float)
        max_rho = max(max_rho, float(np.max(rh)))
        ax_c.plot(centers, rh, ls, color=col, lw=1.35, label=f"$T={Tv:.2f}$ ($\\rho_{{\\min}}={row['rho_min']:.3f}$)")
    ax_c.axhline(1.0 / (2.0 * math.pi), color=BASELINE, ls=":", lw=0.8, label="Uniform $1/(2\\pi)=0.159$")
    ax_c.set_xlim(-math.pi, math.pi)
    ax_c.set_ylim(-0.03, max_rho * 1.18)
    ax_c.set_xlabel("Centered Polyakov angle $\\alpha - \\theta_P$ [rad]")
    ax_c.set_ylabel("Eigenvalue density $\\rho(\\alpha)$ (2-Mat $N=12$)")
    ax_c.legend(loc="upper right", frameon=False, fontsize=5.0)

    # Panel (d): Massless BFSS (d=3, m=0) Finite-N Gauged HMC vs Planar m=0 Ungauged KMS Lower Floor
    s3 = p6c["sweep3_massless_bfss"]
    for Tv, col, mk in ((1.0, PALETTE["blue"], "o"), (2.0, PALETTE["red"], "s")):
        rows = sorted([r for r in s3 if abs(r["T"] - Tv) < 1e-6], key=lambda r: r["N"])
        invN2 = np.array([1.0 / (r["N"] * r["N"]) for r in rows], dtype=float)
        ys = np.array([r["E_UN_per_N2"] for r in rows], dtype=float)
        ye = np.array([r["E_UN_err_per_N2"] for r in rows], dtype=float)
        fl = rows[0]["planar_KMS_m0_E_floor"]
        ax_d.errorbar(invN2, ys, yerr=ye, fmt=f"{mk}-", color=col, ms=4.0, lw=1.3, capsize=2.5, label=f"Gauged $m=0, T={Tv:.0f}$ (run={rows[-1]['runaway_frac']:.3f})")
        ax_d.axhline(fl, color=col, ls="--", lw=0.9, label=f"Un-g. KMS floor $T={Tv:.0f}$ ({fl:.2f})")
    ax_d.text(0.008, 3.65, "Gauged finite-$N$ stays metastable\n(runaway $\\leq 0.7\\%$) below ungauged\nplanar KMS floors by $\\sim(d-1)/d$", fontsize=5.0, color=BASELINE)
    ax_d.set_xlim(-0.005, 0.072)
    ax_d.set_ylim(0.25, 5.25)
    ax_d.set_xlabel("$1 / N^2$ ($N\\in\\{4,6,8\\}$)")
    ax_d.set_ylabel("Massless BFSS $E(T) / N^2$")
    ax_d.legend(loc="lower center", frameon=False, fontsize=5.0, ncol=2, handlelength=1.4, columnspacing=0.8)

    panel_labels(axes)
    save(fig, str(ARTIFACTS_DIR / "fig19_finiteN_matrix_bh_hawking_page"))


def main() -> None:
    p6a = json.loads((ARTIFACTS_DIR / "phase6a_satellite_5pt_results.json").read_text())
    p6b = json.loads((ARTIFACTS_DIR / "phase6b_entanglement_einstein_results.json").read_text())
    p6c = json.loads((ARTIFACTS_DIR / "phase6c_finiteN_hmc_results.json").read_text())
    p5c = json.loads((ARTIFACTS_DIR / "phase5c_3mat_su2_results.json").read_text())

    make_fig17(p6a)
    make_fig18(p6b)
    make_fig19(p6c, p5c)
    print("All 3 Phase 6 figures generated.")


if __name__ == "__main__":
    main()
