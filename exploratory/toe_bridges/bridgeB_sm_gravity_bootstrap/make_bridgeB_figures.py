import math
from pathlib import Path
import sys
from typing import Any, Dict, List

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

BRIDGEB_DIR = Path(__file__).resolve().parent
if str(BRIDGEB_DIR) not in sys.path:
    sys.path.insert(0, str(BRIDGEB_DIR))

import common_bridgeB as cb
import gauge_gravity_moonshot2_test as m3_mod

PAL = cb.OKABE_ITO


def _setup_style() -> None:
    cb.apply_arial_pub_style()
    mpl.rcParams["axes.unicode_minus"] = False


def make_fig1_coupled_wgc(m1: Dict[str, Any]) -> Dict[str, str]:
    """Figure 1: Coupled (c_RF2, g2) bounds + 25 positive controls and WGC vs k2."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.2, 4.9), constrained_layout=True)

    # Panel A: Dimensionless (c_RF2 = h2/k2, g2/k2) boundaries at k2=0.01 and k2=0.50 + controls
    slices = {(s["k2"], s["bh"]): s for s in m1["boundary_2d_slices"]}
    for (k2, bh, lbl, col, ls) in (
        (0.01, False, r"k2=0.01 (no BH)", PAL["sky_blue"], "--"),
        (0.01, True, r"k2=0.01 (BH abs.)", PAL["blue"], "-"),
        (0.5, False, r"k2=0.50 (no BH)", PAL["orange"], "--"),
        (0.5, True, r"k2=0.50 (BH abs.)", PAL["vermilion"], "-"),
    ):
        sl = slices[(k2, bh)]
        xs = np.array([p["c_RF2"] for p in sl["curve"]], dtype=float)
        ys = np.array([p["g2_min"] / k2 for p in sl["curve"]], dtype=float)
        axA.plot(xs, ys, ls=ls, color=col, lw=2.0, label=lbl)
        if k2 == 0.5 and bh:
            axA.fill_between(xs, -62.0, ys, color=PAL["vermilion"], alpha=0.09, label="Excluded below curve")
            out_x = sl["outside_test"]["h2"] / k2
            axA.axvline(out_x, color=PAL["reddish_purple"], ls=":", lw=1.5)
            axA.axvline(-out_x, color=PAL["reddish_purple"], ls=":", lw=1.5)
            axA.scatter([out_x], [-52.0], marker="x", s=55, color=PAL["reddish_purple"], zorder=6)
            axA.annotate("1.25x h2_cap\nFarkas Excl.", xy=(out_x, -52.0), xytext=(9.35, -24.0),
                         fontsize=8.0, color=PAL["reddish_purple"], ha="left",
                         arrowprops={"arrowstyle": "->", "color": PAL["reddish_purple"], "lw": 1.0})

    # Plot representative physical positive controls from k2=0.01
    ctrl_rows = [c for c in m1["positive_controls"]["coupled_controls"] if math.isclose(c["k2"], 0.01) and not c["bh"]]
    markers = {"1loop_QED": ("o", PAL["black"], "1-loop QED"),
               "1loop_sQED": ("s", PAL["bluish_green"], "1-loop Scalar QED"),
               "Heterotic": ("^", PAL["orange"], "Heterotic Tree"),
               "TypeI": ("D", PAL["blue"], "Type I Open-Closed")}
    plotted = set()
    for c in ctrl_rows:
        mname = c["model"]
        tag = next((k for k in markers if k in mname), None)
        if tag and tag not in plotted:
            plotted.add(tag)
            mk, mc, mlbl = markers[tag]
            x_jit = -0.35 if tag == "1loop_QED" else (0.35 if tag == "1loop_sQED" else 0.0)
            axA.scatter([c["c_RF2"] + x_jit], [c["g2"] / c["k2"]], marker=mk, s=54, color=mc, zorder=8, edgecolors="white", linewidths=0.5, label=mlbl)

    axA.axhline(0.0, color="0.5", lw=0.8, ls="-.")
    axA.set_xlabel(r"Non-minimal coupling c_RF2 = h2 / k2")
    axA.set_ylabel(r"Scaled quartic coupling g2 / k2")
    axA.set_title("A. Coupled 3x3+4h Positivity Slice & Positive Controls", fontweight="bold")
    axA.set_xlim(-10.2, 13.0)
    axA.set_ylim(-60.0, 29.0)
    axA.grid(alpha=0.22, lw=0.6)
    axA.legend(loc="center", bbox_to_anchor=(0.50, 0.36), ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)

    # Panel B: Magnitude of allowed negative WGC shift and |c_RF2|_max vs k2 + k2_max wall
    feas = [r for r in m1["wgc_sweeps"] if r["feasible"] and r["k2"] > 0]
    for bh_flag, col, ls, lbl_sfx in ((False, PAL["sky_blue"], "--", "no BH"), (True, PAL["blue"], "-", "BH abs.")):
        sub = sorted([r for r in feas if r["bh"] is bh_flag], key=lambda x: x["k2"])
        k2s = np.array([r["k2"] for r in sub], dtype=float)
        welec = np.array([-r["bounds"]["wgc_elec_min"] for r in sub], dtype=float)
        wdyon = np.array([-r["bounds"]["wgc_dyon_min"] for r in sub], dtype=float)
        axB.loglog(k2s, welec, ls=ls, marker="o", ms=4.2, color=col, lw=1.9, label=f"|min WGC_elec| ({lbl_sfx})")
        if bh_flag:
            axB.loglog(k2s, wdyon, ls="-.", marker="^", ms=4.0, color=PAL["bluish_green"], lw=1.7, label="|min WGC_dyon| (BH abs.)")

    k2_wall = float(m1["k2_cutoffs"]["bh"]["k2_max_feasible"])
    k2_infeas_min = float(m1["k2_cutoffs"]["bh"]["k2_min_infeasible"])
    axB.axvline(k2_wall, color=PAL["vermilion"], lw=1.8, ls=":", label=f"k2_max = {k2_wall:.4f} (Farkas)")
    axB.axvspan(k2_wall, 2.2, color=PAL["vermilion"], alpha=0.10)
    axB.text(1.22, 0.012, f"Farkas\nInfeas.\nk2>={k2_infeas_min:.4f}", color=PAL["vermilion"], fontsize=7.9, fontweight="bold", ha="center")

    axB_r = axB.twinx()
    sub_bh = sorted([r for r in feas if r["bh"]], key=lambda x: x["k2"])
    axB_r.semilogx([r["k2"] for r in sub_bh], [r["c_RF2_max"] for r in sub_bh],
                   color=PAL["orange"], ls=":", marker="s", ms=4.0, lw=1.8, label="|c_RF2|_max (right axis)")
    axB_r.set_ylabel("|c_RF2|_max = |h2|_max / k2", color=PAL["orange"])
    axB_r.tick_params(axis="y", labelcolor=PAL["orange"])
    axB_r.spines["right"].set_visible(True)
    axB_r.set_ylim(2.0, 9.5)

    axB.set_xlabel(r"Dimensionless coupling k2 = G_N M_new^2 / (4 pi)")
    axB.set_ylabel("Max Negative WGC Shift -(g2 + f2 +/- 4h2)_min")
    axB.set_title("B. Extremal BH WGC Violation Bound & Cutoff Wall", fontweight="bold")
    axB.set_xlim(7e-5, 2.2)
    axB.set_ylim(8e-4, 90.0)
    axB.grid(True, which="both", alpha=0.22, lw=0.6)
    h1, l1 = axB.get_legend_handles_labels()
    h2, l2 = axB_r.get_legend_handles_labels()
    axB.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    return cb.save_figure_triplet(fig, "fig1_coupled_wgc_bh_bounds")


def make_fig2_species_scale(m2: Dict[str, Any]) -> Dict[str, str]:
    """Figure 2: Species-scale M_new^max/M_Pl_std vs N_sp (log-log) + SM N_sp=118 comparison."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)
    fits = m2["scaling_fits"]
    series = m2["series"]
    sing = m2["spin2_singlet_and_bh_curves"]["sm_ratio"]

    # Analytic Dvali BH Compton and Spin-2 singlet unitarity curves (N_sp >= 1)
    n_sing = np.array([r["N_sp"] for r in sing if r["N_sp"] > 0], dtype=float)
    bh_m = np.array([r["bh_species_compton_M_MPl_std"] for r in sing if r["N_sp"] > 0], dtype=float)
    s2_m = np.array([r["spin2_singlet_unitarity_M_MPl_std"] for r in sing if r["N_sp"] > 0], dtype=float)
    axA.loglog(n_sing, bh_m, "k--", lw=1.8, label="Dvali BH Compton sqrt(pi/N) (p=0.500)")
    axA.loglog(n_sing, s2_m, color=PAL["reddish_purple"], ls="-.", lw=1.8, label="Spin-2 Singlet Unitarity (p=0.500)")

    curve_specs = [
        ("a4_socp32_sm_stdBH", "A4 SOCP32 SM-ratio", PAL["sky_blue"], "^", "-"),
        ("a4_lp48_sm_stdBH", "A4 LP48 SM-ratio", PAL["orange"], "o", "-"),
        ("a2_R8_uv_sm_stdBH", "A2 R=8 uv_only SM", PAL["bluish_green"], "s", "-"),
        ("a2_R10_irrs_sm_stdBH", "A2 R=10 ir_rs+uv SM", PAL["blue"], "D", "--"),
        ("a2_R12_irrs_sm_stdBH", "A2 R=12 ir_rs+uv SM", PAL["vermilion"], "*", "-"),
        ("a4_lp48_scalar_stdBH", "A4 LP48 Pure Scalar", "0.55", "v", ":"),
    ]
    for skey, sname, col, mk, ls in curve_specs:
        pts = [r for r in series.get(skey, []) if r["N_sp"] > 0 and r.get("M_over_MPl_std_max") is not None]
        if not pts:
            continue
        xs = np.array([r["N_sp"] for r in pts], dtype=float)
        ys = np.array([r["M_over_MPl_std_max"] for r in pts], dtype=float)
        p_exp = fits.get(skey, {}).get("p_exponent")
        lbl = f"{sname} (p={p_exp:.3f})" if p_exp else sname
        axA.loglog(xs, ys, marker=mk, ls=ls, color=col, lw=1.9, ms=5.2 if mk != "*" else 7.0, label=lbl)

    ref = m2["reference_scales_GeV"]
    m_red_ratio = ref["M_Pl_red"] / ref["M_Pl_std"]
    m_gut_ratio = ref["M_GUT"] / ref["M_Pl_std"]
    axA.axvline(118.0, color="0.3", ls=":", lw=1.3)
    axA.text(132.0, 4.2, "SM\nN=118\n(N_T=283)", fontsize=8.0, color="0.2", va="top")
    axA.axhline(m_red_ratio, color="0.45", ls="--", lw=1.0)
    axA.text(750.0, m_red_ratio * 1.16, f"M_Pl,red ({ref['M_Pl_red']:.2e} GeV)", fontsize=7.8, color="0.35")
    axA.axhline(m_gut_ratio, color="0.45", ls=":", lw=1.0)
    axA.text(320.0, m_gut_ratio * 1.18, f"M_GUT ({ref['M_GUT']:.0e} GeV)", fontsize=7.8, color="0.35")

    axA.set_xlabel("Effective Weyl Species Count N_sp")
    axA.set_ylabel("Certified UV Cutoff M_new^max / M_Pl,std")
    axA.set_title("A. Species-Scale Power Law: 4h Dispersive (p~0.23) vs p=1/2", fontweight="bold")
    axA.set_xlim(0.85, 4200.0)
    axA.set_ylim(9e-4, 12.0)
    axA.grid(True, which="both", alpha=0.22, lw=0.6)
    axA.legend(loc="lower left", bbox_to_anchor=(0.01, 0.04), frameon=True, framealpha=0.94, fontsize=7.3)

    # Panel B: SM (N_sp=118) Cutoff Budget in 10^18 GeV + Exponents
    sm_sum = m2["sm_n118_cutoff_summary"]
    order = [
        ("a2_R8_uv_sm_stdBH", "A2 R=8 uv_only", PAL["bluish_green"]),
        ("a2_R10_irrs_sm_stdBH", "A2 R=10 ir_rs+uv", PAL["blue"]),
        ("a2_R12_irrs_sm_stdBH", "A2 R=12 ir_rs+uv", PAL["vermilion"]),
        ("a4_lp48_sm_stdBH", "A4 LP48 SM", PAL["orange"]),
        ("a4_socp32_sm_stdBH", "A4 SOCP32 SM", PAL["sky_blue"]),
        ("bh_species_compton", "BH Compton sqrt(pi/118)", "0.25"),
        ("spin2_singlet_unitarity", "Spin-2 Singlet [hh,S]", PAL["reddish_purple"]),
    ]
    labels_b, vals_b, cols_b, p_ann = [], [], [], []
    for k, lbl, col in order:
        if k not in sm_sum:
            continue
        labels_b.append(lbl)
        vals_b.append(sm_sum[k]["M_GeV"] / 1e18)
        cols_b.append(col)
        p_val = fits.get(k, {}).get("p_exponent")
        p_tail = fits.get(k, {}).get("p_tail_Nge50")
        txt = f"{vals_b[-1]:.2f}"
        if p_val is not None:
            txt += f"  (p={p_val:.3f}" + (f", tail {p_tail:.2f})" if p_tail and abs(p_tail - p_val) > 0.01 else ")")
        p_ann.append(txt)

    y_pos = np.arange(len(labels_b))
    bars = axB.barh(y_pos, vals_b, color=cols_b, alpha=0.88, edgecolor="black", linewidth=0.6, height=0.62)
    axB.axvline(ref["M_Pl_red"] / 1e18, color="0.3", ls="--", lw=1.3, label="M_Pl,red = 2.44e18 GeV")
    axB.axvline(ref["M_GUT"] / 1e18, color=PAL["vermilion"], ls=":", lw=1.5, label="M_GUT = 0.02e18 GeV")
    for bar, txt in zip(bars, p_ann):
        w = bar.get_width()
        axB.text(w + 0.12, bar.get_y() + bar.get_height() / 2, txt, va="center", ha="left", fontsize=7.9)
    axB.set_yticks(y_pos)
    axB.set_yticklabels(labels_b, fontsize=8.8)
    axB.invert_yaxis()
    axB.set_xlim(0.0, max(vals_b) * 1.45)
    axB.set_xlabel("Certified SM (N_sp=118) Cutoff M_new^max (10^18 GeV)")
    axB.set_title("B. Standard Model (N_sp=118) UV Cutoff Hierarchy", fontweight="bold")
    axB.grid(axis="x", alpha=0.22, lw=0.6)
    axB.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)

    return cb.save_figure_triplet(fig, "fig2_sm_species_scale_scaling")


def make_fig3_moonshot2_gauge(m3: Dict[str, Any]) -> Dict[str, str]:
    """Figure 3: Moonshot 2 non-10D window shrinkage vs eta_g and 3x3+4h inclusion summary."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)

    # Panel A: Continuous shrinkage under Regge-saturated mixing eta_g
    wc = m3["window_curves"]
    het_pts = wc["Heterotic_plus_cg_gS24_sat"]
    bos_pts = wc["Bosonic_h0.5_S24_gS24_max_a3_sat"]
    etas = np.array([r["eta_g"] for r in het_pts], dtype=float)
    cg_num = np.array([r["cg_max"] for r in het_pts], dtype=float)
    cg_ana = np.array([r["analytic_schur_envelope"] for r in het_pts], dtype=float)
    a3_bos = np.array([r["a3_max"] for r in bos_pts], dtype=float)

    axA.plot(etas, cg_num, "o-", color=PAL["blue"], lw=2.0, ms=5.0, label="Heterotic + cg gS24: max cg (3x3 SDP)")
    axA.plot(etas, cg_ana, "--", color=PAL["sky_blue"], lw=1.6, label="Piecewise Schur envelope (n=4 & n=2)")
    axA_r = axA.twinx()
    axA_r.plot(etas, a3_bos, "s-", color=PAL["orange"], lw=2.0, ms=5.0, label="Bosonic(h=0.5)+0.5 S24: max |a3| (right)")
    axA_r.axhline(0.65, color=PAL["vermilion"], ls=":", lw=1.2, label="Flagship parity-split a3 = 0.65")
    axA_r.set_ylabel("Max Allowed Spin-3 Coupling |a3| (Bosonic Window)", color=PAL["orange"])
    axA_r.tick_params(axis="y", labelcolor=PAL["orange"])
    axA_r.spines["right"].set_visible(True)
    axA_r.set_ylim(-0.04, 0.96)

    eta_u1 = m3_mod.ETA_TYPEI_U1_LOOP
    eta_sm = m3_mod.ETA_SM_NV12_PERT
    axA.axvline(eta_u1, color="0.4", ls="--", lw=1.1)
    axA.axvline(eta_sm, color=PAL["bluish_green"], ls="-.", lw=1.3)
    axA.annotate(f"Perturb. U(1) ({eta_u1:.0e})\n& SM N_V=12 ({eta_sm:.3f})",
                 xy=(eta_sm, 1.55), xytext=(0.11, 1.48), fontsize=7.8, color=PAL["bluish_green"],
                 arrowprops={"arrowstyle": "->", "color": PAL["bluish_green"], "lw": 1.0})
    axA.annotate("Daughter (4,4) ->\nRegge (2,4) crossover\nat eta_* = 0.957",
                 xy=(0.957, 2.82), xytext=(0.34, 1.84), fontsize=7.9, color=PAL["blue"], ha="center",
                 arrowprops={"arrowstyle": "->", "color": PAL["blue"], "lw": 1.0})

    axA.set_xlabel(r"Regge Saturation Fraction eta_g = |c_hg| / sqrt(c_hh c_gg)")
    axA.set_ylabel("Max Allowed Mixed Coupling |cg| (Heterotic)", color=PAL["blue"])
    axA.set_title("A. Non-10D Window Shrinkage Under Mixed Positivity", fontweight="bold")
    axA.set_xlim(-0.02, 1.03)
    axA.set_ylim(-0.1, 3.25)
    axA.grid(alpha=0.22, lw=0.6)
    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axA_r.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="lower left", frameon=True, framealpha=0.94, fontsize=7.4)

    # Panel B: Model Audit Thresholds across all 10 Moonshot 2 models + Dispersive 3x3+4h note
    audits = m3["model_audits"]
    short_names = [
        ("TypeII_VS", "Type II VS (control)"),
        ("VS_plus_1.5_S24", "VS + 1.5 S24"),
        ("VS_plus_5.0_H3", "VS + 5.0 H3"),
        ("VS_plus_5.0_H3_parity_split_allplus", "VS + 5.0 H3 (split)"),
        ("Heterotic_plus_1.5_S24_parity_split", "Het + 1.5 S24 (split)"),
        ("Heterotic_plus_0.2_gS24_a3_0", "Het + 0.2 gS24"),
        ("Bosonic_parity_even_a3_0.7", "Bosonic (even a3=0.7)"),
        ("Bosonic_plus_1.0_S24_a3_0.7", "Bosonic + 1.0 S24"),
        ("Bosonic_plus_0.5_S24_and_0.5_gS24_a3_0.7", "Bosonic + 0.5 S24 + 0.5 gS24"),
        ("Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65", "Bosonic (split a3=0.65)"),
    ]
    by_name = {r["name"]: r for r in audits}
    y_i = np.arange(len(short_names))
    lams = [by_name[k]["lambda_crit_fixed_het"] for k, _ in short_names]
    etas_c = [by_name[k]["eta_crit_regge_sat"] for k, _ in short_names]

    h = 0.34
    axB.barh(y_i - h / 2, lams, height=h, color=PAL["vermilion"], edgecolor="black", lw=0.5, label="Fixed-Het mixing crit. lam_g")
    axB.barh(y_i + h / 2, etas_c, height=h, color=PAL["bluish_green"], edgecolor="black", lw=0.5, label="Regge-sat mixing crit. eta_g")
    axB.axvline(eta_sm, color="0.3", ls="--", lw=1.1, label=f"Perturbative SM ({eta_sm:.3f})")
    axB.set_yticks(y_i)
    axB.set_yticklabels([s for _, s in short_names], fontsize=8.3)
    axB.set_ylim(len(short_names) + 1.35, -1.75)
    axB.set_xlim(0.0, 1.15)
    axB.set_xlabel("Critical Coupling Threshold for 3x3 Partial-Wave Exclusion")
    axB.set_title("B. Moonshot 2 Gauge Survival & 3x3+4h Dispersive Checks", fontweight="bold")
    axB.grid(axis="x", alpha=0.22, lw=0.6)
    axB.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.5)
    n_disp = len(m3["dispersive_3x3_plus_4h_checks"])
    axB.text(0.55, -1.10, f"Dispersive 3x3+B2_4h & A2 4h ({n_disp}/{n_disp} models): |c_RF2|<=0.5 Feas; c_RF2=5.0 Farkas-Excl.",
             fontsize=7.6, va="center", ha="center",
             bbox={"boxstyle": "round,pad=0.32", "fc": "#f8f9fa", "ec": "0.65"})

    return cb.save_figure_triplet(fig, "fig3_moonshot2_gauge_survival")


def make_fig4_dashboard(m1: Dict[str, Any], m2: Dict[str, Any], m3: Dict[str, Any]) -> Dict[str, str]:
    """Figure 4: Verification dashboard of primal-dual gaps (<1e-8) & Farkas certificates."""
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.2, 4.9), constrained_layout=True)

    # Panel A: Primal-dual gaps across all 3 missions
    gaps_m1: List[float] = []
    for r in m1["positive_controls"]["projective_2203"]:
        gaps_m1.extend([r["beta_free"]["rel_dual_gap"], r["beta_zero"]["rel_dual_gap"]])
    gaps_m1.extend(float(c["rel_dual_gap"]) for c in m1["positive_controls"]["coupled_controls"])
    for w in m1["wgc_sweeps"]:
        if w["feasible"]:
            gaps_m1.extend(float(v) for v in w["rel_dual_gaps"].values())
    for sl in m1["boundary_2d_slices"]:
        gaps_m1.extend(float(p["rel_dual_gap"]) for p in sl["curve"])
    gaps_m1.extend(float(c["max_rel_dual_gap"]) for c in m1["convergence_and_4x4_checks"])

    gaps_m2: List[float] = []
    for k in ("pure_gr_a2_r8", "pure_gr_a4_lp48"):
        fi = m2["positive_controls"][k].get("feas_info") or {}
        if fi.get("rel_dual_gap") is not None:
            gaps_m2.append(float(fi["rel_dual_gap"]))
    for srows in m2["series"].values():
        for r in srows:
            fi = r.get("feas_info") or {}
            if fi.get("rel_dual_gap") is not None:
                gaps_m2.append(float(fi["rel_dual_gap"]))

    gaps_m3: List[float] = []
    for mod in m3["dispersive_3x3_plus_4h_checks"]:
        for krow in mod["results"]:
            for kname, res in krow.items():
                if kname != "k2" and isinstance(res, dict) and res.get("feasible"):
                    gaps_m3.append(float(res["rel_dual_gap"]))

    groups = [
        ("Mission 1\nWGC 3x3+4h", gaps_m1, PAL["blue"]),
        ("Mission 2\nSM Species LP/SOCP", gaps_m2, PAL["bluish_green"]),
        ("Mission 3\nMoonshot2 3x3+4h", gaps_m3, PAL["orange"]),
    ]
    rng = np.random.default_rng(7)
    for idx, (gname, vals, col) in enumerate(groups):
        arr = np.maximum(np.asarray(vals, dtype=float), 1e-16)
        xj = idx + rng.uniform(-0.18, 0.18, size=len(arr))
        axA.scatter(xj, arr, s=18, alpha=0.65, color=col, edgecolors="none",
                    label=f"{gname.replace(chr(10), ' ')} (n={len(arr)}, max={max(vals):.2e})")
        axA.hlines(np.max(arr), idx - 0.25, idx + 0.25, color="black", lw=1.6)

    axA.axhline(1e-8, color=PAL["vermilion"], ls="--", lw=1.8, label="Strict Gate (rel_dual_gap < 1e-8)")
    axA.set_yscale("log")
    axA.set_xticks([0, 1, 2])
    axA.set_xticklabels([g[0] for g in groups], fontsize=9.2)
    axA.set_ylabel("Unscaled Relative Primal-Dual Gap")
    axA.set_title("A. Dual Optimality Gap Audit Across All Solves", fontweight="bold")
    axA.set_ylim(5e-17, 5e-7)
    axA.grid(True, axis="y", which="both", alpha=0.22, lw=0.6)
    axA.legend(loc="upper right", bbox_to_anchor=(0.99, 0.90), frameon=True, framealpha=0.95, fontsize=7.5)

    # Panel B: Farkas Certificate Precision across Mission 1 & Mission 3 SDP exclusions
    fk_m1_k2 = [c["farkas"] for c in m1["infeasible_certificates"]]
    fk_m1_cut = [m1["k2_cutoffs"]["no_bh"]["infeasible_cert"]["farkas"], m1["k2_cutoffs"]["bh"]["infeasible_cert"]["farkas"]]
    fk_m3 = []
    for mod in m3["dispersive_3x3_plus_4h_checks"]:
        for krow in mod["results"]:
            fk = krow["het_gauge_cRF5.0"].get("farkas")
            if fk:
                fk_m3.append(fk)

    for lbl, fks, col, mk in (
        ("Mission 1 k2 >= 0.75 (n=60)", fk_m1_k2, PAL["blue"], "o"),
        ("Mission 1 k2_max wall (n=2)", fk_m1_cut, PAL["vermilion"], "D"),
        ("Mission 3 c_RF2=5.0 (n=14)", fk_m3, PAL["orange"], "s"),
    ):
        xs = np.maximum([abs(f["rel_b_dot_z"]) for f in fks], 1e-16)
        ys = np.maximum([abs(f["rel_AT_z"]) for f in fks], 1e-16)
        axB.loglog(xs, ys, marker=mk, ls="none", ms=5.2, color=col, alpha=0.82, label=lbl)

    axB.axhline(1e-10, color="0.35", ls="--", lw=1.2, label="Dual residual tolerance (1e-10)")
    axB.set_xlabel("Relative Exclusion Margin |b . z| / (||b|| ||z||)")
    axB.set_ylabel("Dual Feasibility Residual ||A^T z||_inf")
    axB.set_title("B. Unscaled Conic Farkas Certificates (SDP Exclusions)", fontweight="bold")
    axB.set_xlim(2e-9, 8e-2)
    axB.set_ylim(1e-16, 1e-9)
    axB.grid(True, which="both", alpha=0.22, lw=0.6)
    axB.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.8)
    pv_max = max(abs(v["rel_err"]) for v in m2["positive_controls"]["parseval"].values())
    axB.text(0.04, 0.10,
             f"Mission 2 LP/SOCP Farkas: {m2['n_farkas_certified_thresholds']} verified\n"
             f"Parseval (1:3:12) err <= {pv_max:.2e}\n"
             f"Heterotic Rank-1 CS err = {m3['positive_controls']['heterotic_n1_to_20_rank1_cs_max_err']:.1e}",
             transform=axB.transAxes, fontsize=7.9, va="bottom",
             bbox={"boxstyle": "round,pad=0.35", "fc": "#f8f9fa", "ec": "0.65"})

    return cb.save_figure_triplet(fig, "fig4_verification_dashboard")


def main() -> None:
    _setup_style()
    m1 = cb.load_json(cb.OUT_DIR / "mission1_wgc_bounds.json")
    m2 = cb.load_json(cb.OUT_DIR / "mission2_species_scale.json")
    m3 = cb.load_json(cb.OUT_DIR / "mission3_moonshot2_gauge.json")

    audit = {
        "fig1": make_fig1_coupled_wgc(m1),
        "fig2": make_fig2_species_scale(m2),
        "fig3": make_fig3_moonshot2_gauge(m3),
        "fig4": make_fig4_dashboard(m1, m2, m3),
    }
    cb.save_json_strict(cb.OUT_DIR / "figures_font_audit.json", audit)
    for k, v in audit.items():
        print(f"Saved {k}: fonts={v['pdf_fonts']} -> {v['png']}")


if __name__ == "__main__":
    main()
