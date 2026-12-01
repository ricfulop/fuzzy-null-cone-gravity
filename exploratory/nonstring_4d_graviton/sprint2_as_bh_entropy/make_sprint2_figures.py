#!/usr/bin/env python3
"""Generate 4 publication-quality multi-panel figures (300 dpi, Arial-only PNG/PDF/SVG) for Front 3."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib.pyplot as plt
import numpy as np

import common_sprint2 as cs

PAL: Dict[str, str] = {
    "orange": "#E69F00",
    "skyblue": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "red": "#D55E00",
    "purple": "#CC79A7",
    "black": "#000000",
    "grey": "#666666",
}


def _load_json(name: str) -> Dict[str, Any]:
    with open(cs.OUT_DIR / name) as f:
        return json.load(f)


def make_fig1_as_idg_scorecard(pa: Dict[str, Any]) -> None:
    """Figure 1: 24-model 5-gate scorecard (a) and Regge vs Shapiro causality plane (b)."""
    cs.apply_arial_pub_style()
    pal = PAL

    models = pa["models"]
    # Order concisely from positive controls -> negative controls -> AS/IDG
    labels = [
        m["name"]
        .replace("_lam0.05", "")
        .replace("_full_dressed_p2_cC1_cW1", "_full")
        .replace("_weyl_contact_only_p2_cC1_cW1", "_weyl")
        .replace("_sigma2_sym_p1_cC1_cW1", "_sig2")
        for m in models
    ]

    cols = [
        "G(i) EFT\nIsland",
        "G(ii-a)\nUHP Anal.",
        "G(ii-b)\nRegge <2",
        "G(iii-a)\nNo Ghost\n& Im>=0",
        "G(iii-b)\nShapiro\n>=0",
        "G(iii-c)\nPW<=1\nUV",
        "G(iv)\nDisp. Sum\nRule",
    ]
    mat = np.zeros((len(models), len(cols)), dtype=float)
    for idx, m in enumerate(models):
        g1 = m["gate_i"]["gate_i_pass"]
        g2a = m["gate_ii"]["analytic_in_uhp"]
        g2b = m["gate_ii"]["regge_phragmen_lindelof_pass"]
        g3a = (not m["gate_iii"]["has_real_ghost_pole"]) and m["gate_iii"]["im_nonnegative"]
        g3b = m["gate_iii"]["shapiro_causal"]
        g3c = m["gate_iii"]["pw_bounded_uv"]
        g4 = m["gate_i"]["gate_iv_pass"]
        mat[idx] = [float(g1), float(g2a), float(g2b), float(g3a), float(g3b), float(g3c), float(g4)]

    fig = plt.figure(figsize=(13.6, 8.2), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.12)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    from matplotlib.colors import ListedColormap

    cmap = ListedColormap(["#D55E00", "#009E73"])
    ax0.imshow(mat, cmap=cmap, aspect="auto", vmin=0.0, vmax=1.0, alpha=0.86)
    ax0.set_xticks(np.arange(len(cols)))
    ax0.set_xticklabels(cols, fontsize=8.5, fontweight="bold")
    ax0.set_yticks(np.arange(len(labels)))
    ax0.set_yticklabels(labels, fontsize=8.0)
    ax0.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False)
    for r in range(len(models)):
        for c in range(len(cols)):
            ok = mat[r, c] > 0.5
            ax0.text(c, r, "PASS" if ok else "FAIL", ha="center", va="center", color="white", fontsize=6.8, fontweight="bold")
        if r in (0, 3, 6, 9, 13, 19):
            ax0.axhline(r + 0.5, color="white", lw=1.8)
    ax0.set_title("(a) Five-Gate Causality & Bootstrap Scorecard (24 Models)", fontsize=10.5, fontweight="bold", pad=12)

    # Panel (b): Regge growth exponent vs min Shapiro phase shift (log-compressed)
    cat_style = {
        "control_pos": (pal["green"], "o", "Pos. Control (VS / 1-loop)"),
        "control_neg": (pal["grey"], "s", "Neg. Control (GR / Stelle)"),
        "as_dkrs": (pal["orange"], "^", "AS DKRS (2007.00733)"),
        "as_pade_rg": (pal["blue"], "D", "AS RG / Pade"),
        "as_lw_fakeon": (pal["purple"], "v", "AS Lee-Wick / Fakeon"),
        "as_platania_frg": (pal["red"], "P", "AS Platania-Wetterich / D3"),
        "idg": (pal["skyblue"], "X", "Ghost-Free IDG / Tomboulis"),
    }
    plotted = set()
    for m in models:
        cat = m["category"]
        col, mk, leg_lbl = cat_style.get(cat, ("black", "o", cat))
        alp = m["gate_ii"]["max_log_growth_exponent"]
        if (not math.isfinite(alp)) or alp > 12.0:
            alp_plot = 6.5  # clipped display ceiling for exponential/IDG blowup
        else:
            alp_plot = min(6.2, float(alp))
        sh = float(m["gate_iii"]["min_shapiro_delta"])
        # Symmetric log map for Shapiro: sign(x) * log10(1 + |x|/1e-3)
        sh_sym = math.copysign(math.log10(1.0 + abs(sh) / 1e-3), sh)
        lbl = leg_lbl if cat not in plotted else None
        plotted.add(cat)
        ax1.scatter(alp_plot, sh_sym, c=col, marker=mk, s=75, edgecolor="black", linewidth=0.7, label=lbl, zorder=4)
        if m["name"] == "VS_typeII":
            ax1.annotate("VS_typeII", (alp_plot, sh_sym), xytext=(-52, 16), textcoords="offset points",
                         fontsize=7.8, fontweight="bold", arrowprops=dict(arrowstyle="->", lw=0.8, color="black"))
        elif m["name"] == "AS_PlataniaWetterich_Z0.65":
            ax1.annotate("AS_PlataniaWetterich_Z0.65", (alp_plot, sh_sym), xytext=(7, -9), textcoords="offset points", fontsize=7.2)
        elif m["name"] == "IDG_exp_n2_M1":
            ax1.annotate("IDG_exp_n2_M1", (alp_plot, sh_sym), xytext=(-80, 9), textcoords="offset points", fontsize=7.2)
        elif m["name"] in ("DKRS_tanh_full_dressed_p2_cC1_cW1", "AS_Fakeon_M1_gam0.25", "AS_Fehre_D3_FRG_spectral"):
            short_n = m["name"].split("_p2")[0].replace("_lam0.05", "")
            ax1.annotate(short_n, (alp_plot, sh_sym), xytext=(6, 4), textcoords="offset points", fontsize=7.2)

    ax1.axvline(2.0, color=pal["red"], ls="--", lw=1.4, label=r"Regge / P-L bound $\alpha_{\max} = 2$")
    ax1.axhline(0.0, color="black", ls=":", lw=1.2, label=r"Shapiro delay $\delta_{\min} = 0$")
    ax1.set_xlim(-0.3, 7.0)
    ax1.set_ylim(-4.2, 13.5)
    ax1.fill_between([-0.3, 2.0], 0.0, 13.5, color=pal["green"], alpha=0.07)
    ax1.set_xlabel(r"Asymptotic Complex-Ray Exponent $\alpha_{\mathrm{eff}}$ (clipped at 6.5 for $\infty$-blowup)", fontsize=9.5)
    ax1.set_ylabel(r"Min. Shapiro Phase Shift $\mathrm{sgn}(\delta)\,\log_{10}(1 + |\delta|/10^{-3})$", fontsize=9.5)
    ax1.set_title("(b) Regge / Phragmen-Lindelof Growth vs. Shapiro Causality", fontsize=10.5, fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", fontsize=7.3, framealpha=0.92)

    res = cs.save_figure_triplet(fig, "fig1_as_idg_causality_scorecard")
    print("Fig 1:", res["font_audit"])
    plt.close(fig)


def make_fig2_as_islands_and_gate_v(pa: Dict[str, Any]) -> None:
    """Figure 2: Non-SUSY EFT islands (a), 2-pt Stieltjes obstruction (b), and Gate (v) minimum violations (c)."""
    cs.apply_arial_pub_style()
    pal = PAL

    fig = plt.figure(figsize=(14.6, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, wspace=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # Panel (a): (|a_3|, g_0) Attack 1 R=10 curves + R=12 corners
    c10 = pa["attack1_and_4_islands"]["corners_r10"]
    c12 = pa["attack1_and_4_islands"]["corners_r12"]
    for corner, col, ls in (("std", pal["blue"], "-"), ("pg_gap4", pal["orange"], "--"), ("no_j0", pal["red"], "-.")):
        pts = c10[corner]["g0_vs_a3_curve"]
        if pts:
            xs = [p["a3"] for p in pts] + [c10[corner]["a3_max"]]
            ys = [p["g0_max"] for p in pts] + [0.0]
            ax0.plot(xs, ys, color=col, ls=ls, lw=2.0, label=f"{corner} (R=10; R=12 g0<={c12[corner]['g0_max']:.1f})")
        else:
            a3_m = float(c12[corner]["a3_max"])
            g0_m = float(c12[corner]["g0_max"])
            ax0.plot([0.0, a3_m, a3_m], [g0_m, g0_m, 0.0], color=col, ls=ls, lw=1.7,
                     label=f"{corner} R=12 box (g0<={g0_m:.1f}, |a3|<={a3_m:.2f})")
    # Overlay Type II Virasoro-Shapiro + AS models
    vs_m = next(m for m in pa["models"] if m["name"] == "VS_typeII")
    ax0.scatter([abs(vs_m["eft"]["a3"])], [vs_m["eft"]["g0"]], c=pal["green"], s=110, marker="*", edgecolor="black", zorder=6, label="VS Type II (passes all 5 gates)")
    dk_m = next(m for m in pa["models"] if m["name"].startswith("DKRS_tanh_full"))
    ax0.scatter([abs(dk_m["eft"]["a3"])], [dk_m["eft"]["g0"]], c=pal["orange"], s=65, marker="^", edgecolor="black", zorder=5, label="DKRS / Pade / IDG (fail G2/G4)")
    ax0.set_xlabel(r"$|a_3|$ (R$^3$ coupling)", fontsize=9.5)
    ax0.set_ylabel(r"$g_0 = g_4 / (8\pi G_N)$", fontsize=9.5)
    ax0.set_xlim(-0.08, 3.2)
    ax0.set_ylim(-1.0, 38.0)
    ax0.grid(True, alpha=0.25)
    ax0.legend(loc="upper right", fontsize=7.0, framealpha=0.93)
    ax0.set_title("(a) 4D Non-SUSY EFT Islands (R=10/12)", fontsize=10.5, fontweight="bold")

    # Panel (b): 2-pt Spin-2 Stieltjes Sum Rule |Q^2 G_2(-Q^2)| at Q^2 = 10^4
    st_dict = pa["gate_v_optimization"]["stieltjes_2pt_obstruction"]
    model_by_name = {m["name"]: m for m in pa["models"]}
    st_names = list(st_dict.keys())
    st_vals = [min(5.0, max(1e-4, float(st_dict[k]["abs_Q2_G2_at_Q2_1e4"]))) for k in st_names]
    st_cols = []
    for k in st_names:
        if st_dict[k]["has_real_ghost"]:
            st_cols.append(pal["grey"])
        elif st_dict[k]["has_uhp_or_nonanalytic"]:
            st_cols.append(pal["red"])
        elif not model_by_name[k]["gate_iii"]["im_nonnegative"]:
            st_cols.append(pal["purple"])
        else:
            st_cols.append(pal["green"])
    short_st = [n.replace("AS_", "").replace("IDG_", "").replace("_p2_cC1_cW1", "").replace("_M1", "").replace("_gstar1", "") for n in st_names]
    y_pos = np.arange(len(st_names))
    ax1.barh(y_pos, st_vals, color=st_cols, edgecolor="black", linewidth=0.5, alpha=0.88)
    ax1.axvline(1.0, color="black", ls="--", lw=1.4)
    from matplotlib.patches import Patch
    legend_b = [
        Patch(facecolor=pal["green"], edgecolor="black", label=r"Clean ($\rho \geq 0, |Q^2 G_2| \geq 1$)"),
        Patch(facecolor=pal["purple"], edgecolor="black", label=r"Ghost branch cut ($\mathrm{Im}\,a_J < 0$)"),
        Patch(facecolor=pal["grey"], edgecolor="black", label="Real ghost pole"),
        Patch(facecolor=pal["red"], edgecolor="black", label="UHP pole / non-analytic / ess. inf"),
    ]
    ax1.set_xscale("log")
    ax1.set_xlim(8e-5, 16.0)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(short_st, fontsize=6.8)
    ax1.set_xlabel(r"$|Q^2 G_2(-Q^2)|$ at $Q^2 = 10^4$ (UV Softening $< 1$)", fontsize=9.0)
    ax1.set_title("(b) Stieltjes 2-Pt Propagator Obstruction", fontsize=10.5, fontweight="bold")
    ax1.grid(True, axis="x", alpha=0.25)
    ax1.legend(handles=legend_b, loc="upper left", fontsize=6.4, framealpha=0.92)

    # Panel (c): Gate (v) DE Minimum Violation Decomposition across AS & IDG parameter families
    fams = pa["gate_v_optimization"]["families"]
    fam_keys = list(fams.keys())
    fam_labels = ["DKRS\ntanh", "Pade\n[1/2]", "Lee-Wick\nPoles", "Platania-\nWetterich", "IDG\nexp(Box^n)"]
    comps = [
        ("pen_uhp", "UHP / Cut", pal["red"]),
        ("pen_regge", "Regge / P-L (cap 3.5)", pal["orange"]),
        ("pen_disp", "Disp. Deficit", pal["blue"]),
        ("pen_shap", "Shapiro < 0", pal["purple"]),
        ("pen_pw", "PW Unitarity", pal["skyblue"]),
    ]
    x_f = np.arange(len(fam_keys))
    bottom = np.zeros(len(fam_keys))
    for ck, clbl, ccol in comps:
        vals = np.array([min(3.5, float(fams[fk].get(ck, 0.0))) for fk in fam_keys])
        ax2.bar(x_f, vals, bottom=bottom, color=ccol, edgecolor="black", linewidth=0.5, label=clbl, width=0.58)
        bottom += vals
    for i, fk in enumerate(fam_keys):
        tot_v = float(fams[fk]["total_violation"])
        tag = f"{tot_v:.2f}*" if float(fams[fk].get("pen_regge", 0.0)) > 3.5 else f"{tot_v:.2f}"
        ax2.text(i, bottom[i] + 0.12, tag, ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(x_f)
    ax2.set_xticklabels(fam_labels, fontsize=8.0)
    ax2.set_ylim(0.0, max(bottom) * 1.22)
    ax2.set_ylabel(r"Min. Joint Violation $\Phi_{\min}$ (0 = Survives)", fontsize=9.5)
    ax2.set_title("(c) Gate (v) Global Optimization Lower Bounds", fontsize=10.5, fontweight="bold")
    ax2.grid(True, axis="y", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=6.8, framealpha=0.92)

    res = cs.save_figure_triplet(fig, "fig2_as_islands_and_gate_v_obstruction")
    print("Fig 2:", res["font_audit"])
    plt.close(fig)


def make_fig3_bh_entropy_ceiling(pb1: Dict[str, Any], pb1_s: Dict[str, Any], p_fk: Dict[str, Any]) -> None:
    """Figure 3: Farkas-certified M_new/M_Pl ceilings (a), 2->N_BH pure-gravity map (b), and island shift (c)."""
    cs.apply_arial_pub_style()
    pal = PAL

    fig = plt.figure(figsize=(14.2, 4.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, wspace=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    # Panel (a): M_new / M_Pl_std <= C_max(beta) across eikonal models & zero-greyzone + R convergence
    betas = [x["beta"] for x in pb1["ceilings_nogrey_rbeta"]]
    y_full_ng = [x["no_grey_b2.0_j20_lp"]["m_over_mpl_std_max"] for x in pb1["ceilings_nogrey_rbeta"]]
    y_rs_r3 = [x["r_min_3_lp"]["m_over_mpl_std_max"] for x in pb1_s["ir_rs_plus_uv"]["by_beta"]]
    y_rs_ng = [x["nogrey_b2j20_lp"]["m_over_mpl_std_max"] for x in pb1_s["ir_rs_plus_uv"]["by_beta"]]
    y_rs_sdp = [x["nogrey_b2j20_sdp"]["m_over_mpl_std_max"] for x in pb1_s["ir_rs_plus_uv"]["by_beta"]]
    y_uv_ng = [x["nogrey_b2j20_lp"]["m_over_mpl_std_max"] for x in pb1_s["uv_only"]["by_beta"]]

    ax0.plot(betas, y_full_ng, "o-", color=pal["blue"], lw=2.0, label="ir_full_plus_uv (No-greyzone LP)")
    ax0.plot(betas, y_rs_r3, "s--", color=pal["orange"], lw=1.8, label="ir_rs_plus_uv (r_min=3.0 greyzone + BH)")
    ax0.plot(betas, y_rs_ng, "^-", color=pal["red"], lw=2.0, label="ir_rs_plus_uv (No-greyzone LP)")
    ax0.plot(betas, y_rs_sdp, "v:", color=pal["purple"], lw=1.8, label="ir_rs_plus_uv (No-greyzone 2x2 SDP)")
    ax0.plot(betas, y_uv_ng, "D-", color=pal["green"], lw=2.0, label="uv_only (No-greyzone LP)")
    ax0.axhline(pb1_s["ir_rs_plus_uv"]["baseline_r3_lp"]["m_over_mpl_std_max"], color=pal["orange"], ls=":", alpha=0.6, label="ir_rs baseline (rho<=2)")
    ax0.axhline(1.0, color="black", ls="--", lw=1.1, label=r"$M_{\mathrm{new}} = M_{\mathrm{Pl,std}}$")

    # Annotate R=8 -> 10 -> 12 convergence at beta=0.84
    r12_v = p_fk["r12_refined_bisect"]["ir_rs_plus_uv"]["m_over_mpl_std_max"]
    ax0.scatter([0.84, 0.84], [0.8387, r12_v], c=["#111111", "#882255"], marker="*", s=95, zorder=6)
    ax0.annotate(f"R=10: 0.839\nR=12: {r12_v:.3f}", xy=(0.84, r12_v), xytext=(0.56, 0.64),
                 arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=7.5, fontweight="bold")
    ax0.set_xlabel(r"BH Disk Radius Fraction $\beta = b_{\mathrm{BH}} / R_S(s)$", fontsize=9.5)
    ax0.set_ylabel(r"Max Allowed $M_{\mathrm{new}} / M_{\mathrm{Pl,std}}$ (Farkas-Certified)", fontsize=9.5)
    ax0.set_xlim(0.45, 1.05)
    ax0.set_ylim(0.2, 3.0)
    ax0.grid(True, alpha=0.25)
    ax0.legend(loc="upper right", fontsize=6.6, framealpha=0.92)
    ax0.set_title("(a) Farkas Scale Ceilings Under BH Entropy", fontsize=10.5, fontweight="bold")

    # Panel (b): Pure-Gravity 2 -> N_BH Self-Completion Map (g_0 bounds vs E_min/M_Pl_std, M_new = E_min)
    pg_full_grey = [r for r in pb1["pure_gravity_checks"] if r["convention"] == "MPl_std" and r["geom_tag"] == "rmin3_grey"]
    pg_rs_ng = [r for r in pb1_s["pure_gravity_ir_rs_nogrey"] if r["convention"] == "MPl_std"]
    ex_fg = [r["E_min_over_MPl"] for r in pg_full_grey if r["with_small_b_disc_bins"]["feasible"]]
    gy_fg = [r["with_small_b_disc_bins"]["g0"] for r in pg_full_grey if r["with_small_b_disc_bins"]["feasible"]]

    ex_rn_f = [r["E_min_over_MPl"] for r in pg_rs_ng if r["result"]["feasible"]]
    gy_rn_f = [r["result"]["g0"] for r in pg_rs_ng if r["result"]["feasible"]]
    ex_rn_i = [r["E_min_over_MPl"] for r in pg_rs_ng if not r["result"]["feasible"]]

    ax1.plot(ex_fg, gy_fg, "o-", color=pal["blue"], lw=1.8, label=r"ir_full + 3R_S greyzone (g0_max)")
    ax1.plot(ex_rn_f, gy_rn_f, "s-", color=pal["green"], lw=2.0, label=r"ir_rs no-greyzone (feasible $E_{\min} < M_{\mathrm{Pl,std}}$)")
    for xi in ex_rn_i:
        ax1.axvline(xi, color=pal["red"], alpha=0.14, lw=8)
    ax1.scatter(ex_rn_i, [2.0] * len(ex_rn_i), c=pal["red"], marker="x", s=70, lw=2.0, zorder=6,
                label=r"Farkas INFEASIBLE (ir_rs no-grey & strict BH)")
    ax1.axvspan(0.95, 8.5, color=pal["red"], alpha=0.07)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    from matplotlib.ticker import NullFormatter
    ax1.set_xticks([0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0])
    ax1.set_xticklabels(["0.25", "0.5", "1", "2", "3", "5", "8"], fontsize=8.5)
    ax1.xaxis.set_minor_formatter(NullFormatter())
    ax1.set_xlim(0.2, 9.5)
    ax1.set_ylim(1.0, 800.0)
    ax1.set_xlabel(r"BH Threshold $E_{\min} / M_{\mathrm{Pl,std}}$ ($M_{\mathrm{new}} = E_{\min}$)", fontsize=9.5)
    ax1.set_ylabel(r"Max Allowed $g_0$ (or Infeasible Wall)", fontsize=9.5)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", fontsize=6.8, framealpha=0.92)
    ax1.set_title(r"(b) $2 \to N_{\mathrm{BH}}$ Pure-Gravity Self-Completion Test", fontsize=10.5, fontweight="bold")

    # Panel (c): Island Bounds (g0_max and a3_max) across G_N = lambda_Pl in [0.005, 0.14]
    isl = pb1["island_sweep"]
    m_std_i = [r["M_over_MPl_std"] for r in isl]
    g0_base = [r["baseline"]["lp_g0_max"] for r in isl]
    g0_bh_lp = [r["bh_ent"]["lp_g0_max"] for r in isl]
    g0_bh_sdp = [r["bh_ent"]["sdp_g0_max"] for r in isl]
    a3_bh_sdp = [r["bh_ent"]["sdp_a3_lin_max"] for r in isl]
    a3_base_lp = [math.sqrt(r["baseline"]["lp_a3sq_max"]) for r in isl]

    ax2.plot(m_std_i, g0_base, "o--", color=pal["grey"], lw=1.8, label=r"$g_0^{\max}$ Baseline ($\rho \leq 2$)")
    ax2.plot(m_std_i, g0_bh_lp, "s-", color=pal["blue"], lw=2.0, label=r"$g_0^{\max}$ BH Entropy (LP)")
    ax2.plot(m_std_i, g0_bh_sdp, "^:", color=pal["orange"], lw=2.0, label=r"$g_0^{\max}$ BH Entropy ($2\times 2$ SDP)")
    ax2.set_ylim(140.0, 455.0)
    ax2.set_xlabel(r"$M_{\mathrm{new}} / M_{\mathrm{Pl,std}} = (G_N M_{\mathrm{new}}^2)^{1/2}$", fontsize=9.5)
    ax2.set_ylabel(r"Upper Bound $g_0^{\max}$", fontsize=9.5, color=pal["blue"])
    ax2_r = ax2.twinx()
    ax2_r.plot(m_std_i, a3_base_lp, "d--", color=pal["red"], alpha=0.7, lw=1.5, label=r"$((a_3^2)^{\max})^{1/2}$ Baseline")
    ax2_r.plot(m_std_i, a3_bh_sdp, "v-", color=pal["purple"], lw=1.8, label=r"$a_3^{\max}$ BH ($2\times 2$ SDP)")
    ax2_r.set_ylabel(r"Upper Bound $|a_3|^{\max}$", fontsize=9.5, color=pal["purple"])
    ax2.grid(True, alpha=0.25)
    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, loc="lower center", fontsize=6.2, framealpha=0.92)
    ax2.set_title(r"(c) EFT Island ($g_0, a_3$) vs. $\lambda_{\mathrm{Pl}}$ (LP & SDP)", fontsize=10.5, fontweight="bold")

    res = cs.save_figure_triplet(fig, "fig3_bh_entropy_pure_gravity_ceiling")
    print("Fig 3:", res["font_audit"])
    plt.close(fig)


def make_fig4_nonproj_zebra_dissolution(pb2: Dict[str, Any]) -> None:
    """Figure 4: Non-projective 2D extremal spectrum Baseline (a) vs BH Entropy (b) and Ceilings (c)."""
    cs.apply_arial_pub_style()
    pal = PAL

    npz = np.load(cs.OUT_DIR / "part_b_nonproj_bh_spectra.npz")
    mus = npz["mus"]
    j_pp = npz["j_pp"]
    rho_base = npz["base_top_rho_pp"]
    rho_bh = npz["bh_top_rho_pp"]
    k2_btop = float(npz["k2_base_top"])
    k2_htop = float(npz["k2_bh_top"])

    # Sort mus ascending for clean pcolormesh plotting
    ord_mu = np.argsort(mus)
    mu_s = mus[ord_mu]
    rb_s = rho_base[:, ord_mu]
    rh_s = rho_bh[:, ord_mu]
    log_mu = np.log10(mu_s)

    fig = plt.figure(figsize=(14.4, 4.9), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.05, 1.0], wspace=0.14)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2])

    for ax, arr, k2_v, ttl in (
        (ax0, rb_s, k2_btop, r"(a) Baseline ($\rho \leq 2$): Zebra Disk ($k_2=" + f"{k2_btop:.2f}$)"),
        (ax1, rh_s, k2_htop, r"(b) BH Entropy ($\beta=0.84, c_{\mathrm{BH}}=0.5$): Smooth Core ($k_2=" + f"{k2_htop:.2f}$)"),
    ):
        j_bh_curve = 0.84 * (k2_v / (8.0 * math.pi)) * mu_s - 0.5
        pcm = ax.pcolormesh(log_mu, j_pp, np.nan_to_num(arr, nan=-0.1), shading="nearest", cmap="RdYlBu_r", vmin=0.0, vmax=2.0)
        ax.plot(log_mu, j_bh_curve, color="black", ls="--", lw=1.8, label=r"$b_{\mathrm{eff}}(J,\mu) = 0.84\,R_S(\mu)$")
        ax.set_ylim(-1.0, min(48.0, float(j_pp[-1])))
        ax.set_xlim(0.0, float(np.max(log_mu)))
        ax.set_xlabel(r"$\log_{10}(\mu / M^2)$", fontsize=9.5)
        ax.set_ylabel(r"Spin $J$ ($0++$ Channel $\rho_J^{++}$)", fontsize=9.5)
        ax.set_title(ttl, fontsize=9.6, fontweight="bold")
        ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)
    cb = fig.colorbar(pcm, ax=[ax0, ax1], shrink=0.88, pad=0.02)
    cb.set_label(r"Absorptive Density $\rho_J^{++}(\mu)$ in $[0, 2]$", fontsize=9.0)

    # Panel (c): M/MPl_red ceilings + BH-disk vs exterior zebra fraction drop
    b_rows = pb2["bh_ceilings_beta"]
    b_x = [0.0] + [r["beta"] for r in b_rows]
    c_48 = [pb2["baseline"]["lp48"]["M_over_MPl_red_max"]] + [r["lp48"]["M_over_MPl_red_max"] for r in b_rows]
    c_64 = [pb2["baseline"]["lp64"]["M_over_MPl_red_max"]] + [r["lp64"]["M_over_MPl_red_max"] for r in b_rows]
    c_sc = [pb2["baseline"]["socp40"]["M_over_MPl_red_max"]] + [r["socp40"]["M_over_MPl_red_max"] for r in b_rows]

    ax2.plot(b_x, c_64, "o-", color=pal["blue"], lw=2.0, label="LP Jmax=64")
    ax2.plot(b_x, c_48, "s-", color=pal["orange"], lw=2.0, label="LP Jmax=48")
    ax2.plot(b_x, c_sc, "^--", color=pal["purple"], lw=1.8, label="Coupled 2x2 SOCP Jmax=32")
    ax2.set_xticks([0.0, 0.5, 0.84, 1.0])
    ax2.set_xticklabels(["Base\n(0)", "0.50", "0.84", "1.00"], fontsize=8.0)
    ax2.set_ylim(2.44, 2.81)
    ax2.set_xlabel(r"BH Disk Radius Fraction $\beta$ (Base = No BH)", fontsize=9.5)
    ax2.set_ylabel(r"Max Cutoff $M / M_{\mathrm{Pl,red}} = (8\pi G_N M^2)^{1/2}$", fontsize=9.5, color=pal["blue"])
    ax2.grid(True, alpha=0.25)

    # Secondary axis: BH-disk vs exterior zebra fraction (bottom half y=0..1, clean separation from curves y>=2.63)
    ax2_r = ax2.twinx()
    zd = pb2["zebra_diagnostics"]
    z_in_b = zd["base_top"]["bh_disk_pp"]["frac_zebra"]
    z_in_h = zd["bh_top"]["bh_disk_pp"]["frac_zebra"]
    z_out_b = zd["base_top"]["ext_disk_pp"]["frac_zebra"]
    z_out_h = zd["bh_top"]["ext_disk_pp"]["frac_zebra"]
    ax2_r.bar([-0.04, 0.80], [z_in_b, z_in_h], width=0.08, color=pal["red"], alpha=0.45, label="BH-disk zebra frac.")
    ax2_r.bar([0.05, 0.89], [z_out_b, z_out_h], width=0.08, color=pal["green"], alpha=0.45, label="Exterior zebra frac.")
    ax2_r.set_ylim(0.0, 2.2)
    ax2_r.set_yticks([0.0, 0.5, 1.0])
    ax2_r.set_ylabel(r"Zebra Saturation Frac. ($|\rho-1|>0.4$)", fontsize=9.0, color=pal["red"])
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="center", bbox_to_anchor=(0.47, 0.45), fontsize=6.4, framealpha=0.95)
    ax2.set_title(r"(c) $M/M_{\mathrm{Pl,red}}$ Ceiling & Zebra Collapse", fontsize=10.0, fontweight="bold")

    res = cs.save_figure_triplet(fig, "fig4_nonproj_bh_ceiling_and_zebra_dissolution")
    print("Fig 4:", res["font_audit"])
    plt.close(fig)


def main() -> None:
    cs.ensure_out_dirs()
    pa = _load_json("part_a_as_idg_audit.json")
    pb1 = _load_json("part_b_eikonal_bh_entropy.json")
    pb1_s = _load_json("part_b_eikonal_bh_supplement.json")
    p_fk = _load_json("part_b_farkas_and_r12_audit.json")
    pb2 = _load_json("part_b_nonproj_bh_entropy.json")

    make_fig1_as_idg_scorecard(pa)
    make_fig2_as_islands_and_gate_v(pa)
    make_fig3_bh_entropy_ceiling(pb1, pb1_s, p_fk)
    make_fig4_nonproj_zebra_dissolution(pb2)
    print(f"All 4 publication figures (300-dpi PNG/PDF/SVG, Arial-only verified) saved in {cs.FIG_DIR}")


if __name__ == "__main__":
    main()
