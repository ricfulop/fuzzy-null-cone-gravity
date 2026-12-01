#!/usr/bin/env python3
"""Generate 4 crisp 300-dpi Arial-only publication figures (PNG+PDF+SVG) for Bridge C.

Figures:
  1. fig1_multilevel_cauchy_n2_to_n5: Prong 1A multi-level (n=3,4,5) Positive
     Control Gate, SpinCap J <= 2n-4 obstruction, and Regime-II dual L_inf bounds.
  2. fig2_3x3_gram_6pt_sdp_closure: Prong 1B 110-digit 3x3 6-point Type II Gram
     Rank-1 / Rank-2 collapse and Clarabel SDP Regimes I-A / I-B / II-A.
  3. fig3_cemz_shockwave_causality: Prong 2A CEMZ 4x4 polarization shockwave
     heatmaps and Im(s)=1.0 / FW-B eigenvalue audit across Moonshot 2 windows.
  4. fig4_bh_greyzone_and_5pt_crossing: Prong 2B+2C Attack 1 corners, pinned
     BH-entropy/Moonshot-1 ceilings, and 5-pt [12]=0 anti-holomorphic pole test.
"""

from __future__ import annotations

import json
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Rectangle

import common_bridgeC as cb


def _load_json(name: str) -> Dict[str, Any]:
    path = cb.OUT_DIR / name
    return json.loads(path.read_text(encoding="utf-8"))


def _ho_nonzero_res(rc_dict: Dict[str, Any], fam: str, lvl_str: str) -> float:
    if fam != "VS_minus_EH" and lvl_str == "1":
        return 0.0
    return float(rc_dict["ho_res_rel"][lvl_str])


def _ho_nonzero_max(rc_dict: Dict[str, Any], fam: str) -> float:
    vals = [float(rc_dict["ho_bnd_rel"]), float(rc_dict["ho_crs_rel"])]
    for k, v in rc_dict["ho_res_rel"].items():
        if fam != "VS_minus_EH" and k == "1":
            continue
        vals.append(float(v))
    return max(vals)


def make_figure1_multilevel_cauchy(d1a: Dict[str, Any]) -> Dict[str, Any]:
    cb.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.3), gridspec_kw={"width_ratios": [1.26, 1.0]})

    # Panel A: n_exact=5 Held-Out Generalization (rc=1e-12) & Dual Lower Bounds across targets
    lvl5 = d1a["levels"]["n_exact=5"]["regimes"]
    fd5 = lvl5["FullDegen_AllowN1"]
    sc5_allow = lvl5["SpinCap_AllowN1"]
    sc5_no1 = lvl5["SpinCap_NoN1"]

    items = [
        ("VS_minus_EH", r"$\mathrm{VS}-\mathrm{EH}$", "FullDegen_AllowN1", "SpinCap_AllowN1"),
        ("S_2_4", r"$S_{2,4}$", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("H_1_m2", r"$H_1^{(2)}$", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("H_2_m2", r"$H_2^{(2)}$", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("H_3_m2", r"$H_3^{(2)}$", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("Combo_Opt_S24_H123", r"Combo $\mathrm{Opt}$", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("NEG_Spin2_n2_viol", r"$\mathrm{NEG}\;J$-viol", "FullDegen_NoN1", "SpinCap_NoN1"),
        ("NEG_DoublePole_n4", r"$\mathrm{NEG}\;n{=}4\;\mathrm{DP}$", "FullDegen_NoN1", "SpinCap_NoN1"),
    ]

    def _get(reg_name: str, fam_name: str) -> Dict[str, Any]:
        rd = lvl5[reg_name]
        return rd["families"][fam_name] if fam_name in rd["families"] else rd["combos"][fam_name]

    fd_ho, sc_ho, sc_dlb = [], [], []
    for fam, _, r_fd, r_sc in items:
        ef = _get(r_fd, fam)
        es = _get(r_sc, fam)
        rc_f = ef["by_rcond"]["rc_1e-12"]
        rc_s = es["by_rcond"]["rc_1e-12"]
        fd_ho.append(max(1e-10, min(1e2, _ho_nonzero_max(rc_f, fam))))
        sc_ho.append(max(1e-10, min(1e2, _ho_nonzero_max(rc_s, fam))))
        sc_dlb.append(max(1e-12, float(es["dual_Linf_LB_w"])))

    x = np.arange(len(items))
    w = 0.25
    ax1.bar(x - w, fd_ho, width=w, color=cb.OKABE_ITO[0], label=r"$\mathrm{FullDegen}$ HO max ($r_c=10^{-12}$)")
    ax1.bar(x, sc_ho, width=w, color=cb.OKABE_ITO[1], label=r"$\mathrm{SpinCap}$ ($J\leq 2n{-}4$) HO max")
    ax1.bar(x + w, sc_dlb, width=w, color=cb.OKABE_ITO[2], label=r"$\mathrm{SpinCap}$ Dual $L_\infty$ LB")
    ax1.axhline(1e-3, color="#444444", ls="--", lw=1.1, label=r"Positive Gate $10^{-3}$")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-11, 2e2)
    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl, _, _ in items], rotation=20, ha="right", fontsize=8.3)
    ax1.set_ylabel("Held-Out Max Error / Certified Dual $L_\\infty$ LB")
    ax1.set_title("(A) Multi-Level $n\\leq 5$ Bootstrap: Positive Control & Regime-II Survival")
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    # Panel B: Trajectory across n_exact=3,4,5 (held-out error at rc=1e-12)
    lvls = sorted(d1a["levels"].keys(), key=lambda k: int(k.split("=")[1]))
    lvl_ns = [int(k.split("=")[1]) for k in lvls]
    series_specs = [
        ("FullDegen_AllowN1", "VS_minus_EH", r"$\mathrm{VS}-\mathrm{EH}$ ($\mathrm{FullDegen}\;\mathrm{AllowN1}$)", cb.OKABE_ITO[0], "-o"),
        ("SpinCap_AllowN1", "VS_minus_EH", r"$\mathrm{VS}-\mathrm{EH}$ ($\mathrm{SpinCap}\;J\leq 2n{-}4$)", cb.OKABE_ITO[1], "-s"),
        ("SpinCap_NoN1", "S_2_4", r"$S_{2,4}$ ($\mathrm{SpinCap}\;\mathrm{NoN1}$)", cb.OKABE_ITO[2], "-D"),
        ("SpinCap_NoN1", "H_3_m2", r"$H_3^{(2)}$ ($\mathrm{SpinCap}\;\mathrm{NoN1}$)", cb.OKABE_ITO[3], ":v"),
        ("SpinCap_NoN1", "Combo_Opt_S24_H123", r"Combo $\mathrm{Opt}$ ($\mathrm{SpinCap}\;\mathrm{NoN1}$)", cb.OKABE_ITO[5], "-.^"),
        ("SpinCap_NoN1", "NEG_Spin2_n2_viol", r"$\mathrm{NEG}\;J$-viol ($\mathrm{SpinCap}\;\mathrm{NoN1}$)", cb.OKABE_ITO[4], "--X"),
    ]
    for reg_n, fam_n, lbl, col, fmt in series_specs:
        ys = []
        for lk in lvls:
            rd = d1a["levels"][lk]["regimes"][reg_n]
            ent = rd["families"][fam_n] if fam_n in rd["families"] else rd["combos"][fam_n]
            ys.append(max(1e-8, _ho_nonzero_max(ent["by_rcond"]["rc_1e-12"], fam_n)))
        ax2.plot(lvl_ns, ys, fmt, color=col, lw=1.8, ms=6.2, label=lbl)

    ax2.axhline(1e-3, color="#444444", ls="--", lw=1.0)
    ax2.set_yscale("log")
    ax2.set_ylim(2e-5, 2e1)
    ax2.set_xticks(lvl_ns)
    ax2.set_xticklabels([f"$n_\\mathrm{{exact}}={n}$" for n in lvl_ns])
    ax2.set_xlabel("Exact $D_{n,m}=D_{m,n}$ Symmetry Horizon $n_\\mathrm{exact}$")
    ax2.set_ylabel("Held-Out Max Error ($r_c=10^{-12}$)")
    ax2.set_title("(B) Convergence vs Rejection Across $n_\\mathrm{exact}=3,4,5$")
    ax2.legend(loc="lower left", fontsize=7.3, frameon=True, framealpha=0.92)

    fig.tight_layout(w_pad=2.2)
    return cb.save_figure_triplet(fig, "fig1_multilevel_cauchy_n2_to_n5", dpi=300)


def make_figure2_3x3_gram_sdp(d1b: Dict[str, Any]) -> Dict[str, Any]:
    cb.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.1), gridspec_kw={"width_ratios": [1.0, 1.18]})

    blocks = [b for b in d1b["ctrl_3x3_n2_to_5_110digit"]["blocks"] if b["dim"] > 1]
    xlbl = [f"n={b['n']}\nJ={b['J']}" for b in blocks]
    vals_rank = []
    cols = []
    for b in blocks:
        if b["is_leading_regge"]:
            vals_rank.append(max(1e-112, abs(float(b["det_rel"]))))
            cols.append(cb.OKABE_ITO[0])
        elif b["is_next_regge"]:
            vals_rank.append(max(1e-112, abs(float(b["det_rel"]))))
            cols.append(cb.OKABE_ITO[2])
        else:
            vals_rank.append(max(1e-112, float(b["min_eig"])))
            cols.append(cb.OKABE_ITO[3])

    xi = np.arange(len(blocks))
    ax1.bar(xi, vals_rank, color=cols, width=0.65, edgecolor="none")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-116, 1e24)
    ax1.set_xticks(xi)
    ax1.set_xticklabels(xlbl, fontsize=8.0)
    ax1.axhline(1e-100, color="#555555", ls="--", lw=1.0)
    ax1.text(0.05, 4e-98, r"$10^{-100}$ exact-null threshold", fontsize=7.8, color="#333333")
    ax1.legend(
        handles=[
            Patch(facecolor=cb.OKABE_ITO[0], label=r"Leading $J=2n{-}2$ Rank-1 ($|\det_\mathrm{rel}|\leq 4.99\times 10^{-111}$)"),
            Patch(facecolor=cb.OKABE_ITO[2], label=r"Next-Regge $J=2n{-}4$ Rank-2 ($|\det_\mathrm{rel}|\leq 8.31\times 10^{-111}$)"),
            Patch(facecolor=cb.OKABE_ITO[3], label=r"Subleading $J\leq 2n{-}6$ Rank-3 ($\lambda_\min \geq 1.214$)"),
        ],
        loc="upper right",
        fontsize=7.4,
        frameon=True,
        framealpha=0.95,
    )
    ax1.set_ylabel(r"Normalized $|\det_\mathrm{rel}(G)|$ (null) or $\lambda_\min(G)$ (Rank-3)")
    ax1.set_title("(A) 110-Digit $3\\times 3$ Type II 6-Pt Gram Regge Rank Collapse")

    fams = ["S_2_4", "H_1_m2", "H_2_m2", "H_3_m2"]
    flbls = [r"$S_{2,4}$", r"$H_1^{(2)}$", r"$H_2^{(2)}$", r"$H_3^{(2)}$"]
    y = np.arange(len(fams)) + 1.0
    for i, f in enumerate(fams):
        fd = d1b["sdp_closure_by_family"][f]
        ib = fd["Regime_I_B_frozen_6pt_free_5pt"]
        ia = fd["Regime_I_A_frozen_all"]
        ax2.hlines(y[i] + 0.14, ib["c_min"], ib["c_max"], color=cb.OKABE_ITO[5], lw=6.5, label=r"Regime I-B / $D4_s$ ($6\mathrm{pt}\;\mathrm{VS}$)" if i == 0 else "")
        ax2.hlines(y[i] - 0.14, max(0.0, ia["c_min"]), ia["c_max"], color=cb.OKABE_ITO[0], lw=6.5, label=r"Regime I-A (frozen $5\mathrm{pt}+6\mathrm{pt}$: $c<0$ closed)" if i == 0 else "")
        ax2.plot(0.0, y[i], "o", color=cb.OKABE_ITO[1], ms=7.0, zorder=5, label=r"Rank-2 ($J=2n{-}4$) preserved ($c=0$)" if i == 0 else "")

    ax2.axvline(0.0, color="#222222", ls="--", lw=1.0)
    ax2.set_yticks(y)
    ax2.set_yticklabels(flbls, fontsize=9.2)
    ax2.set_xlim(-11.2, 12.8)
    ax2.set_ylim(-1.1, 5.1)
    ax2.set_xlabel("Deformation coupling $c$ (truncated at $c\\geq -10$ for $H_k^{(2)}$)")
    ax2.set_title("(B) Clarabel $3\\times 3$ SDP Closure & 6-Pt Spectral Inflation Inset")
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.95)

    ins = ax2.inset_axes([0.52, 0.05, 0.45, 0.28])
    k05 = [next(r["kappa_min"] for r in d1b["sdp_closure_by_family"][f]["Regime_II_A_min_kappa_if_dG5_zero"] if r["tag"] == "0.5_cmin") for f in fams]
    k09 = [next(r["kappa_min"] for r in d1b["sdp_closure_by_family"][f]["Regime_II_A_min_kappa_if_dG5_zero"] if r["tag"] == "0.9_cmin") for f in fams]
    xi_i = np.arange(len(fams))
    ins.bar(xi_i - 0.18, k05, width=0.35, color=cb.OKABE_ITO[3], label=r"$0.5\,c_{\min}$")
    ins.bar(xi_i + 0.18, k09, width=0.35, color=cb.OKABE_ITO[1], label=r"$0.9\,c_{\min}$")
    ins.axhline(1.0, color="#444444", ls=":", lw=0.9)
    ins.set_ylim(0.95, 1.44)
    ins.set_xticks(xi_i)
    ins.set_xticklabels([r"$S_{24}$", r"$H_1$", r"$H_2$", r"$H_3$"], fontsize=7.4)
    ins.tick_params(axis="y", labelsize=7.4)
    ins.set_title(r"Regime II-A $\kappa_{\min}$ ($c<0$)", fontsize=7.8)
    ins.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.9)

    fig.tight_layout(w_pad=2.2)
    return cb.save_figure_triplet(fig, "fig2_3x3_gram_6pt_sdp_closure", dpi=300)


def make_figure3_cemz_shockwave(d2a: Dict[str, Any]) -> Dict[str, Any]:
    from matplotlib.colors import TwoSlopeNorm

    cb.apply_arial_pub_style()
    fig = plt.figure(figsize=(16.0, 4.7))
    gs = fig.add_gridspec(1, 5, width_ratios=[1.0, 1.0, 0.055, 0.48, 1.28], wspace=0.24)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    cax = fig.add_subplot(gs[0, 2])
    ax_sp = fig.add_subplot(gs[0, 3])
    ax_sp.axis("off")
    ax3 = fig.add_subplot(gs[0, 4])

    s_vals = np.array(d2a["s_grid"], dtype=float)
    b_vals = np.array(d2a["b_grid"], dtype=float)
    m_vs = np.array(d2a["models_eps1p0"]["Ctrl_VS_typeII"]["lmin_4x4_re_over_s_grid"], dtype=float)
    m_w3 = np.array(d2a["models_eps1p0"]["Win3_Bosonic_ReggeSafe_a3_0.65"]["lmin_4x4_re_over_s_grid"], dtype=float)
    norm = TwoSlopeNorm(vmin=-0.02, vcenter=0.0, vmax=0.08)

    for ax, grid, ttl in (
        (ax1, m_vs, r"(A) Type II VS: $\lambda_{\min}(\mathrm{Re}\,\Delta t/s) > 0$"),
        (ax2, m_w3, r"(B) Win 3 Bosonic Regge-Safe ($a_3=0.65$)"),
    ):
        im = ax.pcolormesh(np.arange(len(b_vals) + 1), np.arange(len(s_vals) + 1), np.clip(grid, -0.02, 0.08), cmap="RdBu", norm=norm)
        ax.set_xticks(np.arange(len(b_vals))[::2] + 0.5)
        ax.set_xticklabels([f"{b_vals[i]:g}" for i in range(0, len(b_vals), 2)], fontsize=7.6)
        ax.set_yticks(np.arange(len(s_vals))[::2] + 0.5)
        ax.set_yticklabels([f"{s_vals[i]:g}" for i in range(0, len(s_vals), 2)], fontsize=7.6)
        ax.set_xlabel("Impact parameter $bM$")
        ax.set_ylabel("Energy $s/M^2$")
        ax.set_title(ttl, fontsize=9.3)
        if np.min(grid) < 0:
            for ii in range(len(s_vals)):
                for jj in range(len(b_vals)):
                    if grid[ii, jj] < 0:
                        ax.add_patch(Rectangle((jj, ii), 1, 1, fill=False, edgecolor="#111111", lw=1.2))
            wpt = d2a["models_eps1p0"]["Win3_Bosonic_ReggeSafe_a3_0.65"]["worst_point"]
            ax.text(
                len(b_vals) * 0.48,
                len(s_vals) * 0.08,
                f"min = {wpt['lmin_4x4_re_over_s']:.4f}\nat (s={wpt['s']}, b={wpt['b']})",
                fontsize=7.3,
                color="#111111",
                ha="center",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D55E00", alpha=0.95),
            )
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label(r"$\lambda_{\min}(\mathrm{Re}\,\Delta t/s)$", fontsize=8.5)

    keys_im = [
        ("Ctrl_VS_typeII", "Ctrl_VS_typeII", "Ctrl: Type II VS"),
        ("Ctrl_VS_heterotic", "Ctrl_VS_heterotic", "Ctrl: Heterotic"),
        ("Win1_PureAllPlus_VS_plus_10H3", "Win1_ReggeSafe_10H3", r"Win1 RS ($c_h=10$)"),
        ("Win2_Het_0.5gS24_h0", "Win2_Het_0.5gS24_h0", r"Win2 RS ($h=0, 0.5g$)"),
        ("Win3_Bosonic_ReggeSafe_a3_0.65", "Win3_Bosonic_ReggeSafe_a3_0.65", r"Win3 RS ($a_3=0.65$)"),
        ("Win1_Literal_VS_5H3_0.6_4H3", "Win1_Literal_VS_5H3_0.6_4H3", r"Win1 Literal ($-1/stu$)"),
        ("Win2_Het_Literal_0.2gS24_h0.5", "Win2_Het_Literal_h0.5_0.2gS24", r"Win2 Literal ($-1/stu$)"),
        ("Win3_Bosonic_Literal_a3_0.65", "Win3_Bosonic_Literal_a3_0.65", r"Win3 Literal ($-1/stu$)"),
    ]
    y = np.arange(len(keys_im))[::-1]
    v_im = [float(d2a["models_eps1p0"][k1]["min_lmin_4x4_re_over_s"]) for k1, _, _ in keys_im]
    v_fw = [float(d2a["fw_b_cGamma_0p15_suite"][k2]["min_re_4x4"]) for _, k2, _ in keys_im]
    ax3.barh(y + 0.16, v_im, height=0.30, color=cb.OKABE_ITO[0], label=r"$\mathrm{Im}(s)=1.0$ exact sum")
    ax3.barh(y - 0.16, v_fw, height=0.30, color=cb.OKABE_ITO[3], label=r"FW-B ($c_\Gamma=0.15$)")
    ax3.axvline(0.0, color="#111111", ls="--", lw=1.0)
    ax3.set_yticks(y)
    ax3.set_yticklabels([lbl for _, _, lbl in keys_im], fontsize=7.8)
    ax3.set_xscale("symlog", linthresh=0.015)
    ax3.set_xlim(-0.35, 0.04)
    ax3.set_xlabel(r"Worst $\lambda_{\min}(\mathrm{Re}\,\Delta t / s)$ across $(s, b)$")
    ax3.set_title("(C) CEMZ Causality Verdict Across Models", fontsize=9.3)
    ax3.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.95)

    return cb.save_figure_triplet(fig, "fig3_cemz_shockwave_causality", dpi=300)


def make_figure4_bh_and_5pt(d2b: Dict[str, Any], d2c: Dict[str, Any]) -> Dict[str, Any]:
    cb.apply_arial_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), gridspec_kw={"width_ratios": [1.06, 1.12]})

    c_no = d2b["attack1_corners_r10_r12"]["no_j0"]
    c_pg = d2b["attack1_corners_r10_r12"]["pg_gap4"]
    c_std = d2b["attack1_corners_r10_r12"]["std"]
    ax1.add_patch(Rectangle((-0.08, c_std["r10_f0_min"]), c_std["r12_a3_max"] + 0.08, c_std["r10_f0_max"] - c_std["r10_f0_min"], fc="none", ec="#999999", ls=":", lw=1.2, label="Attack 1 std box"))
    ax1.add_patch(Rectangle((-0.05, c_pg["r10_f0_min"]), c_pg["r12_a3_max"] + 0.05, c_pg["r10_f0_max"] - c_pg["r10_f0_min"], fc="#56B4E9", alpha=0.14, ec=cb.OKABE_ITO[0], ls="--", lw=1.3, label=r"Attack 1 pg_gap4 ($|f_0|\leq 0.626$)"))
    ax1.add_patch(Rectangle((-0.03, c_no["r10_f0_min"]), c_no["r12_a3_max"] + 0.03, c_no["r10_f0_max"] - c_no["r10_f0_min"], fc="#009E73", alpha=0.20, ec=cb.OKABE_ITO[2], ls="-", lw=1.5, label=r"Attack 1 no_j0 ($|f_0|\leq 0.322$)"))

    pts = [
        ("Ctrl_VS_typeII", r"Type II / Win2 ($h=0$)", cb.OKABE_ITO[0], "o", (0.04, -0.09)),
        ("Win1_ReggeSafe_VS_5H3_4H3", r"Win1 RS ($4 H_3$)", cb.OKABE_ITO[2], "^", (0.05, 0.05)),
        ("Win1_Literal_VS_5H3_0.6_4H3", r"Win1 Literal", cb.OKABE_ITO[3], "s", (0.05, -0.04)),
        ("Win2_Het_Literal_h0.5_0.2gS24", r"Win2 Literal", cb.OKABE_ITO[4], "D", (0.05, 0.03)),
        ("Win3_Bosonic_ReggeSafe_a3_0.65", r"Win3 RS ($a_3=0.65$): FAILS", cb.OKABE_ITO[1], "X", (0.04, 0.05)),
        ("Win3_Bosonic_Literal_a3_0.65", r"Win3 Literal", cb.OKABE_ITO[7], "P", (0.04, -0.03)),
    ]
    for mk, lbl, col, mrk, off in pts:
        eft = d2b["eft_table_40digit"][mk]
        ax1.scatter([eft["a3"]], [eft["f0"]], color=col, marker=mrk, s=68, zorder=6)
        ax1.annotate(lbl, (eft["a3"], eft["f0"]), xytext=(eft["a3"] + off[0], eft["f0"] + off[1]), fontsize=7.6, color=col, fontweight="bold" if "FAILS" in lbl else "normal")

    ax1.set_xlim(-0.12, 1.80)
    ax1.set_ylim(-1.18, 1.55)
    ax1.set_xlabel(r"$R^3$ / parity-violating coefficient $a_3$")
    ax1.set_ylabel(r"Parity-odd $D^2 R^4$ / contact coefficient $f_0$")
    ax1.set_title("(A) Attack 1 $(a_3, f_0)$ Corners & Win3 Bosonic Exclusion")
    ax1.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95)

    ins = ax1.inset_axes([0.52, 0.05, 0.44, 0.27])
    ins.patch.set_alpha(0.96)
    ceil_keys = ["Ctrl_VS_typeII", "Win1_VS_5H3", "Win2_Het_gS24", "Win3_Bosonic_a3_0.65"]
    ceil_lbls = ["VS II", "Win1", "Win2", "Win3"]
    rho2 = [float(d2b["attack2_pinned_bh_ceilings"][k]["rho_2.0"]["M_max_over_MPl_std"]) for k in ceil_keys]
    rho1 = [float(d2b["attack2_pinned_bh_ceilings"][k]["rho_1.0"]["M_max_over_MPl_std"]) for k in ceil_keys]
    xi_c = np.arange(len(ceil_keys))
    ins.bar(xi_c - 0.18, rho2, width=0.35, color=cb.OKABE_ITO[0], label=r"$\rho_{\max}=2.0$")
    ins.bar(xi_c + 0.18, rho1, width=0.35, color=cb.OKABE_ITO[3], label=r"MS1 $\rho_{\max}=1.0$")
    ins.set_ylim(0.0, 1.15)
    ins.set_xticks(xi_c)
    ins.set_xticklabels(ceil_lbls, fontsize=7.2)
    ins.tick_params(axis="y", labelsize=7.2)
    ins.set_title(r"Pinned BH $M_{\max}/M_{\mathrm{Pl,std}}$", fontsize=7.6)
    ins.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.9)

    fac2c = d2c["factorization_residue_at_12_eq_0"]
    m_list = [
        ("Ctrl_VS_typeII", "Ctrl: Type II VS"),
        ("Ctrl_VS_heterotic", "Ctrl: Heterotic"),
        ("Win1_ReggeSafe_VS_5H3_c4", r"Win1 RS ($4 H_3$)"),
        ("Win2_Het_0.5gS24_h0", r"Win2 RS ($h=0, 0.5g$)"),
        ("Win3_Bosonic_ReggeSafe_a3_0.65", r"Win3 RS ($a_3=0.65$)"),
        ("Win1_Literal_VS_5H3_0.6_4H3", r"Win1 Literal"),
        ("Win2_Het_Literal_h0.5_0.2gS24", r"Win2 Literal"),
        ("Win3_Bosonic_Literal_a3_0.65", r"Win3 Literal"),
    ]
    xm = np.arange(len(m_list))
    v_mm = [max(1e-4, float(fac2c[k]["abs_res_12_mmppp_total"])) for k, _ in m_list]
    v_mp = [max(1e-4, float(fac2c[k]["abs_res_12_mpppp_total"])) for k, _ in m_list]
    ax2.bar(xm - 0.19, v_mm, width=0.38, color=cb.OKABE_ITO[0], label=r"$|\mathrm{Res}_{[12]=0}\,M_5(1^-2^-3^+4^+5^+)|$")
    ax2.bar(xm + 0.19, v_mp, width=0.38, color=cb.OKABE_ITO[1], label=r"$|\mathrm{Res}_{[12]=0}\,M_5(1^-2^+3^+4^+5^+)|$")
    ax2.set_yscale("log")
    ax2.set_ylim(5e-5, 45.0)
    ax2.axhline(1e-3, color="#555555", ls="--", lw=0.9)
    ax2.text(0.05, 1.4e-4, "Exact 0.0\nfor Type II / Het", fontsize=7.6, color="#0072B2", fontweight="bold")
    ax2.set_xticks(xm)
    ax2.set_xticklabels([lbl for _, lbl in m_list], rotation=20, ha="right", fontsize=8.0)
    ax2.set_ylabel(r"Forced $[12]=0$ Factorization Residue (floored at $10^{-4}$)")
    ax2.set_title("(B) 5-Point $[12]=0$ Anti-Holomorphic Pole Consistency Audit")
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.92)

    fig.tight_layout(w_pad=2.2)
    return cb.save_figure_triplet(fig, "fig4_bh_greyzone_and_5pt_crossing", dpi=300)


def main() -> int:
    cb.ensure_out_dirs()
    d1a = _load_json("prong1a_multilevel_cauchy_results.json")
    d1b = _load_json("prong1b_3x3_gram_6pt_results.json")
    d2a = _load_json("prong2a_cemz_shockwave_results.json")
    d2b = _load_json("prong2b_bh_greyzone_compat_results.json")
    d2c = _load_json("prong2c_5pt_antiholo_crossing_results.json")

    audit = {
        "fig1": make_figure1_multilevel_cauchy(d1a),
        "fig2": make_figure2_3x3_gram_sdp(d1b),
        "fig3": make_figure3_cemz_shockwave(d2a),
        "fig4": make_figure4_bh_and_5pt(d2b, d2c),
    }
    cb.save_json("figures_manifest.json", audit)
    for k, v in audit.items():
        print(f"Generated {k}: png={v['paths']['png']} | fonts={v['font_audit']['fonts']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
