#!/usr/bin/env python3
"""Wave 11 Pillar 1: Generate Three Publication-Quality Arial-Only Figures (PNG, PDF, SVG)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.optimize as opt

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module1b_flux_moduli_fourway_closure as m1b
import pillar1_common as p1c


def configure_arial_style() -> None:
    """Configure Matplotlib to embed strictly ArialMT / Arial-BoldMT sans-serif glyphs."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.0,
            "axes.labelweight": "bold",
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
            "legend.fontsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def save_figure_triplet(fig: plt.Figure, stem: str) -> None:
    """Save 300-dpi PNG, TrueType-42 PDF, and clean SVG without banned tokens."""
    p1c.FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = p1c.FIG_DIR / f"{stem}.png"
    pdf_path = p1c.FIG_DIR / f"{stem}.pdf"
    svg_path = p1c.FIG_DIR / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(svg_path, bbox_inches="tight")
    p1c.assert_no_forbidden_tokens(svg_path.read_text(encoding="utf-8"), label=svg_path.name)
    plt.close(fig)


def make_fig1(m1a: Dict[str, Any]) -> None:
    """Create Fig 1: Orientifold RR Tadpole Cancellation & Minimal-Higgs Classification."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.3), constrained_layout=True)

    channels = ["O6_0 (Q0-8)", "O6_1 (Q12-8)", "O6_2 (Q23-8)", "O6_3 (Q31-8)"]
    w10_res = m1a["negative_controls"]["n1_wave10_unoriented_tadpoles"]["orientifold_image_sum_residual_vs_8"]
    n2_res = m1a["negative_controls"]["n2_rr_cancelled_k_theory_violation"]["rr_tadpole_residual"]
    win_res = m1a["gate0_positive_controls"]["winning_minimal_nh7_vacuum"]["rr_tadpole_residual"]

    x = np.arange(len(channels), dtype=float)
    w = 0.25
    ax1.axhline(0.0, color="#222222", lw=1.0, zorder=1)
    ax1.bar(x - w, w10_res, width=w, color="#C0392B", label="Wave 10 Unoriented (fails RR; NH=25)", zorder=3)
    ax1.bar(x, n2_res, width=w, color="#D68910", edgecolor="#7D6608", hatch="//", label="Neg Control 2 (RR=0, fails K-theory)", zorder=3)
    ax1.bar(x + w, win_res, width=w, color="#148F77", edgecolor="#0E6251", label="Wave 11 Winner k=(0,0,1) (RR=0, K=0, SUSY=0)", zorder=4)

    for xi, val in zip(x - w, w10_res):
        va = "bottom" if val >= 0 else "top"
        dy = 0.4 if val >= 0 else -0.4
        ax1.text(xi, val + dy, f"{val:+d}", ha="center", va=va, fontsize=8.5, fontweight="bold", color="#922B21")
    for xi, val in zip(x, n2_res):
        if val == 0:
            ax1.scatter([xi], [0.0], marker="D", color="#D68910", edgecolor="#7D6608", s=28, zorder=5)
            ax1.text(xi, -0.55, "0", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#9C640C")
    for xi, val in zip(x + w, win_res):
        ax1.scatter([xi], [0.0], color="#148F77", s=42, zorder=5)
        ax1.text(xi, 0.55, "0", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#117864")

    ax1.set_xticks(x)
    ax1.set_xticklabels(channels)
    ax1.set_ylim(-14.8, 9.2)
    ax1.set_ylabel("RR Tadpole Residual (Sum M*Q_r - 8)")
    ax1.set_title("(a) 4-Channel Orientifold RR Tadpole Cancellation")
    ax1.grid(axis="y", ls=":", alpha=0.45)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92)
    ax1.text(
        0.97,
        0.95,
        "Winner k=(0,0,1):\nK-mod2 = [0,0,0,0]\narctan err = 0.00 rad",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=8.5,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#E8F8F5", "edgecolor": "#117864"},
    )

    hist_raw = m1a["systematic_classification"]["by_tilt_sector"]["[0, 0, 1]"]["higgs_chiral_vl_histogram"]
    nh_counts: Dict[int, int] = {}
    for key, cnt in hist_raw.items():
        parts = key.strip("()").split(",")
        nh = int(parts[0]) + int(parts[1])
        nh_counts[nh] = nh_counts.get(nh, 0) + int(cnt)

    nh_vals = sorted(nh_counts.keys())
    cnts = [nh_counts[k] for k in nh_vals]
    colors = ["#148F77" if k == 7 else "#2E86C1" for k in nh_vals]

    ax2.axvspan(0.2, 6.5, color="#FADBD8", alpha=0.55, zorder=1, label="Empty bound: 0 vacua with NH <= 6 (Class A & B)")
    ax2.bar(nh_vals, cnts, width=0.72, color=colors, edgecolor="#1B2631", linewidth=0.6, zorder=3)
    tot_k001 = int(m1a["systematic_classification"]["by_tilt_sector"]["[0, 0, 1]"]["u4_u2L_u2R_exact_vacua_count"])
    usp2r_cnt = int(m1a["systematic_classification"]["by_tilt_sector"]["[0, 0, 1]"]["u4_u2L_usp2R_exact_vacua_count"])
    usp2r_min = int(m1a["systematic_classification"]["by_tilt_sector"]["[0, 0, 1]"]["u4_u2L_usp2R_min_N_H"])
    ax2.axvline(25, color="#C0392B", lw=1.8, ls="--", zorder=4, label="Wave 10 baseline (NH=25 pairs)")
    ax2.axvline(usp2r_min, color="#7D3C98", lw=1.5, ls=":", zorder=4, label=f"USp(2)_R min (NH={usp2r_min}; {usp2r_cnt} vacua)")

    ax2.annotate(
        f"Global min NH = 7\n({nh_counts[7]} vacua; 64 (7,0),\n3.6x pairs / 7.1x fields)",
        xy=(7, nh_counts[7]),
        xytext=(0.65, 225),
        arrowprops={"arrowstyle": "->", "color": "#117864", "lw": 1.3},
        fontsize=8.2,
        fontweight="bold",
        color="#0E6251",
    )
    ax2.text(3.35, 112, "0 vacua\n(Class A & B)", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#922B21")

    ax2.set_xlim(0.2, 26.5)
    ax2.set_ylim(0, max(cnts) + 55)
    ax2.set_xlabel("Total Higgs Bidoublet Pairs N_H (Chiral + Vector-Like)")
    ax2.set_ylabel("Exact SUSY+RR+K-Theory Vacua Count (k=(0,0,1))")
    ax2.set_title(f"(b) Bounded Search ({tot_k001:,} Vacua): Minimal N_H = 7 Floor")
    ax2.grid(axis="y", ls=":", alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)

    save_figure_triplet(fig, "fig1_orientifold_tadpole_higgs_landscape")


def make_fig2(m1b_data: Dict[str, Any]) -> None:
    """Create Fig 2: Stabilized KKLT Potential, 14x14 Positive Hessian, and 4-Way Closure."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.0, 4.9), constrained_layout=True)

    p = m1b_data["primary_stabilized_vacuum"]
    ds = p["ds_uplifted_solution"]
    fw = p["fourway_closure_and_bounds"]
    f_vec = np.array(m1b_data["gvw_flux_benchmark"]["F3_integers"], dtype=np.float64)
    h_vec = np.array(m1b_data["gvw_flux_benchmark"]["H3_integers"], dtype=np.float64)
    w_tw = float(p["w_tw"])
    a_np = np.array(p["a_np"], dtype=np.float64)
    A_np = np.array(p["A_np"], dtype=np.float64)
    c_up = float(ds["C_up"])
    s_star = 1.0 / float(ds["g_s"])
    u_star = ds["u_stabilized"]
    s0_flux = 1.0 / float(m1b_data["gvw_flux_benchmark"]["target_g_s"])
    u0_flux = m1b_data["gvw_flux_benchmark"]["target_chi_ratios"]

    tau_scan = np.linspace(1.88, 3.65, 240)
    v_ads_curve = np.zeros_like(tau_scan)
    v_ds_curve = np.zeros_like(tau_scan)
    v_runaway_curve = np.zeros_like(tau_scan)
    a_zero = np.zeros(3, dtype=np.float64)

    def _solve_su_for_tau(tau_val: float, w_off: float) -> np.ndarray:
        y_seed = np.array(
            [
                math.log(s_star),
                math.log(u_star[0]),
                math.log(u_star[1]),
                math.log(u_star[2]),
                0.0,
                0.0,
                0.0,
                0.0,
            ],
            dtype=np.float64,
        )

        def _grad8(y8: np.ndarray) -> np.ndarray:
            y14_full = np.array(
                [
                    y8[0],
                    y8[1],
                    y8[2],
                    y8[3],
                    math.log(tau_val),
                    math.log(tau_val),
                    math.log(tau_val),
                    y8[4],
                    y8[5],
                    y8[6],
                    y8[7],
                    0.0,
                    0.0,
                    0.0,
                ],
                dtype=np.float64,
            )
            g14 = m1b.evaluate_full_kklt_state(y14_full, f_vec, h_vec, w_off, a_np, A_np, 0.0)["grad_y14"]
            return np.concatenate([g14[:4], g14[7:11]])

        sol8 = opt.root(_grad8, y_seed, method="hybr", tol=1e-12)
        if not sol8.success:
            raise RuntimeError(f"Profile SU stabilization failed at tau={tau_val}: {sol8.message}")
        y8_s = sol8.x
        return np.array(
            [
                y8_s[0],
                y8_s[1],
                y8_s[2],
                y8_s[3],
                math.log(tau_val),
                math.log(tau_val),
                math.log(tau_val),
                y8_s[4],
                y8_s[5],
                y8_s[6],
                y8_s[7],
                0.0,
                0.0,
                0.0,
            ],
            dtype=np.float64,
        )

    w_tw_run = float(m1b_data["negative_control_noscale_runaway"]["w_tw"])
    for idx_t, tv in enumerate(tau_scan):
        y14_np = _solve_su_for_tau(float(tv), w_tw)
        y14_run = np.array(
            [
                math.log(s0_flux),
                math.log(u0_flux[0]),
                math.log(u0_flux[1]),
                math.log(u0_flux[2]),
                math.log(float(tv)),
                math.log(float(tv)),
                math.log(float(tv)),
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ],
            dtype=np.float64,
        )
        v_ads_curve[idx_t] = m1b.evaluate_full_kklt_state(y14_np, f_vec, h_vec, w_tw, a_np, A_np, 0.0)["V_tot"]
        v_ds_curve[idx_t] = m1b.evaluate_full_kklt_state(y14_np, f_vec, h_vec, w_tw, a_np, A_np, c_up)["V_tot"]
        v_runaway_curve[idx_t] = m1b.evaluate_full_kklt_state(y14_run, f_vec, h_vec, w_tw_run, a_zero, a_zero, 0.0)["V_tot"]

    scale = 1e8
    ax1.axhline(0.0, color="#444444", lw=0.9, ls="--")
    ax1.plot(tau_scan, scale * v_ads_curve, color="#2471A3", lw=1.8, label="AdS (before anti-D3 uplift)")
    ax1.plot(tau_scan, scale * v_ds_curve, color="#148F77", lw=2.2, label="Uplifted dS well (C_up > 0)")
    ax1.plot(tau_scan, scale * v_runaway_curve, color="#C0392B", lw=1.8, ls=":", label=f"Neg Control A=0 (w_tw={w_tw_run:g}; 1/tau^3)")
    ax1.scatter([ds["tau_stabilized"][0]], [scale * ds["V_dS_min_M_P4"]], color="#117864", s=55, zorder=5)
    ax1.scatter([p["ads_solution"]["tau_ads"][0]], [scale * p["ads_solution"]["V_ads_M_P4"]], color="#2471A3", s=45, zorder=5)
    ax1.annotate(
        f"dS min tau={ds['tau_stabilized'][0]:.3f}\nv6={ds['v6_string']:.3f}, g_s={ds['g_s']:.3f}",
        xy=(ds["tau_stabilized"][0], scale * ds["V_dS_min_M_P4"]),
        xytext=(2.68, -2.55),
        arrowprops={"arrowstyle": "->", "color": "#117864", "lw": 1.2},
        fontsize=8.3,
        fontweight="bold",
        color="#0E6251",
    )
    ax1.set_ylim(-3.6, 8.8)
    ax1.set_xlabel("Kahler 4-Cycle Modulus tau_1 = tau_2 = tau_3")
    ax1.set_ylabel("Scalar Potential 10^8 * V (M_P^4 units)")
    ax1.set_title("(a) Stabilized KKLT Radial Well vs A=0 Runaway")
    ax1.grid(ls=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)

    idx_14 = np.arange(1, 15)
    eigs_ads = p["ads_solution"]["hessian_14x14_eigenvalues"]
    eigs_ds = ds["hessian_14x14_eigenvalues"]
    eigs_flux = m1b_data["gvw_flux_benchmark"]["flux_8x8_hessian_eigenvalues"]

    ax2.semilogy(idx_14, eigs_ads, "o-", color="#2471A3", lw=1.5, ms=5, label=f"AdS 14x14 (min={eigs_ads[0]:.2e})")
    ax2.semilogy(idx_14, eigs_ds, "s--", color="#148F77", lw=1.6, ms=4.5, label=f"dS 14x14 (min={eigs_ds[0]:.2e})")
    ax2.semilogy(np.arange(7, 15), eigs_flux, "^:", color="#7D3C98", lw=1.5, ms=5.5, label=f"GVW Flux 8x8 (min={eigs_flux[0]:.2e})")
    ax2.axhline(1e-12, color="#999999", lw=0.8, ls="-.")
    ax2.set_xticks(idx_14)
    ax2.set_xlabel("Sorted Hessian Mode Index k")
    ax2.set_ylabel("Mass-Squared Eigenvalue lambda_k > 0")
    ax2.set_title("(b) All 14 Scalar Modes Strictly Positive-Definite")
    ax2.grid(which="both", ls=":", alpha=0.4)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)

    m_gap_sec = m1b_data["secondary_large_w0_benchmark"]["fourway_closure_and_bounds"]["M_gap_GeV"]
    b_a2 = fw["bridgeB_bounds_comparison"]["A2_R8_uv_only"]["bound_GeV"]
    b_a4 = fw["bridgeB_bounds_comparison"]["A4_SOCP32"]["bound_GeV"]
    b_bh = fw["bridgeB_bounds_comparison"]["BH_Compton"]["bound_GeV"]
    labels_b = [
        f"W11 Primary\nM_s ({fw['M_s_GeV'] / 1e17:.2f}e17)",
        f"W11 Primary\nM_gap ({fw['M_gap_GeV'] / 1e17:.2f}e17)",
        f"W11 W0=-0.025\nM_gap ({m_gap_sec / 1e17:.2f}e17)",
        f"Bridge B A2 R8\nBound ({b_a2 / 1e17:.2f}e17)",
        f"Bridge B A4\nSOCP32 ({b_a4 / 1e18:.2f}e18)",
        f"BH Compton\nLimit ({b_bh / 1e18:.2f}e18)",
    ]
    vals_b = [
        fw["M_s_GeV"] / 1e17,
        fw["M_gap_GeV"] / 1e17,
        m_gap_sec / 1e17,
        b_a2 / 1e17,
        b_a4 / 1e17,
        b_bh / 1e17,
    ]
    cols_b = ["#2E86C1", "#148F77", "#1ABC9C", "#D68910", "#B7950B", "#7F8C8D"]
    y_pos = np.arange(len(labels_b))
    ax3.barh(y_pos, vals_b, color=cols_b, edgecolor="#1B2631", linewidth=0.6)
    ax3.axvline(b_a2 / 1e17, color="#C0392B", lw=1.6, ls="--", label=f"Bridge B UV-only ceiling ({b_a2 / 1e17:.2f}e17 GeV)")
    for yi, vb in zip(y_pos, vals_b):
        ax3.text(vb + 0.35, yi, f"{vb:.2f}", va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(labels_b, fontsize=8.0)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 23.2)
    ax3.set_xlabel("Mass Scale (10^17 GeV)")
    ax3.set_title("(c) 4-Way Closure M_gap vs Bridge B Species Ceiling")
    ax3.grid(axis="x", ls=":", alpha=0.45)
    ax3.text(
        0.97,
        0.95,
        f"alpha_GUT(cls)={fw['alpha_GUT_from_D6_closure']:.5f}\n"
        f"alpha_GUT(2L-RG)={m1b_data['rg_vs_closure_alpha_GUT_agreement']['alpha_GUT_2loop_RG']:.5f}\n"
        f"CC tuning: {fw['cc_tuning_audit']['remaining_tuning_decades_W0_or_uplift']:.1f} dec.",
        transform=ax3.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.38", "facecolor": "#FEF9E7", "edgecolor": "#B7950B"},
    )

    save_figure_triplet(fig, "fig2_flux_moduli_potential_and_closure")


def make_fig3(m1b_data: Dict[str, Any], m1c: Dict[str, Any]) -> None:
    """Create Fig 3: CIM Worldsheet Yukawa Hierarchies & Wave 10 -> Wave 11 UV Ledger."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), constrained_layout=True)

    r1 = m1c["factorizable_rank1_single_higgs"]
    r2 = m1c["factorizable_rank2_mixed_higgs_obstruction"]
    r3 = m1c["nonfactorizable_rank3_siegel_lift"]
    a_r0 = float(m1c["stabilized_torus_areas_string_units"][0])
    mc_max = float(r2["mc_50_random_wilson_vev_max_m1_over_m3"])
    cc_dec = float(m1b_data["primary_stabilized_vacuum"]["fourway_closure_and_bounds"]["cc_tuning_audit"]["remaining_tuning_decades_W0_or_uplift"])

    regimes = ["Gen 3 (m3/m3)", "Gen 2 (m2/m3)", "Gen 1 (m1/m3)"]
    x = np.arange(3, dtype=float)
    w = 0.19

    floor_val = 1e-18
    y_r1 = [1.0, max(r1["m2_over_m3"], floor_val), floor_val]
    y_r2_u = [1.0, r2["up_m2_over_m3"], max(r2["up_m1_over_m3"], floor_val)]
    y_r3_u = [max(v, floor_val) for v in r3["up_ratios_m_over_m3"]]
    y_r3_d = [max(v, floor_val) for v in r3["down_ratios_m_over_m3"]]

    ax1.bar(x - 1.5 * w, y_r1, width=w, color="#7F8C8D", label="Factorizable 1-Higgs (Rank 1)")
    ax1.bar(x - 0.5 * w, y_r2_u, width=w, color="#D68910", label="Factorizable Mixed Higgs (Rank 2; m1=0 exact)")
    ax1.bar(x + 0.5 * w, y_r3_u, width=w, color="#1F618D", label="Non-Factorizable Siegel Up (Rank 3)")
    ax1.bar(x + 1.5 * w, y_r3_d, width=w, color="#148F77", label="Non-Factorizable Siegel Down (Rank 3)")

    ax1.set_yscale("log")
    ax1.set_ylim(2e-19, 40.0)
    ax1.axhline(1e-15, color="#C0392B", lw=1.2, ls="--", label=f"Machine-zero ceiling (50 MC draws max {mc_max:.2e})")

    ax1.text(x[1] - 1.5 * w, 3.0e-15, "0\n(Rank 1)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#566573")
    ax1.text(x[2] - 1.5 * w, floor_val * 2.5, "0", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#566573")
    ax1.text(x[2] - 0.5 * w, y_r2_u[2] * 3.0, "<2e-16", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#9C640C")
    ax1.text(x[2] + 0.5 * w, y_r3_u[2] * 1.5, f"{y_r3_u[2]:.1e}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#154360")
    ax1.text(x[2] + 1.5 * w, y_r3_d[2] * 2.1, f"{y_r3_d[2]:.1e}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0E6251")

    ax1.set_xticks(x)
    ax1.set_xticklabels(regimes)
    ax1.set_ylabel("Normalized Yukawa Singular Value (m_k / m_3)")
    ax1.set_title(f"(a) CIM Worldsheet Instanton Singular Values (A_r = {a_r0:.3f})")
    ax1.grid(axis="y", which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.3)
    ax1.text(
        0.97,
        0.96,
        f"Rank-3 CKM:\n|V_ud|={r3['V_ud']:.3f}, |V_us|={r3['V_us']:.3f}\n|V_cb|={r3['V_cb']:.3f}, |V_tb|={r3['V_tb']:.3f}",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=8.2,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#EBF5FB", "edgecolor": "#1F618D"},
    )

    metrics = [
        "RR Tadpole L1 Defect\n(32 -> 0)",
        "K-Theory Probe Defects\n(unverified -> 0)",
        "Higgs Doublets N_H\n(25 VL pairs -> 7 chiral)",
        "Unstabilized Moduli Sectors\n(3 -> 0; 14/14 eigs>0)",
        "Yukawa Rank Obstruction\n(3 missing -> Rank 3)",
        f"Open CC Fine-Tuning\n({cc_dec:.1f} dec. remaining)",
    ]
    w10_norm = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    w11_norm = [0.0, 0.0, 7.0 / 50.0, 0.0, 0.0, cc_dec / 122.0]
    y2 = np.arange(len(metrics), dtype=float)
    h = 0.34

    ax2.barh(y2 - h / 2, w10_norm, height=h, color="#C0392B", alpha=0.85, label="Wave 10 Pillar 2 Baseline (normalized to 1)")
    cols_w11 = ["#148F77", "#148F77", "#148F77", "#148F77", "#148F77", "#D68910"]
    ax2.barh(y2 + h / 2, w11_norm, height=h, color=cols_w11, edgecolor="#1B2631", linewidth=0.5, label="Wave 11 Pillar 1 (teal = cured/reduced; amber = caveat)")

    for yi, x_v in zip(y2, w11_norm):
        if x_v == 0.0:
            ax2.scatter([0.0], [yi + h / 2], marker="D", s=34, color="#148F77", edgecolor="#0E6251", zorder=5)

    labels_right = [
        "0 / 0 / 0 / 0 (CURES W10)",
        "0 mod 2 across 4 probes",
        "7 chiral (6 decoupled at M_int)",
        "14/14 positive (dS min)",
        "Rank 3 (needs T2xT3 Siegel)",
        f"{cc_dec:.1f} decades (honest open)",
    ]
    for yi, x_v, txt in zip(y2, w11_norm, labels_right):
        col = "#9C640C" if "open" in txt else "#0E6251"
        ax2.text(max(x_v, 0.02) + 0.03, yi + h / 2, txt, va="center", ha="left", fontsize=8.0, fontweight="bold", color=col)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(metrics, fontsize=8.3)
    ax2.set_ylim(-0.65, 6.45)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.65)
    ax2.set_xlabel("Relative Unresolved Fraction vs Wave 10 Baseline")
    ax2.set_title("(b) Wave 10 -> Wave 11 UV Obstruction & Parameter Ledger")
    ax2.grid(axis="x", ls=":", alpha=0.45)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.6)

    save_figure_triplet(fig, "fig3_yukawa_hierarchy_and_parameter_ledger")


def main() -> None:
    """Load Modules 1a/1b/1c JSON outputs and build all three figure triplets."""
    configure_arial_style()
    with (PKG_DIR / "module1a_results.json").open("r", encoding="utf-8") as fh:
        m1a = json.load(fh)
    with (PKG_DIR / "module1b_results.json").open("r", encoding="utf-8") as fh:
        m1b_res = json.load(fh)
    with (PKG_DIR / "module1c_results.json").open("r", encoding="utf-8") as fh:
        m1c_res = json.load(fh)

    make_fig1(m1a)
    make_fig2(m1b_res)
    make_fig3(m1b_res, m1c_res)
    print("[figures] Generated fig1, fig2, fig3 triplets in figures/")


if __name__ == "__main__":
    main()
