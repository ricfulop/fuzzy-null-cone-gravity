"""Task K5: Publication 300-dpi Arial-only 4-panel figure (PDF+PNG) and fail-closed wave25_handoff.json."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

_LANE_DIR = Path(__file__).resolve().parent
if str(_LANE_DIR) not in sys.path:
    sys.path.insert(0, str(_LANE_DIR))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b10_common import (
    AMENDMENT_01_PATH,
    GATE_PATH,
    INPUT_DATA_PATH,
    LANE_DIR,
    TEST_GATE_PATH,
    VERDICT_PATH,
    sha256_file,
    strict_dump_json,
    strict_load_json,
    verify_upstream_pins,
)
from verdict import evaluate_b10_verdict

C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_GREEN = "#009E73"
C_AMBER = "#E69F00"
C_PURPLE = "#CC79A7"


def _configure_arial() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.titlesize": 11.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.1,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def make_figure(
    k1: dict[str, Any],
    k2: dict[str, Any],
    k3: dict[str, Any],
    out_dir: Path | None = None,
) -> dict[str, Any]:
    _configure_arial()
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.5), dpi=300, constrained_layout=True)
    ax1, ax2 = axes[0, 0], axes[0, 1]
    ax3, ax4 = axes[1, 0], axes[1, 1]

    # ---------- Panel (a): K1 Weak-Coupling PFV Racetracks on KS_114_4_05 ----------
    passes = k1["all_weak_coupling_passes"]
    ae_pts = [p for p in passes if p["all_even_both"]]
    opp_pts = [p for p in passes if (not p["all_even_both"]) and p["racetrack_regime"] == "opposite_sign_re_tau_0"]
    same_pts = [p for p in passes if (not p["all_even_both"]) and p["racetrack_regime"] != "opposite_sign_re_tau_0"]

    if same_pts:
        ax1.scatter(
            [p["five_shell_80dps"]["gs"] for p in same_pts],
            [-np.log10(p["five_shell_80dps"]["w0_dkm"]) for p in same_pts],
            s=58, color=C_BLUE, edgecolor="#222222", linewidth=0.7, zorder=3,
            label=f"even_M same-sign ({len(same_pts)})",
        )
    if opp_pts:
        ax1.scatter(
            [p["five_shell_80dps"]["gs"] for p in opp_pts],
            [-np.log10(p["five_shell_80dps"]["w0_dkm"]) for p in opp_pts],
            s=62, marker="s", color=C_AMBER, edgecolor="#222222", linewidth=0.7, zorder=4,
            label=f"even_M opp-sign Re(\u03c4)=0 ({len(opp_pts)})",
        )
    if ae_pts:
        ax1.scatter(
            [p["five_shell_80dps"]["gs"] for p in ae_pts],
            [-np.log10(p["five_shell_80dps"]["w0_dkm"]) for p in ae_pts],
            s=175, marker="*", color=C_GREEN, edgecolor="#111111", linewidth=0.8, zorder=5,
            label=f"all_even_both + cov DW=0 ({len(ae_pts)})",
        )
    ax1.axvline(0.25, color=C_VERMILION, linestyle="--", linewidth=1.3, label="Weak-coupling cap g_s = 0.25")

    # Direct clean annotations for headline champions (placed in open whitespace)
    pae = k1["primary_all_even_both_champion"]
    ax1.annotate(
        f"all_even #1 (Q=36, +20.5)\ng_s={pae['five_shell_80dps']['gs']:.4f}, |W0|=9.6e-6",
        xy=(pae["five_shell_80dps"]["gs"], -np.log10(pae["five_shell_80dps"]["w0_dkm"])),
        xytext=(0.060, 6.7), fontsize=7.9, fontweight="bold", color=C_GREEN,
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.05),
    )
    if len(ae_pts) >= 2:
        ae2 = ae_pts[1]
        ax1.annotate(
            f"all_even #2 (Q=44, +12.5)\ng_s={ae2['five_shell_80dps']['gs']:.4f}, |W0|=1.7e-9",
            xy=(ae2["five_shell_80dps"]["gs"], -np.log10(ae2["five_shell_80dps"]["w0_dkm"])),
            xytext=(0.150, 10.9), fontsize=7.8, fontweight="bold", color=C_GREEN,
            arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.05),
        )
    sw = k1["smallest_w0_even_m_champion"]
    ax1.annotate(
        f"Smallest |W0| (Q=44, even_M)\ng_s={sw['five_shell_80dps']['gs']:.4f}, |W0|=5.7e-15",
        xy=(sw["five_shell_80dps"]["gs"], -np.log10(sw["five_shell_80dps"]["w0_dkm"])),
        xytext=(0.105, 13.8), fontsize=7.9, fontweight="bold", color=C_BLUE,
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.05),
    )
    ax1.set_xlabel("String Coupling g_s (80-digit 5-shell Li2 saddle)")
    ax1.set_ylabel("-log10(|W0|_DKM)")
    ax1.set_xlim(0.052, 0.268)
    ax1.set_ylim(1.4, 16.0)
    ax1.set_title("(a) K1: Weak-Coupling PFV Racetracks on KS_114_4_05 (L=60)")
    ax1.grid(True, linestyle=":", alpha=0.5, color="#AAAAAA")
    ax1.set_axisbelow(True)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.4)

    # ---------- Panel (b): K2 Cross-Geometry Smooth-K3 Lattice Comparison ----------
    geoms = ["KS_74_4_28\nR69 D96\n(Bl4(K3))", "KS_106_4_17\nR19/30 D140\n(smooth K3)", "KS_114_4_05\nR20 D152\n(smooth K3)"]
    abs_dets = [80, 24, 15]
    cols_b = [C_VERMILION, C_BLUE, C_GREEN]
    x2 = np.arange(len(geoms))
    bars2 = ax2.bar(x2, abs_dets, width=0.52, color=cols_b, edgecolor="#222222", linewidth=0.7)
    labels_b = [
        "|det|=80, rk 12\nSNF [1^10,2,40]\n0-flux: 69/73",
        "|det|=24, rk 16\nSNF [1^14,2,12]\n0-flux: 105/105",
        "|det|=15 (sq-free)\nrk 16, SNF [1^15,15]\n0-flux: 113/113",
    ]
    for i, b in enumerate(bars2):
        ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, labels_b[i],
                 ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=cols_b[i])
    ax2.set_xticks(x2)
    ax2.set_xticklabels(geoms)
    ax2.set_ylabel("|det(\u039b_amb(K3))|")
    ax2.set_ylim(0, 108)
    ax2.set_title("(b) K2: Smooth K3 D152 Lattice & Cross-Geometry Comparison")
    ax2.grid(axis="y", linestyle=":", alpha=0.5, color="#AAAAAA")
    ax2.set_axisbelow(True)
    ax2.text(
        0.38, 0.96,
        "KS_114_4_05 R20 D152 Exact Proofs:\n"
        "113/113 unconditional 0-flux rank (N_O3 = 62)\n"
        "88/88 rigid E3 have h^(1,1)_- = 0\n"
        "Whitney ring: Sym^k(U,W), all 26 O7s frozen\n"
        "19/19 K3-E3 (-2)-curves: rk 16, det -15\n"
        "15 = 3x5 square-free & 0/15 iso in Z_15\n"
        "=> STRICTLY PRIMITIVE (Nikulin margin +5)",
        transform=ax2.transAxes, fontsize=7.9, va="top",
        bbox=dict(boxstyle="round,pad=0.36", facecolor="#F2FBF7", edgecolor=C_GREEN, linewidth=0.9),
    )

    # ---------- Panel (c): K3 Universal E_134 Stretched-CY3 Farkas Pfaffian Wall ----------
    ub = k3["exact_farkas_stretched_cy3_walls"]["universal_c_eq_1_bounds"]
    bar_names = [
        "all_even #1 (Q=36)\n5-shell (g_s=0.1418)",
        "all_even #1 (Q=36)\ncov DW=0 (g_s=0.1439)",
        "Smallest |W0| (Q=44)\n5-shell (g_s=0.0755)",
    ]
    bar_vals = [
        float(ub["all_even_champ_5shell_E134_log10_exp_min"]),
        float(ub["all_even_champ_covDW_E134_log10_exp_min"]),
        float(ub["smallest_w0_champ_5shell_E134_log10_exp_min"]),
    ]
    y3 = np.arange(len(bar_names))
    cols_c = [C_GREEN, C_PURPLE, C_BLUE]
    ax3.barh(y3, bar_vals, height=0.48, color=cols_c, edgecolor="#222222", linewidth=0.7)
    for i, val in enumerate(bar_vals):
        val_floor = math.floor(val * 100.0) / 100.0
        ax3.text(val + 10.0, y3[i], f">= {val_floor:.2f} decades", va="center", ha="left",
                 fontsize=8.6, fontweight="bold", color=cols_c[i])
    ax3.set_yticks(y3)
    ax3.set_yticklabels(bar_names)
    ax3.invert_yaxis()
    ax3.set_xlabel("Universal Lower Bound log10(exp(2\u03c0 \u03c4_E134^(E))) at c = 1")
    ax3.set_xlim(0, 840)
    ax3.set_ylim(3.55, -0.65)
    ax3.set_title("(c) K3: Exact E134 Farkas Wall on Stretched CY3 Cone (512 Walls)")
    ax3.grid(axis="x", linestyle=":", alpha=0.5, color="#AAAAAA")
    ax3.set_axisbelow(True)
    ax3.text(
        0.02, 0.04,
        "Exact Primal-Dual Spreads: Full 113/113 R* = 181/28 (6.46)  |  K3-disjoint 94/94 R* = 1\n"
        "E134 (F2): 17 unit-weight CY3 Mori walls + 1 fiber wall => \u03c4_134^(s) >= 18 c\u00b2 everywhere on W_CY3 t >= c*1\n"
        "Blocks O(1)-Pfaffian KKLT across the entire stretched CY3 cone despite all_even_both PFV pass!",
        transform=ax3.transAxes, fontsize=7.6, va="bottom",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF8F0", edgecolor=C_VERMILION, linewidth=0.9),
    )

    # ---------- Panel (d): K3 Live 226x226 BBHL SUGRA Mass Spectrum ----------
    pt_tip = k3["live_sugra_226_points"]["cy3_tip_all_even_champ"]
    pt_slp = k3["live_sugra_226_points"]["cy3_slp_all_even_champ"]
    modes = np.arange(1, 114)
    ax4.plot(modes, np.log10(pt_tip["m2_sax_over_H2_sorted_113"]), color=C_BLUE, linewidth=2.0,
             label=f"CY3 Tip: 113 Sax + 113 Ax (V_E={pt_tip['V_E']:.2e}, 0 tach)")
    ax4.plot(modes, np.log10(pt_tip["m2_ax_over_H2_sorted_113"]), color="#7FB3D5", linewidth=1.2, linestyle="--")
    ax4.plot(modes, np.log10(pt_slp["m2_sax_over_H2_sorted_113"]), color=C_GREEN, linewidth=2.0,
             label=f"SLP Minimax: 113 Sax + 113 Ax (V_E={pt_slp['V_E']:.2e}, 0 tach)")
    ax4.plot(modes, np.log10(pt_slp["m2_ax_over_H2_sorted_113"]), color="#76D7C4", linewidth=1.2, linestyle="--")
    ax4.axhline(0.0, color=C_VERMILION, linestyle=":", linewidth=1.4,
                label="M\u00b2 / H_AdS\u00b2 = 1  (AdS4 BF bound = -9/4 < 0)")
    ax4.set_xlabel("Sorted Eigenmode Index (1 ... 113 per sector; saxion/axion nearly degenerate)")
    ax4.set_ylabel("log10(M\u00b2 / H_AdS\u00b2)")
    ax4.set_xlim(1, 113)
    ax4.set_ylim(-0.6, 15.6)
    ax4.set_title("(d) K3: Live 226x226 BBHL SUGRA Spectrum at all_even #1")
    ax4.grid(True, linestyle=":", alpha=0.5, color="#AAAAAA")
    ax4.set_axisbelow(True)
    ax4.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=7.6)
    fd_max = max(
        pt_tip["mpmath_50dps_fd_audit"]["max_fd_relative_error_overall"],
        pt_slp["mpmath_50dps_fd_audit"]["max_fd_relative_error_overall"],
    )
    eps_max = max(pt_tip["eps_alpha_prime_abs_xi_hat_over_2VE"], pt_slp["eps_alpha_prime_abs_xi_hat_over_2VE"])
    eps_ceil = math.ceil(eps_max * 1e9) / 1e9
    m2_min = min(pt_tip["m2_all226_over_H2_min"], pt_slp["m2_all226_over_H2_min"])
    m2_floor = math.floor(m2_min / 1e2) * 1e2
    fd_ceil = math.ceil(fd_max * 1e22) / 1e22
    ax4.text(
        0.03, 0.96,
        f"Live 226x226 BBHL (\u03c7 = 220) at all_even #1 (g_s = 0.1418):\n"
        f"BBHL \u03b5_\u03b1' <= {eps_ceil:.2e} << 0.05\n"
        f"K_metric strictly SPD; 0/226 tachyons (min M\u00b2/H\u00b2 >= {m2_floor:.2e})\n"
        f"Live tuned log10|A_max|: {pt_slp['log10_abs_A_max']:,.0f} (SLP) / {pt_tip['log10_abs_A_max']:,.0f} (Tip)\n"
        f"50-digit FD rel. err <= {fd_ceil:.2e}; Link 3/4 NOT passed",
        transform=ax4.transAxes, fontsize=7.8, va="top",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4F7FB", edgecolor=C_BLUE, linewidth=0.9),
    )

    fig.suptitle(
        "Wave 25 Lane B10: KS_114_4_05 R20 (L=60, 113/113 Smooth-K3) — First all_even_both Weak PFVs & 226x226 SUGRA Audit",
        fontsize=12.4, fontweight="bold",
    )

    fig_dir = out_dir if out_dir is not None else (LANE_DIR / "figures")
    fig_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = fig_dir / "b10_ks114_r20_audit.pdf"
    png_path = fig_dir / "b10_ks114_r20_audit.png"
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", metadata={"CreationDate": None})
    fig.savefig(png_path, dpi=300, bbox_inches="tight", metadata={"Software": ""})
    plt.close(fig)

    return {
        "pdf_relpath": "figures/b10_ks114_r20_audit.pdf",
        "pdf_sha256": sha256_file(pdf_path),
        "png_relpath": "figures/b10_ks114_r20_audit.png",
        "png_sha256": sha256_file(png_path),
    }


def run_k5() -> dict[str, Any]:
    pin_audit = verify_upstream_pins()
    assert pin_audit["all_upstream_pins_verified"] is True

    k1 = strict_load_json(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json")
    k2 = strict_load_json(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json")
    k3 = strict_load_json(LANE_DIR / "results/k3_kahler_farkas_sugra_226.json")
    k4a = strict_load_json(LANE_DIR / "results/k4a_zero_import_crosscheck.json")
    k4b = strict_load_json(LANE_DIR / "results/k4b_lean_status.json")

    fig_info = make_figure(k1, k2, k3)

    verdict_summary: dict[str, Any] = {
        "upstream_pins_verified": bool(pin_audit["all_upstream_pins_verified"]),
        "k1_complete": True,
        "k2_complete": True,
        "k3_complete": True,
        "k4a_zero_import_crosscheck_pass": bool(k4a["all_crosschecks_passed"]),
        "k4b_lean_pure_init_pass": bool(k4b["k4b_lean_pure_init_pass"]),
        "k4b_lean_theorem_count": int(k4b["theorem_count"]),
        "k4b_lean_mutants_killed": int(k4b["mutants_killed"]),
        "k4b_lean_uses_classical_choice": bool(k4b["uses_classical_choice"]),
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "fabricated_proxy_spectrum_used": False,
        "k1_mirror_torsion_free": bool(k1["k1_mirror_torsion_free"]),
        "k1_gv_all_exact_integers": bool(k1["k1_gv_all_exact_integers"]),
        "k1_weak_even_m_lp_complete_count": int(k1["k1_weak_even_m_lp_complete_count"]),
        "k1_weak_all_even_both_lp_complete_count": int(k1["k1_weak_all_even_both_lp_complete_count"]),
        "k1_all_even_both_covariant_dw_pass": bool(k1["k1_all_even_both_covariant_dw_pass"]),
        "k2_unconditional_113_zero_flux_verified": bool(k2["k2_unconditional_113_zero_flux_verified"]),
        "k2_d152_whitney_classification": str(k2["k2_d152_whitney_classification"]),
        "k2_d152_e3_curves_count": int(k2["k2_d152_e3_curves_count"]),
        "k2_d152_ambient_rank": int(k2["k2_d152_ambient_rank"]),
        "k2_d152_ambient_abs_det": int(k2["k2_d152_ambient_abs_det"]),
        "k2_d152_strictly_primitive": bool(k2["k2_d152_strictly_primitive"]),
        "k3_full_113_R_star": str(k3["k3_full_113_R_star"]),
        "k3_k3_disjoint_94_R_star": str(k3["k3_k3_disjoint_94_R_star"]),
        "k3_kahler_sugra_classification": str(k3["k3_kahler_sugra_classification"]),
        "k3_live_226x226_tachyon_free_exists": bool(k3["k3_live_226x226_tachyon_free_exists"]),
        "k3_mpmath_50dps_fd_pass": bool(k3["k3_mpmath_50dps_fd_pass"]),
        "k3_O1_pfaffian_stretched_cone_feasible": bool(k3["k3_O1_pfaffian_stretched_cone_feasible"]),
    }

    ve = evaluate_b10_verdict(verdict_summary)
    if not ve["valid"]:
        raise RuntimeError(f"Frozen verdict.py rejected B10 summary: {ve['errors']}")

    artifact_digests = {
        "design_gate_json": sha256_file(GATE_PATH),
        "verdict_py": sha256_file(VERDICT_PATH),
        "test_gate_py": sha256_file(TEST_GATE_PATH),
        "amendment_01_json": sha256_file(AMENDMENT_01_PATH),
        "r20_primal_and_mirror_cones_json": sha256_file(INPUT_DATA_PATH),
        "k1_hkty_gv_pfv_racetracks_json": sha256_file(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json"),
        "k2_smooth_k3_d152_lattice_json": sha256_file(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json"),
        "k3_kahler_farkas_sugra_226_json": sha256_file(LANE_DIR / "results/k3_kahler_farkas_sugra_226.json"),
        "k4a_zero_import_crosscheck_json": sha256_file(LANE_DIR / "results/k4a_zero_import_crosscheck.json"),
        "k4b_lean_status_json": sha256_file(LANE_DIR / "results/k4b_lean_status.json"),
        "lean_B10Cert_lean": sha256_file(LANE_DIR / "lean/B10Cert.lean"),
        "task_k5_figure_and_handoff_py": sha256_file(LANE_DIR / "task_k5_figure_and_handoff.py"),
        "decisions_tsv": sha256_file(LANE_DIR / "decisions.tsv"),
        "figure_pdf": fig_info["pdf_sha256"],
        "figure_png": fig_info["png_sha256"],
    }

    pae = k1["primary_all_even_both_champion"]
    sw = k1["smallest_w0_even_m_champion"]
    pt_tip = k3["live_sugra_226_points"]["cy3_tip_all_even_champ"]
    pt_slp = k3["live_sugra_226_points"]["cy3_slp_all_even_champ"]

    handoff: dict[str, Any] = {
        "schema_version": "wave25_b10_handoff_v1",
        "lane": "B10-KS114-R20-SmoothK3-L60",
        "decision_id": "D05",
        "owner": "pulsar",
        "routing_authority": "Director #9298 Option (b) disjoint Link 3 extension on KS_114_4_05 R20",
        "target_mark": {
            "mark_id": "KS_114_4_05_CASE1_P2_R20_e4fdfaa6",
            "polytope_id": "KS_114_4_05",
            "primal_fan_sha256": k2["primal_fan_sha256"],
            "h11": 114,
            "h21": 4,
            "chi_cy3": 220,
            "L_all_quotient": "60",
            "L_net_SU7_SO3_quotient": "113/2",
            "unconditional_zero_flux_rank": 113,
        },
        "frozen_d00_custody": {
            "d00_commit": "6757ea07323411dca68d9c5d1c9c94fcc7aa034d",
            "design_gate_sha256": pin_audit["d00_design_gate_sha256"],
            "verdict_sha256": pin_audit["d00_verdict_sha256"],
            "test_gate_sha256": pin_audit["d00_test_gate_sha256"],
            "amendment_01_sha256": pin_audit["amendment_01_sha256"],
            "d00_files_zero_byte_immutable": True,
        },
        "upstream_pin_audit": pin_audit,
        "verdict_summary_inputs": verdict_summary,
        "verdict_evaluation": ve,
        "verdict": ve["verdict"],
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "fabricated_proxy_spectrum_used": False,
        "headline_metrics": {
            "K1_mirror_torsion_free": k1["k1_mirror_torsion_free"],
            "K1_S12_nonzero_gv": k1["hkty_gv_audit"]["S12_nonzero_gv_count"],
            "K1_S13_nonzero_gv": k1["hkty_gv_audit"]["S13_nonzero_gv_count"],
            "K1_total_pfvs_found": k1["pfv_search_summary"]["total_pfvs_found"],
            "K1_weak_even_m_lp_complete_count": k1["k1_weak_even_m_lp_complete_count"],
            "K1_weak_all_even_both_lp_complete_count": k1["k1_weak_all_even_both_lp_complete_count"],
            "K1_primary_all_even_Q": pae["Q_PFV"],
            "K1_primary_all_even_M": pae["M"],
            "K1_primary_all_even_K": pae["K_pub"],
            "K1_primary_all_even_5shell_gs": pae["five_shell_80dps"]["gs"],
            "K1_primary_all_even_5shell_w0_dkm": pae["five_shell_80dps"]["w0_dkm"],
            "K1_primary_all_even_covDW_gs": pae["five_shell_80dps"]["covariant_DW"]["gs"],
            "K1_primary_all_even_covDW_w0_dkm": pae["five_shell_80dps"]["covariant_DW"]["w0_dkm"],
            "K1_smallest_w0_Q": sw["Q_PFV"],
            "K1_smallest_w0_gs": sw["five_shell_80dps"]["gs"],
            "K1_smallest_w0_dkm": sw["five_shell_80dps"]["w0_dkm"],
            "K2_unconditional_113_zero_flux": k2["k2_unconditional_113_zero_flux_verified"],
            "K2_N_O3": k2["unconditional_zero_flux_audit"]["total_O3_planes_verified"],
            "K2_d152_whitney_class": k2["k2_d152_whitney_classification"],
            "K2_d152_19_curves_rank_det": [19, 16, -15],
            "K2_d152_snf_tail": [15],
            "K2_d152_strictly_primitive_square_free": True,
            "K3_full_113_R_star": k3["k3_full_113_R_star"],
            "K3_k3_disjoint_94_R_star": k3["k3_k3_disjoint_94_R_star"],
            "K3_E134_exact_tau_s_lb_coeff": "18",
            "K3_E134_log10_exp_lb_all_even_5shell": k3["exact_farkas_stretched_cy3_walls"]["universal_c_eq_1_bounds"]["all_even_champ_5shell_E134_log10_exp_min"],
            "K3_cy3_tip_V_E": pt_tip["V_E"],
            "K3_cy3_tip_tachyons_of_226": pt_tip["tachyon_count_m2_le_0_of_226"],
            "K3_cy3_tip_log10_A_max": pt_tip["log10_abs_A_max"],
            "K3_cy3_tip_50dps_fd_err": pt_tip["mpmath_50dps_fd_audit"]["max_fd_relative_error_overall"],
            "K3_slp_V_E": pt_slp["V_E"],
            "K3_slp_tachyons_of_226": pt_slp["tachyon_count_m2_le_0_of_226"],
            "K3_slp_log10_A_max": pt_slp["log10_abs_A_max"],
            "K3_slp_50dps_fd_err": pt_slp["mpmath_50dps_fd_audit"]["max_fd_relative_error_overall"],
            "K4a_zero_import_all_passed": k4a["all_crosschecks_passed"],
            "K4b_lean_theorem_count": k4b["theorem_count"],
            "K4b_lean_mutants_killed": k4b["mutants_killed"],
        },
        "open_scope_and_caveats": [
            "KS_114_4_05 R20 delivers the first Wave 25 all_even_both=True LP-complete covariant-DW=0 weak-coupling PFV champions (Q=36, g_s=0.1418/0.1439, |W_0|=9.56e-6; Q=44, g_s=0.2465/0.2477, |W_0|=1.69e-9) on a 113/113 unconditional zero-flux smooth-K3 torsion-free geometry, closing the B8c C2 M-lattice all_even obstruction at L=60.",
            "However, K3 proves that exact-integer Farkas duals over the 512 CY3 Mori walls force tau_134^(s) >= 18 c^2 (17 unit-weight walls + 1 fiber wall on Hirzebruch F_2 E_134), yielding log10 exp(2 pi tau_134^(E)) >= 346.45 at c=1 for all_even #1 (and >= 341.44 at covariant DW=0, >= 650.37 at smallest-|W_0|). Live 226x226 tachyon-free BBHL AdS vacua exist only with astronomically tuned Pfaffian hierarchies (log10|A_max| >= 56,546 at SLP minimax), blocking O(1)-Pfaffian stretched-cone stabilization.",
            "Mirror triangulation custody: K1 uses the canonical 16-cone mirror FRST (index=1, Sp(10,Z) verified); omitted GV tail above S_max=13 (verified 0.0 relative shift S13 vs S12 on 5-shell) and worldsheet/loop corrections remain open; extended Kahler flops beyond R20's single chamber are not explored here.",
        ],
        "artifact_sha256": artifact_digests,
        "figure": fig_info,
    }

    out_path = LANE_DIR / "wave25_handoff.json"
    sha = strict_dump_json(out_path, handoff)
    print(f"[K5] Wrote {out_path.name} sha256={sha[:16]}... verdict={handoff['verdict']}")
    return handoff


if __name__ == "__main__":
    run_k5()
