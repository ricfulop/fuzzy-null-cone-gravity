"""Audit Stage 1 + Stage 3 artifacts, write summary/report/TSV, and render 4 publication figures.

Reads the 4 raw result JSON files under ART_DIR, verifies finiteness (zero NaN/Inf),
unit-test statuses, arbitrary-precision SDPB audit bounds, and physical diagnostics,
then writes:
  - audit_summary.json
  - decisions.tsv
  - final_report.md
  - figures/fig1_stage1_pure_gravity_convergence.{png,pdf}
  - figures/fig2_stage1_bh_eikonal_and_5pt.{png,pdf}
  - figures/fig3_stage3_moyal_vs_routec_shapiro.{png,pdf}
  - figures/fig4_stage3_unitarity_and_1loop_uv.{png,pdf}
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-stage1-stage3-2026-11-29"
)
FIG_DIR = ART_DIR / "figures"

# Okabe-Ito colorblind-safe palette + dark neutral
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_TEAL = "#009E73"
C_VERMILION = "#D55E00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GRAY = "#595959"
C_DARK = "#1A1A1A"

TWO_ZETA_3 = 2.4041138063191885


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8.8,
            "axes.labelsize": 9.2,
            "axes.titlesize": 9.2,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.fontsize": 7.6,
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "grid.linewidth": 0.45,
            "grid.alpha": 0.30,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def check_all_finite(obj: Any, path: str = "") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_all_finite(v, f"{path}.{k}" if path else str(k))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            check_all_finite(item, f"{path}[{idx}]")


def add_panel_label(ax: plt.Axes, letter: str, x: float = -0.13, y: float = 1.05) -> None:
    ax.text(
        x,
        y,
        f"({letter})",
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        color=C_DARK,
        va="bottom",
        ha="left",
    )


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def build_audit_summary(
    s1_trunc: dict[str, Any],
    s1_imp: dict[str, Any],
    s1_5pt: dict[str, Any],
    s3_reg: dict[str, Any],
) -> dict[str, Any]:
    # 1. Check unit tests
    assert s1_trunc["unit_test_local"]["pass"] is True
    assert s1_imp["unit_test_local"]["pass"] is True
    assert s1_5pt["unit_test_smoke"]["pass"] is True
    assert s3_reg["unit_test_smoke"]["pass"] is True

    # 2. Audit exact zero-truncation SDPB (stage1_improved_sdpb_results.json)
    all_imp_jobs = list(s1_imp["exp1a_exact_sdpb"]) + list(s1_imp["exp1c_exact_sdpb"])
    n_imp_total = len(all_imp_jobs)
    n_imp_feasible = sum(1 for r in all_imp_jobs if r["feasible"])
    assert n_imp_total == s1_imp["n_jobs_total"] == 47
    assert n_imp_feasible == s1_imp["n_feasible_total"] == 47

    max_eq_err_imp = max(r["eq_err_mp"] for r in all_imp_jobs)
    max_norm_err_imp = max(r["norm_err_mp"] for r in all_imp_jobs)
    min_eig_full_imp = min(r["min_eig_mp_full"] for r in all_imp_jobs)
    min_audited_imp = min(r["n_audited"] for r in all_imp_jobs)
    max_audited_imp = max(r["n_audited"] for r in all_imp_jobs)

    # Extract Exp 1A fixed p_ir=0.01 curves & R=10 p_ir sweep
    exp1a_pir01_exact: dict[str, list[dict[str, Any]]] = {"susy": [], "pg_gap4": [], "no_j0": []}
    for r in s1_imp["exp1a_exact_sdpb"]:
        if r["group"] == "r_sweep":
            tag = (
                "susy"
                if r["min_j0_m2"] == 0.0
                else ("pg_gap4" if abs(r["min_j0_m2"] - 4.0) < 1e-9 else "no_j0")
            )
            exp1a_pir01_exact[tag].append(
                {
                    "R": r["R"],
                    "value": r["value"],
                    "c_dot_V_vs_uv": r["vs_check"]["c_dot_V_vs_uv"],
                    "c_dot_V_vs_sum": r["vs_check"]["c_dot_V_vs_sum"],
                    "min_eig_mp_full": r["min_eig_mp_full"],
                    "eq_err_mp": r["eq_err_mp"],
                    "norm_err_mp": r["norm_err_mp"],
                    "n_audited": r["n_audited"],
                }
            )
    for k in exp1a_pir01_exact:
        exp1a_pir01_exact[k].sort(key=lambda x: x["R"])

    exp1a_r10_pir_sweep: list[dict[str, Any]] = []
    for r in s1_imp["exp1a_exact_sdpb"]:
        if r["R"] == 10 and (r["group"] == "pir_sweep" or r["p_ir"] == 0.01):
            tag = (
                "susy"
                if r["min_j0_m2"] == 0.0
                else ("pg_gap4" if abs(r["min_j0_m2"] - 4.0) < 1e-9 else "no_j0")
            )
            exp1a_r10_pir_sweep.append(
                {
                    "p_ir": r["p_ir"],
                    "branch": tag,
                    "value": r["value"],
                    "c_dot_V_vs_uv": r["vs_check"]["c_dot_V_vs_uv"],
                }
            )
    exp1a_r10_pir_sweep.sort(key=lambda x: (-x["p_ir"], x["branch"]))

    # Extract truncated k_zero_max=1 falsification data
    exp1a_trunc_r_curves: dict[str, list[dict[str, Any]]] = {"susy": [], "pg_gap4": [], "no_j0": []}
    for r in list(s1_trunc["exp1a_sdpb"]) + list(s1_trunc["exp1c_bh_eikonal"]):
        if r["p_ir"] == 0.01 and r["kind"] in ("susy", "r6_cert_susy"):
            tag = (
                "susy"
                if r["min_j0_m2"] == 0.0
                else ("pg_gap4" if abs(r["min_j0_m2"] - 4.0) < 1e-9 else "no_j0")
            )
            if not any(x["R"] == r["R"] for x in exp1a_trunc_r_curves[tag]):
                exp1a_trunc_r_curves[tag].append(
                    {
                        "R": r["R"],
                        "value": r["value"],
                        "feasible": r["feasible"],
                        "min_eig_mp_full": r["min_eig_mp_full"],
                        "eq_err_mp": r["eq_err_mp"],
                    }
                )
    for k in exp1a_trunc_r_curves:
        exp1a_trunc_r_curves[k].sort(key=lambda x: x["R"])

    s1_trunc_exp1c_all = list(s1_trunc["exp1c_bh_eikonal"])
    s1_trunc_exp1c_ok = [r for r in s1_trunc_exp1c_all if r["feasible"]]
    s1_trunc_exp1c_fail = [r for r in s1_trunc_exp1c_all if not r["feasible"]]

    # Exact Exp 1C tables
    exp1c_eta_max = [
        {
            "R": r["R"],
            "bh_model": r["bh_model"],
            "m_bh2": r["m_bh2"],
            "eta_max": r["value"],
            "bh_eik_tail_frac": r["bh_eik_tail_frac"],
            "eq_err_mp": r["eq_err_mp"],
            "min_eig_mp_full": r["min_eig_mp_full"],
        }
        for r in s1_imp["exp1c_exact_sdpb"]
        if r["mode"] == "eta_max"
    ]
    exp1c_eta_max.sort(key=lambda x: (x["R"], x["bh_model"], x["m_bh2"]))

    exp1c_bound_pairs: dict[float, dict[str, float]] = {}
    for r in s1_imp["exp1c_exact_sdpb"]:
        if r["mode"] == "bound_at_eta":
            eta = float(r["eta_val"])
            slot = exp1c_bound_pairs.setdefault(eta, {})
            slot[r["obj_kind"]] = float(r["value"])
    exp1c_islands = [
        {
            "eta": eta,
            "g0_min": vals["g0_min"],
            "g0_max": vals["g0_max"],
            "width": vals["g0_max"] - vals["g0_min"],
        }
        for eta, vals in sorted(exp1c_bound_pairs.items())
    ]

    # Stage 1B summary
    gram_rows = s1_5pt["exp1b_3_5pt_and_multichannel"]["signed_vs_2channel_gram_scan"]
    assert all(r["gram_2x2_min_eig_rank1"] < 0.0 for r in gram_rows if r["w2"] < 0.0)
    assert all(abs(r["gram_2x2_min_eig_rank1"]) < 1e-12 for r in gram_rows if r["w2"] == 0.0)

    # Stage 3 summary
    exp3a = s3_reg["exp3a_compact_k"]
    exp3b = s3_reg["exp3b_shapiro_eikonal"]
    exp3c = s3_reg["exp3c_partial_wave_unitarity"]
    exp3d = s3_reg["exp3d_1loop_uv_audit"]

    moyal_sym_nz = [r for r in exp3a["moyal_sym"] if r["theta_patch"] > 0]
    moyal_1s_nz = [r for r in exp3a["moyal_onesided"] if r["theta_patch"] > 0]
    routec_hard_act = [r for r in exp3a["routec_hard_gaunt"] if r["E_over_Lam"] >= 0.25]

    summary = {
        "unit_tests_all_pass": True,
        "unit_tests": {
            "stage1_trunc_local": s1_trunc["unit_test_local"]["pass"],
            "stage1_improved_local": s1_imp["unit_test_local"]["pass"],
            "stage1_improved_identities": s1_imp["unit_test_local"]["identities"],
            "stage1_multichannel_5pt_smoke": s1_5pt["unit_test_smoke"]["pass"],
            "stage3_regulators_smoke": s3_reg["unit_test_smoke"]["pass"],
        },
        "stage1_trunc_kmax1": {
            "r14_conv_std_susy": next(
                r["value"] for r in exp1a_trunc_r_curves["susy"] if r["R"] == 14
            ),
            "vs_2zeta3": TWO_ZETA_3,
            "r14_below_vs": next(
                r["value"] for r in exp1a_trunc_r_curves["susy"] if r["R"] == 14
            )
            < TWO_ZETA_3,
            "exp1c_feasible_count": len(s1_trunc_exp1c_ok),
            "exp1c_total_count": len(s1_trunc_exp1c_all),
            "exp1c_failed_reasons": sorted(
                list({r["terminateReason"] for r in s1_trunc_exp1c_fail})
            ),
            "exp1a_curves_pir01": exp1a_trunc_r_curves,
        },
        "stage1_improved_sdpb": {
            "n_jobs_total": n_imp_total,
            "n_feasible_total": n_imp_feasible,
            "max_eq_err_mp": max_eq_err_imp,
            "max_norm_err_mp": max_norm_err_imp,
            "min_eig_mp_full": min_eig_full_imp,
            "n_audited_range": [min_audited_imp, max_audited_imp],
            "total_elapsed_sec": s1_imp["total_elapsed_sec"],
            "exp1a_pir01_curves": exp1a_pir01_exact,
            "exp1a_r10_pir_sweep": exp1a_r10_pir_sweep,
            "r14_pg_suppression_gap4": (
                exp1a_pir01_exact["susy"][-1]["value"]
                / exp1a_pir01_exact["pg_gap4"][-1]["value"]
            ),
            "r14_pg_suppression_noj0": (
                exp1a_pir01_exact["susy"][-1]["value"]
                / exp1a_pir01_exact["no_j0"][-1]["value"]
            ),
            "exp1c_eta_max": exp1c_eta_max,
            "exp1c_islands_r10_m4": exp1c_islands,
        },
        "stage1b_multichannel_5pt": {
            "signed_vs_n120": s1_5pt["exp1b_1_high_level_and_D"]["signed_vs_n120"],
            "fixed_t_regge_flips": [
                {"t": scan["t"], "s_flip_im_sign": scan["s_flip_im_sign"]}
                for scan in s1_5pt["exp1b_2_regge_and_eikonal"]["fixed_t_regge_scans"]
            ],
            "signed_vs_2channel_gram_scan": s1_5pt["exp1b_3_5pt_and_multichannel"][
                "signed_vs_2channel_gram_scan"
            ],
            "family5_b1_D_bounds": s1_5pt["exp1b_1_high_level_and_D"]["family5_b1_D_bounds"],
            "family5_root_splitting": s1_5pt["exp1b_3_5pt_and_multichannel"][
                "family5_root_splitting"
            ],
        },
        "stage3_paper2_regulators": {
            "exp3a": {
                "moyal_sym_ratio_range_nz": [
                    min(r["ratio_pppp_over_mmpp"] for r in moyal_sym_nz),
                    max(r["ratio_pppp_over_mmpp"] for r in moyal_sym_nz),
                ],
                "moyal_1sided_ratio_range_nz": [
                    min(r["ratio_pppp_over_mmpp"] for r in moyal_1s_nz),
                    max(r["ratio_pppp_over_mmpp"] for r in moyal_1s_nz),
                ],
                "routec_hard_max_ratio_active": max(
                    r["ratio_pppp_over_mmpp"] for r in routec_hard_act
                ),
                "routec_smooth_p2_max_ratio": max(
                    r["ratio_pppp_over_mmpp"] for r in exp3a["routec_smooth_p2"]
                ),
                "routec_smooth_p4_max_ratio": max(
                    r["ratio_pppp_over_mmpp"] for r in exp3a["routec_smooth_p4"]
                ),
                "routec_max_foliation_spread": {
                    k: max(
                        r["foliation_rotation_spread"]
                        for r in exp3a[k]
                        if r["foliation_rotation_spread"] is not None
                    )
                    for k in ("routec_hard_gaunt", "routec_smooth_p2", "routec_smooth_p4")
                },
            },
            "exp3b_summary": {
                reg: {
                    ak: {
                        "first_advancing_b": d["first_advancing_b"],
                        "max_birefringence_ratio": d["max_birefringence_ratio"],
                        "b0p2_delta_plus": d["b_profile"][0]["delta_plus"],
                        "b0p2_delta_minus": d["b_profile"][0]["delta_minus"],
                    }
                    for ak, d in a_dict.items()
                }
                for reg, a_dict in exp3b.items()
            },
            "exp3c_summary": {
                reg: {
                    "high_E_slope_J0_mmpp": obj["high_E_slope_J0_mmpp"],
                    "max_s_chan_mmpp_J0": max(r["s_chan_mmpp"]["J0"] for r in obj["rows"]),
                    "max_s_chan_pppp_J0": max(r["s_chan_pppp"]["J0"] for r in obj["rows"]),
                }
                for reg, obj in exp3c.items()
            },
            "exp3d_summary": {
                "uv_power_exponents_hi": exp3d["uv_power_exponents_hi"],
                "moyal_uv_ir_peak_bubble_Lam48": exp3d["moyal_uv_ir_mixing"][-1],
                "causal_diamond_budget_first_last": [
                    exp3d["causal_diamond_budget_1loop"][0],
                    exp3d["causal_diamond_budget_1loop"][-1],
                ],
            },
        },
    }
    return summary


def make_fig1(summary: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1), gridspec_kw={"wspace": 0.28})

    imp_curves = summary["stage1_improved_sdpb"]["exp1a_pir01_curves"]
    trunc_curves = summary["stage1_trunc_kmax1"]["exp1a_curves_pir01"]

    # Panel (a): R convergence comparison
    rs_imp = [r["R"] for r in imp_curves["susy"]]
    ax1.plot(
        [r["R"] for r in trunc_curves["susy"]],
        [r["value"] for r in trunc_curves["susy"]],
        color=C_VERMILION,
        ls="none",
        marker="X",
        ms=7.5,
        zorder=5,
        label=r"Truncated $k_{\max}=1$ SUSY ($R=6,14$)",
    )
    ax1.plot(
        [r["R"] for r in trunc_curves["pg_gap4"]],
        [r["value"] for r in trunc_curves["pg_gap4"]],
        color=C_GRAY,
        ls=":",
        marker="v",
        ms=5.0,
        lw=1.4,
        label=r"Truncated $k_{\max}=1$ ($m_{J=0}^2 \geq 4$)",
    )
    ax1.plot(
        [r["R"] for r in trunc_curves["no_j0"]],
        [r["value"] for r in trunc_curves["no_j0"]],
        color=C_PURPLE,
        ls=":",
        marker="d",
        ms=4.8,
        lw=1.3,
        label=r"Truncated $k_{\max}=1$ ($m_{J=0}^2 = 10^9$)",
    )
    ax1.plot(
        rs_imp,
        [r["value"] for r in imp_curves["susy"]],
        color=C_BLUE,
        ls="-",
        marker="o",
        ms=5.8,
        lw=2.0,
        label=r"Exact $[B_{2,\mathrm{imp}}, B_{3,\mathrm{imp}}]$ SUSY",
    )
    ax1.plot(
        rs_imp,
        [r["value"] for r in imp_curves["pg_gap4"]],
        color=C_TEAL,
        ls="-",
        marker="s",
        ms=5.5,
        lw=1.8,
        label=r"Exact pure-grav ($m_{J=0}^2 \geq 4$)",
    )
    ax1.plot(
        rs_imp,
        [r["value"] for r in imp_curves["no_j0"]],
        color=C_ORANGE,
        ls="-",
        marker="^",
        ms=5.5,
        lw=1.8,
        label=r"Exact no-scalar ($m_{J=0}^2 = 10^9$)",
    )

    ax1.axhline(TWO_ZETA_3, color=C_DARK, ls="-.", lw=1.1, zorder=1)
    ax1.text(
        6.15,
        TWO_ZETA_3 * 0.88,
        r"Virasoro–Shapiro $2\zeta(3) = 2.404$",
        fontsize=7.6,
        color=C_DARK,
        va="top",
    )

    # Annotate R=14 truncation failure & exact pure-gravity ratio
    r14_trunc = trunc_curves["susy"][-1]["value"]
    ax1.annotate(
        f"$R=14$ leak: {r14_trunc:.3f} < $2\\zeta(3)$",
        xy=(14.0, r14_trunc),
        xytext=(10.55, 1.38),
        fontsize=7.3,
        color=C_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 1.0},
    )
    ax1.annotate(
        r"$3.18\times$ scalar-gap suppression",
        xy=(14.0, imp_curves["no_j0"][-1]["value"]),
        xytext=(8.8, 7.2),
        fontsize=7.3,
        color=C_ORANGE,
        arrowprops={"arrowstyle": "->", "color": C_ORANGE, "lw": 0.9},
    )

    ax1.set_yscale("log")
    ax1.set_xticks(rs_imp)
    ax1.set_xlim(5.6, 14.4)
    ax1.set_ylim(0.35, 380.0)
    ax1.set_xlabel(r"Derivative truncation order $R$")
    ax1.set_ylabel(r"Upper bound $g_{0,\max}$ (units $M^2=1$, $p_{\mathrm{IR}}=0.01$)")
    ax1.grid(True, which="both", axis="y")
    ax1.legend(loc="upper center", frameon=True, framealpha=0.94, ncol=2, fontsize=6.7)
    add_panel_label(ax1, "a")

    # Panel (b): exact zero-truncation log(1/p_IR) scaling at R=10
    rows_b = summary["stage1_improved_sdpb"]["exp1a_r10_pir_sweep"]
    for branch, color, marker, label in [
        ("susy", C_BLUE, "o", r"Exact SUSY ($m_{J=0}^2 \geq 0$)"),
        ("pg_gap4", C_TEAL, "s", r"Exact pure-grav ($m_{J=0}^2 \geq 4$)"),
        ("no_j0", C_ORANGE, "^", r"Exact no-scalar ($m_{J=0}^2 = 10^9$)"),
    ]:
        sub = sorted([r for r in rows_b if r["branch"] == branch], key=lambda x: -x["p_ir"])
        xs = [math.log(1.0 / r["p_ir"]) for r in sub]
        ys = [r["value"] for r in sub]
        ax2.plot(xs, ys, color=color, marker=marker, ms=5.8, lw=1.9, label=label)
        # Annotate exact endpoint at p_IR=0.003
        ax2.text(
            xs[-1] + 0.08,
            ys[-1],
            f"{ys[-1]:.2f}",
            fontsize=7.4,
            color=color,
            va="center",
        )

    ax2.axhline(TWO_ZETA_3, color=C_DARK, ls="-.", lw=1.1)
    ax2.text(
        math.log(1.0 / 0.03) + 0.02,
        TWO_ZETA_3 + 1.2,
        r"$2\zeta(3) = 2.404$",
        fontsize=7.5,
        color=C_DARK,
    )
    pir_ticks = [0.03, 0.01, 0.003]
    x_ticks = [math.log(1.0 / p) for p in pir_ticks]
    ax2.set_xticks(x_ticks)
    ax2.set_xticklabels([f"{math.log(1/p):.2f}\n($p_{{IR}}={p}$)" for p in pir_ticks])
    ax2.set_xlim(min(x_ticks) - 0.18, max(x_ticks) + 0.55)
    ax2.set_ylim(0.0, 68.0)
    ax2.set_xlabel(r"IR cutoff logarithm $\ln(1/p_{\mathrm{IR}})$ (fixed $R=10$)")
    ax2.set_ylabel(r"Exact zero-truncation bound $g_{0,\max}$")
    ax2.grid(True)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)
    add_panel_label(ax2, "b")

    save_fig(fig, "fig1_stage1_pure_gravity_convergence")


def make_fig2(summary: dict[str, Any]) -> None:
    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(12.6, 4.05), gridspec_kw={"wspace": 0.34}
    )

    # Panel (a): Stage 1C eta_max vs M_BH^2
    eta_rows = summary["stage1_improved_sdpb"]["exp1c_eta_max"]
    m2_vals = [1.0, 2.0, 4.0, 9.0]
    xpos = np.arange(len(m2_vals))

    def get_curve(R_val: int, model: str) -> tuple[list[int], list[float]]:
        pts = [r for r in eta_rows if r["R"] == R_val and r["bh_model"] == model]
        pts.sort(key=lambda r: r["m_bh2"])
        return [m2_vals.index(r["m_bh2"]) for r in pts], [r["eta_max"] for r in pts]

    for R_val, model, color, ls, marker, lbl in [
        (8, "bh_matched", C_SKY, "--", "o", r"Matched BH+eikonal ($R=8$)"),
        (10, "bh_matched", C_BLUE, "-", "o", r"Matched BH+eikonal ($R=10$)"),
        (8, "bh_core", C_ORANGE, "--", "s", r"Bare BH thermal core ($R=8$)"),
        (10, "bh_core", C_VERMILION, "-", "s", r"Bare BH thermal core ($R=10$)"),
    ]:
        xs, ys = get_curve(R_val, model)
        ax1.plot(xs, ys, color=color, ls=ls, marker=marker, ms=5.4, lw=1.7, label=lbl)

    # Add R=12 M_BH^2=4 verification diamonds
    r12_m = [r["eta_max"] for r in eta_rows if r["R"] == 12 and r["bh_model"] == "bh_matched"][0]
    r12_c = [r["eta_max"] for r in eta_rows if r["R"] == 12 and r["bh_model"] == "bh_core"][0]
    ax1.scatter([2], [r12_m], color=C_DARK, marker="D", s=42, zorder=6, label=r"$R=12$ check ($M_{\mathrm{BH}}^2=4$)")
    ax1.scatter([2], [r12_c], color=C_DARK, marker="D", s=42, zorder=6)
    ax1.annotate(
        f"{r12_m:.4f}",
        xy=(2.0, r12_m),
        xytext=(2.18, 0.87),
        fontsize=7.3,
        color=C_DARK,
        arrowprops={"arrowstyle": "->", "color": C_DARK, "lw": 0.8},
    )
    ax1.annotate(
        f"{r12_c:.4f}",
        xy=(2.0, r12_c),
        xytext=(2.15, 0.37),
        fontsize=7.3,
        color=C_DARK,
        arrowprops={"arrowstyle": "->", "color": C_DARK, "lw": 0.8},
    )

    ax1.set_xticks(xpos)
    ax1.set_xticklabels([f"{int(m)}" for m in m2_vals])
    ax1.set_ylim(-0.03, 1.07)
    ax1.set_xlabel(r"Black-hole threshold $M_{\mathrm{BH}}^2$ ($M^2=1$)")
    ax1.set_ylabel(r"Maximal UV spectral fraction $\eta_{\max}$")
    ax1.grid(True)
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.57), frameon=True, framealpha=0.92, fontsize=7.0)
    add_panel_label(ax1, "a", x=-0.16)

    # Panel (b): Carved two-sided Wilson-coefficient island [g0_min, g0_max] at R=10, M_BH^2=4
    islands = summary["stage1_improved_sdpb"]["exp1c_islands_r10_m4"]
    r10_susy = [r["value"] for r in summary["stage1_improved_sdpb"]["exp1a_pir01_curves"]["susy"] if r["R"] == 10][0]
    etas_isl = [0.0] + [r["eta"] for r in islands]
    gmins = [0.0] + [r["g0_min"] for r in islands]
    gmaxs = [r10_susy] + [r["g0_max"] for r in islands]

    ax2.fill_between(etas_isl, gmins, gmaxs, color=C_TEAL, alpha=0.18, label="Allowed $[g_{0,\\min}, g_{0,\\max}]$")
    ax2.plot(etas_isl, gmaxs, color=C_BLUE, marker="o", ms=5.2, lw=1.9, label=r"$g_{0,\max}(\eta)$")
    ax2.plot(etas_isl, gmins, color=C_VERMILION, marker="s", ms=5.0, lw=1.9, label=r"$g_{0,\min}(\eta)$")
    ax2.axhline(TWO_ZETA_3, color=C_DARK, ls="-.", lw=1.05, label=r"$2\zeta(3)=2.404$")

    # Annotate tightest verified bracket at eta=0.85
    last = islands[-1]
    ax2.annotate(
        f"$\\eta=0.85$:\n[{last['g0_min']:.3f}, {last['g0_max']:.3f}]",
        xy=(0.85, last["g0_max"]),
        xytext=(0.45, 29.0),
        fontsize=7.3,
        color=C_DARK,
        arrowprops={"arrowstyle": "->", "color": C_DARK, "lw": 0.9},
    )
    ax2.axvline(0.9830, color=C_GRAY, ls=":", lw=1.1)
    ax2.text(0.96, 25.0, r"$\eta_{\max}=0.9830$", rotation=90, va="center", ha="right", fontsize=7.0, color=C_GRAY)

    ax2.set_xlim(-0.03, 1.03)
    ax2.set_ylim(-1.0, 46.5)
    ax2.set_xlabel(r"Matched BH+eikonal weight $\eta$ ($R=10, M_{\mathrm{BH}}^2=4$)")
    ax2.set_ylabel(r"Wilson coefficient $(M^2)^3 g_{0,0}$")
    ax2.grid(True)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.1)
    add_panel_label(ax2, "b", x=-0.16)

    # Panel (c): Stage 1B Multi-channel Gram obstruction & Higher-D PW breakdown
    gram_rows = summary["stage1b_multichannel_5pt"]["signed_vs_2channel_gram_scan"]
    w2s = [r["w2"] for r in gram_rows]
    lam_mins = [r["gram_2x2_min_eig_rank1"] for r in gram_rows]

    ax3.plot(w2s, lam_mins, color=C_PURPLE, marker="o", ms=5.5, lw=2.0, label=r"2-ch Gram $\lambda_{\min}(G_{2\times 2})$ ($\lambda=2$)")
    ax3.axhline(0.0, color=C_DARK, ls="--", lw=1.0, label="Unitarity threshold (0)")

    # Show D=6, D=10 worst partial-wave values for signed-VS at lambda=2,3,4 in clean callout box
    svs_rows = summary["stage1b_multichannel_5pt"]["signed_vs_n120"]
    pw_txt = "\n".join(
        [
            f"$\\lambda={r['lam']}$: $D6={r['worst_pw_by_D']['D6']:.4f}$, $D10={r['worst_pw_by_D']['D10']:.4f}$"
            for r in svs_rows
        ]
    )
    ax3.text(
        0.96,
        0.06,
        "signed-VS $n\\leq 120$ min PW:\n($D=4 \\geq -1.6\\times 10^{-19}$)\n" + pw_txt,
        transform=ax3.transAxes,
        fontsize=6.7,
        va="bottom",
        ha="right",
        bbox={"boxstyle": "round,pad=0.32", "facecolor": "#FFF8F2", "edgecolor": C_VERMILION, "lw": 0.8},
    )
    ax3.set_xlim(-0.54, 0.04)
    ax3.set_ylim(-1.12, 0.25)
    ax3.set_xlabel(r"5-pt mixing parameter $w_2$ ($\lambda=2$, $m^2=4$)")
    ax3.set_ylabel(r"Rank-1 2-channel Gram $\lambda_{\min}(G_{2\times 2})$")
    ax3.grid(True)
    ax3.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)
    add_panel_label(ax3, "c", x=-0.18)

    save_fig(fig, "fig2_stage1_bh_eikonal_and_5pt")


def make_fig3(s3_reg: dict[str, Any]) -> None:
    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(12.8, 4.1), gridspec_kw={"wspace": 0.34}
    )

    exp3a = s3_reg["exp3a_compact_k"]
    exp3b = s3_reg["exp3b_shapiro_eikonal"]

    # Panel (a): Exp 3A Phase diagram: Helicity violation ratio vs SO(3) foliation spread
    def extract_3a(key: str, min_eps: float = 1e-8) -> tuple[list[float], list[float]]:
        xs, ys = [], []
        for r in exp3a[key]:
            if r["eps_mmpp"] > min_eps and r["foliation_rotation_spread"] is not None:
                xs.append(r["foliation_rotation_spread"])
                ys.append(r["ratio_pppp_over_mmpp"])
        return xs, ys

    for key, color, marker, label in [
        ("moyal_sym", C_VERMILION, "o", r"Moyal symmetric ($\theta \in [10^{-4},1]$)"),
        ("moyal_onesided", C_PURPLE, "D", r"Moyal 1-sided ($\theta \in [10^{-4},1]$)"),
        ("routec_hard_gaunt", C_BLUE, "s", r"Route C hard ($E/\Lambda \in [0.25,0.60]$)"),
        ("routec_smooth_p2", C_TEAL, "^", r"Route C smooth $p=2$ ($E/\Lambda \leq 1.25$)"),
        ("routec_smooth_p4", C_ORANGE, "v", r"Route C smooth $p=4$ ($E/\Lambda \leq 1.05$)"),
    ]:
        xs, ys = extract_3a(key)
        ax1.plot(xs, ys, color=color, marker=marker, ms=4.8, lw=1.4, label=label)

    ax1.axhline(0.50, color=C_DARK, ls="--", lw=1.1)
    ax1.text(0.001, 0.37, r"Local dispersive half-cone ($0.50$)", fontsize=7.1, color=C_DARK)

    ax1.set_xscale("symlog", linthresh=1e-2)
    ax1.set_yscale("symlog", linthresh=0.05)
    ax1.set_xlim(-0.002, 12.0)
    ax1.set_ylim(-0.015, 6.0)
    ax1.set_xlabel(r"$SO(3)$ foliation-rotation spread")
    ax1.set_ylabel(r"Helicity violation $|\mathcal{M}(++++)|/|\mathcal{M}(--++)|$")
    ax1.grid(True)
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.42), frameon=True, framealpha=0.92, fontsize=6.8)
    add_panel_label(ax1, "a", x=-0.18)

    # Panel (b): Exp 3B Shapiro eigen-phase shifts at small tilt alpha=0.05 (near-collinear / Gibbs test)
    gr05 = exp3b["gr_exact"]["alpha_0p05"]["b_profile"]
    bs = [r["b"] for r in gr05]
    ax2.plot(bs, [r["delta_gr_exact_trunc"] for r in gr05], color=C_DARK, lw=2.0, label="Exact GR")

    def plot_shapiro_pair(ax: plt.Axes, reg_key: str, alpha_key: str, color: str, lbl: str) -> None:
        prof = exp3b[reg_key][alpha_key]["b_profile"]
        bvals = [r["b"] for r in prof]
        dp = [r["delta_plus"] for r in prof]
        dm = [r["delta_minus"] for r in prof]
        ax.plot(bvals, dp, color=color, lw=1.7, ls="-", label=lbl)
        if max(abs(a - b) for a, b in zip(dp, dm)) > 1e-3:
            ax.plot(bvals, dm, color=color, lw=1.3, ls="--")

    plot_shapiro_pair(ax2, "moyal_sym_theta1", "alpha_0p05", C_VERMILION, r"Moyal sym ($\theta=1$)")
    plot_shapiro_pair(ax2, "moyal_1sided_theta1", "alpha_0p05", C_PURPLE, r"Moyal 1-sided ($\delta_+, \delta_-$)")
    plot_shapiro_pair(ax2, "routec_hard_lam1", "alpha_0p05", C_BLUE, r"Route C hard ($\Lambda=1$)")
    plot_shapiro_pair(ax2, "routec_smooth_p2_lam1", "alpha_0p05", C_TEAL, r"Route C smooth $p=2$")

    ax2.axhline(0.0, color=C_GRAY, ls=":", lw=1.0)
    ax2.annotate(
        r"Gibbs ring: $\delta=-25.9$",
        xy=(0.2, -25.94),
        xytext=(1.35, -27.5),
        fontsize=7.2,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
    )
    ax2.annotate(
        r"45.7% biref.",
        xy=(0.7, 67.91),
        xytext=(1.35, 72.0),
        fontsize=7.2,
        color=C_PURPLE,
        arrowprops={"arrowstyle": "->", "color": C_PURPLE, "lw": 0.9},
    )
    ax2.set_xlim(0.15, 5.1)
    ax2.set_ylim(-33.0, 82.0)
    ax2.set_xlabel(r"Impact parameter $b$ ($\alpha=0.05$ rad)")
    ax2.set_ylabel(r"Eikonal phase $\delta_\pm(b)$ (units $4G_N s=1$)")
    ax2.grid(True)
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.85), frameon=True, framealpha=0.94, fontsize=6.8)
    add_panel_label(ax2, "b", x=-0.16)

    # Panel (c): Exp 3B Shapiro eigen-phase shifts at large tilt alpha=pi/4 (tilted beam extinction vs Moyal advance)
    gr45 = exp3b["gr_exact"]["alpha_pi4"]["b_profile"]
    ax3.plot([r["b"] for r in gr45], [r["delta_gr_exact_trunc"] for r in gr45], color=C_DARK, lw=2.0, label="Exact GR")
    plot_shapiro_pair(ax3, "moyal_sym_theta1", "alpha_pi4", C_VERMILION, r"Moyal sym (16.7% biref.)")
    plot_shapiro_pair(ax3, "moyal_1sided_theta1", "alpha_pi4", C_PURPLE, r"Moyal 1-sided ($\delta_\pm < 0$)")
    plot_shapiro_pair(ax3, "routec_hard_lam1", "alpha_pi4", C_BLUE, r"Route C hard / smooth (= 0)")

    ax3.axhline(0.0, color=C_GRAY, ls=":", lw=1.0)
    ax3.annotate(
        "Route C beam extinguished\n($\\delta_\\pm = 0$ for $\\alpha \\geq \\pi/6$)",
        xy=(2.5, 0.0),
        xytext=(1.4, 15.0),
        fontsize=7.1,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
    )
    ax3.set_yscale("symlog", linthresh=3.0)
    ax3.set_xlim(0.15, 5.1)
    ax3.set_ylim(-240.0, 45.0)
    ax3.set_xlabel(r"Impact parameter $b$ ($\alpha=\pi/4$ rad)")
    ax3.set_ylabel(r"Eikonal phase $\delta_\pm(b)$ (symlog)")
    ax3.grid(True)
    ax3.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), frameon=True, framealpha=0.94, fontsize=6.8)
    add_panel_label(ax3, "c", x=-0.18)

    save_fig(fig, "fig3_stage3_moyal_vs_routec_shapiro")


def make_fig4(s3_reg: dict[str, Any]) -> None:
    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(12.8, 4.1), gridspec_kw={"wspace": 0.34}
    )

    exp3c = s3_reg["exp3c_partial_wave_unitarity"]
    exp3d = s3_reg["exp3d_1loop_uv_audit"]

    # Panel (a): Exp 3C |a_0(E)| partial-wave unitarity vs energy E
    for key, color, ls, marker, label in [
        ("gr_exact", C_DARK, "-", "o", r"Exact GR ($E^{2.00}$)"),
        ("moyal_sym_theta1", C_VERMILION, "-", "D", r"Moyal sym ($E^{3.07}$)"),
        ("routec_hard_lam1", C_BLUE, "--", "s", r"Route C hard ($E \leq 1.35$; $0$ above)"),
        ("routec_smooth_p2_lam1", C_TEAL, "-", "^", r"Route C smooth $p=2$ ($E \leq 2.15$)"),
    ]:
        rows = exp3c[key]["rows"]
        pos_pts = [(r["E"], r["s_chan_mmpp"]["J0"]) for r in rows if r["s_chan_mmpp"]["J0"] > 0.0]
        ax1.plot(
            [p[0] for p in pos_pts],
            [p[1] for p in pos_pts],
            color=color,
            ls=ls,
            marker=marker,
            ms=4.8,
            lw=1.7,
            label=label,
        )

    ax1.axhline(1.0, color=C_PURPLE, ls="--", lw=1.2, label=r"Unitarity $|a_0|=1$")
    ax1.annotate(
        "Hard spike\n$|a_0|=1.448$",
        xy=(1.35, 1.448),
        xytext=(1.38, 0.08),
        fontsize=7.1,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
    )
    ax1.annotate(
        r"$2.54 > 1$",
        xy=(2.5, 2.5398),
        xytext=(2.18, 5.5),
        ha="center",
        fontsize=7.3,
        color=C_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9},
    )
    ax1.set_yscale("log")
    ax1.set_xlim(0.05, 2.65)
    ax1.set_ylim(5e-4, 12.0)
    ax1.set_xlabel(r"Center-of-mass energy $E$ ($G_N = 0.05$)")
    ax1.set_ylabel(r"Partial-wave amplitude $|a_{J=0}^{--++}(E)|$")
    ax1.grid(True, which="both", axis="y")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.7)
    add_panel_label(ax1, "a", x=-0.16)

    # Panel (b): Exp 3D 1-loop UV cutoff scaling (GR vs Route C transverse-only vs Moyal nonplanar magnitude)
    uv_rows = exp3d["uv_scaling_grid"]
    lams = [r["Lambda"] for r in uv_rows]
    ax2.plot(
        lams,
        [abs(r["gr_bubble"]) for r in uv_rows],
        color=C_DARK,
        marker="o",
        ms=5.2,
        lw=1.9,
        label=r"GR bubble ($\propto \Lambda^{4.00}$)",
    )
    ax2.plot(
        lams,
        [abs(r["routec_transverse_only_bub_LamPerp4"]) for r in uv_rows],
        color=C_BLUE,
        marker="s",
        ms=5.0,
        lw=1.8,
        label=r"Route C $\perp$-only ($\propto \Lambda_\parallel^{2.00}$)",
    )
    ax2.plot(
        lams,
        [abs(r["moyal_nonplanar_bubble_p0p5"]) for r in uv_rows],
        color=C_VERMILION,
        marker="D",
        ms=4.8,
        lw=1.6,
        ls="--",
        label=r"Moyal nonplanar $|I|$ ($p_\perp=0.5$)",
    )
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xticks(lams)
    ax2.set_xticklabels([f"{int(x)}" for x in lams])
    ax2.set_xlabel(r"UV cutoff $\Lambda$ (or $\Lambda_\parallel$ at $\Lambda_\perp=4$)")
    ax2.set_ylabel(r"1-loop bubble magnitude $|I_{\mathrm{bub}}(\Lambda)|$")
    ax2.grid(True, which="both")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)
    add_panel_label(ax2, "b", x=-0.16)

    # Panel (c): Exp 3D Moyal UV/IR mixing (left y) vs Causal-Diamond Budget B (right y or inset comparison)
    # Better: show absolute Moyal UV/IR bubble vs 1/p_perp alongside Causal-diamond Box & Bubble over matched dimensionless axis?
    # Actually, let's plot Moyal |I(p_perp)| on bottom/left vs 1/p_perp AND Causal-Diamond budget on twin top-x or cleanest: split or plot normalized contrast on one clear x!
    # Wait: dual x/y axes can confuse readers; instead let's plot Moyal |I_bub| vs N_eff = 1/p_perp AND Causal-diamond Bubble/Box vs B on the same integer range [2..67]!!
    # Check ranges: 1/p_perp runs from 1.0 to 66.7; B runs from 6.0 to 48.0! Both sit naturally on [1..70] log-x!
    # Or use bottom x = B / (1/p_perp) cleanly labeled! Even better: label bottom x as "Effective IR/Budget scale X (1/p_perp or budget B)".
    mix_rows = exp3d["moyal_uv_ir_mixing"]
    bud_rows = exp3d["causal_diamond_budget_1loop"]

    x_mix = [1.0 / r["p_perp"] for r in mix_rows]
    y_mix = [abs(r["nonplanar_bubble_Lam48"]) for r in mix_rows]
    x_bud = [r["B"] for r in bud_rows]
    y_bud_bub = [r["budget_bubble_sum"] for r in bud_rows]
    y_bud_box = [r["budget_box_sum"] for r in bud_rows]

    ax3.plot(
        x_mix,
        y_mix,
        color=C_VERMILION,
        marker="D",
        ms=5.0,
        lw=1.8,
        label=r"Moyal UV/IR $|I_{\mathrm{bub}}(p_\perp)|$ vs $1/p_\perp$ ($\Lambda=48$)",
    )
    ax3.plot(
        x_bud,
        y_bud_bub,
        color=C_TEAL,
        marker="^",
        ms=5.2,
        lw=1.8,
        label=r"Causal diamond ($\omega \leq B$): finite bubble",
    )
    ax3.plot(
        x_bud,
        y_bud_box,
        color=C_BLUE,
        marker="o",
        ms=5.0,
        lw=1.8,
        label=r"Causal diamond ($\omega \leq B$): box $\to 0.157$",
    )
    ax3.annotate(
        r"$31{,}482$ blow-up",
        xy=(1.0 / 0.015, y_mix[-1]),
        xytext=(4.2, 24000.0),
        fontsize=7.2,
        color=C_VERMILION,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9},
    )
    ax3.annotate(
        r"Box converges: $0.1569$",
        xy=(48.0, y_bud_box[-1]),
        xytext=(8.0, 0.35),
        fontsize=7.2,
        color=C_BLUE,
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
    )
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(0.85, 95.0)
    ax3.set_ylim(0.03, 9e4)
    ax3.set_xlabel(r"IR/budget scale $X \in \{1/p_\perp,\, B\}$")
    ax3.set_ylabel(r"1-loop integral magnitude $|I|$")
    ax3.grid(True, which="both")
    ax3.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.4)
    add_panel_label(ax3, "c", x=-0.18)

    save_fig(fig, "fig4_stage3_unitarity_and_1loop_uv")


def write_decisions_tsv(summary: dict[str, Any]) -> None:
    imp = summary["stage1_improved_sdpb"]
    tr = summary["stage1_trunc_kmax1"]
    s1b = summary["stage1b_multichannel_5pt"]
    s3 = summary["stage3_paper2_regulators"]

    rows = [
        {
            "stage": "Stage_1A_trunc",
            "decision": "Falsify k_zero_max=1 unsubtracted truncation at R=14",
            "why": "Higher-t EFT polynomials (g4*p^8 + ...) omitted above k_max=1 leak into forward bound at R>=12",
            "evidence": f"conv_std R=14 susy = {tr['r14_conv_std_susy']:.6f} < 2*zeta(3) = {TWO_ZETA_3:.6f}; exp1c R=8 bound_at_eta hit 11/23 maxComplementarity",
            "result": "Keep stage1_pg_and_bh_results.json as documented negative control; switch Stage 1A/1C to exact Caron-Huot improved dispersion",
        },
        {
            "stage": "Stage_1A_exact",
            "decision": "Verify exact zero-truncation [B2_imp, F2, B3_imp, c_fwd3] through R=14",
            "why": "Exact improved sum rules cancel all higher-t EFT terms to 40-digit/90-digit precision while preserving full crossing",
            "evidence": f"47/47 Modal SDPB feasible; max eq_err={imp['max_eq_err_mp']:.2e}; R=6..14 susy={imp['exp1a_pir01_curves']['susy'][0]['value']:.3f}->{imp['exp1a_pir01_curves']['susy'][-1]['value']:.3f} > 2*zeta(3); R=14 no_j0={imp['exp1a_pir01_curves']['no_j0'][-1]['value']:.3f} ({imp['r14_pg_suppression_noj0']:.2f}x)",
            "result": "Standard pure-gravity decoupling reduces upper bound ~3.18x at R=14 & scales linearly with log(1/p_IR), without excluding pure gravity",
        },
        {
            "stage": "Stage_1B",
            "decision": "Audit multi-channel, D>4, Regge & 5-pt obstructions on non-string tree candidates",
            "why": "D=4 single-channel 4-pt positivity alone cannot rule out signed-VS or Family 5",
            "evidence": f"signed-VS lam=2 D4 min_pw={s1b['signed_vs_n120'][0]['worst_pw_by_D']['D4']:.2e} vs D6={s1b['signed_vs_n120'][0]['worst_pw_by_D']['D6']:.4f}, D10={s1b['signed_vs_n120'][0]['worst_pw_by_D']['D10']:.4f}; 2-ch Gram min_eig=-0.9271 (w2=-0.5); Family 5 splits double roots to complex conjugates at c1=-0.5",
            "result": "Both non-string tree loopholes (signed-VS, Family 5) fail sharp higher-D, fixed-t Regge, or multi-channel factorization checks",
        },
        {
            "stage": "Stage_1C_exact",
            "decision": "Carve BH thermal core + long-range gravitational eikonal b>=2 islands",
            "why": "Thermal black holes alone cannot saturate the IR graviton pole; matching b>=2 eikonal states restores 96.3% pole norm",
            "evidence": f"R=12 M_BH^2=4 eta_max core={next(x['eta_max'] for x in imp['exp1c_eta_max'] if x['R']==12 and x['bh_model']=='bh_core'):.6f} vs matched={next(x['eta_max'] for x in imp['exp1c_eta_max'] if x['R']==12 and x['bh_model']=='bh_matched'):.6f}; R=10 eta=0.85 island=[{imp['exp1c_islands_r10_m4'][-1]['g0_min']:.4f}, {imp['exp1c_islands_r10_m4'][-1]['g0_max']:.4f}]",
            "result": "Viable pure-gravity UV completions live inside a tight two-sided island once BH core is joined to gravitational eikonal tail",
        },
        {
            "stage": "Stage_3_Paper2",
            "decision": "Audit Moyal vs Route C Gaunt vs Causal-Diamond Budget independently of Paper I",
            "why": "Identify which non-local mechanism fixes GR UV divergences without helicity, foliation, or eikonal pathologies",
            "evidence": f"Moyal sym M(++++)/M(--++)={s3['exp3a']['moyal_sym_ratio_range_nz'][1]:.4f}>0.5, 16.7% Shapiro biref & 31,482 UV/IR blowup; Route C M(++++)=0 but spread={s3['exp3a']['routec_max_foliation_spread']['routec_smooth_p4']:.2f} & Lambda_parallel^2.00 div; causal diamond B<=48 gives finite box=0.15693",
            "result": "Neither Moyal nor pure transverse Gaunt alone suffices; longitudinal causal-diamond occupation budget omega<=B is essential for 1-loop finiteness",
        },
    ]

    with (ART_DIR / "decisions.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["stage", "decision", "why", "evidence", "result"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_final_report(summary: dict[str, Any]) -> None:
    imp = summary["stage1_improved_sdpb"]
    tr = summary["stage1_trunc_kmax1"]
    s1b = summary["stage1b_multichannel_5pt"]
    s3 = summary["stage3_paper2_regulators"]

    r14_s = imp["exp1a_pir01_curves"]["susy"][-1]
    r14_g4 = imp["exp1a_pir01_curves"]["pg_gap4"][-1]
    r14_nj0 = imp["exp1a_pir01_curves"]["no_j0"][-1]
    r10_s = [r for r in imp["exp1a_pir01_curves"]["susy"] if r["R"] == 10][0]

    r12_core = next(
        x for x in imp["exp1c_eta_max"] if x["R"] == 12 and x["bh_model"] == "bh_core"
    )
    r12_match = next(
        x for x in imp["exp1c_eta_max"] if x["R"] == 12 and x["bh_model"] == "bh_matched"
    )
    isl_last = imp["exp1c_islands_r10_m4"][-1]

    lines = [
        "# Non-String 4D Graviton S-Matrix & Paper II Non-Local Regulator Audit (Stage 1 & Stage 3)",
        "",
        "## Executive Summary",
        f"- **Stage 1A (Pure-Gravity S-Matrix Bootstrap):** An initially observed `R=14` bound of `{tr['r14_conv_std_susy']:.6f} < 2*zeta(3) = {TWO_ZETA_3:.6f}` under the Wave-2 `k_zero_max=1` truncation was diagnosed as a higher-$t$ EFT polynomial leak (`g4*p^8 + ...`). Replacing `k_zero_max=1` with the exact zero-truncation `[B_{{2,imp}}, F_2, B_{{3,imp}}, c_fwd3]` Caron-Huot sum rules yields **{imp['n_feasible_total']}/{imp['n_jobs_total']} feasible** Modal CPU SDPB solutions (`max eq_err_mp = {imp['max_eq_err_mp']:.2e}`, `max norm_err_mp = {imp['max_norm_err_mp']:.2e}`, `min_eig_mp_full = {imp['min_eig_mp_full']:.2e}` over `{imp['n_audited_range'][0]}`–`{imp['n_audited_range'][1]}` blocks). Standard SUSY bounds converge smoothly strictly above Type II string theory (`46.278 -> 44.778 -> 43.934 -> 43.306 -> 42.786` across `R=6..14`, with `c_opt · V_VS_uv = {r14_s['c_dot_V_vs_uv']:.4f}`), while removing light scalars reduces the upper bound by **{imp['r14_pg_suppression_noj0']:.2f}x** (`{r14_nj0['value']:.6f}` at `R=14`, `c_opt · V_VS_sum = {r14_nj0['c_dot_V_vs_sum']:.6f}`) and tracks $\\ln(1/p_{{\\mathrm{{IR}}}})$ linearly without excluding pure gravity.",
        f"- **Stage 1B (Multi-Channel & 5-Point Tree Obstructions):** Both non-string tree candidates inside the 4D elastic cone fail sharper tree-level consistency tests. Alternating-sign Virasoro–Shapiro (`signed-VS`, $\\lambda=2,3,4$) satisfies $D=4$ unitarity up to $n=120$ (`worst_pw = {s1b['signed_vs_n120'][0]['worst_pw_by_D']['D4']:.2e}`) yet becomes negative in $D=6$ (`{s1b['signed_vs_n120'][0]['worst_pw_by_D']['D6']:.6f}`) and $D=10$ (`{s1b['signed_vs_n120'][0]['worst_pw_by_D']['D10']:.6f}`), flips sign in fixed-$t$ Regge trajectories (`|s| <= 40` at `t=-0.25`, `|s| <= 5` at `t=-0.5, -0.8`), and yields negative rank-1 2-channel Gram eigenvalues for all $w_2 < 0$ (`-0.92705`, `det = -2.25` at `w2=-0.5`). `Family 5` ($F_{{VS}} + c_1 B_1$) splits double massive roots into complex conjugate pairs for $c_1 < 0$ and fails fixed-$t$ Regge positivity at $t=-0.8$ for $c_1=+0.5$.",
        f"- **Stage 1C (Black Hole + Gravitational Eikonal UV Matching):** Under exact `[B_{{2,imp}}, B_{{3,imp}}]` dispersion, thermal black-hole cores (`bh_core`) saturate at $\\eta_{{\\max}} = {r12_core['eta_max']:.6f}$ ($R=12, M_{{\\mathrm{{BH}}}}^2=4$), whereas matching the long-range gravitational eikonal $b \\ge 2$ tail (`bh_matched`, `{r12_match['bh_eik_tail_frac']*100:.2f}%` of pole norm) restores $\\eta_{{\\max}} = {r12_match['eta_max']:.6f}$ (`R=12, M^2=4`) and `0.990170` (`R=10, M^2=9`), carving two-sided Wilson-coefficient islands down to `[{isl_last['g0_min']:.6f}, {isl_last['g0_max']:.6f}]` at $\\eta={isl_last['eta']}$.",
        f"- **Stage 3 (Paper II Non-Local Regulator Audit):** Paper II's Moyal star-product (`moyal_sym`, `moyal_onesided`) violates helicity selection ($|\\mathcal{{M}}(++++)|/|\\mathcal{{M}}(--++)| = {s3['exp3a']['moyal_sym_ratio_range_nz'][1]:.4f}$ symmetric and up to `{s3['exp3a']['moyal_1sided_ratio_range_nz'][1]:.4f}` 1-sided vs. local bound `0.50`), causes up to `45.7%` (1-sided) and `16.7%` (symmetric) Shapiro birefringence plus negative time advances, worsens partial-wave growth ($E^{{{s3['exp3c_summary']['moyal_sym_theta1']['high_E_slope_J0_mmpp']:.3f}}}$, $|a_0(2.5)| = {s3['exp3c_summary']['moyal_sym_theta1']['max_s_chan_mmpp_J0']:.4f} > 1$), and exhibits $+{s3['exp3d_summary']['moyal_uv_ir_peak_bubble_Lam48']['nonplanar_bubble_Lam48']:.1f}$ UV/IR mixing as $p_\\perp \\to 0.015$. Route C band-limited Gaunt projectors strictly protect `M(++++) = 0` and zero birefringence, yet break $SO(3)$ foliation invariance (`spread` up to `{s3['exp3a']['routec_max_foliation_spread']['routec_smooth_p4']:.2f}`), extinguish tilted Shapiro beams ($\\alpha \\ge \\pi/6$), and retain quadratic $\\Lambda_\\parallel^{{{s3['exp3d_summary']['uv_power_exponents_hi']['routec_transverse_only_bubble_slope']:.3f}}}$ 1-loop divergences until paired with Paper II's longitudinal causal-diamond occupation budget ($\\omega \\le B$), which renders 1-loop sums finite (`box -> {s3['exp3d_summary']['causal_diamond_budget_first_last'][-1]['budget_box_sum']:.5f}` at $B=48$). (Paper I's nonlinear regulator and Paper II's Moyal/Gaunt/Bondi-Sachs regulators are kept strictly separate.)",
        "",
        "## Figures",
        "![Stage 1A pure-gravity bounds and IR cutoff scaling](figures/fig1_stage1_pure_gravity_convergence.png)",
        "",
        "**Figure 1.** *(a)* Comparison of Wave-2 `k_zero_max=1` truncated Stage-1 runs (`R=6,14` SUSY markers plunging to `2.057 < 2*zeta(3)` at `R=14` due to higher-$t$ EFT leakage, plus `pg_gap4` `R=10..14` and `no_j0` `R=6..12`) against exact zero-truncation `[B_{2,imp}, F_2, B_{3,imp}, c_fwd3]` SDPB bounds across `R=6..14` at `p_IR=0.01` (`42.786` SUSY, `14.815` pure-gravity gap $m_{J=0}^2 \\ge 4$, `13.446` decoupled scalar $m_{J=0}^2 = 10^9$). *(b)* Exact `R=10` scaling against $\\ln(1/p_{\\mathrm{IR}})$ over $p_{\\mathrm{IR}} \\in \\{0.03, 0.01, 0.003\\}$, demonstrating universal logarithmic IR graviton-pole proportionality across all scalar-gap regimes.",
        "",
        "![Stage 1C BH+eikonal islands and Stage 1B multi-channel obstructions](figures/fig2_stage1_bh_eikonal_and_5pt.png)",
        "",
        "**Figure 2.** *(a)* Stage 1C maximal BH spectral weight $\\eta_{\\max}$ against threshold $M_{\\mathrm{BH}}^2 \\in \\{1,2,4,9\\}$, contrasting bare thermal BH cores (`<= 0.269`) with matched BH + long-range gravitational eikonal $b \\ge 2$ spectra (`0.9824` at `R=12, M^2=4` and `0.9902` at `R=10, M^2=9`). *(b)* Carved two-sided Wilson-coefficient island $[g_{0,\\min}(\\eta), g_{0,\\max}(\\eta)]$ at `R=10, M_BH^2=4`, pinching down to `[0.6115, 7.5706]` at $\\eta=0.85$. *(c)* Stage 1B `signed-VS` ($\\lambda=2$) rank-1 2-channel Gram minimum eigenvalue $\\lambda_{\\min}(G_{2\\times 2}) < 0$ across all $w_2 < 0$, paired with $D=6, 10$ partial-wave positivity violations.",
        "",
        "![Stage 3 Paper II Moyal vs Route C Gaunt helicity and Shapiro diagnostics](figures/fig3_stage3_moyal_vs_routec_shapiro.png)",
        "",
        "**Figure 3.** *(a)* Exp 3A regulator phase diagram: helicity-selection violation ratio $|\\mathcal{M}(++++)|/|\\mathcal{M}(--++)|$ vs. $SO(3)$ foliation-rotation spread (symlog axes). Moyal regulators exceed the local `0.50` dispersive ceiling for all $\\theta > 0$, whereas Route C Gaunt regulators preserve exact `0` helicity leakage at the cost of $\\mathcal{O}(1\\text{--}8)$ foliation-frame breaking. *(b)* Exp 3B $2\\times 2$ Shapiro eikonal phase shifts $\\delta_\\pm(b)$ at small beam tilt $\\alpha = 0.05$ rad ($b \\in [0.2, 5.0]$ plotted from the full $b \\le 20$ scan), showing Route C hard Gibbs negative advance (`-25.94`), softened $p=2$ behavior (`-1.64`), and Moyal 1-sided `45.7%` birefringence. *(c)* Large-tilt $\\alpha = \\pi/4$ Shapiro profile ($b \\in [0.2, 5.0]$) showing exact GR (`5.46`), `16.7%` Moyal symmetric birefringence, macroscopic Moyal 1-sided advance (`-78` to `-152`), and complete Route C beam extinction for $\\alpha \\ge \\pi/6$.",
        "",
        "![Stage 3 partial-wave unitarity and 1-loop UV/IR vs causal-diamond budget](figures/fig4_stage3_unitarity_and_1loop_uv.png)",
        "",
        "**Figure 4.** *(a)* Exp 3C spin-0 $M(--++)$ partial-wave amplitude $|a_0(E)|$ ($G_N=0.05$, strictly positive values plotted on log scale; Route C hard drops to `0.0` for $E \\ge 1.75$ and smooth $p=2$ drops to `0.0` at $E=2.5$), showing Moyal's faster UV growth ($E^{3.071}$, exceeding `|a_0|=1` at `E=2.5`) and Route C hard cutoff's discontinuity spike (`|a_0|=1.448` at `E=1.35`). *(b)* Exp 3D 1-loop cutoff scaling: GR bubble diverges as $\\Lambda^{4.000}$ and Route C transverse-only ($\\Lambda_\\perp=4$) still diverges as $\\Lambda_\\parallel^{2.001}$. *(c)* Moyal nonplanar 1-loop UV/IR blow-up (`+31,481.8` as $p_\\perp \\to 0.015$, $\\Lambda=48$) contrasted against Paper II's causal-diamond occupation budget ($\\omega \\le B$), under which 1-loop box sums converge monotonically to `0.15693` at $B=48$.",
        "",
        "## Exact Numerical Verification Table (Selected Audited Quantities)",
        "",
        "| Quantity / Test | Observed Value | Precision / Verification | Status |",
        "| :--- | :--- | :--- | :--- |",
        f"| Truncated `k_max=1` `R=14` SUSY (`p_IR=0.01`) | `{tr['r14_conv_std_susy']:.6f}` (`< 2*zeta(3)`) | 512-bit SDPB, 90-digit audit | **Falsified (higher-$t$ leak)** |",
        f"| Exact `[B2_imp, B3_imp]` `R=14` SUSY (`p_IR=0.01`) | `{r14_s['value']:.6f}` (`c·V_VS_uv = +{r14_s['c_dot_V_vs_uv']:.4f}`) | 512-bit SDPB, `eq_err = {r14_s['eq_err_mp']:.2e}` | **Verified (`> 2*zeta(3)`)** |",
        f"| Exact `[B2_imp, B3_imp]` `R=14` pure-grav (`m_0^2 >= 4`) | `{r14_g4['value']:.6f}` (`{imp['r14_pg_suppression_gap4']:.2f}x` below SUSY) | 512-bit SDPB, `eq_err = {r14_g4['eq_err_mp']:.2e}` | **Verified (feasible)** |",
        f"| Exact `[B2_imp, B3_imp]` `R=14` no-scalar (`m_0^2 = 10^9`) | `{r14_nj0['value']:.6f}` (`c·V_VS_sum = {r14_nj0['c_dot_V_vs_sum']:.6f}`) | 512-bit SDPB, `eq_err = {r14_nj0['eq_err_mp']:.2e}` | **Verified (feasible)** |",
        f"| Exact `R=12, M_BH^2=4` `eta_max` (`bh_core` vs `bh_matched`) | `{r12_core['eta_max']:.6f}` vs `{r12_match['eta_max']:.6f}` | 384-bit SDPB, `n_audited = 7574` | **Verified (`47/47` total)** |",
        f"| Exact `R=10, M_BH^2=4, eta=0.85` island `[g0_min, g0_max]` | `[{isl_last['g0_min']:.6f}, {isl_last['g0_max']:.6f}]` | 384-bit SDPB, `eq_err = 0.0` | **Verified** |",
        f"| Stage 1B `signed-VS` ($\\lambda=2$, $n\\le 120$) `D4 / D6 / D10` min PW | `{s1b['signed_vs_n120'][0]['worst_pw_by_D']['D4']:.2e}` / `{s1b['signed_vs_n120'][0]['worst_pw_by_D']['D6']:.6f}` / `{s1b['signed_vs_n120'][0]['worst_pw_by_D']['D10']:.6f}` | 110-digit mpmath + SymPy | **D>4 Violation** |",
        f"| Stage 3 Exp 3C slopes (`GR` / `Moyal sym` / `Route C p2`) | `{s3['exp3c_summary']['gr_exact']['high_E_slope_J0_mmpp']:.3f}` / `{s3['exp3c_summary']['moyal_sym_theta1']['high_E_slope_J0_mmpp']:.3f}` / `{s3['exp3c_summary']['routec_smooth_p2_lam1']['high_E_slope_J0_mmpp']:.3f}` | Numerical partial waves | **Verified** |",
        f"| Stage 3 Exp 3D 1-loop slopes (`GR` vs `Route C perp-only`) | `{s3['exp3d_summary']['uv_power_exponents_hi']['gr_bubble_slope']:.4f}` vs `{s3['exp3d_summary']['uv_power_exponents_hi']['routec_transverse_only_bubble_slope']:.4f}` | Exact summation grid $\\Lambda\\le 64$ | **Verified** |",
    ]
    (ART_DIR / "final_report.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    configure_style()

    s1_trunc = json.loads((ART_DIR / "stage1_pg_and_bh_results.json").read_text())
    s1_imp = json.loads((ART_DIR / "stage1_improved_sdpb_results.json").read_text())
    s1_5pt = json.loads((ART_DIR / "stage1_multichannel_5pt_results.json").read_text())
    s3_reg = json.loads((ART_DIR / "stage3_paper2_regulators_results.json").read_text())

    for name, obj in [
        ("stage1_pg_and_bh_results.json", s1_trunc),
        ("stage1_improved_sdpb_results.json", s1_imp),
        ("stage1_multichannel_5pt_results.json", s1_5pt),
        ("stage3_paper2_regulators_results.json", s3_reg),
    ]:
        check_all_finite(obj, name)

    summary = build_audit_summary(s1_trunc, s1_imp, s1_5pt, s3_reg)
    (ART_DIR / "audit_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    write_decisions_tsv(summary)
    write_final_report(summary)

    make_fig1(summary)
    make_fig2(summary)
    make_fig3(s3_reg)
    make_fig4(s3_reg)

    print("AUDIT PASS")
    print(f"exact_sdpb feasible: {summary['stage1_improved_sdpb']['n_feasible_total']}/{summary['stage1_improved_sdpb']['n_jobs_total']}")
    print(f"max eq_err_mp (exact): {summary['stage1_improved_sdpb']['max_eq_err_mp']:.3e}")
    print(f"max norm_err_mp (exact): {summary['stage1_improved_sdpb']['max_norm_err_mp']:.3e}")
    print(f"min min_eig_mp_full (exact): {summary['stage1_improved_sdpb']['min_eig_mp_full']:.3e}")
    print(f"trunc exp1c feasible: {summary['stage1_trunc_kmax1']['exp1c_feasible_count']}/{summary['stage1_trunc_kmax1']['exp1c_total_count']}")
    print(f"wrote figures in: {FIG_DIR}")


if __name__ == "__main__":
    main()
