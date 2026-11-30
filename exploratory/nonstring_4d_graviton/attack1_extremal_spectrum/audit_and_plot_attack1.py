#!/usr/bin/env python3
"""Automated numerical audit and 300-dpi Arial-only publication figures for Attack 1.

Reads ART_DIR/model_verification.json and ART_DIR/attack1_islands_and_spectra.json,
writes ART_DIR/audit_summary.json, and generates four multi-panel figures (PNG, PDF, SVG)
in ART_DIR/figures/ using Arial exclusively across all text and math glyphs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ART_DIR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30")
FIG_DIR = ART_DIR / "figures"

# Strictly Arial-only font stack; ASCII/Unicode safe to guarantee zero DejaVu/CM fallback
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.unicode_minus": False,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.0,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "legend.fontsize": 8.6,
    "figure.titlesize": 12.5,
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_VERM = "#D55E00"
C_GREEN = "#009E73"
C_SKY = "#56B4E9"
C_PURPLE = "#CC79A7"
C_YELLOW = "#F0E442"
C_BLACK = "#1A1A1A"
C_GRAY = "#666666"
C_LGRAY = "#D9D9D9"


def _save_fig(fig: plt.Figure, stem: str) -> List[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths: List[str] = []
    for ext in ("png", "pdf", "svg"):
        p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        paths.append(str(p))
    plt.close(fig)
    return paths


def run_audit(mv: Dict[str, Any], res: Dict[str, Any]) -> Dict[str, Any]:
    """Run exhaustive quantitative consistency checks across Deliverables 1, 2, and 3."""
    p1 = res["part1_zero_truncation_and_islands"]
    p2 = res["part2_extremal_spectra"]
    p2b = res["part2b_mesh_refinement"]
    p2c = res["part2c_exclusion_carving"]

    sw85 = p1["pmax_sweeps"]["pmax_0p850"]
    sw995 = p1["pmax_sweeps"]["pmax_0p995"]

    checks: Dict[str, Any] = {}
    checks["model_verification_pass"] = bool(mv.get("pass", False))
    checks["symbolic_contact_zero_leakage"] = bool(mv.get("symbolic_contact_zero_leakage", False))
    checks["float64_mpmath_parity_lt_1e11"] = float(mv["float64_mpmath_parity_max_rel_err"]) < 1e-11
    checks["b500_bessel_lt_1e12"] = max(float(mv["b500_j0_rel_err"]), float(mv["b500_j8_rel_err"])) < 1e-12

    susy85 = float(sw85["susy"]["R10"]["g0_max_std"])
    susy995 = float(sw995["susy"]["R10"]["g0_max_std"])
    checks["susy_pmax_drop_pass"] = (43.5 <= susy85 <= 44.1) and (35.4 <= susy995 <= 35.9)
    checks["susy_pmax085_R10"] = susy85
    checks["susy_pmax0995_R10"] = susy995

    # Monotonicity across R = 8 -> 10 -> 12 for coupled pmax=0.995
    cpl995 = sw995["coupled"]
    mono_R_violations: List[str] = []
    for k in ("g0_max_std", "g0_max_pg_gap4", "g0_max_no_j0", "a3sq_max_std", "a3sq_max_pg_gap4", "a3sq_max_no_j0", "f0_max_std"):
        v8, v10, v12 = float(cpl995["R8"][k]), float(cpl995["R10"][k]), float(cpl995["R12"][k])
        if v10 > v8 + 5e-3 or v12 > v10 + 5e-3:
            mono_R_violations.append(f"{k}: R8={v8:.5f}, R10={v10:.5f}, R12={v12:.5f}")
    checks["monotonicity_R_coupled_pass"] = len(mono_R_violations) == 0
    checks["monotonicity_R_violations"] = mono_R_violations

    # Monotonicity across corners std >= pg_gap4 >= no_j0
    mono_corner_violations: List[str] = []
    for rk in ("R8", "R10", "R12"):
        for prefix in ("g0_max", "a3sq_max"):
            vs, vg, vn = float(cpl995[rk][f"{prefix}_std"]), float(cpl995[rk][f"{prefix}_pg_gap4"]), float(cpl995[rk][f"{prefix}_no_j0"])
            if vg > vs + 5e-3 or vn > vg + 5e-3:
                mono_corner_violations.append(f"{rk} {prefix}: std={vs:.5f}, gap4={vg:.5f}, no_j0={vn:.5f}")
    checks["monotonicity_corner_coupled_pass"] = len(mono_corner_violations) == 0
    checks["monotonicity_corner_violations"] = mono_corner_violations

    # Benchmark containment
    bc = p1["benchmark_containment"]
    checks["benchmarks_vs_het_feasible_std"] = bool(bc["typeII_VS"]["feasible_std"] and bc["heterotic_a3_0"]["feasible_std"])
    checks["benchmark_containment"] = bc

    # Per-corner audit across all 21 Part 2 corners
    part2_corners: Dict[str, Any] = {}
    duality_fails: List[str] = []
    mp_crit_fails: List[str] = []
    pole_cons_fails: List[str] = []
    g0_cons_fails: List[str] = []
    a3sq_cons_fails: List[str] = []

    for rk in ("R8", "R10", "R12"):
        part2_corners[rk] = {}
        for ck, rec in p2[rk].items():
            cls = rec["classification"]
            gap = float(rec["rel_dual_gap"])
            mp_min = float(rec["mp_audit"]["min_eig_mp_critical"]) if rec.get("mp_audit") else float("nan")
            pole_sum = float(sum(cls["pole_budget"].values()))
            g0_sum = float(sum(cls["g0_budget"].values()))
            a3sq_val = float(rec["a3_sq"])
            a3sq_sum = float(sum(cls["a3sq_budget"].values())) if cls.get("a3sq_budget") else None
            db3_rel = float(rec.get("db3_rel_err", abs(a3sq_sum - 1.0) if a3sq_sum is not None else 0.0))

            if math.isnan(gap) or gap >= 2e-4:
                duality_fails.append(f"{rk}.{ck}:{gap:.2e}")
            if math.isnan(mp_min) or mp_min <= -3e-4:
                mp_crit_fails.append(f"{rk}.{ck}:{mp_min:.2e}")
            if abs(pole_sum - 1.0) >= 2e-3:
                pole_cons_fails.append(f"{rk}.{ck}:{pole_sum:.6f}")
            if abs(g0_sum - 1.0) >= 2e-3:
                g0_cons_fails.append(f"{rk}.{ck}:{g0_sum:.6f}")
            if a3sq_sum is not None and a3sq_val > 1e-3:
                tol_a3s = 5e-3 if rk in ("R8", "R10") else 8e-2
                if abs(a3sq_sum - 1.0) >= tol_a3s:
                    a3sq_cons_fails.append(f"{rk}.{ck}:{a3sq_sum:.6f}")

            part2_corners[rk][ck] = {
                "status": rec["status"],
                "g0": float(rec["g0"]),
                "f0": float(rec["f0"]),
                "a3_sq": a3sq_val,
                "a3_sq_bisect_max": rec.get("a3_sq_bisect_max"),
                "rel_dual_gap": gap,
                "min_eig_f64": float(rec["min_eig_f64"]),
                "min_eig_mp_critical": mp_min,
                "n_cuts_added": int(rec.get("n_cuts_added", 0)),
                "n_clusters": int(rec["n_clusters"]),
                "n_dual_zeros": len(rec["efm_zeros_mp"]),
                "primal_dual_match_frac": float(cls["primal_dual_match_frac"]),
                "pole_sum": pole_sum,
                "g0_sum": g0_sum,
                "a3sq_sum": a3sq_sum,
                "db3_rel_err": db3_rel,
                "f_thresh_1p25_wt": float(cls["f_thresh_1p25_wt"]),
                "f_thresh_1p25_pole": float(cls["f_thresh_1p25_pole"]),
                "f_large_b_pole": float(cls["pole_budget"]["large_b_eikonal"]),
                "gamma_pow": cls["power_regge_fit"]["gamma"] if cls.get("power_regge_fit") else None,
                "r2_pow": cls["power_regge_fit"]["r2"] if cls.get("power_regge_fit") else None,
                "alpha_prime_lin": cls["linear_regge_fit"]["alpha_prime"] if cls.get("linear_regge_fit") else None,
                "r2_lin": cls["linear_regge_fit"]["r2"] if cls.get("linear_regge_fit") else None,
                "b_eff_median": cls["b_eff_stats"]["median"] if cls.get("b_eff_stats") else None,
                "verdict": cls["verdict"],
            }

    checks["part2_duality_pass"] = len(duality_fails) == 0
    checks["part2_duality_fails"] = duality_fails
    checks["part2_mp_critical_pass"] = len(mp_crit_fails) == 0
    checks["part2_mp_critical_fails"] = mp_crit_fails
    checks["part2_pole_conservation_pass"] = len(pole_cons_fails) == 0
    checks["part2_pole_conservation_fails"] = pole_cons_fails
    checks["part2_g0_conservation_pass"] = len(g0_cons_fails) == 0
    checks["part2_g0_conservation_fails"] = g0_cons_fails
    checks["part2_a3sq_conservation_pass"] = len(a3sq_cons_fails) == 0
    checks["part2_a3sq_conservation_fails"] = a3sq_cons_fails

    # Mesh refinement summary
    g60, g120, g240 = float(p2b["nm2_60"]["g0_max_std"]), float(p2b["nm2_120"]["g0_max_std"]), float(p2b["nm2_240"]["g0_max_std"])
    a60, a120, a240 = float(p2b["nm2_60"]["a3sq_max_no_j0"]), float(p2b["nm2_120"]["a3sq_max_no_j0"]), float(p2b["nm2_240"]["a3sq_max_no_j0"])
    mesh_summary = {
        "g0_max_std": {"nm2_60": g60, "nm2_120": g120, "nm2_240": g240, "rel_diff_60_240": abs(g60 - g240) / g240, "rel_diff_120_240": abs(g120 - g240) / g240},
        "a3sq_max_no_j0": {"nm2_60": a60, "nm2_120": a120, "nm2_240": a240, "rel_diff_60_240": abs(a60 - a240) / a240, "rel_diff_120_240": abs(a120 - a240) / a240},
    }

    overall_pass = all([
        checks["model_verification_pass"],
        checks["symbolic_contact_zero_leakage"],
        checks["float64_mpmath_parity_lt_1e11"],
        checks["b500_bessel_lt_1e12"],
        checks["susy_pmax_drop_pass"],
        checks["monotonicity_R_coupled_pass"],
        checks["monotonicity_corner_coupled_pass"],
        checks["benchmarks_vs_het_feasible_std"],
        checks["part2_duality_pass"],
        checks["part2_mp_critical_pass"],
        checks["part2_pole_conservation_pass"],
        checks["part2_g0_conservation_pass"],
        checks["part2_a3sq_conservation_pass"],
    ])

    return {
        "audit_pass": overall_pass,
        "checks": checks,
        "part2_corners": part2_corners,
        "mesh_refinement": mesh_summary,
        "exclusion_carving": p2c,
    }


def make_fig1(res: Dict[str, Any]) -> List[str]:
    """Fig 1: Zero-truncation vs p_max suppression, 2D (a3^2, g0) & (f0, g0) islands, R convergence."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2), constrained_layout=True)
    p1 = res["part1_zero_truncation_and_islands"]
    meta = res["metadata"]
    exp1a = meta["prior_5706406_exp1a_pmax085_R10"]
    exp1b = meta["prior_5706406_exp1b_k_zero_drift_R10"]
    sw85 = p1["pmax_sweeps"]["pmax_0p850"]
    sw995 = p1["pmax_sweeps"]["pmax_0p995"]

    # Panel (a): Exp 1A/1B (5706406) vs Exact Zero-Truncation p_max=0.85 -> 0.995
    ax = axes[0, 0]
    cats = [
        "g0 max\n(std)",
        "a3^2 max\n(std)",
        "a3^2 max\n(gap>=4)",
        "a3^2 max\n(no J=0)",
        "f0 max\n(std)",
    ]
    vals_5706 = [
        exp1a["g0_max_std"],
        exp1a["a3sq_max_std"],
        exp1a["a3sq_max_pg_gap4"],
        exp1a["a3sq_max_no_j0"],
        exp1a["f0_max_std"],
    ]
    vals_c85 = [
        sw85["coupled"]["R10"]["g0_max_a3_0_std"],
        sw85["coupled"]["R10"]["a3sq_max_std"],
        sw85["coupled"]["R10"]["a3sq_max_pg_gap4"],
        sw85["coupled"]["R10"]["a3sq_max_no_j0"],
        sw85["coupled"]["R10"]["f0_max_a3_0_std"],
    ]
    vals_c995 = [
        sw995["coupled"]["R10"]["g0_max_std"],
        sw995["coupled"]["R10"]["a3sq_max_std"],
        sw995["coupled"]["R10"]["a3sq_max_pg_gap4"],
        sw995["coupled"]["R10"]["a3sq_max_no_j0"],
        sw995["coupled"]["R10"]["f0_max_std"],
    ]
    x = np.arange(len(cats))
    w = 0.25
    b1 = ax.bar(x - w, vals_5706, w, color=C_GRAY, alpha=0.78, edgecolor=C_BLACK, linewidth=0.6, label="5706406 Exp 1A-NS (p_max=0.85)")
    b2 = ax.bar(x, vals_c85, w, color=C_ORANGE, alpha=0.88, edgecolor=C_BLACK, linewidth=0.6, label="Zero-trunc 2x2 (p_max=0.85, R=10)")
    b3 = ax.bar(x + w, vals_c995, w, color=C_BLUE, alpha=0.92, edgecolor=C_BLACK, linewidth=0.6, label="Zero-trunc 2x2 (p_max=0.995, R=10)")
    ax.set_yscale("log")
    ax.set_ylim(1.0, 2600.0)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylabel("Upper Bound [8piG = 1, M_gap = 1]")
    ax.set_title("(a) Zero-Truncation + p_max=0.85 -> 0.995 Suppression")
    ax.grid(axis="y", which="both", linestyle=":", alpha=0.45)

    for bars, dy_f in ((b1, 1.10), (b2, 1.09), (b3, 1.09)):
        for rect in bars:
            h = rect.get_height()
            lbl = f"{h:.0f}" if h >= 100 else (f"{h:.1f}" if h >= 10 else f"{h:.2f}")
            ax.text(rect.get_x() + rect.get_width() / 2.0, h * dy_f, lbl, ha="center", va="bottom", fontsize=7.2, rotation=90)

    drift_txt = (
        f"Exp 1B-NS k_zero=1..3 drift (5706406):\n"
        f"  g0: {exp1b['k_zero_1_g0']:.2f} -> {exp1b['k_zero_2_g0']:.2f} -> {exp1b['k_zero_3_g0']:.2f}\n"
        f"Exact zero-trunc (eliminates drift):\n"
        f"  SUSY g0: {sw85['susy']['R10']['g0_max_std']:.2f} -> {sw995['susy']['R10']['g0_max_std']:.2f}"
    )
    ax.text(0.98, 0.97, drift_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.9,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=C_GRAY, alpha=0.94))
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92)

    # Panel (b): 2D (a3^2, g0) islands at R=10, p_max=0.995
    ax = axes[0, 1]
    isl_a3 = p1["islands_a3sq_g0_R10"]
    for cname, label_c, col, ls in (
        ("std", "Standard non-SUSY (std)", C_BLUE, "-"),
        ("pg_gap4", "Heavy scalar gap (m_0^2 >= 4)", C_ORANGE, "--"),
        ("no_j0", "Scalar-decoupled (no J=0)", C_VERM, "-."),
    ):
        rec = isl_a3[cname]
        pts = [s for s in rec["slices"] if s["g0_max"] is not None and s["g0_min"] is not None]
        xs = np.array([s["a3_sq"] for s in pts])
        yu = np.array([s["g0_max"] for s in pts])
        yl = np.array([s["g0_min"] for s in pts])
        # Close smoothly at a3_sq_max
        p2_edge = res["part2_extremal_spectra"]["R10"][f"{cname}_max_a3sq"]
        xs_c = np.append(xs, float(rec["a3_sq_max"]))
        g_ed = float(p2_edge["g0"])
        yu_c = np.append(yu, g_ed)
        yl_c = np.append(yl, min(g_ed, yl[-1] + 0.5 * max(0.0, g_ed - yl[-1])))
        ax.fill_between(xs_c, yl_c, yu_c, color=col, alpha=0.14)
        poly_x = np.concatenate([xs_c, xs_c[::-1]])
        poly_y = np.concatenate([yu_c, yl_c[::-1]])
        ax.plot(poly_x, poly_y, color=col, linestyle=ls, linewidth=2.0, label=f"{label_c} (a3^2<={rec['a3_sq_max']:.2f})")

    bc = p1["benchmark_containment"]
    b_styles = [
        ("typeII_VS", "Type II VS", "*", C_GREEN, 130, (2.05, -0.9)),
        ("heterotic_a3_0", "Heterotic (a3=0)", "D", C_PURPLE, 60, (2.05, 0.7)),
        ("bosonic_tach_sub", "Bosonic (tach-sub)", "^", C_BLACK, 65, (2.05, 1.5)),
    ]
    for bkey, bname, mk, bcol, sz, (dx, dy) in b_styles:
        bv = bc[bkey]
        ax.scatter([bv["a3"] ** 2], [bv["g0"]], marker=mk, s=sz, color=bcol, zorder=6, edgecolor="white", linewidth=0.7)
        feas_tag = "std/gap4/noj0" if bv["feasible_no_j0"] else ("std/gap4" if bv["feasible_pg_gap4"] else ("std only" if bv["feasible_std"] else "excluded"))
        ax.annotate(
            f"{bname}\n({feas_tag})",
            xy=(bv["a3"] ** 2, bv["g0"]),
            xytext=(bv["a3"] ** 2 + dx, bv["g0"] + dy),
            fontsize=7.6,
            color=bcol,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=bcol, alpha=0.9),
            arrowprops=dict(arrowstyle="->", color=bcol, lw=0.8),
        )
    ax.set_xlim(-0.35, 9.6)
    ax.set_ylim(-0.8, 38.0)
    ax.set_xlabel("$a_3^2$ (non-SUSY Gauss-Bonnet coupling squared)")
    ax.set_ylabel("$g_0$ (R^4 Wilson coefficient)")
    ax.set_title("(b) Coupled 2D ($a_3^2$, $g_0$) Islands at R=10, p_max=0.995")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92)

    # Panel (c): 2D (f0, g0) islands at R=10 std
    ax = axes[1, 0]
    isl_f0 = p1["islands_f0_g0_R10"]
    for tkey, tlbl, col, ls in (
        ("a3_0", "$a_3 = 0$", C_BLUE, "-"),
        ("a3_half", "$a_3 = 0.5 a_{3,max}$", C_VERM, "--"),
    ):
        rec = isl_f0[tkey]
        pts = [s for s in rec["slices"] if s["g0_max"] is not None and s["g0_min"] is not None]
        fx = np.array([s["f0"] for s in pts])
        yu = np.array([s["g0_max"] for s in pts])
        yl = np.array([s["g0_min"] for s in pts])
        ax.fill_between(fx, yl, yu, color=col, alpha=0.16)
        ax.plot(np.concatenate([fx, fx[::-1], [fx[0]]]), np.concatenate([yu, yl[::-1], [yu[0]]]),
                color=col, linestyle=ls, linewidth=2.0, label=f"{tlbl}: f0 in [{rec['f0_min']:.2f}, {rec['f0_max']:.2f}]")
    vs = bc["typeII_VS"]
    ax.scatter([vs["f0"]], [vs["g0"]], marker="*", s=140, color=C_GREEN, edgecolor="white", linewidth=0.7, zorder=6, label=f"Type II VS (0, {vs['g0']:.2f})")
    ax.set_xlabel("$f_0$ (parity-odd R^4 coupling)")
    ax.set_ylabel("$g_0$ (R^4 Wilson coefficient)")
    ax.set_title("(c) Coupled 2D ($f_0$, $g_0$) Allowed Islands (R=10, std)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92)

    # Panel (d): R = 8, 10, 12 Convergence
    ax = axes[1, 1]
    Rs = np.array([8, 10, 12])
    ax2 = ax.twinx()
    lns = []
    for k, lbl, col, mk, use_r in (
        ("g0_max_std", "g0 max (std)", C_BLUE, "o", False),
        ("g0_max_pg_gap4", "g0 max (m_0^2 >= 4)", C_ORANGE, "s", False),
        ("g0_max_no_j0", "g0 max (no J=0)", C_VERM, "^", False),
        ("a3sq_max_std", "a3^2 max (std, right axis)", C_SKY, "o", True),
        ("a3sq_max_pg_gap4", "a3^2 max (gap4, right axis)", C_PURPLE, "s", True),
        ("a3sq_max_no_j0", "a3^2 max (no J=0, right axis)", C_GREEN, "^", True),
    ):
        ys = np.array([float(sw995["coupled"][f"R{R}"][k]) for R in Rs])
        target_ax = ax2 if use_r else ax
        ls = "--" if use_r else "-"
        ln = target_ax.plot(Rs, ys, color=col, marker=mk, markersize=6, linestyle=ls, linewidth=1.8, label=lbl)
        lns.extend(ln)
    # Add SUSY baseline dotted reference
    ys_susy = np.array([float(sw995["susy"][f"R{R}"]["g0_max_std"]) for R in Rs])
    ln_s = ax.plot(Rs, ys_susy, color=C_BLACK, linestyle=":", marker="x", markersize=6, linewidth=1.6, label="SUSY baseline g0 (std)")
    lns.extend(ln_s)

    ax.set_xticks(Rs)
    ax.set_xlabel("Derivative truncation order $R$")
    ax.set_ylabel("$g_{0,max}$ (solid/dotted, left axis)")
    ax2.set_ylabel("$a_{3,max}^2$ (dashed, right axis)")
    ax.set_ylim(0.0, 41.0)
    ax2.set_ylim(0.0, 11.5)
    ax.set_title("(d) Derivative Truncation Convergence (p_max = 0.995)")
    ax.grid(True, linestyle=":", alpha=0.45)
    labels_all = [l.get_label() for l in lns]
    ax.legend(lns, labels_all, loc="center right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle("4D Non-SUSY Graviton Bootstrap: Exact Zero-Truncation Bounds and Allowed Islands", fontweight="bold")
    return _save_fig(fig, "fig1_zero_truncation_pmax_and_islands")


def make_fig2(res: Dict[str, Any]) -> List[str]:
    """Fig 2: (m^2, J) extremal spectrum across 3 corners x {max g0, max a3^2} at R=10."""
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 10.0), sharex=True, sharey=True, constrained_layout=True)
    p2_r10 = res["part2_extremal_spectra"]["R10"]

    corners = [("std", "Standard non-SUSY (std)"), ("pg_gap4", "Heavy scalar gap (m_0^2 >= 4)"), ("no_j0", "Scalar-decoupled (no J=0)")]
    objs = [("max_g0", "max $g_0$ ($a_3 = 0$)"), ("max_a3sq", "max $a_3^2$ boundary")]

    ch_styles = {
        "2x2": (C_BLUE, "o", "2x2 PSD (J even >= 4)"),
        "h0+": (C_ORANGE, "s", "h0+ (scalar J=0 / J=2)"),
        "h0-": (C_VERM, "s", "h0- (odd parity J=0)"),
        "h4+": (C_SKY, "^", "h4+"),
        "h4-": (C_GREEN, "^", "h4- (J odd >= 5)"),
    }
    m2_grid_ref = np.geomspace(1.0, 180.0, 150)

    for row_i, (obj_sfx, obj_ttl) in enumerate(objs):
        for col_i, (cname, c_ttl) in enumerate(corners):
            ax = axes[row_i, col_i]
            rec = p2_r10[f"{cname}_{obj_sfx}"]
            cls = rec["classification"]
            zeros = rec["efm_zeros_mp"]
            clusters = rec["top_clusters"]

            # Threshold band m^2 in [1.0, 1.25]
            ax.axvspan(1.0, 1.25, color=C_LGRAY, alpha=0.55, zorder=1)
            # Type II VS leading Regge line J = m^2 + 2
            ax.plot(m2_grid_ref, m2_grid_ref + 2.0, color=C_GRAY, linestyle="--", linewidth=1.3, zorder=2, label="Type II VS: J = m^2 + 2")

            # Fitted power-law Regge curve J = c * (m^2)^gamma
            pf = cls.get("power_regge_fit")
            if pf is not None:
                j_fit = pf["coeff"] * (m2_grid_ref ** pf["gamma"])
                ax.plot(
                    m2_grid_ref,
                    j_fit,
                    color=C_PURPLE,
                    linestyle="-",
                    linewidth=1.7,
                    zorder=3,
                    label=f"Fit J ~ (m^2)^{pf['gamma']:.2f} (R^2={pf['r2']:.2f})",
                )

            # Plot primal clusters grouped by channel
            max_disc_wt = max((c["weight_norm"] for c in clusters), default=1.0)
            sig_c = [c for c in clusters if abs(c["pole_share"]) >= 1e-3 or c["weight_norm"] >= 1e-2 * max_disc_wt]
            for ch_k, (col_c, mk_c, _) in ch_styles.items():
                sub = [c for c in sig_c if c["channel"] == ch_k]
                if not sub:
                    continue
                xs = [c["m2_peak"] for c in sub]
                ys = [c["J"] for c in sub]
                szs = [45.0 + 750.0 * math.sqrt(min(1.0, max(0.0, abs(c["pole_share"])))) for c in sub]
                ax.scatter(xs, ys, s=szs, color=col_c, marker=mk_c, alpha=0.80, edgecolor=C_BLACK, linewidth=0.7, zorder=4)

            # Overlay efm_zeros_mp continuous dual zeros
            zx = [z["m2"] for z in zeros]
            zy = [z["J"] for z in zeros]
            ax.scatter(zx, zy, s=42, marker="x", color=C_BLACK, linewidths=1.3, zorder=5, label="efm_zeros_mp (60-digit)")

            # Summary badge
            b_pole = cls["pole_budget"]["large_b_eikonal"]
            th_wt = cls["f_thresh_1p25_wt"]
            match_f = cls["primal_dual_match_frac"]
            b_med = cls["b_eff_stats"]["median"] if cls.get("b_eff_stats") else float("nan")
            val_hdr = f"a3^2={rec['a3_sq']:.3f}, g0={rec['g0']:.2f}" if obj_sfx == "max_a3sq" else f"g0={rec['g0']:.3f}"
            info_txt = (
                f"{val_hdr} | gap={rec['rel_dual_gap']:.1e}\n"
                f"match={match_f:.2f} | thr_wt={th_wt:.2f} | large-b={100*b_pole:.1f}%\n"
                f"b_eff med={b_med:.1f} | {cls['verdict'].replace('_', ' ')}"
            )
            ax.text(
                0.03,
                0.97,
                info_txt,
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=C_GRAY, alpha=0.92),
                zorder=6,
            )
            ax.set_xscale("log")
            ax.set_xlim(0.90, 220.0)
            ax.set_ylim(-1.8, 43.0)
            ax.grid(True, which="both", linestyle=":", alpha=0.40)
            if row_i == 0:
                ax.set_title(c_ttl, fontweight="bold")
            if col_i == 0:
                ax.set_ylabel(f"{obj_ttl}\nSpin $J$")
            if row_i == 1:
                ax.set_xlabel("$m^2 / M^2$")
            ax.legend(loc="lower right", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.90)

    # Global channel legend strip at bottom
    handles = [
        plt.Line2D([0], [0], marker=mk, color="w", markerfacecolor=col, markeredgecolor=C_BLACK, markersize=8, label=lbl)
        for _, (col, mk, lbl) in ch_styles.items()
    ] + [plt.Line2D([0], [0], marker="x", color=C_BLACK, linestyle="None", markersize=7, label="efm_zeros_mp continuous minimum")]
    fig.legend(handles=handles, loc="outside lower center", ncol=6, frameon=True, facecolor="white", fontsize=8.8)
    fig.suptitle("4D Non-SUSY Extremal Spectrum in the ($m^2$, $J$) Plane Across Three Corners (R=10, p_max=0.995)", fontweight="bold")
    return _save_fig(fig, "fig2_extremal_spectrum_m2_J_three_corners")


def make_fig3(res: Dict[str, Any]) -> List[str]:
    """Fig 3: R=8,10,12 spectral convergence, mesh stability, lambda_min(m^2), & lambda_min(b)."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2), constrained_layout=True)
    p2 = res["part2_extremal_spectra"]
    p2b = res["part2b_mesh_refinement"]

    # Panel (a): R=8, 10, 12 efm_zeros_mp convergence on std_max_g0 and no_j0_max_a3sq
    ax = axes[0, 0]
    m2_ref = np.geomspace(1.0, 180.0, 120)
    ax.plot(m2_ref, m2_ref + 2.0, color=C_GRAY, linestyle="--", linewidth=1.2, label="Type II VS: J = m^2 + 2")
    r_styles = [
        ("R8", C_SKY, "o", 55),
        ("R10", C_ORANGE, "s", 45),
        ("R12", C_BLUE, "x", 60),
    ]
    for rk, col, mk, sz in r_styles:
        zs = p2[rk]["std_max_g0"]["efm_zeros_mp"]
        # Offset J by tiny delta on J for visual clarity across R
        dj = -0.35 if rk == "R8" else (0.0 if rk == "R10" else 0.35)
        ax.scatter(
            [z["m2"] for z in zs],
            [z["J"] + dj for z in zs],
            s=sz,
            color=col,
            marker=mk,
            alpha=0.88,
            linewidths=1.3,
            label=f"std max g0 ({rk}, {len(zs)} zeros)",
        )
    # Also overlay no_j0 R=10 zeros in vermilion diamonds
    znj = p2["R10"]["no_j0_max_a3sq"]["efm_zeros_mp"]
    ax.scatter([z["m2"] for z in znj], [z["J"] for z in znj], s=55, marker="D", facecolors="none", edgecolors=C_VERM, linewidths=1.3,
               label=f"no J=0 max a3^2 (R10, {len(znj)} zeros)")
    ax.set_xscale("log")
    ax.set_xlim(0.90, 190.0)
    ax.set_ylim(-1.8, 43.0)
    ax.set_xlabel("$m^2 / M^2$")
    ax.set_ylabel("Spin $J$")
    ax.set_title("(a) Continuous Dual Zero Convergence Across R = 8, 10, 12")
    ax.grid(True, which="both", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92)

    # Panel (b): Mesh refinement stability n_m2 = 60, 120, 240
    ax = axes[0, 1]
    nms = np.array([60, 120, 240])
    g_vals = np.array([float(p2b[f"nm2_{n}"]["g0_max_std"]) for n in nms])
    a_vals = np.array([float(p2b[f"nm2_{n}"]["a3sq_max_no_j0"]) for n in nms])
    g_drift_pct = 100.0 * (g_vals - g_vals[-1]) / g_vals[-1]
    a_drift_pct = 100.0 * (a_vals - a_vals[-1]) / a_vals[-1]

    # Leading high-spin peak m2 (e.g., max J >= 16 cluster peak)
    def _lead_m2(c_list: List[Dict[str, Any]]) -> float:
        hi = [c for c in c_list if int(c["J"]) >= 20]
        if not hi:
            return float(c_list[0]["m2_peak"])
        top = max(hi, key=lambda c: abs(c["pole_share"]))
        return float(top["m2_peak"])

    m_vals = np.array([_lead_m2(p2b[f"nm2_{n}"]["std_top_clusters"]) for n in nms])
    ax.plot(nms, g_drift_pct, "-o", color=C_BLUE, linewidth=2.0, markersize=7, label=f"std g0_max (R10, n=240: {g_vals[-1]:.4f})")
    ax.plot(nms, a_drift_pct, "--s", color=C_VERM, linewidth=2.0, markersize=7, label=f"no_j0 a3^2_max (R10, n=240: {a_vals[-1]:.4f})")
    ax.axhline(0.0, color=C_GRAY, linestyle=":", linewidth=1.0)
    for idx_n, (n, gv, av, mv) in enumerate(zip(nms, g_vals, a_vals, m_vals)):
        x_box = 70 if n == 60 else (120 if n == 120 else 226)
        ax.annotate(
            f"g0={gv:.4f}\na3^2={av:.4f}",
            xy=(n, g_drift_pct[idx_n]),
            xytext=(x_box, 0.55),
            ha="center",
            va="bottom",
            fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=C_LGRAY, alpha=0.92),
            arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.8),
        )
    ax.set_xticks(nms)
    ax.set_ylim(-0.35, 4.15)
    ax.set_xlabel("Mass Grid Resolution $n_{m^2}$ (R = 10)")
    ax.set_ylabel("Relative Drift vs $n_{m^2}=240$ (%)")
    ax.set_title("(b) Discretization Convergence vs Mass Mesh Refinement")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92)

    # Panel (c): Continuous dual profiles lambda_min(m^2) for key spins at R=10 std_max_g0
    ax = axes[1, 0]
    profs = p2["R10"]["std_max_g0"].get("profiles_m2", {})
    pick_keys = [
        ("h0+_J0", "h0+ (J=0)", C_ORANGE, "--"),
        ("h0-_J0", "h0- (J=0)", C_VERM, "-."),
        ("2x2_J4", "2x2 (J=4)", C_BLUE, "-"),
        ("2x2_J8", "2x2 (J=8)", C_GREEN, "-"),
        ("2x2_J12", "2x2 (J=12)", C_PURPLE, "-"),
        ("2x2_J16", "2x2 (J=16)", C_SKY, "-"),
        ("h4-_J5", "h4- (J=5)", C_BLACK, ":"),
    ]
    for pk, lbl, col, ls in pick_keys:
        if pk not in profs:
            continue
        m2a = np.array(profs[pk]["m2"])
        va = np.array(profs[pk]["val"])
        ax.plot(m2a, va, color=col, linestyle=ls, linewidth=1.7, label=lbl)
    ax.axhline(0.0, color=C_GRAY, linestyle="-", linewidth=0.9)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=5e-4)
    ax.set_xlim(1.0, 160.0)
    ax.set_ylim(-6e-4, 0.30)
    ax.set_xlabel("$m^2 / M^2$")
    ax.set_ylabel("Normalized Dual Eigenvalue λ ($m^2$)")
    ax.set_title("(c) Dual Extremal Profiles vs Mass (R=10, std max g0)")
    ax.grid(True, which="both", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", ncol=2, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

    # Panel (d): Impact-parameter dual profile lambda_min(b) at R=10
    ax = axes[1, 1]
    pb_std = p2["R10"]["std_max_g0"].get("profiles_b", {})
    pb_nj = p2["R10"]["no_j0_max_a3sq"].get("profiles_b", {})
    if pb_std and "b" in pb_std:
        ba = np.array(pb_std["b"])
        ax.plot(ba, np.array(pb_std["lam_2x2"]), color=C_BLUE, linewidth=2.0, label="std max g0: 2x2 PSD (b)")
        ax.plot(ba, np.array(pb_std["val_0m"]), color=C_ORANGE, linestyle="--", linewidth=1.6, label="std max g0: b_0- (b)")
        ax.plot(ba, np.array(pb_std["val_4m"]), color=C_GREEN, linestyle="-.", linewidth=1.6, label="std max g0: b_4- (b)")
        # Mark active primal b_states_top
        top_b = p2["R10"]["std_max_g0"].get("b_states_top", [])
        b_2x2_pts = [s["b"] for s in top_b if s["channel"] == "b_2x2" and abs(s["pole_share"]) > 1e-3]
        if b_2x2_pts:
            for idx_b, bv in enumerate(b_2x2_pts[:4]):
                ax.axvline(bv, color=C_BLUE, linestyle=":", alpha=0.45, linewidth=1.1, label="Primal active b_2x2" if idx_b == 0 else None)
    if pb_nj and "b" in pb_nj:
        ax.plot(np.array(pb_nj["b"]), np.array(pb_nj["lam_2x2"]), color=C_VERM, linestyle=":", linewidth=2.0, label="no_j0 max a3^2: 2x2 PSD (b)")
    ax.axhline(0.0, color=C_GRAY, linestyle="-", linewidth=0.9)
    ax.set_xlim(0.0, 150.0)
    ax.set_yscale("symlog", linthresh=5e-4)
    ax.set_ylim(-6e-4, 0.30)
    ax.set_xlabel("Impact parameter $b = 2J / m$")
    ax.set_ylabel("Normalized Dual Eigenvalue λ ($b$)")
    ax.set_title("(d) Impact-Parameter Dual Positivity & Large-$b$ Pinch (R=10)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle("Convergence Across Truncation $R$, Mass Mesh Resolution, and Continuous Dual Functional Positivity", fontweight="bold")
    return _save_fig(fig, "fig3_R_convergence_and_dual_profiles")


def make_fig4(res: Dict[str, Any]) -> List[str]:
    """Fig 4: Conservation budgets, AKR exclusion carving, b_eff & Regge fits, & 2x2 mixing."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2), constrained_layout=True)
    p2_r10 = res["part2_extremal_spectra"]["R10"]
    p2c = res["part2c_exclusion_carving"]

    # Panel (a): 100% Stacked Sector Budgets at R=10 across corners (v_pole and v_g0/v_a3sq)
    ax = axes[0, 0]
    c_keys = [
        ("std_max_g0", "std\nmax g0"),
        ("pg_gap4_max_g0", "gap4\nmax g0"),
        ("no_j0_max_g0", "no J=0\nmax g0"),
        ("std_max_a3sq", "std\nmax a3^2"),
        ("pg_gap4_max_a3sq", "gap4\nmax a3^2"),
        ("no_j0_max_a3sq", "no J=0\nmax a3^2"),
    ]
    buckets = [
        ("threshold_m2_lt_1p25", "Threshold (m^2 < 1.25)", C_VERM),
        ("intermediate_m2", "Intermediate discrete (m^2 >= 1.25)", C_BLUE),
        ("large_b_eikonal", "Large-b eikonal (r2 + b + binf)", C_GREEN),
        ("forward_asymptotic", "Forward rays", C_ORANGE),
    ]
    x = np.arange(len(c_keys))
    w_bar = 0.34
    bottom_p = np.zeros(len(c_keys))
    bottom_g = np.zeros(len(c_keys))
    for bkey, blbl, bcol in buckets:
        vals_p = np.array([100.0 * p2_r10[ck]["classification"]["pole_budget"][bkey] for ck, _ in c_keys])
        vals_g = np.array([100.0 * p2_r10[ck]["classification"]["g0_budget"][bkey] for ck, _ in c_keys])
        vp_pos = np.maximum(vals_p, 0.0)
        vg_pos = np.maximum(vals_g, 0.0)
        ax.bar(x - 0.19, vp_pos, bottom=bottom_p, width=w_bar, color=bcol, alpha=0.90, edgecolor=C_BLACK, linewidth=0.6, label=blbl)
        ax.bar(x + 0.19, vg_pos, bottom=bottom_g, width=w_bar, color=bcol, alpha=0.62, hatch="///", edgecolor=C_BLACK, linewidth=0.6)
        for idx_r in range(len(c_keys)):
            if vp_pos[idx_r] >= 9.0:
                ax.text(x[idx_r] - 0.19, bottom_p[idx_r] + 0.5 * vp_pos[idx_r], f"{vals_p[idx_r]:.0f}%", ha="center", va="center", fontsize=6.8, color="white" if bcol != C_ORANGE else C_BLACK, fontweight="bold")
            if vg_pos[idx_r] >= 9.0:
                ax.text(x[idx_r] + 0.19, bottom_g[idx_r] + 0.5 * vg_pos[idx_r], f"{vals_g[idx_r]:.0f}%", ha="center", va="center", fontsize=6.8, color=C_BLACK, fontweight="bold")
        bottom_p = bottom_p + vp_pos
        bottom_g = bottom_g + vg_pos
    for idx_r in range(len(c_keys)):
        ax.text(x[idx_r] - 0.19, 101.2, "P", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_BLACK)
        ax.text(x[idx_r] + 0.19, 101.2, "g0", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_GRAY)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in c_keys], fontsize=8.2)
    ax.set_ylim(0.0, 124.0)
    ax.set_ylabel("Budget Share (%): Pole (solid) vs g0 (hatched)")
    ax.set_title("(a) Sum-Rule Budget Split: Large-b Pole vs Threshold g0 (R=10)")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper center", ncol=2, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)

    # Panel (b): AKR Spurious-State Exclusion Carving (% drops)
    ax = axes[0, 1]
    excl_order = [
        ("excl_thresh_j0", "No thresh J=0 (m^2<1.5)"),
        ("excl_thresh_j2_j4", "No thresh J=2,4 (m^2<1.5)"),
        ("excl_thresh_all", "No thresh all J (m^2<1.25)"),
        ("excl_highJ_lowM", "No J > 2 m^2 + 2"),
        ("excl_above_vs", "No states above J=m^2+2"),
        ("excl_interm", "No interm (1.5<=m^2<=100)"),
        ("excl_large_b", "Cap b <= 40"),
    ]
    y = np.arange(len(excl_order))
    h_b = 0.20
    series = [
        ("g0_max_std", "g0 max (std)", C_BLUE, +1.5 * h_b),
        ("g0_max_pg_gap4", "g0 max (gap4)", C_ORANGE, +0.5 * h_b),
        ("g0_max_no_j0", "g0 max (no J=0)", C_VERM, -0.5 * h_b),
        ("a3sq_max_std", "a3^2 max (std)", C_GREEN, -1.5 * h_b),
    ]
    for sk, slbl, col, dy in series:
        vals_s = []
        feas_s = []
        for ex, _ in excl_order:
            rec = p2c[ex][sk]
            feas_s.append(bool(rec["feasible"]))
            vals_s.append(float(rec["drop_pct"]) if rec["feasible"] and rec["drop_pct"] is not None else 100.0)
        bars = ax.barh(y + dy, vals_s, height=h_b, color=col, alpha=0.88, edgecolor=C_BLACK, linewidth=0.5, label=slbl)
        for idx_b, (bar, ok_f, vv) in enumerate(zip(bars, feas_s, vals_s)):
            if not ok_f:
                bar.set_hatch("//")
                bar.set_alpha(0.35)
                ax.text(101.5, y[idx_b] + dy, "INFEAS", va="center", ha="left", fontsize=7.0, color=col, fontweight="bold")
            elif vv >= 10.0:
                ax.text(vv + 1.2, y[idx_b] + dy, f"{vv:.1f}%", va="center", ha="left", fontsize=7.0, color=col)
    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in excl_order], fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(-1.0, 124.0)
    ax.set_xlabel("Bound Reduction Under Exclusion (%)")
    ax.set_title("(b) AKR Exclusion Carving Sensitivity Tests (R=10)")
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

    # Panel (c): b_eff(J) = 2J/sqrt(m^2) vs Spin J + Linear vs Power-Law R^2
    ax = axes[1, 0]
    for ck, lbl, col, mk in (
        ("std_max_g0", "std max g0", C_BLUE, "o"),
        ("pg_gap4_max_g0", "gap4 max g0", C_ORANGE, "s"),
        ("no_j0_max_g0", "no J=0 max g0", C_VERM, "^"),
        ("std_max_a3sq", "std max a3^2", C_GREEN, "D"),
    ):
        cls = p2_r10[ck]["classification"]
        rpts = cls["regge_pts"]
        if not rpts:
            continue
        js = [p["J"] for p in rpts]
        bs = [p["b_eff"] for p in rpts]
        pf = cls.get("power_regge_fit")
        lf = cls.get("linear_regge_fit")
        g_s = f"gam={pf['gamma']:.2f}, R2={pf['r2']:.2f} vs lin {lf['r2']:.2f}" if (pf and lf) else ""
        ax.plot(js, bs, color=col, marker=mk, markersize=5.5, linewidth=1.6, label=f"{lbl} ({g_s})")
    # Reference Type II VS string curve: J = m^2 + 2 => b_eff = 2J / sqrt(J - 2) ~ 2*sqrt(J)
    j_str = np.linspace(4.0, 42.0, 100)
    ax.plot(j_str, 2.0 * j_str / np.sqrt(np.maximum(1.0, j_str - 2.0)), color=C_GRAY, linestyle="--", linewidth=1.4, label="Type II VS: 2J / sqrt(J-2)")
    ax.set_xlim(1.0, 43.0)
    ax.set_xlabel("Spin $J$")
    ax.set_ylabel("Effective Impact Parameter $b_{eff} = 2J / m$")
    ax.set_title("(c) Fixed-$b$ Eikonal Plateau vs String Regge Growth (R=10)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.92)

    # Panel (d): 2x2 PSD Rank-1 Purity (lambda2/lambda1) and Mixing Angle theta_deg
    ax = axes[1, 1]
    has_pts = False
    for ck, lbl, col, mk in (
        ("std_max_g0", "std max g0", C_BLUE, "o"),
        ("pg_gap4_max_g0", "gap4 max g0", C_ORANGE, "s"),
        ("no_j0_max_a3sq", "no J=0 max a3^2", C_VERM, "D"),
    ):
        top_c = p2_r10[ck]["top_clusters"]
        max_disc_wt = max((c.get("weight_norm", 0.0) for c in top_c), default=1.0)
        sub2 = [
            c
            for c in top_c
            if c["channel"] == "2x2"
            and c.get("theta_deg") is not None
            and (abs(c["pole_share"]) >= 1e-4 or c.get("weight_norm", 0.0) >= 1e-3 * max_disc_wt)
        ]
        if not sub2:
            continue
        has_pts = True
        xs = [c["m2_peak"] for c in sub2]
        ys = [c["theta_deg"] for c in sub2]
        szs = [40.0 + 700.0 * math.sqrt(min(1.0, abs(c["pole_share"]))) for c in sub2]
        ax.scatter(xs, ys, s=szs, color=col, marker=mk, alpha=0.78, edgecolor=C_BLACK, linewidth=0.7, label=lbl)
    if not has_pts:
        ax.text(0.5, 0.5, "No significant 2x2 clusters", transform=ax.transAxes, ha="center")
    # Compute rank-1 purity fraction on R=10 std_max_g0 2x2
    std2 = [c for c in p2_r10["std_max_g0"]["top_clusters"] if c["channel"] == "2x2" and abs(c["pole_share"]) >= 1e-4]
    max_pur = max((c["rank1_purity"] for c in std2), default=0.0)
    med_pur = float(np.median([c["rank1_purity"] for c in std2])) if std2 else 0.0
    ax.axhline(0.0, color=C_GRAY, linestyle=":", linewidth=1.0, label="Pure h0+ (theta = 0 deg)")
    ax.axhline(90.0, color=C_GRAY, linestyle="--", linewidth=0.9)
    ax.axhline(-90.0, color=C_GRAY, linestyle="--", linewidth=0.9)
    ax.text(
        0.97,
        0.96,
        f"2x2 PSD Rank-1 Check (R=10 std):\n  median(lam2/lam1) = {med_pur:.2e}\n  max(lam2/lam1) = {max_pur:.2e}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=C_GRAY, alpha=0.92),
    )
    ax.set_xscale("log")
    ax.set_xlim(0.85, 550.0)
    ax.set_ylim(-98.0, 98.0)
    ax.set_yticks([-90, -45, 0, 45, 90])
    ax.set_xlabel("$m^2 / M^2$")
    ax.set_ylabel("2x2 Eigenvector Mixing Angle θ (deg)")
    ax.set_title("(d) Coupled 2x2 PSD Rank-1 Factorization & Mixing Angle")
    ax.grid(True, which="both", linestyle=":", alpha=0.45)
    ax.legend(loc="center left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle("Quantitative Classification: Pole/Coupling Budgets, Exclusion Carving, Eikonal Scaling, and 2x2 Structure", fontweight="bold")
    return _save_fig(fig, "fig4_quantitative_classification_and_budgets")


def main() -> None:
    mv_path = ART_DIR / "model_verification.json"
    res_path = ART_DIR / "attack1_islands_and_spectra.json"
    mv = json.loads(mv_path.read_text())
    res = json.loads(res_path.read_text())

    audit = run_audit(mv, res)
    audit_path = ART_DIR / "audit_summary.json"
    audit_path.write_text(json.dumps(audit, indent=2))
    print(f"[AUDIT PASS={audit['audit_pass']}] -> {audit_path}", flush=True)
    for k, v in audit["checks"].items():
        if isinstance(v, bool):
            print(f"  check {k}: {v}", flush=True)

    fpaths: List[str] = []
    fpaths.extend(make_fig1(res))
    fpaths.extend(make_fig2(res))
    fpaths.extend(make_fig3(res))
    fpaths.extend(make_fig4(res))
    print(f"[FIGURES GENERATED] {len(fpaths)} files in {FIG_DIR}", flush=True)


if __name__ == "__main__":
    main()
