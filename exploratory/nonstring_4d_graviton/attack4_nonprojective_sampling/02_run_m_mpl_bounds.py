#!/usr/bin/env python3
"""Step 3: Stability audit, two-regime discovery, & non-projective 4D spinning M/M_Pl bounds.

Runs (parallelized across local CPU cores via ProcessPoolExecutor with single-threaded BLAS):
  1. Stability window sweep in r = J_max / Na_low in {2.4..6.0} at J_max in {24, 32, 48}.
  2. Discretization (N_mu in {100, 200, 300}, trapezoidal vs riemann) & B2_5 sensitivity
     across both Regime I (r=3.0) and Regime II (r=5.0).
  3. Fixed-Na_low plateau sweep (Peng Fig. 21 analog for Na_low in {6, 8, 10, 12, 14} up to J_max=72),
     exact LP dual-marginal node-weight audit (r=3.0 vs r=5.0), and analytical Bessel-disk ceiling.
  4. Main J_max in {16, 24, 32, 48, 64, 72} non-projective M/M_Pl bounds for:
     - std (spin-4 cutoff, min_j0_m2 = 1.0)
     - gap4 (heavy scalar gap, min_j0_m2 = 4.0)
     - no_j0 (scalar decoupled, min_j0_m2 = 1e9)
     in BOTH:
       - Regime I (`r3p0_crossing`): Na_low = max(4, round(Jmax / 3.0)), Na_mid = max(2, Jmax // 8)
       - Regime II (`r5p0_plateau`): Na_low = max(4, round(Jmax / 5.0)), Na_mid = max(2, round(Na_low / 2.5))
     plus projective g4/(8*pi*G) sweep and coupled (f, g, h) 2x2 PSD Clarabel SOCP checks.
  5. Scaling fits of 8*pi*G_max and M/M_Pl vs ln(2 * J_max) in both regimes.

Saves JSON to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/nonproj_4d_spinning_bounds.json
"""

from __future__ import annotations

import os

for _env_k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_env_k, "1")

import concurrent.futures
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import j1 as sp_j1
from scipy.special import jn_zeros

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from graviton4d_sampler import SamplingConfig, build_4d_system, solve_system  # noqa: E402

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30"
)
MAX_WORKERS = min(8, os.cpu_count() or 4)

GAP_BRANCHES = [
    ("std", 1.0),
    ("gap4", 4.0),
    ("no_j0", 1e9),
]


def _regime_na(Jmax: int, regime: str) -> Tuple[int, int]:
    if regime == "r3p0_crossing":
        return max(4, int(round(Jmax / 3.0))), max(2, Jmax // 8)
    if regime == "r5p0_plateau":
        na_low = max(4, int(round(Jmax / 5.0)))
        na_mid = max(2, int(round(na_low / 2.5)))
        return na_low, na_mid
    raise ValueError(f"Unknown regime: {regime}")


def _solve_one_job(job: Dict[str, Any]) -> Dict[str, Any]:
    """Picklable worker executing one (cfg, objective) solve."""
    cfg = SamplingConfig(**job["cfg"])
    sys_o = build_4d_system(cfg)
    res = solve_system(
        sys_o,
        job["objective"],
        fixed_eft=job.get("fixed_eft"),
        extra_eqs=job.get("extra_eqs"),
        lp_backend=job.get("lp_backend", "auto"),
        return_dual=job.get("return_dual", False),
    )
    out = {k: v for k, v in res.items() if k != "x"}
    return {"meta": job["meta"], "res": out}


def _run_jobs(jobs: List[Dict[str, Any]], max_workers: int = MAX_WORKERS) -> List[Dict[str, Any]]:
    if not jobs:
        return []
    if max_workers <= 1 or len(jobs) == 1:
        return [_solve_one_job(j) for j in jobs]
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_workers, len(jobs))) as ex:
        return list(ex.map(_solve_one_job, jobs))


def run_stability_window() -> Dict[str, Any]:
    print("=== 1. Stability Window, Dual Node-Weight Audit & Plateau Verification ===")

    # 1a. Ratio window sweep r in [2.4..6.0] at Jmax in {24, 32, 48}
    ratios = [2.4, 2.67, 2.8, 3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0]
    rw_jobs = []
    rw_keys: List[Tuple[int, float, int, int]] = []
    for Jm in [24, 32, 48]:
        Na_mid = max(2, Jm // 8)
        for r in ratios:
            Na_low = max(4, int(round(Jm / r)))
            rw_keys.append((Jm, r, Na_low, Na_mid))
            rw_jobs.append({
                "cfg": dict(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=150, nonproj=True, mode="mhv_lp"),
                "objective": "k2_max",
                "meta": ("np", Jm, r, Na_low, Na_mid),
            })
            rw_jobs.append({
                "cfg": dict(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=150, nonproj=False, mode="mhv_lp"),
                "objective": "g4_max",
                "lp_backend": "highs",
                "meta": ("proj", Jm, r, Na_low, Na_mid),
            })

    rw_done = _run_jobs(rw_jobs)
    rw_map = {item["meta"]: item["res"] for item in rw_done}
    window_rows = []
    for Jm, r, Na_low, Na_mid in rw_keys:
        res_np = rw_map[("np", Jm, r, Na_low, Na_mid)]
        res_p = rw_map[("proj", Jm, r, Na_low, Na_mid)]
        r_eff = Jm / Na_low
        row = {
            "Jmax": Jm,
            "target_ratio": r,
            "Na_low": Na_low,
            "Na_mid": Na_mid,
            "r_eff": round(r_eff, 4),
            "nonproj_ok": res_np["success"],
            "k2_max": res_np["eft"]["k2"] if res_np["success"] else None,
            "M_over_MPl": res_np["M_over_MPl"] if res_np["success"] else None,
            "nonproj_rel_eq": res_np.get("rel_eq_res"),
            "proj_ok": res_p["success"],
            "proj_status": res_p.get("status"),
            "proj_g4_max": res_p["eft"]["g4"] if res_p["success"] else None,
        }
        window_rows.append(row)
        pg4_str = f"{row['proj_g4_max']:.2f}" if row["proj_g4_max"] is not None else "UNBND/INF"
        print(
            f"  Jmax={Jm:2d}, Na=({Na_low:2d},{Na_mid:2d}), r={r_eff:.2f}: "
            f"8piG_max={row['k2_max'] if row['k2_max'] is not None else -1:7.4f} "
            f"(M/MPl={row['M_over_MPl'] if row['M_over_MPl'] is not None else -1:.4f}), "
            f"proj_g4_max={pg4_str}"
        )

    # 1b. N_mu & quadrature weight sensitivity in both Regime I (r=3.0) and Regime II (r=5.0)
    nmu_jobs = []
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        j_list = [32, 48] if regime == "r3p0_crossing" else [48]
        for Jm in j_list:
            Na_low, Na_mid = _regime_na(Jm, regime)
            for Nmu, wm in [(100, "riemann"), (200, "riemann"), (300, "riemann"), (200, "trapezoidal")]:
                nmu_jobs.append({
                    "cfg": dict(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=Nmu, weight_mode=wm, nonproj=True, mode="mhv_lp"),
                    "objective": "k2_max",
                    "meta": (regime, Jm, Nmu, wm),
                })
    nmu_done = _run_jobs(nmu_jobs)
    nmu_rows = []
    for item in nmu_done:
        regime, Jm, Nmu, wm = item["meta"]
        res = item["res"]
        assert res["success"], item
        nmu_rows.append({
            "regime": regime,
            "Jmax": Jm,
            "Nmu": Nmu,
            "weight_mode": wm,
            "k2_max": res["eft"]["k2"],
            "M_over_MPl": res["M_over_MPl"],
            "rel_eq_res": res["rel_eq_res"],
            "elapsed_sec": res["elapsed_sec"],
        })
        print(f"  [Nmu {regime:13s}] Jmax={Jm}, Nmu={Nmu:3d} ({wm:11s}): 8piG_max={res['eft']['k2']:.4f}, M/MPl={res['M_over_MPl']:.4f} ({res['elapsed_sec']}s)")

    # 1c. Higher-k B2_5 sensitivity
    b25_jobs = []
    for regime, Jm in [("r3p0_crossing", 32), ("r3p0_crossing", 48), ("r5p0_plateau", 48)]:
        Na_low, Na_mid = _regime_na(Jm, regime)
        Na_hi = max(2, Jm // 16)
        b25_jobs.append({
            "cfg": dict(
                Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Na_high=Na_hi, Nmu=200,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B2_5"), nonproj=True, mode="mhv_lp",
            ),
            "objective": "k2_max",
            "meta": (regime, Jm, Na_low, Na_mid, Na_hi),
        })
    b25_rows = []
    for item in _run_jobs(b25_jobs):
        regime, Jm, Na_low, Na_mid, Na_hi = item["meta"]
        res = item["res"]
        b25_rows.append({
            "regime": regime,
            "Jmax": Jm,
            "Na_low": Na_low,
            "Na_mid": Na_mid,
            "Na_high": Na_hi,
            "success": res["success"],
            "k2_max": res["eft"]["k2"] if res["success"] else None,
            "M_over_MPl": res["M_over_MPl"] if res["success"] else None,
            "elapsed_sec": res["elapsed_sec"],
        })
        print(f"  [B2_5 {regime:13s}] Jmax={Jm}, Na_high={Na_hi}: k2_max={b25_rows[-1]['k2_max']:.4f}, M/MPl={b25_rows[-1]['M_over_MPl']:.4f}")

    # 1d. Fixed-Na_low plateau sweep (Peng Fig. 21 analog for Na_low in {6, 8, 10, 12, 14})
    fna_jobs = []
    for Na_fix in [6, 8, 10, 12, 14]:
        Na_mid_fix = max(2, int(round(Na_fix / 2.5)))
        for Jm in [16, 20, 24, 32, 40, 48, 56, 64, 72]:
            if Jm < 2 * Na_fix:
                continue
            fna_jobs.append({
                "cfg": dict(Jmax=Jm, Na_low=Na_fix, Na_mid=Na_mid_fix, Nmu=150, nonproj=True, mode="mhv_lp"),
                "objective": "k2_max",
                "meta": (Na_fix, Na_mid_fix, Jm),
            })
    fixed_na_rows = []
    for item in _run_jobs(fna_jobs):
        Na_fix, Na_mid_fix, Jm = item["meta"]
        res = item["res"]
        fixed_na_rows.append({
            "Na_low": Na_fix,
            "Na_mid": Na_mid_fix,
            "Jmax": Jm,
            "ratio": round(Jm / Na_fix, 4),
            "success": res["success"],
            "k2_max": res["eft"]["k2"] if res["success"] else None,
            "M_over_MPl": res["M_over_MPl"] if res["success"] else None,
            "elapsed_sec": res["elapsed_sec"],
        })
    print(f"  [Fixed-Na plateau] Computed {len(fixed_na_rows)} (Na_low, Jmax) plateau points cleanly.")

    # 1e. Exact LP dual-marginal node-weight audit (Regime I r=3.0 vs Regime II r=5.0 at Jmax=32, 48)
    dual_audit: Dict[str, Any] = {}
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        for Jm in [32, 48]:
            Na_low, Na_mid = _regime_na(Jm, regime)
            cfg = SamplingConfig(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=150, nonproj=True, mode="mhv_lp")
            sys_o = build_4d_system(cfg)
            res = solve_system(sys_o, "k2_max", lp_backend="highs", return_dual=True)
            assert res["success"]
            y = res["dual_marginals"]
            k2c = res["k2_dual_contrib"]
            per_rule = {}
            for rule in cfg.rules:
                idx = [i for i, lbl in enumerate(sys_o.rule_labels) if lbl == rule]
                per_rule[rule] = {
                    "n_nodes": len(idx),
                    "max_abs_y": float(np.max(np.abs(y[idx]))),
                    "sum_k2_contrib": float(np.sum(k2c[idx])),
                }
            b1_idx = [i for i, lbl in enumerate(sys_o.rule_labels) if lbl == "B1_2"]
            tag = f"{regime}_J{Jm}"
            dual_audit[tag] = {
                "regime": regime,
                "Jmax": Jm,
                "Na_low": Na_low,
                "Na_mid": Na_mid,
                "k2_max": res["eft"]["k2"],
                "sum_k2_dual_norm": float(np.sum(k2c)),
                "b1_2_top_node_weights": [float(v) for v in k2c[b1_idx[:6]]],
                "per_rule": per_rule,
            }
            print(
                f"  [DUAL {tag:20s}] k2={res['eft']['k2']:.4f}, B1_2[0]={k2c[b1_idx[0]]:.4f}, "
                f"B1_2[1]={k2c[b1_idx[1]]:.4f}, max|y_B3_2|={per_rule['B3_2']['max_abs_y']:.4f}"
            )

    # 1f. Analytical single-node Bessel-disk ceiling in D=4:
    # From B1_2(p_min): 2*k2 = p_min^2 * integral_{1}^{inf} dmu * Sum 16*(2J+1) rho_J (2*mu + 3*p_min^2)/mu^4 * P_J(xs)
    # In the eikonal impact-parameter limit rho_J = 2*Theta(2J/sqrt(mu) - b_max), integrating yields:
    # k2_max(u) = 16 * u * J_1(u) where u = p_min * b_max; maximized at Bessel zero j_{0,1} = 2.4048255577 -> 19.97536!
    j01 = float(jn_zeros(0, 1)[0])
    bessel_k2_ceil = float(16.0 * j01 * sp_j1(j01))
    bessel_ceiling = {
        "j01_first_bessel_j0_zero": j01,
        "k2_max_bessel_disk_4d": bessel_k2_ceil,
        "M_over_MPl_bessel_disk_4d": math.sqrt(bessel_k2_ceil),
        "lambda_Pl_bessel_disk_4d": bessel_k2_ceil / (8.0 * math.pi),
        "formula": "16 * u_1 * J_1(u_1) with u_1 = j_{0,1} = 2.404826",
    }
    print(f"  [ANALYTICAL BESSEL CEILING] 16*j01*J1(j01) = {bessel_k2_ceil:.5f} (M/MPl = {math.sqrt(bessel_k2_ceil):.4f})")

    return {
        "ratio_window": window_rows,
        "nmu_convergence": nmu_rows,
        "b25_sensitivity": b25_rows,
        "fixed_na_plateau": fixed_na_rows,
        "dual_node_audit": dual_audit,
        "analytical_bessel_ceiling": bessel_ceiling,
    }


def _fit_scaling(xs_ln: np.ndarray, ys: np.ndarray) -> Dict[str, Any]:
    """Fit 3 competing laws: A + B*ln(2J), B + A/ln(2J), and A/(ln(2J) - C)."""
    b1, a1 = np.polyfit(xs_ln, ys, 1)
    p1 = a1 + b1 * xs_ln
    ss_tot = max(1e-30, float(np.sum((ys - np.mean(ys)) ** 2)))
    r2_lin = float(1.0 - np.sum((ys - p1) ** 2) / ss_tot)
    rmse_lin = float(np.sqrt(np.mean((ys - p1) ** 2)))

    inv_x = 1.0 / xs_ln
    a_inv, b_inv = np.polyfit(inv_x, ys, 1)
    p2 = b_inv + a_inv * inv_x
    r2_inv = float(1.0 - np.sum((ys - p2) ** 2) / ss_tot)
    rmse_inv = float(np.sqrt(np.mean((ys - p2) ** 2)))

    try:
        popt, _ = curve_fit(lambda x, A, C: A / (x - C), xs_ln, ys, p0=[float(ys[0] * 2.0), 1.0], maxfev=5000)
        p3 = popt[0] / (xs_ln - popt[1])
        r2_pole = float(1.0 - np.sum((ys - p3) ** 2) / ss_tot)
        rmse_pole = float(np.sqrt(np.mean((ys - p3) ** 2)))
        pole_fit = {"A": float(popt[0]), "C": float(popt[1]), "r2": r2_pole, "rmse": rmse_pole}
    except Exception as exc:
        pole_fit = {"error": str(exc)}

    return {
        "linear_in_ln": {"A": float(a1), "B": float(b1), "r2": r2_lin, "rmse": rmse_lin},
        "inv_ln": {"A": float(a_inv), "B": float(b_inv), "r2": r2_inv, "rmse": rmse_inv},
        "shifted_inv_ln": pole_fit,
    }


def run_main_sweeps() -> Dict[str, Any]:
    print("\n=== 2. Main Two-Regime 4D Spinning M/M_Pl & Projective Sweeps (J_max = 16..72) ===")
    jmax_list = [16, 24, 32, 48, 64, 72]

    # 2a. Non-projective MHV LP sweeps across Regime I (r=3.0) and Regime II (r=5.0) x 3 gap branches
    lp_jobs = []
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        for branch_name, min_j0 in GAP_BRANCHES:
            for Jm in jmax_list:
                Na_low, Na_mid = _regime_na(Jm, regime)
                Nmu = 250 if Jm <= 48 else 220
                lp_jobs.append({
                    "cfg": dict(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=Nmu, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
                    "objective": "k2_max",
                    "meta": (regime, branch_name, min_j0, Jm, Na_low, Na_mid, Nmu),
                })
    lp_done = _run_jobs(lp_jobs)

    mhv_lp_sweeps: Dict[str, List[Dict[str, Any]]] = {}
    for item in lp_done:
        regime, branch_name, min_j0, Jm, Na_low, Na_mid, Nmu = item["meta"]
        res = item["res"]
        assert res["success"], f"Failed {branch_name}_{regime} Jmax={Jm}: {res}"
        assert res["rel_eq_res"] < 1e-6, res
        key = f"{branch_name}_{regime}"
        row = {
            "Jmax": Jm,
            "ln_2Jmax": math.log(2.0 * Jm),
            "Na_low": Na_low,
            "Na_mid": Na_mid,
            "Nmu": Nmu,
            "r_eff": round(Jm / Na_low, 4),
            "regime": regime,
            "branch": branch_name,
            "min_j0_m2": min_j0,
            "k2_max": res["eft"]["k2"],
            "M_over_MPl": res["M_over_MPl"],
            "lambda_Pl": res["lambda_Pl"],
            "g4_at_opt": res["eft"]["g4"],
            "g3_abs_at_opt": res["g3_abs"],
            "backend": res.get("backend"),
            "rel_eq_res": res["rel_eq_res"],
            "elapsed_sec": res["elapsed_sec"],
        }
        mhv_lp_sweeps.setdefault(key, []).append(row)

    for key, rows in mhv_lp_sweeps.items():
        rows.sort(key=lambda r: r["Jmax"])
        for row in rows:
            print(
                f"  [LP {key:20s}] J={row['Jmax']:2d} Na=({row['Na_low']:2d},{row['Na_mid']:2d}) Nmu={row['Nmu']}: "
                f"8piG_max={row['k2_max']:7.4f}, M/MPl={row['M_over_MPl']:.4f}, lam_Pl={row['lambda_Pl']:.4f} "
                f"[{row['backend']}, {row['elapsed_sec']}s]"
            )

    # Scaling fits vs ln(2 Jmax) in BOTH regimes
    scaling_fits: Dict[str, Any] = {}
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        scaling_fits[regime] = {}
        for branch_name, _ in GAP_BRANCHES:
            rows = mhv_lp_sweeps[f"{branch_name}_{regime}"]
            xs = np.array([r["ln_2Jmax"] for r in rows])
            yk2 = np.array([r["k2_max"] for r in rows])
            ymp = np.array([r["M_over_MPl"] for r in rows])
            scaling_fits[regime][branch_name] = {
                "k2_max_vs_ln2J": _fit_scaling(xs, yk2),
                "M_over_MPl_vs_ln2J": _fit_scaling(xs, ymp),
            }

    # 2b. Projective g4/(8*pi*G) sweep (Regime I r=3.0) across Jmax=16..72
    proj_jobs = []
    for branch_name, min_j0 in GAP_BRANCHES:
        for Jm in jmax_list:
            Na_low, Na_mid = _regime_na(Jm, "r3p0_crossing")
            Nmu = 200 if Jm <= 48 else 180
            for obj in ("g4_max", "g4_min"):
                proj_jobs.append({
                    "cfg": dict(Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=Nmu, min_j0_m2=min_j0, mode="mhv_lp", nonproj=False),
                    "objective": obj,
                    "lp_backend": "highs",
                    "meta": (branch_name, Jm, Na_low, Na_mid, Nmu, obj),
                })
    proj_done = _run_jobs(proj_jobs)
    proj_map = {item["meta"]: item["res"] for item in proj_done}
    proj_sweeps: Dict[str, List[Dict[str, Any]]] = {}
    for branch_name, _ in GAP_BRANCHES:
        rows = []
        for Jm in jmax_list:
            Na_low, Na_mid = _regime_na(Jm, "r3p0_crossing")
            Nmu = 200 if Jm <= 48 else 180
            res_hi = proj_map[(branch_name, Jm, Na_low, Na_mid, Nmu, "g4_max")]
            res_lo = proj_map[(branch_name, Jm, Na_low, Na_mid, Nmu, "g4_min")]
            rows.append({
                "Jmax": Jm,
                "ln_2Jmax": math.log(2.0 * Jm),
                "Na_low": Na_low,
                "Na_mid": Na_mid,
                "Nmu": Nmu,
                "g4_max_norm": res_hi["eft"]["g4"] if res_hi["success"] else None,
                "g4_min_norm": res_lo["eft"]["g4"] if res_lo["success"] else None,
                "rel_eq_res": res_hi.get("rel_eq_res"),
                "elapsed_sec": res_hi["elapsed_sec"],
            })
            print(f"  [PROJ {branch_name:5s}] Jmax={Jm:2d}: g4/(8piG) in [{rows[-1]['g4_min_norm']:.4f}, {rows[-1]['g4_max_norm']:.2f}]")
        proj_sweeps[branch_name] = rows

    # 2c. Coupled (f, g, h) 2x2 PSD Clarabel SOCP sweeps:
    #     (i) g3=0 exact parity verification vs LP in Regime I (std, no_j0, Jmax=16..72) + Regime II (std, Jmax=32,48,64)
    #    (ii) Nonzero |g3| in {0.5, 1.0, 1.5, 2.0} at Jmax=32, 48 in BOTH Regime I and Regime II
    print("\n=== 3. Coupled (f, g, h) Clarabel SOCP Sweeps ===")
    socp_zero_jobs = []
    socp_zero_specs: List[Tuple[str, str, float, int]] = []
    for branch_name, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        for Jm in jmax_list:
            socp_zero_specs.append(("r3p0_crossing", branch_name, min_j0, Jm))
    for Jm in [32, 48, 64]:
        socp_zero_specs.append(("r5p0_plateau", "std", 1.0, Jm))

    for regime, branch_name, min_j0, Jm in socp_zero_specs:
        Na_low, Na_mid = _regime_na(Jm, regime)
        Na_coup = max(4, Jm // 6) if regime == "r3p0_crossing" else max(4, Na_low // 2)
        Nmu = 150 if Jm <= 48 else 120
        socp_zero_jobs.append({
            "cfg": dict(
                Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Na_coupled=Na_coup, Nmu=Nmu,
                min_j0_m2=min_j0, mode="coupled_socp", nonproj=True,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
            ),
            "objective": "k2_max",
            "fixed_eft": {"q3": 0.0, "c3": 0.0},
            "meta": ("socp", regime, branch_name, Jm, Na_low, Na_mid, Na_coup, Nmu),
        })
        socp_zero_jobs.append({
            "cfg": dict(
                Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=Nmu,
                min_j0_m2=min_j0, mode="mhv_lp", nonproj=True,
            ),
            "objective": "k2_max",
            "fixed_eft": {"q3": 0.0},
            "meta": ("lp", regime, branch_name, Jm, Na_low, Na_mid, Na_coup, Nmu),
        })

    # Run at most 4 workers for heavy SOCP jobs to avoid memory pressure & maximize Clarabel throughput
    sz_done = _run_jobs(socp_zero_jobs, max_workers=4)
    sz_map = {item["meta"]: item["res"] for item in sz_done}

    coupled_g3_zero: Dict[str, List[Dict[str, Any]]] = {}
    for regime, branch_name, min_j0, Jm in socp_zero_specs:
        Na_low, Na_mid = _regime_na(Jm, regime)
        Na_coup = max(4, Jm // 6) if regime == "r3p0_crossing" else max(4, Na_low // 2)
        Nmu = 150 if Jm <= 48 else 120
        r_sc = sz_map[("socp", regime, branch_name, Jm, Na_low, Na_mid, Na_coup, Nmu)]
        r_lp = sz_map[("lp", regime, branch_name, Jm, Na_low, Na_mid, Na_coup, Nmu)]
        assert r_sc["success"] and r_lp["success"], (regime, branch_name, Jm, r_sc, r_lp)
        assert r_sc["rel_eq_res"] < 1e-5, r_sc
        rel_diff = abs(r_sc["eft"]["k2"] - r_lp["eft"]["k2"]) / r_lp["eft"]["k2"]
        assert rel_diff < 1e-4, (regime, branch_name, Jm, r_sc["eft"]["k2"], r_lp["eft"]["k2"])
        key = f"{branch_name}_{regime}"
        coupled_g3_zero.setdefault(key, []).append({
            "Jmax": Jm,
            "ln_2Jmax": math.log(2.0 * Jm),
            "regime": regime,
            "Nmu": Nmu,
            "Na_low": Na_low,
            "Na_mid": Na_mid,
            "Na_coupled": Na_coup,
            "k2_max_socp": r_sc["eft"]["k2"],
            "k2_max_lp_q3_0": r_lp["eft"]["k2"],
            "M_over_MPl": r_sc["M_over_MPl"],
            "rel_diff_lp_socp": rel_diff,
            "rel_eq_res": r_sc["rel_eq_res"],
            "elapsed_sec": r_sc["elapsed_sec"],
        })
        print(f"  [SOCP {key:20s} g3=0] Jmax={Jm:2d} Nmu={Nmu}: 8piG_max={r_sc['eft']['k2']:.4f}, rel_diff_vs_LP={rel_diff:.2e} ({r_sc['elapsed_sec']}s)")

    # Nonzero fixed |g3| check in BOTH Regime I and Regime II
    nz_jobs = []
    nz_keys = []
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        for Jm in [32, 48]:
            Na_low, Na_mid = _regime_na(Jm, regime)
            Na_coup = max(4, Jm // 6) if regime == "r3p0_crossing" else max(4, Na_low // 2)
            Nmu = 150
            for v_g3 in [0.5, 1.0, 1.5, 2.0]:
                nz_keys.append((regime, Jm, v_g3, Nmu))
                nz_jobs.append({
                    "cfg": dict(
                        Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Nmu=Nmu,
                        min_j0_m2=1.0, mode="mhv_lp", nonproj=True,
                    ),
                    "objective": "k2_max",
                    "extra_eqs": [({"q3": 1.0, "k2": -(v_g3 ** 2)}, 0.0)],
                    "meta": ("lp", regime, Jm, v_g3),
                })
                nz_jobs.append({
                    "cfg": dict(
                        Jmax=Jm, Na_low=Na_low, Na_mid=Na_mid, Na_coupled=Na_coup, Nmu=Nmu,
                        min_j0_m2=1.0, mode="coupled_socp", nonproj=True,
                        rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
                    ),
                    "objective": "k2_max",
                    "extra_eqs": [({"q3": 1.0, "k2": -(v_g3 ** 2)}, 0.0), ({"c3": 1.0, "k2": -0.5 * v_g3}, 0.0)],
                    "meta": ("socp", regime, Jm, v_g3),
                })

    nz_done = _run_jobs(nz_jobs, max_workers=6)
    nz_map = {item["meta"]: item["res"] for item in nz_done}
    nonzero_g3_rows = []
    for regime, Jm, v_g3, Nmu in nz_keys:
        r_lp = nz_map[("lp", regime, Jm, v_g3)]
        r_sc = nz_map[("socp", regime, Jm, v_g3)]
        k2_lp = r_lp["eft"]["k2"] if r_lp["success"] else 0.0
        k2_sc = r_sc["eft"]["k2"] if r_sc["success"] else 0.0
        row = {
            "regime": regime,
            "Jmax": Jm,
            "Nmu": Nmu,
            "g3_abs": v_g3,
            "k2_max_lp": k2_lp,
            "M_MPl_lp": math.sqrt(max(0.0, k2_lp)),
            "k2_max_socp": k2_sc,
            "M_MPl_socp": math.sqrt(max(0.0, k2_sc)),
            "rel_tightening": (k2_lp - k2_sc) / k2_lp if k2_lp > 1e-12 else 0.0,
        }
        nonzero_g3_rows.append(row)
        print(
            f"  [Nonzero |g3|={v_g3:.1f} {regime:13s} J={Jm}] "
            f"LP={k2_lp:7.4f} (M/MPl={row['M_MPl_lp']:.3f}) vs SOCP={k2_sc:7.4f} (M/MPl={row['M_MPl_socp']:.3f})"
        )

    return {
        "mhv_lp_sweeps": mhv_lp_sweeps,
        "scaling_fits": scaling_fits,
        "proj_sweeps": proj_sweeps,
        "coupled_socp_sweeps": {
            "g3_zero": coupled_g3_zero,
            "nonzero_g3_k2max": nonzero_g3_rows,
        },
    }


def main() -> None:
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    stab = run_stability_window()
    sweeps = run_main_sweeps()
    payload = {
        "elapsed_sec": round(time.time() - t0, 2),
        "stability_audit": stab,
        **sweeps,
    }
    out_path = ART_DIR / "nonproj_4d_spinning_bounds.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(f"\n[STEP 3 COMPLETE in {payload['elapsed_sec']:.2f}s] Saved -> {out_path}")


if __name__ == "__main__":
    main()
