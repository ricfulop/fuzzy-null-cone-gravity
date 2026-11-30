#!/usr/bin/env python3
"""Step 4: Map the non-projective (g_4, |g_3|) island at finite M/M_Pl and compare
against Pasiecznik (2506.09884) projective bounds, Type II Virasoro-Shapiro, and
Exp 1C-SC (commit 5706406).

Parallelized across local CPU cores via ProcessPoolExecutor + worker sys cache.

Computes:
  1. MHV-only LP (g4/(8*pi*G), |g3|) and (g4, |g3|) islands:
     - Regime I (`r3p0_crossing`): J_max = 48 (N_mu = 160, n_g4 = 17) across std, gap4, no_j0
       at projective (k2=1) and k2/k2_max in {0.10, 0.50, 0.85, 0.95} (15 islands),
       plus J_max = 64 convergence check (N_mu = 150, n_g4 = 13) for std & no_j0 at f={0.50, 0.85} (4 islands).
     - Regime II (`r5p0_plateau`): J_max = 48 (N_mu = 160, n_g4 = 17) for std & no_j0
       at k2/k2_max in {0.10, 0.50, 0.85} (6 islands).
  2. Deprojected (8*pi*G, [g4_min, g4_max]) and (8*pi*G, |g3|_max) envelopes at J_max = 48
     for std, gap4, no_j0 in BOTH Regime I and Regime II.
  3. Full coupled (f, g, h) 2x2 PSD Clarabel SOCP islands:
     - Regime I: J_max = 32 (std, no_j0, f in {0.10, 0.50, 0.85}, N_mu = 150, n_v = 9)
       and J_max = 48 (std, no_j0, f = 0.50, N_mu = 120, n_v = 8), plus matched MHV LP at exact same (Jmax, Nmu).
     - Regime II: J_max = 32 (std, f = 0.50, N_mu = 150, n_v = 9) + matched MHV LP.
  4. Quantitative comparison against Exp 1C-SC (commit 5706406), Pasiecznik (2506.09884), and VS.

Saves JSON to:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/island_g4_g3_results.json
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

import argparse
import concurrent.futures
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from graviton4d_sampler import AssembledSystem, SamplingConfig, build_4d_system, solve_system  # noqa: E402

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30"
)
EXP1CSC_JSON = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/nonstring-4d-graviton-final-targets-2026-11-30/target1_strong_coupling_nonsusy_results.json"
)
MAX_WORKERS = min(8, os.cpu_count() or 4)

# Per-process cache avoids reassembling A_eq for repeated fixed_eft solves on the same grid
_SYS_CACHE: Dict[str, AssembledSystem] = {}


def _get_cached_sys(cfg_dict: Dict[str, Any]) -> AssembledSystem:
    key = json.dumps(cfg_dict, sort_keys=True)
    if key not in _SYS_CACHE:
        _SYS_CACHE[key] = build_4d_system(SamplingConfig(**cfg_dict))
    return _SYS_CACHE[key]


def _regime_na(Jmax: int, regime: str) -> Tuple[int, int, int]:
    if regime == "r3p0_crossing":
        return max(4, int(round(Jmax / 3.0))), max(2, Jmax // 8), max(4, Jmax // 6)
    if regime == "r5p0_plateau":
        na_low = max(4, int(round(Jmax / 5.0)))
        na_mid = max(2, int(round(na_low / 2.5)))
        na_coup = max(4, na_low // 2)
        return na_low, na_mid, na_coup
    raise ValueError(f"Unknown regime: {regime}")


def _worker_solve(job: Dict[str, Any]) -> Dict[str, Any]:
    sys_o = _get_cached_sys(job["cfg"])
    res = solve_system(
        sys_o,
        job["objective"],
        fixed_eft=job.get("fixed_eft"),
        extra_eqs=job.get("extra_eqs"),
        c3_q3_cone=job.get("c3_q3_cone", False),
        lp_backend=job.get("lp_backend", "auto"),
    )
    out = {k: v for k, v in res.items() if k != "x"}
    return {"meta": job["meta"], "res": out}


def _worker_bisect_socp_peak(task: Dict[str, Any]) -> Dict[str, Any]:
    """Bisect exact peak |g3| for a coupled SOCP island using matched MHV LP upper bracket."""
    sys_sc = _get_cached_sys(task["cfg"])
    k2_val = float(task["k2"])
    lp_v_peak = float(task["lp_v_peak"])

    lo = 0.0
    hi = 1.05 * lp_v_peak
    infeasible_hi = False
    for _ in range(4):
        r_test = solve_system(sys_sc, "g4_min", fixed_eft={"k2": k2_val, "q3": k2_val * hi * hi, "c3": 0.5 * k2_val * hi})
        if not r_test["success"]:
            infeasible_hi = True
            break
        lo = hi
        hi *= 1.5
    assert infeasible_hi, f"Failed to find upper bracket for {task['key']} above lp_v_peak={lp_v_peak}"

    for _ in range(16):
        mid = 0.5 * (lo + hi)
        r_test = solve_system(sys_sc, "g4_min", fixed_eft={"k2": k2_val, "q3": k2_val * mid * mid, "c3": 0.5 * k2_val * mid})
        if r_test["success"]:
            lo = mid
        else:
            hi = mid
    return {"key": task["key"], "v_peak": float(lo)}


def _run_batch(jobs: List[Dict[str, Any]], fn: Any = _worker_solve, max_workers: int = MAX_WORKERS) -> List[Dict[str, Any]]:
    if not jobs:
        return []
    if max_workers <= 1 or len(jobs) == 1:
        return [fn(j) for j in jobs]
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_workers, len(jobs))) as ex:
        return list(ex.map(fn, jobs))


def _polygon_area(xs: List[float], ys: List[float]) -> float:
    if len(xs) < 2:
        return 0.0
    x_arr = np.array(xs, dtype=np.float64)
    y_arr = np.array(ys, dtype=np.float64)
    order = np.argsort(x_arr)
    return float(np.trapezoid(y_arr[order], x_arr[order]))


def compute_mhv_lp_islands_batch(specs: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Batch-solve endpoints + q3_max curves across many MHV LP islands in parallel."""
    end_jobs = []
    for sp in specs:
        lp_bk = "highs" if not sp["cfg"]["nonproj"] else "auto"
        for obj in ("g4_min", "g4_max"):
            end_jobs.append({
                "cfg": sp["cfg"],
                "objective": obj,
                "fixed_eft": {"k2": sp["k2"]},
                "lp_backend": lp_bk,
                "meta": (sp["key"], obj),
            })
    end_done = _run_batch(end_jobs)
    end_map = {it["meta"]: it["res"] for it in end_done}

    q3_jobs = []
    g4_grids: Dict[str, np.ndarray] = {}
    for sp in specs:
        key = sp["key"]
        k2v = sp["k2"]
        r_min = end_map[(key, "g4_min")]
        r_max = end_map[(key, "g4_max")]
        assert r_min["success"] and r_max["success"], (key, r_min, r_max)
        g4_lo, g4_hi = r_min["eft"]["g4"], r_max["eft"]["g4"]
        u_grid = np.linspace(0.0, 1.0, sp["n_g4_pts"])
        g4_grid = g4_lo + (g4_hi - g4_lo) * (0.5 * u_grid + 0.5 * (u_grid ** 1.25))
        g4_grid[0] = g4_lo
        g4_grid[-1] = g4_hi
        g4_grids[key] = g4_grid
        lp_bk = "highs" if not sp["cfg"]["nonproj"] else "auto"
        for gi, g4_v in enumerate(g4_grid):
            q3_jobs.append({
                "cfg": sp["cfg"],
                "objective": "q3_max",
                "fixed_eft": {"k2": k2v, "g4": float(g4_v)},
                "lp_backend": lp_bk,
                "meta": (key, gi, float(g4_v)),
            })

    q3_done = _run_batch(q3_jobs)
    q3_by_key: Dict[str, List[Tuple[int, float, Dict[str, Any]]]] = {sp["key"]: [] for sp in specs}
    for it in q3_done:
        key, gi, g4_v = it["meta"]
        q3_by_key[key].append((gi, g4_v, it["res"]))

    islands: Dict[str, Any] = {}
    for sp in specs:
        key = sp["key"]
        k2v = sp["k2"]
        rows = sorted(q3_by_key[key], key=lambda t: t[0])
        pts = []
        for _, g4_v, rq in rows:
            if not rq["success"]:
                continue
            q3 = max(0.0, rq["eft"]["q3"])
            g3_sq = q3 / k2v
            pts.append({
                "g4": float(g4_v),
                "g4_over_k2": float(g4_v / k2v),
                "q3_max": float(q3),
                "g3_sq_max": float(g3_sq),
                "g3_abs_max": float(math.sqrt(g3_sq)),
                "rel_eq_res": rq["rel_eq_res"],
            })
        g4_lo = end_map[(key, "g4_min")]["eft"]["g4"]
        g4_hi = end_map[(key, "g4_max")]["eft"]["g4"]
        g4_norm_pts = [p["g4_over_k2"] for p in pts]
        g3_abs_pts = [p["g3_abs_max"] for p in pts]
        g3_sq_pts = [p["g3_sq_max"] for p in pts]
        g4_raw_pts = [p["g4"] for p in pts]
        islands[key] = {
            "regime": sp["regime"],
            "branch": sp["branch"],
            "Jmax": sp["cfg"]["Jmax"],
            "Nmu": sp["cfg"]["Nmu"],
            "min_j0_m2": sp["cfg"]["min_j0_m2"],
            "nonproj": sp["cfg"]["nonproj"],
            "k2": k2v,
            "M_over_MPl": math.sqrt(k2v),
            "lambda_Pl": k2v / (8.0 * math.pi),
            "g4_min": float(g4_lo),
            "g4_max": float(g4_hi),
            "g4_over_k2_min": float(g4_lo / k2v),
            "g4_over_k2_max": float(g4_hi / k2v),
            "g3_abs_peak": float(max(g3_abs_pts)),
            "g3_sq_peak": float(max(g3_sq_pts)),
            "area_g4norm_vs_g3abs": _polygon_area(g4_norm_pts, g3_abs_pts),
            "area_g4norm_vs_g3sq": _polygon_area(g4_norm_pts, g3_sq_pts),
            "area_g4_vs_g3abs": _polygon_area(g4_raw_pts, g3_abs_pts),
            "points": pts,
        }
    return islands


def compute_coupled_socp_islands_batch(specs: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Batch-compute exact coupled (f,g,h) 2x2 PSD SOCP islands in parallel."""
    bis_done = _run_batch(specs, fn=_worker_bisect_socp_peak)
    v_peaks = {d["key"]: d["v_peak"] for d in bis_done}

    slice_jobs = []
    for sp in specs:
        key = sp["key"]
        k2v = sp["k2"]
        vp = v_peaks[key]
        v_grid = list(np.linspace(0.0, 0.995 * vp, sp["n_v_pts"]))
        for vi, v in enumerate(v_grid):
            fx = {"k2": k2v, "q3": k2v * float(v * v), "c3": 0.5 * k2v * float(v)}
            for obj in ("g4_min", "g4_max"):
                slice_jobs.append({
                    "cfg": sp["cfg"],
                    "objective": obj,
                    "fixed_eft": fx,
                    "meta": (key, vi, float(v), obj, False),
                })
        slice_jobs.append({
            "cfg": sp["cfg"],
            "objective": "g4_min",
            "fixed_eft": {"k2": k2v, "q3": k2v * vp * vp, "c3": 0.5 * k2v * vp},
            "meta": (key, len(v_grid), float(vp), "g4_tip", True),
        })

    sl_done = _run_batch(slice_jobs)
    sl_map = {it["meta"][:4]: it["res"] for it in sl_done}

    out: Dict[str, Any] = {}
    for sp in specs:
        key = sp["key"]
        k2v = sp["k2"]
        vp = v_peaks[key]
        v_grid = list(np.linspace(0.0, 0.995 * vp, sp["n_v_pts"]))
        slices = []
        for vi, v in enumerate(v_grid):
            r_lo = sl_map[(key, vi, float(v), "g4_min")]
            r_hi = sl_map[(key, vi, float(v), "g4_max")]
            if not (r_lo["success"] and r_hi["success"]):
                continue
            slices.append({
                "g3_abs": float(v),
                "g3_sq": float(v * v),
                "g4_min": float(r_lo["eft"]["g4"]),
                "g4_max": float(r_hi["eft"]["g4"]),
                "g4_over_k2_min": float(r_lo["eft"]["g4"] / k2v),
                "g4_over_k2_max": float(r_hi["eft"]["g4"] / k2v),
                "rel_eq_res": max(r_lo["rel_eq_res"], r_hi["rel_eq_res"]),
            })
        r_tip = sl_map.get((key, len(v_grid), float(vp), "g4_tip"))
        if r_tip and r_tip["success"]:
            slices.append({
                "g3_abs": float(vp),
                "g3_sq": float(vp * vp),
                "g4_min": float(r_tip["eft"]["g4"]),
                "g4_max": float(r_tip["eft"]["g4"]),
                "g4_over_k2_min": float(r_tip["eft"]["g4"] / k2v),
                "g4_over_k2_max": float(r_tip["eft"]["g4"] / k2v),
                "rel_eq_res": r_tip["rel_eq_res"],
            })

        vs = [s["g3_abs"] for s in slices]
        widths_norm = [s["g4_over_k2_max"] - s["g4_over_k2_min"] for s in slices]
        widths_raw = [s["g4_max"] - s["g4_min"] for s in slices]
        out[key] = {
            "regime": sp["regime"],
            "branch": sp["branch"],
            "Jmax": sp["cfg"]["Jmax"],
            "Nmu": sp["cfg"]["Nmu"],
            "min_j0_m2": sp["cfg"]["min_j0_m2"],
            "k2": k2v,
            "M_over_MPl": math.sqrt(k2v),
            "g3_abs_peak": float(vp),
            "g3_sq_peak": float(vp * vp),
            "area_g4norm_vs_g3abs": _polygon_area(vs, widths_norm),
            "area_g4_vs_g3abs": _polygon_area(vs, widths_raw),
            "slices": slices,
        }
    return out


def compute_deprojected_envelopes_batch(k2_max_map: Dict[Tuple[str, str, int], float]) -> Dict[str, Any]:
    """Compute (8piG, [g4_min, g4_max], |g3|_max) envelopes at Jmax=48 for all branches & both regimes."""
    fracs = [0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.65, 0.78, 0.88, 0.94, 0.98, 0.999]
    jobs = []
    specs = []
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        na_low, na_mid, _ = _regime_na(48, regime)
        for branch, min_j0 in [("std", 1.0), ("gap4", 4.0), ("no_j0", 1e9)]:
            k2m = k2_max_map[(regime, branch, 48)]
            cfg = dict(Jmax=48, Na_low=na_low, Na_mid=na_mid, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True)
            specs.append((regime, branch, k2m))
            for fi, f in enumerate(fracs):
                k2v = f * k2m
                for obj in ("g4_min", "g4_max", "q3_max"):
                    jobs.append({
                        "cfg": cfg,
                        "objective": obj,
                        "fixed_eft": {"k2": k2v},
                        "meta": (regime, branch, fi, f, k2v, obj),
                    })
    done = _run_batch(jobs)
    rmap = {it["meta"]: it["res"] for it in done}

    envs: Dict[str, Any] = {}
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        envs[regime] = {}
        for branch, _ in [("std", 1.0), ("gap4", 4.0), ("no_j0", 1e9)]:
            k2m = k2_max_map[(regime, branch, 48)]
            rows = []
            for fi, f in enumerate(fracs):
                k2v = f * k2m
                r_lo = rmap[(regime, branch, fi, f, k2v, "g4_min")]
                r_hi = rmap[(regime, branch, fi, f, k2v, "g4_max")]
                r_q3 = rmap[(regime, branch, fi, f, k2v, "q3_max")]
                if not (r_lo["success"] and r_hi["success"] and r_q3["success"]):
                    continue
                rows.append({
                    "frac_k2_max": f,
                    "k2": k2v,
                    "M_over_MPl": math.sqrt(k2v),
                    "lambda_Pl": k2v / (8.0 * math.pi),
                    "g4_min": r_lo["eft"]["g4"],
                    "g4_max": r_hi["eft"]["g4"],
                    "g4_over_k2_min": r_lo["eft"]["g4"] / k2v,
                    "g4_over_k2_max": r_hi["eft"]["g4"] / k2v,
                    "g3_abs_max": math.sqrt(max(0.0, r_q3["eft"]["q3"]) / k2v),
                    "q3_max": r_q3["eft"]["q3"],
                })
            envs[regime][branch] = rows
    return envs


def main() -> None:
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    bounds_path = ART_DIR / "nonproj_4d_spinning_bounds.json"
    assert bounds_path.exists(), f"Run 02_run_m_mpl_bounds.py first: missing {bounds_path}"
    bdata = json.loads(bounds_path.read_text())

    k2_max_map: Dict[Tuple[str, str, int], float] = {}
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        for branch in ("std", "gap4", "no_j0"):
            for row in bdata["mhv_lp_sweeps"][f"{branch}_{regime}"]:
                k2_max_map[(regime, branch, row["Jmax"])] = float(row["k2_max"])

    print("=== 1. MHV LP (g4, |g3|) Islands (Regime I + Regime II + Jmax=64 Check) ===")
    lp_specs: List[Dict[str, Any]] = []

    # Regime I Jmax=48 across std, gap4, no_j0 (proj + 4 finite-k2 slices)
    na48_1, mid48_1, _ = _regime_na(48, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("gap4", 4.0), ("no_j0", 1e9)]:
        k2_48 = k2_max_map[("r3p0_crossing", branch, 48)]
        lp_specs.append({
            "key": f"{branch}_J48_proj",
            "regime": "r3p0_crossing",
            "branch": branch,
            "k2": 1.0,
            "n_g4_pts": 17,
            "cfg": dict(Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=False),
        })
        for frac in [0.10, 0.50, 0.85, 0.95]:
            lp_specs.append({
                "key": f"{branch}_J48_f{int(round(frac * 100)):02d}",
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_48,
                "n_g4_pts": 17,
                "cfg": dict(Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime I Jmax=64 convergence check (std & no_j0 at f=0.50, f=0.85)
    na64_1, mid64_1, _ = _regime_na(64, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_64 = k2_max_map[("r3p0_crossing", branch, 64)]
        for frac in [0.50, 0.85]:
            lp_specs.append({
                "key": f"{branch}_J64_f{int(round(frac * 100)):02d}",
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_64,
                "n_g4_pts": 13,
                "cfg": dict(Jmax=64, Na_low=na64_1, Na_mid=mid64_1, Nmu=150, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime II (r5p0_plateau) Jmax=48 islands (std & no_j0 at f=0.10, 0.50, 0.85)
    na48_2, mid48_2, _ = _regime_na(48, "r5p0_plateau")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_48_p = k2_max_map[("r5p0_plateau", branch, 48)]
        for frac in [0.10, 0.50, 0.85]:
            lp_specs.append({
                "key": f"{branch}_J48_r5p0_f{int(round(frac * 100)):02d}",
                "regime": "r5p0_plateau",
                "branch": branch,
                "k2": frac * k2_48_p,
                "n_g4_pts": 17,
                "cfg": dict(Jmax=48, Na_low=na48_2, Na_mid=mid48_2, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    mhv_islands = compute_mhv_lp_islands_batch(lp_specs)
    for key, isl in mhv_islands.items():
        print(
            f"  [LP {key:22s}] k2={isl['k2']:6.3f} (M/MPl={isl['M_over_MPl']:.3f}): "
            f"g4/k2 in [{isl['g4_over_k2_min']:.3f}, {isl['g4_over_k2_max']:6.2f}], "
            f"|g3|_max={isl['g3_abs_peak']:.4f}, area={isl['area_g4norm_vs_g3abs']:6.2f}"
        )

    print("\n=== 2. Deprojected (8piG, g4) & (8piG, |g3|) Envelopes (Jmax=48, Both Regimes) ===")
    envelopes = compute_deprojected_envelopes_batch(k2_max_map)
    for reg in ("r3p0_crossing", "r5p0_plateau"):
        print(f"  Computed envelopes for {reg}: " + ", ".join(f"{b}({len(envelopes[reg][b])} pts)" for b in ("std", "gap4", "no_j0")))

def compute_pasiecznik_b25_calibration() -> Dict[str, Any]:
    """6-rule (+B2_5) + dense-Na_mid calibration matching Pasiecznik (2506.09884) Fig. 7 scale."""
    rules_6 = ("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B2_5")
    grid_configs = [
        (32, 11, 8, 4, 150),
        (48, 16, 11, 5, 150),
    ]
    k2_jobs = []
    for Jm, Nal, Nam, Nah, Nmu in grid_configs:
        for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
            k2_jobs.append({
                "cfg": dict(Jmax=Jm, Na_low=Nal, Na_mid=Nam, Na_high=Nah, Nmu=Nmu, min_j0_m2=min_j0, rules=rules_6, mode="mhv_lp", nonproj=True),
                "objective": "k2_max",
                "meta": (Jm, branch),
            })
    k2_done = _run_batch(k2_jobs)
    k2_6rule = {it["meta"]: it["res"] for it in k2_done}

    cal_specs: List[Dict[str, Any]] = []
    for Jm, Nal, Nam, Nah, Nmu in grid_configs:
        for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
            rk2 = k2_6rule[(Jm, branch)]
            assert rk2["success"], (Jm, branch, rk2)
            k2m = float(rk2["eft"]["k2"])
            # Projective + f=0.50 non-projective
            cal_specs.append({
                "key": f"b25_{branch}_J{Jm}_proj",
                "regime": "r3p0_b25_calib",
                "branch": branch,
                "k2": 1.0,
                "n_g4_pts": 15,
                "k2_max_6rule": k2m,
                "cfg": dict(Jmax=Jm, Na_low=Nal, Na_mid=Nam, Na_high=Nah, Nmu=Nmu, min_j0_m2=min_j0, rules=rules_6, mode="mhv_lp", nonproj=False),
            })
            cal_specs.append({
                "key": f"b25_{branch}_J{Jm}_f50",
                "regime": "r3p0_b25_calib",
                "branch": branch,
                "k2": 0.50 * k2m,
                "n_g4_pts": 15,
                "k2_max_6rule": k2m,
                "cfg": dict(Jmax=Jm, Na_low=Nal, Na_mid=Nam, Na_high=Nah, Nmu=Nmu, min_j0_m2=min_j0, rules=rules_6, mode="mhv_lp", nonproj=True),
            })

    islands = compute_mhv_lp_islands_batch(cal_specs)
    summary = {}
    for sp in cal_specs:
        key = sp["key"]
        isl = islands[key]
        ln2j = math.log(2.0 * sp["cfg"]["Jmax"])
        isl["k2_max_6rule"] = sp["k2_max_6rule"]
        isl["M_over_MPl_max_6rule"] = math.sqrt(sp["k2_max_6rule"])
        isl["ln_2Jmax"] = ln2j
        isl["g4_over_k2_ln2J_max"] = isl["g4_over_k2_max"] / ln2j
        isl["g3_sq_over_ln2J_peak"] = isl["g3_sq_peak"] / ln2j
        summary[key] = {
            "Jmax": sp["cfg"]["Jmax"],
            "Na_low": sp["cfg"]["Na_low"],
            "Na_mid": sp["cfg"]["Na_mid"],
            "Na_high": sp["cfg"]["Na_high"],
            "branch": sp["branch"],
            "nonproj": sp["cfg"]["nonproj"],
            "k2": isl["k2"],
            "k2_max_6rule": sp["k2_max_6rule"],
            "M_over_MPl_max_6rule": math.sqrt(sp["k2_max_6rule"]),
            "g4_over_k2_max": isl["g4_over_k2_max"],
            "g4_over_k2_ln2J_max": isl["g4_over_k2_ln2J_max"],
            "g3_abs_peak": isl["g3_abs_peak"],
            "g3_sq_over_ln2J_peak": isl["g3_sq_over_ln2J_peak"],
            "area_g4norm_vs_g3abs": isl["area_g4norm_vs_g3abs"],
        }
        print(
            f"  [CALIB {key:22s}] k2max={sp['k2_max_6rule']:6.3f}, g4/k2_max={isl['g4_over_k2_max']:6.2f} "
            f"(g4/(k2 ln)={isl['g4_over_k2_ln2J_max']:5.2f}), |g3|_max={isl['g3_abs_peak']:6.2f}, "
            f"|g3|^2/ln={isl['g3_sq_over_ln2J_peak']:6.2f}"
        )
    return {"summary": summary, "islands": islands}


def _enrich_and_validate_socp(socp_islands: Dict[str, Any], matched_lps: Dict[str, Any]) -> None:
    for k_key, sc in socp_islands.items():
        lp_m = matched_lps[f"{k_key}_lp_match"]
        sc["matched_mhv_lp_g3_abs_peak"] = lp_m["g3_abs_peak"]
        sc["matched_mhv_lp_area_g4norm_vs_g3abs"] = lp_m["area_g4norm_vs_g3abs"]
        sc["matched_mhv_lp_g4_over_k2_max"] = lp_m["g4_over_k2_max"]
        sc["g3_tightening_factor"] = lp_m["g3_abs_peak"] / max(1e-12, sc["g3_abs_peak"])
        sc["area_tightening_factor"] = lp_m["area_g4norm_vs_g3abs"] / max(1e-12, sc["area_g4norm_vs_g3abs"])
        assert sc["g3_tightening_factor"] >= 0.999999, (k_key, sc["g3_tightening_factor"], lp_m["g3_abs_peak"], sc["g3_abs_peak"])
        assert all(sl["rel_eq_res"] < 1e-6 for sl in sc["slices"]), k_key
        if k_key == "no_j0_J48_f50":
            assert len(sc["slices"]) >= 3
            penult = sc["slices"][-2]
            assert penult["g4_over_k2_max"] < 15.0, (k_key, "penultimate slice did not pinch", penult)
        print(
            f"  [SOCP {k_key:18s}] |g3|_max: {lp_m['g3_abs_peak']:.4f} (LP) -> {sc['g3_abs_peak']:.4f} (SOCP, {sc['g3_tightening_factor']:.3f}x), "
            f"area: {lp_m['area_g4norm_vs_g3abs']:.2f} -> {sc['area_g4norm_vs_g3abs']:.2f} ({sc['area_tightening_factor']:.3f}x)"
        )


def _build_socp_and_match_specs(k2_max_map: Dict[Tuple[str, str, int], float]) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    socp_specs: List[Dict[str, Any]] = []
    match_lp_specs: List[Dict[str, Any]] = []

    # Regime I Jmax=32 (std, no_j0, f in {0.10, 0.50, 0.85})
    na32_1, mid32_1, coup32_1 = _regime_na(32, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_32 = k2_max_map[("r3p0_crossing", branch, 32)]
        for frac in [0.10, 0.50, 0.85]:
            k_key = f"{branch}_J32_f{int(round(frac * 100)):02d}"
            socp_specs.append({
                "key": k_key,
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_32,
                "n_v_pts": 11,
                "cfg": dict(
                    Jmax=32, Na_low=na32_1, Na_mid=mid32_1, Na_coupled=coup32_1, Nmu=150,
                    min_j0_m2=min_j0, mode="coupled_socp", nonproj=True,
                    rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
                ),
            })
            match_lp_specs.append({
                "key": f"{k_key}_lp_match",
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_32,
                "n_g4_pts": 17,
                "cfg": dict(Jmax=32, Na_low=na32_1, Na_mid=mid32_1, Nmu=150, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime I Jmax=48 (std, no_j0 at f=0.50, Nmu=120) + matched MHV LP at exact Nmu=120
    na48_1, mid48_1, coup48_1 = _regime_na(48, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_48 = k2_max_map[("r3p0_crossing", branch, 48)]
        k_key = f"{branch}_J48_f50"
        socp_specs.append({
            "key": k_key,
            "regime": "r3p0_crossing",
            "branch": branch,
            "k2": 0.50 * k2_48,
            "n_v_pts": 11,
            "cfg": dict(
                Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Na_coupled=coup48_1, Nmu=120,
                min_j0_m2=min_j0, mode="coupled_socp", nonproj=True,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
            ),
        })
        match_lp_specs.append({
            "key": f"{k_key}_lp_match",
            "regime": "r3p0_crossing",
            "branch": branch,
            "k2": 0.50 * k2_48,
            "n_g4_pts": 17,
            "cfg": dict(Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Nmu=120, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
        })

    # Regime II Jmax=32 check (std at f=0.50, Nmu=150) + matched MHV LP
    na32_2, mid32_2, coup32_2 = _regime_na(32, "r5p0_plateau")
    k2_32_p = k2_max_map[("r5p0_plateau", "std", 32)]
    socp_specs.append({
        "key": "std_J32_r5p0_f50",
        "regime": "r5p0_plateau",
        "branch": "std",
        "k2": 0.50 * k2_32_p,
        "n_v_pts": 11,
        "cfg": dict(
            Jmax=32, Na_low=na32_2, Na_mid=mid32_2, Na_coupled=coup32_2, Nmu=150,
            min_j0_m2=1.0, mode="coupled_socp", nonproj=True,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
        ),
    })
    match_lp_specs.append({
        "key": "std_J32_r5p0_f50_lp_match",
        "regime": "r5p0_plateau",
        "branch": "std",
        "k2": 0.50 * k2_32_p,
        "n_g4_pts": 17,
        "cfg": dict(Jmax=32, Na_low=na32_2, Na_mid=mid32_2, Nmu=150, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
    })
    return socp_specs, match_lp_specs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--patch-socp-and-calib", action="store_true", help="Patch no_j0_J48_f50 & std_J32_f50 SOCP islands + run B2_5 calibration into existing JSON.")
    args = parser.parse_args()

    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    bounds_path = ART_DIR / "nonproj_4d_spinning_bounds.json"
    assert bounds_path.exists(), f"Run 02_run_m_mpl_bounds.py first: missing {bounds_path}"
    bdata = json.loads(bounds_path.read_text())

    k2_max_map: Dict[Tuple[str, str, int], float] = {}
    for regime in ("r3p0_crossing", "r5p0_plateau"):
        for branch in ("std", "gap4", "no_j0"):
            for row in bdata["mhv_lp_sweeps"][f"{branch}_{regime}"]:
                k2_max_map[(regime, branch, row["Jmax"])] = float(row["k2_max"])

    out_path = ART_DIR / "island_g4_g3_results.json"
    socp_all, match_all = _build_socp_and_match_specs(k2_max_map)

    if args.patch_socp_and_calib and out_path.exists():
        print("=== PATCH MODE: Recomputing no_j0_J48_f50 & std_J32_f50 SOCP + B2_5 Pasiecznik Calibration ===")
        payload = json.loads(out_path.read_text())
        patch_keys = {"no_j0_J48_f50", "std_J32_f50"}
        sub_socp = [sp for sp in socp_all if sp["key"] in patch_keys]
        matched_map = {}
        for sp in sub_socp:
            lp_k = f"{sp['key']}_lp_match"
            lp_m = payload["mhv_lp_islands"][lp_k]
            matched_map[lp_k] = lp_m
            sp["lp_v_peak"] = float(lp_m["g3_abs_peak"])

        patched_socp = compute_coupled_socp_islands_batch(sub_socp)
        _enrich_and_validate_socp(patched_socp, matched_map)
        payload["coupled_socp_islands"].update(patched_socp)

        print("\n=== Running 6-rule (+B2_5) Pasiecznik Fig. 7 Calibration ===")
        payload["pasiecznik_b25_calibration"] = compute_pasiecznik_b25_calibration()
        payload["patch_elapsed_sec"] = round(time.time() - t0, 2)
        out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
        print(f"\n[STEP 4 PATCH COMPLETE in {payload['patch_elapsed_sec']:.2f}s] Updated -> {out_path}")
        return

    print("=== 1. MHV LP (g4, |g3|) Islands (Regime I + Regime II + Jmax=64 Check) ===")
    lp_specs: List[Dict[str, Any]] = []

    # Regime I Jmax=48 across std, gap4, no_j0 (proj + 4 finite-k2 slices)
    na48_1, mid48_1, _ = _regime_na(48, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("gap4", 4.0), ("no_j0", 1e9)]:
        k2_48 = k2_max_map[("r3p0_crossing", branch, 48)]
        lp_specs.append({
            "key": f"{branch}_J48_proj",
            "regime": "r3p0_crossing",
            "branch": branch,
            "k2": 1.0,
            "n_g4_pts": 17,
            "cfg": dict(Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=False),
        })
        for frac in [0.10, 0.50, 0.85, 0.95]:
            lp_specs.append({
                "key": f"{branch}_J48_f{int(round(frac * 100)):02d}",
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_48,
                "n_g4_pts": 17,
                "cfg": dict(Jmax=48, Na_low=na48_1, Na_mid=mid48_1, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime I Jmax=64 convergence check (std & no_j0 at f=0.50, f=0.85)
    na64_1, mid64_1, _ = _regime_na(64, "r3p0_crossing")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_64 = k2_max_map[("r3p0_crossing", branch, 64)]
        for frac in [0.50, 0.85]:
            lp_specs.append({
                "key": f"{branch}_J64_f{int(round(frac * 100)):02d}",
                "regime": "r3p0_crossing",
                "branch": branch,
                "k2": frac * k2_64,
                "n_g4_pts": 13,
                "cfg": dict(Jmax=64, Na_low=na64_1, Na_mid=mid64_1, Nmu=150, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime II (r5p0_plateau) Jmax=48 islands (std & no_j0 at f=0.10, 0.50, 0.85)
    na48_2, mid48_2, _ = _regime_na(48, "r5p0_plateau")
    for branch, min_j0 in [("std", 1.0), ("no_j0", 1e9)]:
        k2_48_p = k2_max_map[("r5p0_plateau", branch, 48)]
        for frac in [0.10, 0.50, 0.85]:
            lp_specs.append({
                "key": f"{branch}_J48_r5p0_f{int(round(frac * 100)):02d}",
                "regime": "r5p0_plateau",
                "branch": branch,
                "k2": frac * k2_48_p,
                "n_g4_pts": 17,
                "cfg": dict(Jmax=48, Na_low=na48_2, Na_mid=mid48_2, Nmu=160, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    mhv_islands = compute_mhv_lp_islands_batch(lp_specs)
    for key, isl in mhv_islands.items():
        print(
            f"  [LP {key:22s}] k2={isl['k2']:6.3f} (M/MPl={isl['M_over_MPl']:.3f}): "
            f"g4/k2 in [{isl['g4_over_k2_min']:.3f}, {isl['g4_over_k2_max']:6.2f}], "
            f"|g3|_max={isl['g3_abs_peak']:.4f}, area={isl['area_g4norm_vs_g3abs']:6.2f}"
        )

    print("\n=== 2. Deprojected (8piG, g4) & (8piG, |g3|) Envelopes (Jmax=48, Both Regimes) ===")
    envelopes = compute_deprojected_envelopes_batch(k2_max_map)
    for reg in ("r3p0_crossing", "r5p0_plateau"):
        print(f"  Computed envelopes for {reg}: " + ", ".join(f"{b}({len(envelopes[reg][b])} pts)" for b in ("std", "gap4", "no_j0")))

    print("\n=== 3. Coupled (f, g, h) 2x2 PSD Clarabel SOCP Islands + Matched LP Comparisons ===")
    matched_lps = compute_mhv_lp_islands_batch(match_all)
    mhv_islands.update(matched_lps)
    for sp in socp_all:
        sp["lp_v_peak"] = float(matched_lps[f"{sp['key']}_lp_match"]["g3_abs_peak"])
    socp_islands = compute_coupled_socp_islands_batch(socp_all)
    _enrich_and_validate_socp(socp_islands, matched_lps)

    print("\n=== 4. 6-Rule (+B2_5) Pasiecznik Fig. 7 Calibration ===")
    pas_cal = compute_pasiecznik_b25_calibration()

    # 5. External literature & Exp 1C-SC comparison block
    exp1c_comp: Dict[str, Any] = {}
    if EXP1CSC_JSON.exists():
        d_1c = json.loads(EXP1CSC_JSON.read_text())
        sc_1c = d_1c["exp1c_strong_coupling_finite_gn"]
        exp1c_comp = {
            "strict_gap_crit_r10_pir001": next(
                r for r in sc_1c["strict_gap_smeared_critical_bisection"] if r["R"] == 10 and r["p_ir"] == 0.01 and r["min_j0_m2"] == 0.0
            ),
            "strict_gap_crit_r8_pir001": next(
                r for r in sc_1c["strict_gap_smeared_critical_bisection"] if r["R"] == 8 and r["p_ir"] == 0.01 and r["min_j0_m2"] == 0.0
            ),
            "spot_checks_r10_pir001": [r for r in sc_1c["spot_checks_smeared"] if r["R"] == 10 and r["p_ir"] == 0.01],
        }
        for kname in ("strict_gap_crit_r10_pir001", "strict_gap_crit_r8_pir001"):
            rec = exp1c_comp[kname]
            lam = 0.5 * (rec["gn_crit_lo"] + rec["gn_crit_hi"])
            rec["k2_crit"] = 8.0 * math.pi * lam
            rec["M_over_MPl_crit"] = math.sqrt(8.0 * math.pi * lam)

    lit_refs = {
        "virasoro_shapiro_type_ii": {
            "g4_over_k2": 2.0 * float(np.sum([1.0 / (n ** 3) for n in range(1, 5000)])),
            "g3_abs": 0.0,
        },
        "pasiecznik_2506_09884_notes": (
            "Fig. 6-7 projective bounds in (g4/(8piG ln(M/mIR)), |g3|^2 M^8 / ln(M/mIR)): "
            "pmax=M excl. light matter max g4/(8piG ln)~10, |g3|^2/ln~10; pmax=M/sqrt(3) excl. max g4~25, |g3|^2~24."
        ),
        "exp1c_sc_5706406": exp1c_comp,
    }

    payload = {
        "elapsed_sec": round(time.time() - t0, 2),
        "mhv_lp_islands": mhv_islands,
        "deprojected_envelopes_J48": envelopes,
        "coupled_socp_islands": socp_islands,
        "pasiecznik_b25_calibration": pas_cal,
        "literature_and_exp1c_sc": lit_refs,
    }
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(f"\n[STEP 4 COMPLETE in {payload['elapsed_sec']:.2f}s] Saved -> {out_path}")


if __name__ == "__main__":
    main()
