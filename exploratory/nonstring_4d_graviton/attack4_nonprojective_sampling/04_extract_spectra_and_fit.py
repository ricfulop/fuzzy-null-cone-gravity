#!/usr/bin/env python3
"""Step 5: Extract extremal spectral densities rho_J^{++}(s), rho_J^{+-}(s) across
J_max = 32..72 in BOTH Regime I (r=3.0) and Regime II (r=5.0) and perform decisive
Regge trajectory / band fitting.

Tests three competing physical hypotheses on every extracted band:
  - Model A (Power law J(s) = c * s^alpha, fit cleanly on interior s in (1.05, 0.85*Nmu)):
      alpha = 0.5  <=>  s ~ J^2 (Peng et al. 2604.15235 constant-b Bessel band)
      alpha = 1.0  <=>  J ~ s   (linear string Regge trajectory or 4D Kerr/Schwarzschild BH)
      alpha = 2.0  <=>  J ~ s^2 (superlinear)
  - Model B (Peng Eq. 5.5 quadratic s(J) = b0 + b1*J + b2*J^2 vs linear s(J) = a0 + a1*J):
      R^2, RMSE, AIC, BIC + Delta BIC(lin - quad).
  - Model C (Impact parameter b = 2*J / sqrt(s) projection):
      Isolates constant-b zebra bands (Regime I) vs constant-b outer boundary of the
      unitarity-saturated black disk (Regime II), and compares Delta b against Bessel scale.

Saves:
  - /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/extremal_spectra_fits.json
  - /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30/extremal_spectra_grids.npz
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
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.ndimage import label as nd_label

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from graviton4d_sampler import SamplingConfig, build_4d_system, extract_spectral_grids, solve_system  # noqa: E402

ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack4-4d-nonprojective-sampling-2026-11-30"
)
MAX_WORKERS = min(8, os.cpu_count() or 4)


def _regime_na(Jmax: int, regime: str) -> Tuple[int, int]:
    if regime == "r3p0_crossing":
        return max(4, int(round(Jmax / 3.0))), max(2, Jmax // 8)
    if regime == "r5p0_plateau":
        na_low = max(4, int(round(Jmax / 5.0)))
        na_mid = max(2, int(round(na_low / 2.5)))
        return na_low, na_mid
    raise ValueError(f"Unknown regime: {regime}")


def _aic_bic(n: int, rss: float, k_params: int) -> Tuple[float, float]:
    rss_c = max(rss, 1e-30)
    aic = float(n * math.log(rss_c / n) + 2 * k_params)
    bic = float(n * math.log(rss_c / n) + k_params * math.log(max(2, n)))
    return aic, bic


def _fit_ridge(
    J_pts: np.ndarray,
    s_pts: np.ndarray,
    s_max_grid: float,
    rng: np.random.Generator,
    min_s: float = 1.05,
) -> Dict[str, Any]:
    """Fit J(s) = c * s^alpha (bootstrap 95% CI), quadratic s(J) vs linear, and s = s0 + (2J/b)^2."""
    mask = (J_pts >= 6.0) & (s_pts > min_s) & (s_pts < 0.85 * s_max_grid)
    Jp = J_pts[mask]
    sp = s_pts[mask]
    if len(Jp) < 6:
        return {"fit_valid": False, "n_pts": int(len(Jp)), "reason": "fewer_than_6_interior_points"}

    lx = np.log(sp)
    ly = np.log(Jp)
    if float(np.std(lx)) <= 0.05 or float(np.std(ly)) <= 0.05:
        return {"fit_valid": False, "n_pts": int(len(Jp)), "reason": "degenerate_log_variance"}

    m_pts = len(Jp)
    alpha_ols, ln_c_ols = np.polyfit(lx, ly, 1)
    ly_pred = ln_c_ols + alpha_ols * lx
    ss_tot_l = max(1e-30, float(np.sum((ly - np.mean(ly)) ** 2)))
    r2_pow = float(1.0 - np.sum((ly - ly_pred) ** 2) / ss_tot_l)

    alphas_bs = []
    for _ in range(400):
        idx = rng.integers(0, m_pts, size=m_pts)
        if np.std(lx[idx]) < 0.02:
            continue
        a_b, _ = np.polyfit(lx[idx], ly[idx], 1)
        alphas_bs.append(float(a_b))
    ci_lo, ci_hi = (
        (float(np.percentile(alphas_bs, 2.5)), float(np.percentile(alphas_bs, 97.5)))
        if alphas_bs
        else (float(alpha_ols), float(alpha_ols))
    )

    # Model B1: linear s(J) = a0 + a1 * J
    ss_tot_s = max(1e-30, float(np.sum((sp - np.mean(sp)) ** 2)))
    c1_lin, c0_lin = np.polyfit(Jp, sp, 1)
    sp_lin = c0_lin + c1_lin * Jp
    rss_lin = float(np.sum((sp - sp_lin) ** 2))
    r2_s_lin = float(1.0 - rss_lin / ss_tot_s)
    aic_lin, bic_lin = _aic_bic(m_pts, rss_lin, 2)

    # Model B2: quadratic s(J) = b0 + b1 * J + b2 * J^2 (Peng Eq. 5.5)
    b2, b1, b0 = np.polyfit(Jp, sp, 2)
    sp_quad = b0 + b1 * Jp + b2 * (Jp ** 2)
    rss_quad = float(np.sum((sp - sp_quad) ** 2))
    r2_s_quad = float(1.0 - rss_quad / ss_tot_s)
    aic_quad, bic_quad = _aic_bic(m_pts, rss_quad, 3)

    # Model C: constant impact parameter b = 2*J / sqrt(s) and pure s = s0 + (2J/b)^2 fit
    b_vals = 2.0 * Jp / np.sqrt(sp)
    b_mean = float(np.mean(b_vals))
    b_std = float(np.std(b_vals))
    b_cv = b_std / max(1e-12, b_mean)

    sl_j2, s0_j2 = np.polyfit(Jp ** 2, sp, 1)
    sp_j2 = s0_j2 + sl_j2 * (Jp ** 2)
    r2_j2 = float(1.0 - np.sum((sp - sp_j2) ** 2) / ss_tot_s)
    b_j2 = float(2.0 / math.sqrt(sl_j2)) if sl_j2 > 1e-15 else 0.0

    return {
        "fit_valid": True,
        "n_pts": int(m_pts),
        "J_range": [float(np.min(Jp)), float(np.max(Jp))],
        "s_range": [float(np.min(sp)), float(np.max(sp))],
        "powerlaw_J_of_s": {
            "c": float(math.exp(ln_c_ols)),
            "alpha": float(alpha_ols),
            "alpha_ci95": [ci_lo, ci_hi],
            "r2_loglog": r2_pow,
        },
        "linear_s_of_J": {
            "a0": float(c0_lin),
            "a1": float(c1_lin),
            "r2": r2_s_lin,
            "rmse": float(math.sqrt(rss_lin / m_pts)),
            "aic": aic_lin,
            "bic": bic_lin,
        },
        "quadratic_s_of_J": {
            "b0": float(b0),
            "b1": float(b1),
            "b2": float(b2),
            "r2": r2_s_quad,
            "rmse": float(math.sqrt(rss_quad / m_pts)),
            "aic": aic_quad,
            "bic": bic_quad,
            "delta_bic_lin_minus_quad": float(bic_lin - bic_quad),
        },
        "const_b_quadratic": {
            "s0": float(s0_j2),
            "b_fit": b_j2,
            "r2": r2_j2,
        },
        "impact_param_b": {
            "b_mean": b_mean,
            "b_std": b_std,
            "b_rel_std": b_cv,
            "b2_from_b_mean": float(4.0 / max(1e-12, b_mean ** 2)),
        },
    }


def analyze_channel_bands(
    J_arr: np.ndarray,
    mus: np.ndarray,
    rho_grid: np.ndarray,
    rng: np.random.Generator,
    min_spins: int = 8,
) -> Dict[str, Any]:
    """Extract connected bands & solid-disk outer edges from rho(J, mu) sorted ascending in s = mu."""
    s_asc = mus[::-1].copy()
    s_max_grid = float(np.max(s_asc))
    rho_asc = rho_grid[:, ::-1].copy()
    valid = ~np.isnan(rho_asc)
    vals = rho_asc[valid]
    frac_hi = float(np.mean(vals >= 1.99))
    frac_lo = float(np.mean(vals <= 0.01))
    frac_bangbang = frac_hi + frac_lo

    active = np.where(valid, rho_asc >= 1.0, False)
    struct = np.ones((3, 3), dtype=int)
    labeled, n_comp = nd_label(active, structure=struct)

    bands = []
    for cid in range(1, n_comp + 1):
        ji_idx, si_idx = np.where(labeled == cid)
        uniq_j = np.unique(ji_idx)
        if len(uniq_j) < min_spins:
            continue

        J_list, s_bot_l, s_top_l, s_mid_l = [], [], [], []
        for ji in uniq_j:
            cols = si_idx[ji_idx == ji]
            sb = float(s_asc[np.min(cols)])
            st = float(s_asc[np.max(cols)])
            sm = math.sqrt(sb * st)
            J_list.append(float(J_arr[ji]))
            s_bot_l.append(sb)
            s_top_l.append(st)
            s_mid_l.append(sm)

        J_vec = np.array(J_list, dtype=np.float64)
        s_bot = np.array(s_bot_l, dtype=np.float64)
        s_top = np.array(s_top_l, dtype=np.float64)
        s_mid = np.array(s_mid_l, dtype=np.float64)

        # Exclude pure flat low-s threshold walls
        if float(np.max(s_top)) < 2.0:
            continue

        frac_at_smax = float(np.mean(s_top >= 0.95 * s_max_grid))
        is_solid_disk = bool(frac_at_smax > 0.25)

        fit_bot = _fit_ridge(J_vec, s_bot, s_max_grid, rng, min_s=1.15 if is_solid_disk else 1.05)
        if is_solid_disk and not fit_bot.get("fit_valid", False):
            fit_bot = _fit_ridge(J_vec, s_bot, s_max_grid, rng, min_s=1.05)
        fit_mid = _fit_ridge(J_vec, s_mid, s_max_grid, rng, min_s=1.05)
        fit_top = _fit_ridge(J_vec, s_top, s_max_grid, rng, min_s=1.05)

        uniq_s = np.unique(si_idx)
        s_col_l, J_col_mid_l = [], []
        for si in uniq_s:
            rows_j = ji_idx[si_idx == si]
            s_col_l.append(float(s_asc[si]))
            J_col_mid_l.append(float(np.mean(J_arr[rows_j])))
        fit_col = _fit_ridge(np.array(J_col_mid_l), np.array(s_col_l), s_max_grid, rng)

        fit_primary_key = "fit_bot_by_J" if is_solid_disk else "fit_mid_by_J"
        fit_primary = fit_bot if is_solid_disk else fit_mid
        if not fit_primary.get("fit_valid", False):
            if fit_bot.get("fit_valid", False):
                fit_primary_key = "fit_bot_by_J"
                fit_primary = fit_bot
            else:
                continue

        is_thresh_coal = bool((not is_solid_disk) and float(np.min(s_bot)) <= 1.05)
        is_resolved = bool((not is_solid_disk) and float(np.min(s_bot)) > 1.05)
        b_rep = float(fit_primary["impact_param_b"]["b_mean"])
        bands.append({
            "component_id": int(cid),
            "is_solid_disk": is_solid_disk,
            "is_threshold_coalesced": is_thresh_coal,
            "is_resolved_zebra_band": is_resolved,
            "frac_at_smax": frac_at_smax,
            "fit_primary_key": fit_primary_key,
            "n_cells": int(len(ji_idx)),
            "n_spins": int(len(uniq_j)),
            "J_min": float(np.min(J_vec)),
            "J_max": float(np.max(J_vec)),
            "s_min": float(np.min(s_bot)),
            "s_max": float(np.max(s_top)),
            "b_mean_primary": b_rep,
            "b_mean_all_cells": float(np.mean(2.0 * J_arr[ji_idx] / np.sqrt(s_asc[si_idx]))),
            "fit_primary": fit_primary,
            "fit_mid_by_J": fit_mid,
            "fit_bot_by_J": fit_bot,
            "fit_top_by_J": fit_top,
            "fit_mid_by_s": fit_col,
            "ridge_J": [float(v) for v in J_vec],
            "ridge_s_bot": [float(v) for v in s_bot],
            "ridge_s_mid": [float(v) for v in s_mid],
            "ridge_s_top": [float(v) for v in s_top],
        })

    bands.sort(key=lambda b: b["b_mean_primary"], reverse=True)
    for idx_b, b in enumerate(bands):
        b["band_rank_by_b"] = idx_b + 1

    b_means = [b["b_mean_primary"] for b in bands]
    b_spacings = [b_means[i] - b_means[i + 1] for i in range(len(b_means) - 1)]
    b_res = [b["b_mean_primary"] for b in bands if b["is_resolved_zebra_band"]]
    b_res_spacings = [b_res[i] - b_res[i + 1] for i in range(len(b_res) - 1)]

    return {
        "frac_rho_ge_1p99": frac_hi,
        "frac_rho_le_0p01": frac_lo,
        "frac_bangbang": frac_bangbang,
        "n_bands_detected": len(bands),
        "n_resolved_zebra_bands": len(b_res),
        "b_means_descending": b_means,
        "b_spacings": b_spacings,
        "b_means_resolved_descending": b_res,
        "b_spacings_resolved": b_res_spacings,
        "bessel_two_pi_sqrt3": float(2.0 * math.pi * math.sqrt(3.0)),
        "bessel_pi_sqrt3": float(math.pi * math.sqrt(3.0)),
        "bands": bands,
    }


def _worker_extract_job(job: Dict[str, Any]) -> Dict[str, Any]:
    tag = job["tag"]
    cfg = SamplingConfig(**job["cfg"])
    seed = abs(hash(tag)) % (2 ** 31)
    rng = np.random.default_rng(42 + seed)

    sys_o = build_4d_system(cfg)
    res = solve_system(sys_o, job["objective"], fixed_eft=job.get("fixed_eft"))
    assert res["success"], f"Failed {tag}: {res}"
    grids = extract_spectral_grids(sys_o, res["x"])
    an_pp = analyze_channel_bands(grids["j_pp"], grids["mus"], grids["rho_pp"], rng)
    an_pm = analyze_channel_bands(grids["j_pm"], grids["mus"], grids["rho_pm"], rng)

    rec = {
        "tag": tag,
        "regime": job.get("regime", "r3p0_crossing"),
        "branch": job.get("branch", "std"),
        "Jmax": cfg.Jmax,
        "Na_low": cfg.Na_low,
        "Na_mid": cfg.Na_mid,
        "Nmu": cfg.Nmu,
        "min_j0_m2": cfg.min_j0_m2,
        "mode": cfg.mode,
        "nonproj": cfg.nonproj,
        "objective": job["objective"],
        "eft": res["eft"],
        "M_over_MPl": res["M_over_MPl"],
        "lambda_Pl": res["lambda_Pl"],
        "g3_abs": res["g3_abs"],
        "rel_eq_res": res["rel_eq_res"],
        "elapsed_sec": res["elapsed_sec"],
        "pp": an_pp,
        "pm": an_pm,
    }
    return {"tag": tag, "rec": rec, "grids": grids}


def _run_extract_batch(jobs: List[Dict[str, Any]], max_workers: int = MAX_WORKERS) -> List[Dict[str, Any]]:
    if not jobs:
        return []
    if max_workers <= 1 or len(jobs) == 1:
        return [_worker_extract_job(j) for j in jobs]
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_workers, len(jobs))) as ex:
        return list(ex.map(_worker_extract_job, jobs))


def _build_summary_rows(spectra_records: Dict[str, Any]) -> List[Dict[str, Any]]:
    print("\n=== SUMMARY: Leading Resolved Band & Black-Disk Scaling ===")
    summary_rows = []
    for tag, rec in spectra_records.items():
        for ch in ("pp", "pm"):
            bands = rec[ch]["bands"]
            if not bands:
                continue
            resolved = [b for b in bands if b["is_resolved_zebra_band"]]
            b_sel = resolved[0] if resolved else bands[0]
            fp = b_sel["fit_primary"]
            pw = fp["powerlaw_J_of_s"]
            qd = fp["quadratic_s_of_J"]
            ln = fp["linear_s_of_J"]
            cq = fp["const_b_quadratic"]
            ib = fp["impact_param_b"]

            lam = max(1e-6, rec["lambda_Pl"])
            s_ref = float(fp["s_range"][1])
            kind_lbl = "DISK-EDGE" if b_sel["is_solid_disk"] else f"ZEBRA-B{b_sel['band_rank_by_b']}"
            srow = {
                "tag": tag,
                "regime": rec["regime"],
                "channel": ch,
                "Jmax": rec["Jmax"],
                "selected_band_rank": b_sel["band_rank_by_b"],
                "band_type": kind_lbl,
                "is_solid_disk": b_sel["is_solid_disk"],
                "fit_target": b_sel["fit_primary_key"],
                "n_bands": rec[ch]["n_bands_detected"],
                "n_resolved_zebra_bands": rec[ch]["n_resolved_zebra_bands"],
                "frac_bangbang": rec[ch]["frac_bangbang"],
                "alpha": pw["alpha"],
                "alpha_ci95": pw["alpha_ci95"],
                "r2_loglog": pw["r2_loglog"],
                "const_b_quad_r2": cq["r2"],
                "const_b_quad_bfit": cq["b_fit"],
                "const_b_quad_s0": cq["s0"],
                "s_quad_b2": qd["b2"],
                "s_quad_r2": qd["r2"],
                "s_lin_r2": ln["r2"],
                "delta_bic_lin_minus_quad": qd["delta_bic_lin_minus_quad"],
                "b_mean": ib["b_mean"],
                "b_rel_std": ib["b_rel_std"],
                "b_spacings": rec[ch]["b_spacings"][:4],
                "b_spacings_resolved": rec[ch]["b_spacings_resolved"][:4],
                "j_edge_max": float(fp["J_range"][1]),
                "j_kerr_bh_at_smax": lam * s_ref,
                "j_vs_string_at_smax": 2.0 * s_ref + 2.0,
            }
            summary_rows.append(srow)
            print(
                f"  {tag:28s} [{ch}] {kind_lbl:9s}: alpha={pw['alpha']:.4f} [{pw['alpha_ci95'][0]:.3f},{pw['alpha_ci95'][1]:.3f}], "
                f"cbR2={cq['r2']:.4f}, qR2={qd['r2']:.4f} vs lR2={ln['r2']:.4f} (dBIC={qd['delta_bic_lin_minus_quad']:+.1f}), "
                f"b={ib['b_mean']:.2f}+-{ib['b_rel_std']*100:.1f}%"
            )
    return summary_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refit-only", action="store_true", help="Re-run ridge & band fits directly from saved .npz + .json without re-solving LPs.")
    args = parser.parse_args()

    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    npz_path = ART_DIR / "extremal_spectra_grids.npz"
    out_path = ART_DIR / "extremal_spectra_fits.json"

    if args.refit_only and npz_path.exists() and out_path.exists():
        old_payload = json.loads(out_path.read_text())
        npz = np.load(npz_path)
        spectra_records = old_payload["spectra_records"]
        for tag, rec in spectra_records.items():
            rng = np.random.default_rng(42 + abs(hash(tag)) % (2 ** 31))
            rec["pp"] = analyze_channel_bands(npz[f"{tag}__j_pp"], npz[f"{tag}__mus"], npz[f"{tag}__rho_pp"], rng)
            rec["pm"] = analyze_channel_bands(npz[f"{tag}__j_pm"], npz[f"{tag}__mus"], npz[f"{tag}__rho_pm"], rng)
        summary_rows = _build_summary_rows(spectra_records)
        old_payload["summary_leading_bands"] = summary_rows
        old_payload["refit_elapsed_sec"] = round(time.time() - t0, 2)
        out_path.write_text(json.dumps(old_payload, indent=2, allow_nan=False))
        print(f"\n[STEP 5 REFIT COMPLETE in {old_payload['refit_elapsed_sec']:.2f}s] Updated -> {out_path}")
        return

    npz_payload: Dict[str, np.ndarray] = {}
    spectra_records: Dict[str, Any] = {}

    # Batch 1: Main k2_max sweeps across Regime I (r=3.0) + Regime II (r=5.0) + Nmu convergence
    jobs1: List[Dict[str, Any]] = []
    # Regime I across Jmax in {32, 48, 64, 72}
    for Jm, Nmu in [(32, 250), (48, 250), (64, 220), (72, 220)]:
        na_low, na_mid = _regime_na(Jm, "r3p0_crossing")
        for branch, min_j0 in [("std", 1.0), ("gap4", 4.0), ("no_j0", 1e9)]:
            if Jm in (32, 64) and branch == "gap4":
                continue
            jobs1.append({
                "tag": f"k2max_{branch}_J{Jm}",
                "regime": "r3p0_crossing",
                "branch": branch,
                "objective": "k2_max",
                "cfg": dict(Jmax=Jm, Na_low=na_low, Na_mid=na_mid, Nmu=Nmu, min_j0_m2=min_j0, mode="mhv_lp", nonproj=True),
            })

    # Regime II (r=5.0) across Jmax in {32, 48, 64, 72} for std
    for Jm, Nmu in [(32, 250), (48, 250), (64, 220), (72, 220)]:
        na_low, na_mid = _regime_na(Jm, "r5p0_plateau")
        jobs1.append({
            "tag": f"k2max_std_r5p0_J{Jm}",
            "regime": "r5p0_plateau",
            "branch": "std",
            "objective": "k2_max",
            "cfg": dict(Jmax=Jm, Na_low=na_low, Na_mid=na_mid, Nmu=Nmu, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        })

    # Nmu discretization convergence check at Jmax=48 std (r=3.0)
    na48, mid48 = _regime_na(48, "r3p0_crossing")
    for Nmu in [150, 320]:
        jobs1.append({
            "tag": f"k2max_std_J48_Nmu{Nmu}",
            "regime": "r3p0_crossing",
            "branch": "std",
            "objective": "k2_max",
            "cfg": dict(Jmax=48, Na_low=na48, Na_mid=mid48, Nmu=Nmu, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        })

    print(f"=== 1. Running {len(jobs1)} Main Extremal Spectral Extractions (Batch 1) ===")
    res1 = _run_extract_batch(jobs1, max_workers=6)
    for item in res1:
        tag = item["tag"]
        rec = item["rec"]
        grids = item["grids"]
        spectra_records[tag] = rec
        npz_payload[f"{tag}__mus"] = grids["mus"]
        npz_payload[f"{tag}__j_pp"] = grids["j_pp"]
        npz_payload[f"{tag}__j_pm"] = grids["j_pm"]
        npz_payload[f"{tag}__rho_pp"] = grids["rho_pp"]
        npz_payload[f"{tag}__rho_pm"] = grids["rho_pm"]

    # Batch 2: Boundary corners at f=0.50*(8*pi*G)_max, projective contrast, and coupled SOCP corner
    k2_48_std = spectra_records["k2max_std_J48"]["eft"]["k2"]
    k2_48_p = spectra_records["k2max_std_r5p0_J48"]["eft"]["k2"]
    k2_32_std = spectra_records["k2max_std_J32"]["eft"]["k2"]
    na48_2, mid48_2 = _regime_na(48, "r5p0_plateau")
    na32_1, mid32_1 = _regime_na(32, "r3p0_crossing")

    jobs2 = [
        {
            "tag": "f50_std_J48_g4max",
            "regime": "r3p0_crossing", "branch": "std", "objective": "g4_max",
            "fixed_eft": {"k2": 0.5 * k2_48_std},
            "cfg": dict(Jmax=48, Na_low=na48, Na_mid=mid48, Nmu=250, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        },
        {
            "tag": "f50_std_J48_g4min",
            "regime": "r3p0_crossing", "branch": "std", "objective": "g4_min",
            "fixed_eft": {"k2": 0.5 * k2_48_std},
            "cfg": dict(Jmax=48, Na_low=na48, Na_mid=mid48, Nmu=250, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        },
        {
            "tag": "f50_std_J48_q3max",
            "regime": "r3p0_crossing", "branch": "std", "objective": "q3_max",
            "fixed_eft": {"k2": 0.5 * k2_48_std},
            "cfg": dict(Jmax=48, Na_low=na48, Na_mid=mid48, Nmu=250, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        },
        {
            "tag": "f50_std_r5p0_J48_g4max",
            "regime": "r5p0_plateau", "branch": "std", "objective": "g4_max",
            "fixed_eft": {"k2": 0.5 * k2_48_p},
            "cfg": dict(Jmax=48, Na_low=na48_2, Na_mid=mid48_2, Nmu=250, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        },
        {
            "tag": "proj_std_J48_g4max",
            "regime": "r3p0_crossing", "branch": "std", "objective": "g4_max",
            "fixed_eft": {"k2": 1.0},
            "cfg": dict(Jmax=48, Na_low=na48, Na_mid=mid48, Nmu=200, min_j0_m2=1.0, mode="mhv_lp", nonproj=False),
        },
        {
            "tag": "socp_f50_std_J32_g3_0p5_g4max",
            "regime": "r3p0_crossing", "branch": "std", "objective": "g4_max",
            "fixed_eft": {"k2": 0.5 * k2_32_std, "q3": 0.5 * k2_32_std * 0.25, "c3": 0.5 * 0.5 * k2_32_std * 0.5},
            "cfg": dict(
                Jmax=32, Na_low=na32_1, Na_mid=mid32_1, Na_coupled=6, Nmu=150,
                min_j0_m2=1.0, mode="coupled_socp", nonproj=True,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
            ),
        },
    ]

    print(f"\n=== 2. Running {len(jobs2)} Corner, Projective & Coupled SOCP Extractions (Batch 2) ===")
    res2 = _run_extract_batch(jobs2, max_workers=6)
    for item in res2:
        tag = item["tag"]
        rec = item["rec"]
        grids = item["grids"]
        spectra_records[tag] = rec
        npz_payload[f"{tag}__mus"] = grids["mus"]
        npz_payload[f"{tag}__j_pp"] = grids["j_pp"]
        npz_payload[f"{tag}__j_pm"] = grids["j_pm"]
        npz_payload[f"{tag}__rho_pp"] = grids["rho_pp"]
        npz_payload[f"{tag}__rho_pm"] = grids["rho_pm"]
        if "rho_off" in grids:
            npz_payload[f"{tag}__rho_off"] = grids["rho_off"]

    summary_rows = _build_summary_rows(spectra_records)

    np.savez_compressed(npz_path, **npz_payload)

    payload = {
        "elapsed_sec": round(time.time() - t0, 2),
        "npz_file": str(npz_path),
        "summary_leading_bands": summary_rows,
        "spectra_records": spectra_records,
    }
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False))
    print(f"\n[STEP 5 COMPLETE in {payload['elapsed_sec']:.2f}s] Saved -> {out_path} and {npz_path}")


if __name__ == "__main__":
    main()
