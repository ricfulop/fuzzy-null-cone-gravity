#!/usr/bin/env python3
"""Full local-CPU campaign driver for Attack 2: 4D Dynamical Finite-s Eikonal + Absorptive BH Core SDR Bootstrap.

Stages (run via --stage 1|2|3|4|merge|all):
  1: Parameter sweeps (lambda_Pl in [1e-3, 2.0], m_IR/M, r_min, b_min, j_eik_min, log_reg vs K0,
     exact Planck wall bisections across ir_full_plus_uv, ir_rs_plus_uv, uv_only, no_eikonal).
  2: Deliverable 2a — Absorptive black-hole core radius J_BH(s) vs s & scaling exponent p (Methods A1, A2, A3).
  3: Deliverable 2b — Finite-G_N pure-gravity 2D (g_0, a_3^2) islands & coupled 2x2 PSD CLARABEL SDP.
  4: Deliverable 2c — Explicit anti-tautology controls, exact 60-digit VS & GR containment, global
     dual-gap <= 1e-9 audit, and (R, p_max, grid, quad_mult) convergence matrix.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from core_4d_eikonal_bootstrap import (
    ART_DIR,
    G0_VS,
    ResidualUVSystem,
    SmearingBasis,
    append_decision,
    build_dynamical_eikonal_vector,
    build_residual_uv_system,
    build_smearing_basis,
    build_virasoro_shapiro_uv_mp,
    schwarzschild_radius_4d,
)
from solvers_lp_sdp import (
    evaluate_dual_on_vs,
    solve_lp_certified,
    solve_sdp_2x2_clarabel,
)

BASE_PARAMS = {
    "R": 8,
    "p_ir": 0.01,
    "p_max": 0.85,
    "r_min": 3.0,
    "b_min": 2.0,
    "j_eik_min": 20,
    "s_eik_min": 1.0,
    "s_grid_max": 300.0,
    "n_s_main": 42,
    "n_s_tail": 12,
    "j_disc_cap": 50,
    "b_bins_per_s": 16,
}

HIRES_PARAMS = {
    "R": 8,
    "p_ir": 0.01,
    "p_max": 0.85,
    "r_min": 3.0,
    "b_min": 2.0,
    "j_eik_min": 20,
    "s_eik_min": 1.0,
    "s_grid_max": 400.0,
    "n_s_main": 56,
    "n_s_tail": 14,
    "j_disc_cap": 70,
    "b_bins_per_s": 18,
}

SDP_PARAMS = {
    "s_grid_max": 300.0,
    "n_s_main": 40,
    "n_s_tail": 10,
    "j_disc_cap": 45,
    "b_bins_per_s": 14,
}


def _stage_path(name: str) -> str:
    ART_DIR.mkdir(parents=True, exist_ok=True)
    return str(ART_DIR / name)


def _save_json(path: str, data: Dict[str, Any]) -> None:
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)
    os.replace(tmp, path)


def _load_json(path: str) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _gap_keep_mask(sys_uv: ResidualUVSystem, gap_name: str) -> np.ndarray:
    if gap_name == "std":
        return np.ones(len(sys_uv.W_rho), dtype=bool)
    if gap_name == "pg_gap4":
        return ~(sys_uv.is_j0 & (sys_uv.s_arr < 4.0 - 1e-9))
    if gap_name == "no_j0":
        return ~sys_uv.is_j0
    raise ValueError(f"Unknown gap_name={gap_name}")


def _record_audit(audit: List[Dict[str, Any]], tag: str, kind: str, res: Dict[str, Any]) -> None:
    if not res.get("feasible", False):
        return
    rec = {
        "tag": tag,
        "kind": kind,
        "obj": res.get("obj_kind"),
        "solver": res.get("solver_used", "clarabel"),
        "rel_dual_gap": float(res["rel_dual_gap"]),
        "rel_eq_res": float(res["rel_eq_res"]),
    }
    if "worst_psd_eig" in res:
        rec["worst_psd_eig"] = float(res["worst_psd_eig"])
    audit.append(rec)


def _ols_log_fit(s_vals: np.ndarray, j_vals: np.ndarray) -> Dict[str, Any]:
    """Ordinary least squares fit ln(J + 0.5) = p * ln(s) + c with SE and R^2."""
    valid = np.isfinite(s_vals) & np.isfinite(j_vals) & (s_vals > 0.0) & (j_vals > -0.45)
    sv = s_vals[valid]
    jv = j_vals[valid] + 0.5
    n = len(sv)
    if n < 3:
        return {"n_pts": int(n), "p": None, "p_se": None, "intercept": None, "r2": None}
    x = np.log(sv)
    y = np.log(jv)
    xm, ym = float(np.mean(x)), float(np.mean(y))
    dx = x - xm
    dy = y - ym
    sxx = float(np.sum(dx * dx))
    if sxx <= 1e-15:
        return {"n_pts": int(n), "p": None, "p_se": None, "intercept": None, "r2": None}
    slope = float(np.sum(dx * dy) / sxx)
    intercept = ym - slope * xm
    resid = y - (slope * x + intercept)
    sse = float(np.sum(resid * resid))
    sst = float(np.sum(dy * dy))
    r2 = 1.0 - sse / sst if sst > 1e-15 else 1.0
    p_se = math.sqrt((sse / max(n - 2, 1)) / sxx)
    return {
        "n_pts": int(n),
        "p": slope,
        "p_se": p_se,
        "intercept": intercept,
        "pref_C": math.exp(intercept),
        "r2": r2,
    }


def _bh_disk_bounds(
    sys_uv: ResidualUVSystem,
    beta: float,
    eta: float,
    E_min: float = 2.0,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Return (rho_lo, rho_hi, n_locked) forcing 2*rho - rho^2 >= eta inside b <= beta*R_S(s), s >= E_min^2."""
    n_all = len(sys_uv.W_rho)
    rho_lo = np.zeros(n_all, dtype=np.float64)
    rho_hi = np.full(n_all, 2.0, dtype=np.float64)
    if beta <= 0.0 or eta <= 0.0:
        return rho_lo, rho_hi, 0
    s_min = E_min * E_min - 1e-12
    mask = (sys_uv.s_arr >= s_min) & (sys_uv.b_over_rs <= beta + 1e-12)
    sq = math.sqrt(max(1.0 - eta, 0.0))
    rho_lo[mask] = 1.0 - sq
    rho_hi[mask] = 1.0 + sq
    return rho_lo, rho_hi, int(np.sum(mask))


def _j_eff_array(sys_uv: ResidualUVSystem) -> np.ndarray:
    """Exact spin J for discrete bins, semiclassical J_eff = 0.5*sqrt(s)*b - 0.5 for continuum bins."""
    j_eff = np.empty(len(sys_uv.W_rho), dtype=np.float64)
    sq_s = np.sqrt(sys_uv.s_arr)
    for i, (ch, _, jb) in enumerate(sys_uv.meta):
        if ch.startswith("b_"):
            j_eff[i] = max(0.0, 0.5 * sq_s[i] * float(jb) - 0.5)
        else:
            j_eff[i] = float(jb)
    return j_eff


def _bisect_wall(
    eval_feasible_fn,
    lo_feas: float,
    hi_infeas: float,
    tol: float = 1e-4,
) -> Dict[str, Any]:
    """Bisect phase boundary between feasible lo_feas and infeasible hi_infeas."""
    history = []
    lo = float(lo_feas)
    hi = float(hi_infeas)
    for _ in range(18):
        if hi - lo <= tol:
            break
        mid = 0.5 * (lo + hi)
        ok, info = eval_feasible_fn(mid)
        history.append({"lam": mid, "feasible": ok, **info})
        if ok:
            lo = mid
        else:
            hi = mid
    return {
        "lam_crit_lo": lo,
        "lam_crit_hi": hi,
        "lam_crit_mid": 0.5 * (lo + hi),
        "history": history,
    }


def _solve_interval_lp(
    sys_uv: ResidualUVSystem,
    v_rhs_l1: np.ndarray,
    keep_mask: np.ndarray,
    rho_lo: Optional[np.ndarray],
    rho_hi: Optional[np.ndarray],
    audit: List[Dict[str, Any]],
    tag: str,
    with_a3sq: bool = True,
) -> Dict[str, Any]:
    rm = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_max", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "LP", rm)
    if not rm["feasible"]:
        return {
            "feasible": False,
            "farkas_certified": bool((rm.get("farkas") or {}).get("certified_infeasible", False)),
            "message": rm.get("message", "infeasible"),
        }
    rn = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_min", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "LP", rn)
    out = {
        "feasible": True,
        "g0_min": float(rn["primal_val"]),
        "g0_max": float(rm["primal_val"]),
        "rel_dual_gap": max(float(rm["rel_dual_gap"]), float(rn["rel_dual_gap"])),
        "rel_eq_res": max(float(rm["rel_eq_res"]), float(rn["rel_eq_res"])),
    }
    if with_a3sq:
        ra = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="a3sq_max", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
        _record_audit(audit, tag, "LP", ra)
        out["a3sq_max"] = float(ra["primal_val"])
        out["rel_dual_gap"] = max(out["rel_dual_gap"], float(ra["rel_dual_gap"]))
    return out


# ==============================================================================
# STAGE 1: Parameter Sweeps & Exact Planck Wall Bisections
# ==============================================================================
def run_stage1() -> Dict[str, Any]:
    t0 = time.time()
    print("=== Running Stage 1: Sweeps (lambda_Pl, m_IR/M, r_min, b_min, j_eik_min, log_reg vs K0) ===")
    audit: List[Dict[str, Any]] = []
    basis_cache: Dict[Tuple[int, float, float], SmearingBasis] = {}

    def get_basis(R: int = 8, p_ir: float = 0.01, p_max: float = 0.85) -> SmearingBasis:
        key = (R, p_ir, p_max)
        if key not in basis_cache:
            basis_cache[key] = build_smearing_basis(R=R, p_ir=p_ir, p_max=p_max)
        return basis_cache[key]

    b8 = get_basis(8, 0.01, 0.85)
    lam_grid = [0.001, 0.005, 0.01, 0.03, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]

    # 1A. Primary lambda_Pl sweep across all 4 models + gap choices
    sys_cache_b8: Dict[float, ResidualUVSystem] = {}
    lam_sweep: Dict[str, Dict[str, List[Dict[str, Any]]]] = {
        "ir_full_plus_uv": {"std": [], "pg_gap4": [], "no_j0": []},
        "ir_rs_plus_uv": {"std": [], "pg_gap4": [], "no_j0": []},
        "uv_only": {"std": []},
        "no_eikonal": {"std": []},
    }

    # Build unrestricted full_uv_free reference ONCE at G_N = 1.0 matching Commit 5706406 (j_disc_cap=30)
    FREE_PARAMS = {
        "s_grid_max": 300.0,
        "n_s_main": 36,
        "n_s_tail": 12,
        "j_disc_cap": 30,
        "b_bins_per_s": 14,
    }
    sys_free_ref = build_residual_uv_system(
        b8,
        G_N=1.0,
        r_min=3.0,
        b_min=2.0,
        j_eik_min=20,
        s_grid_max=FREE_PARAMS["s_grid_max"],
        n_s_main=FREE_PARAMS["n_s_main"],
        n_s_tail=FREE_PARAMS["n_s_tail"],
        j_disc_cap=FREE_PARAMS["j_disc_cap"],
        b_bins_per_s=FREE_PARAMS["b_bins_per_s"],
        full_uv_free=True,
    )

    def _free_view_for_gn(G_N: float) -> ResidualUVSystem:
        return ResidualUVSystem(
            basis=sys_free_ref.basis,
            G_N=G_N,
            r_min=sys_free_ref.r_min,
            b_min=sys_free_ref.b_min,
            min_j0_m2=0.0,
            m_gap2=1.0,
            s_grid_max=sys_free_ref.s_grid_max,
            j_disc_cap=sys_free_ref.j_disc_cap,
            M_l1=sys_free_ref.M_l1,
            M_l2=sys_free_ref.M_l2,
            W_rho=sys_free_ref.W_rho / G_N,
            meta=sys_free_ref.meta,
            s_arr=sys_free_ref.s_arr,
            b_arr=sys_free_ref.b_arr,
            b_over_rs=sys_free_ref.b_over_rs / G_N,
            is_j0=sys_free_ref.is_j0,
            is_coupled=sys_free_ref.is_coupled,
            coupled_pairs=sys_free_ref.coupled_pairs,
            scalar_indices=sys_free_ref.scalar_indices,
            ds_arr=sys_free_ref.ds_arr,
            db_or_dJ_weight=sys_free_ref.db_or_dJ_weight,
        )

    for gn in lam_grid:
        sys_uv = build_residual_uv_system(
            b8,
            G_N=gn,
            r_min=3.0,
            b_min=2.0,
            j_eik_min=20,
            s_grid_max=BASE_PARAMS["s_grid_max"],
            n_s_main=BASE_PARAMS["n_s_main"],
            n_s_tail=BASE_PARAMS["n_s_tail"],
            j_disc_cap=BASE_PARAMS["j_disc_cap"],
            b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
        )
        sys_cache_b8[gn] = sys_uv

        for model in ("ir_full_plus_uv", "ir_rs_plus_uv", "uv_only"):
            eik = build_dynamical_eikonal_vector(
                b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model
            )
            vr1 = b8.v_pole_l1 - eik["v_tot_l1"]
            alpha_ir = float(np.linalg.norm(eik["v_ir_l1"][:9]) / np.linalg.norm(b8.v_pole_l1[:9]))
            gaps = ("std", "pg_gap4", "no_j0") if model != "uv_only" else ("std",)
            for gname in gaps:
                km = _gap_keep_mask(sys_uv, gname)
                res = _solve_interval_lp(sys_uv, vr1, km, None, None, audit, f"s1_{model}_{gname}_gn{gn}")
                lam_sweep[model][gname].append(
                    {
                        "lambda_pl": gn,
                        "alpha_uv": float(eik["uv_pole_frac"]),
                        "alpha_ir": alpha_ir,
                        "alpha_tot": float(eik["tot_pole_frac"]),
                        "uv_f2_l2_norm": float(eik["uv_f2_l2_norm"]),
                        **res,
                    }
                )

        # no_eikonal control
        sys_nf = _free_view_for_gn(gn)
        km_nf = _gap_keep_mask(sys_nf, "std")
        res_nf = _solve_interval_lp(sys_nf, b8.v_pole_l1, km_nf, None, None, audit, f"s1_no_eikonal_gn{gn}")
        lam_sweep["no_eikonal"]["std"].append(
            {
                "lambda_pl": gn,
                "alpha_uv": 0.0,
                "alpha_ir": 0.0,
                "alpha_tot": 0.0,
                "uv_f2_l2_norm": 0.0,
                **res_nf,
            }
        )
        print(
            f"  [lam={gn:5.3f}] full: g0max={lam_sweep['ir_full_plus_uv']['std'][-1]['g0_max']:.2f} | "
            f"rs: {lam_sweep['ir_rs_plus_uv']['std'][-1].get('g0_max', 'INF')} | "
            f"uv: {lam_sweep['uv_only']['std'][-1].get('g0_max', 'INF')} | "
            f"free: {res_nf.get('g0_max', 'INF')}"
        )

    # 1B. Exact Planck wall bisections
    walls: Dict[str, Any] = {}
    for model, gaps in (("ir_rs_plus_uv", ("std", "pg_gap4", "no_j0")), ("uv_only", ("std",))):
        walls[model] = {}
        for gname in gaps:
            pts = lam_sweep[model][gname]
            feas_pts = [p["lambda_pl"] for p in pts if p["feasible"]]
            infeas_pts = [p["lambda_pl"] for p in pts if not p["feasible"]]
            if feas_pts and infeas_pts:
                lo_f = max(feas_pts)
                hi_i = min(x for x in infeas_pts if x > lo_f)

                def _chk(lam_mid: float, _m=model, _g=gname):
                    su = build_residual_uv_system(
                        b8,
                        G_N=lam_mid,
                        r_min=3.0,
                        b_min=2.0,
                        j_eik_min=20,
                        s_grid_max=BASE_PARAMS["s_grid_max"],
                        n_s_main=BASE_PARAMS["n_s_main"],
                        n_s_tail=BASE_PARAMS["n_s_tail"],
                        j_disc_cap=BASE_PARAMS["j_disc_cap"],
                        b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
                    )
                    ek = build_dynamical_eikonal_vector(
                        b8, G_N=lam_mid, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=_m
                    )
                    rm = solve_lp_certified(su, b8.v_pole_l1 - ek["v_tot_l1"], obj_kind="feasibility", keep_mask=_gap_keep_mask(su, _g), compute_farkas=False)
                    _record_audit(audit, f"wall_{_m}_{_g}", "LP", rm)
                    return bool(rm["feasible"]), {}

                walls[model][gname] = _bisect_wall(_chk, lo_f, hi_i, tol=1e-4)
                print(f"  [Wall] {model} ({gname}): lambda_crit = {walls[model][gname]['lam_crit_mid']:.5f}")

    # Bisect no_eikonal strict-gap wall using view, then verify exact endpoints with fresh build
    nf_pts = lam_sweep["no_eikonal"]["std"]
    lo_nf = max(p["lambda_pl"] for p in nf_pts if p["feasible"])
    hi_nf = min(p["lambda_pl"] for p in nf_pts if not p["feasible"] and p["lambda_pl"] > lo_nf)

    def _chk_nf(lam_mid: float):
        su = _free_view_for_gn(lam_mid)
        rm = solve_lp_certified(su, b8.v_pole_l1, obj_kind="feasibility", keep_mask=_gap_keep_mask(su, "std"), compute_farkas=False)
        _record_audit(audit, "wall_no_eikonal", "LP", rm)
        return bool(rm["feasible"]), {}

    w_nf = _bisect_wall(_chk_nf, lo_nf, hi_nf, tol=1e-4)
    # Cross-check exact fresh build right below wall:
    su_lo = build_residual_uv_system(
        b8, G_N=w_nf["lam_crit_lo"], r_min=3.0, b_min=2.0, j_eik_min=20,
        s_grid_max=FREE_PARAMS["s_grid_max"], n_s_main=FREE_PARAMS["n_s_main"],
        n_s_tail=FREE_PARAMS["n_s_tail"], j_disc_cap=FREE_PARAMS["j_disc_cap"],
        b_bins_per_s=FREE_PARAMS["b_bins_per_s"], full_uv_free=True,
    )
    w_nf["verified_fresh_lo_feasible"] = bool(solve_lp_certified(su_lo, b8.v_pole_l1, obj_kind="feasibility", compute_farkas=False)["feasible"])
    walls["no_eikonal"] = {"std": w_nf}
    print(f"  [Wall] no_eikonal (std): lambda_crit = {w_nf['lam_crit_mid']:.5f} (fresh lo feas={w_nf['verified_fresh_lo_feasible']})")

    # 1C. m_IR / M sweep at lambda_Pl in {0.01, 0.1, 0.5, 1.0}
    m_ir_grid = [0.003, 0.01, 0.03, 0.05]
    m_ir_sweep: List[Dict[str, Any]] = []
    for p_ir in m_ir_grid:
        bp = get_basis(8, p_ir, 0.85)
        for gn in (0.01, 0.1, 0.5, 1.0):
            su = build_residual_uv_system(
                bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
                vr1 = bp.v_pole_l1 - ek["v_tot_l1"]
                for gname in ("std", "pg_gap4"):
                    res = _solve_interval_lp(su, vr1, _gap_keep_mask(su, gname), None, None, audit, f"mir_{p_ir}_{model}_{gname}_gn{gn}")
                    m_ir_sweep.append(
                        {
                            "p_ir": p_ir,
                            "ln_M_over_mIR": math.log(1.0 / p_ir),
                            "lambda_pl": gn,
                            "model": model,
                            "gap": gname,
                            "alpha_uv": float(ek["uv_pole_frac"]),
                            "alpha_tot": float(ek["tot_pole_frac"]),
                            **res,
                        }
                    )

    # Fit log(M/m_IR) slopes for g0_max & alpha_tot
    m_ir_fits: List[Dict[str, Any]] = []
    for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
        for gname in ("std", "pg_gap4"):
            for gn in (0.01, 0.1, 0.5, 1.0):
                sub = [r for r in m_ir_sweep if r["model"] == model and r["gap"] == gname and abs(r["lambda_pl"] - gn) < 1e-12 and r["feasible"]]
                if len(sub) >= 3:
                    lx = np.array([r["ln_M_over_mIR"] for r in sub])
                    gy = np.array([r["g0_max"] for r in sub])
                    ay = np.array([r["alpha_tot"] for r in sub])
                    sg, ig = np.polyfit(lx, gy, 1)
                    sa, ia = np.polyfit(lx, ay, 1)
                    m_ir_fits.append(
                        {
                            "model": model,
                            "gap": gname,
                            "lambda_pl": gn,
                            "slope_g0max_per_log": float(sg),
                            "intercept_g0max": float(ig),
                            "slope_alpha_per_log": float(sa),
                        }
                    )
    print(f"  [Stage 1C] m_IR/M sweep done ({len(m_ir_sweep)} solves, t={time.time()-t0:.1f}s)", flush=True)

    # 1D. Transition-scale & IR-regulator sweeps at lambda_Pl in {0.01, 0.1, 0.5, 1.0}
    trans_sweep: Dict[str, List[Dict[str, Any]]] = {"r_min": [], "b_min": [], "j_eik_min": [], "phase_mode": []}
    for gn in (0.01, 0.1, 0.5, 1.0):
        for r_min in (1.5, 2.0, 3.0, 5.0):
            su = build_residual_uv_system(
                b8, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
                res = _solve_interval_lp(su, b8.v_pole_l1 - ek["v_tot_l1"], _gap_keep_mask(su, "std"), None, None, audit, f"rmin_{r_min}_{model}_gn{gn}")
                trans_sweep["r_min"].append({"r_min": r_min, "lambda_pl": gn, "model": model, "alpha_uv": float(ek["uv_pole_frac"]), "alpha_tot": float(ek["tot_pole_frac"]), **res})

        for b_min in (2.0, 4.0, 6.0):
            su = build_residual_uv_system(
                b8, G_N=gn, r_min=3.0, b_min=b_min, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=b_min, j_eik_min=20, phase_mode="k0", eik_model=model)
                res = _solve_interval_lp(su, b8.v_pole_l1 - ek["v_tot_l1"], _gap_keep_mask(su, "std"), None, None, audit, f"bmin_{b_min}_{model}_gn{gn}")
                trans_sweep["b_min"].append({"b_min": b_min, "lambda_pl": gn, "model": model, "alpha_uv": float(ek["uv_pole_frac"]), "alpha_tot": float(ek["tot_pole_frac"]), **res})

        for jmin in (10, 20, 30):
            su = build_residual_uv_system(
                b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=jmin,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=jmin, phase_mode="k0", eik_model=model)
                res = _solve_interval_lp(su, b8.v_pole_l1 - ek["v_tot_l1"], _gap_keep_mask(su, "std"), None, None, audit, f"jmin_{jmin}_{model}_gn{gn}")
                trans_sweep["j_eik_min"].append({"j_eik_min": jmin, "lambda_pl": gn, "model": model, "alpha_uv": float(ek["uv_pole_frac"]), "alpha_tot": float(ek["tot_pole_frac"]), **res})
        print(f"  [Stage 1D trans] gn={gn} done (t={time.time()-t0:.1f}s)", flush=True)

    for p_ir in (0.01, 0.03):
        bp = get_basis(8, p_ir, 0.85)
        for gn in (0.01, 0.1, 0.5, 1.0):
            su = build_residual_uv_system(
                bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for pmode in ("k0", "log_reg"):
                for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                    ek = build_dynamical_eikonal_vector(bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode=pmode, eik_model=model)
                    res = _solve_interval_lp(su, bp.v_pole_l1 - ek["v_tot_l1"], _gap_keep_mask(su, "std"), None, None, audit, f"pm_{pmode}_{p_ir}_{model}_gn{gn}")
                    trans_sweep["phase_mode"].append({"phase_mode": pmode, "p_ir": p_ir, "lambda_pl": gn, "model": model, "alpha_uv": float(ek["uv_pole_frac"]), "alpha_tot": float(ek["tot_pole_frac"]), **res})
    print(f"  [Stage 1D phase_mode] done (t={time.time()-t0:.1f}s)", flush=True)

    max_gap = max(a["rel_dual_gap"] for a in audit)
    out = {
        "base_params": BASE_PARAMS,
        "lam_grid": lam_grid,
        "lam_sweep": lam_sweep,
        "planck_walls": walls,
        "m_ir_sweep": m_ir_sweep,
        "m_ir_fits": m_ir_fits,
        "transition_sweep": trans_sweep,
        "audit": audit,
        "max_rel_dual_gap": max_gap,
        "elapsed_s": time.time() - t0,
    }
    _save_json(_stage_path("stage1_sweeps.json"), out)
    append_decision(
        "Stage1_Sweeps",
        "Complete finite-lambda_Pl (1e-3..2.0), m_IR/M, transition-scale (r_min,b_min,J_eik_min), log_reg vs K0, and exact Planck wall bisections",
        f"wall_uv_only={walls['uv_only']['std']['lam_crit_mid']:.5f}, wall_no_eik={walls['no_eikonal']['std']['lam_crit_mid']:.5f}, wall_ir_rs_std={walls['ir_rs_plus_uv']['std']['lam_crit_mid']:.5f}, wall_ir_rs_gap4={walls['ir_rs_plus_uv']['pg_gap4']['lam_crit_mid']:.5f}, max_gap={max_gap:.2e}, t={out['elapsed_s']:.1f}s",
        "COMPLETE_STAGE1",
        "Proceed to Stage 2 (BH core J_BH(s) scaling and exponent p)",
    )
    print(f"=== Stage 1 DONE in {out['elapsed_s']:.1f}s | max_rel_dual_gap={max_gap:.2e} ===")
    return out


# ==============================================================================
# STAGE 2 (Deliverable 2a): Absorptive BH Core Radius J_BH(s) vs s & Exponent p
# ==============================================================================
def _extract_core_trajectories(
    sys_uv: ResidualUVSystem,
    rho: np.ndarray,
    j_eff: np.ndarray,
    s_grid_hi: float = 280.0,
) -> Dict[str, Any]:
    """Extract per-energy-slice spin scaling J_BH(s) from extremal or absorption-selected rho."""
    s_unique = np.sort(np.unique(sys_uv.s_arr[sys_uv.s_arr <= s_grid_hi]))
    A0 = rho * (2.0 - rho)
    meta_ch = np.array([m[0] for m in sys_uv.meta])
    ch_masks = {
        "0+": (meta_ch == "h0+") | (meta_ch == "b_h0+"),
        "0-": (meta_ch == "h0-") | (meta_ch == "b_h0-"),
        "+-": (meta_ch == "h4+") | (meta_ch == "b_h4+") | (meta_ch == "h4-") | (meta_ch == "b_h4-"),
        "all": np.ones(len(sys_uv.W_rho), dtype=bool),
    }

    per_ch_series: Dict[str, Dict[str, List[Optional[float]]]] = {}
    fits: Dict[str, Dict[str, Any]] = {}
    for ch_name, cmask in ch_masks.items():
        j_ref_l, j_a05_l, j_a09_l, j_area_l = [], [], [], []
        for sv in s_unique:
            sel = cmask & (np.abs(sys_uv.s_arr - sv) < 1e-12 * max(sv, 1.0))
            if not np.any(sel):
                j_ref_l.append(None); j_a05_l.append(None); j_a09_l.append(None); j_area_l.append(None)
                continue
            js = j_eff[sel]
            rs = rho[sel]
            a0s = A0[sel]
            # Reflective upper edge (rho >= 1.8)
            m_ref = rs >= 1.8
            j_ref_l.append(float(np.max(js[m_ref])) if np.any(m_ref) else None)
            # Absorption edges A0 >= 0.5 and A0 >= 0.9
            m_5 = a0s >= 0.5
            m_9 = a0s >= 0.9
            j_a05_l.append(float(np.max(js[m_5])) if np.any(m_5) else None)
            j_a09_l.append(float(np.max(js[m_9])) if np.any(m_9) else None)
            # Integrated black-disk spin radius: sum (2J+1) A0 = (J_area + 1)^2 (per single channel)
            # Here db_or_dJ_weight / ds_arr = (2J+1)/s^2 (for disc) or 0.25*b*db/s (for cont, since b*db ~ (2J+1)*4/(2s)? Wait: sum (2J+1) ~ (s/4) b db * 4 / 2? Better: total W * G_N * pi * s^3 / dm2 = (2J+1)!)
            # Check: W_disc = (2J+1)*dm2 / (pi*G_N*s^3), W_cont = b*db*dm2 / (4*pi*G_N*s^2) = (2J+1)*dm2 / (pi*G_N*s^3) after summing 2+2! Wait: W_rho * G_N * pi * s^3 / ds_arr = (2J+1) for EVERY discrete/continuum single channel!
            eff_deg = sys_uv.W_rho[sel] * sys_uv.G_N * math.pi * (sv ** 3) / sys_uv.ds_arr[sel]
            mult_ch = 4.0 if ch_name == "all" else 1.0
            total_black_area = float(np.sum(eff_deg * a0s)) / mult_ch
            # Recall sum_{J=0}^{J_max} (2J+1) [for even J = 1/2*(J_max+1)^2, average across parities] -> J_area ~ sqrt(total_black_area) - 0.5
            j_area = math.sqrt(max(2.0 * total_black_area, 0.0)) - 0.5
            j_area_l.append(j_area if j_area > 0.0 else None)

        per_ch_series[ch_name] = {
            "j_ref": j_ref_l,
            "j_a05": j_a05_l,
            "j_a09": j_a09_l,
            "j_area": j_area_l,
        }
        # OLS fits on s in [4.0, 250.0]
        fits[ch_name] = {}
        win_mask = (s_unique >= 4.0 - 1e-9) & (s_unique <= 250.0 + 1e-9)
        for key_name, lst in per_ch_series[ch_name].items():
            arr = np.array([np.nan if v is None else float(v) for v in lst], dtype=np.float64)
            fits[ch_name][key_name] = _ols_log_fit(s_unique[win_mask], arr[win_mask])

    return {"s_vals": [float(x) for x in s_unique], "series": per_ch_series, "fits": fits}


def _bin_2d_heatmap(sys_uv: ResidualUVSystem, values: np.ndarray, j_eff: np.ndarray, s_edges: np.ndarray, j_edges: np.ndarray) -> List[List[Optional[float]]]:
    """Bin spectral values into clean (len(j_edges)-1, len(s_edges)-1) heatmap matrix."""
    out: List[List[Optional[float]]] = []
    for ij in range(len(j_edges) - 1):
        row: List[Optional[float]] = []
        jm = (j_eff >= j_edges[ij]) & (j_eff < j_edges[ij + 1])
        for is_i in range(len(s_edges) - 1):
            sm = jm & (sys_uv.s_arr >= s_edges[is_i]) & (sys_uv.s_arr < s_edges[is_i + 1])
            row.append(float(np.mean(values[sm])) if np.any(sm) else None)
        out.append(row)
    return out


def run_stage2() -> Dict[str, Any]:
    t0 = time.time()
    print("=== Running Stage 2 (Deliverable 2a): J_BH(s) vs s & Black-Disk Exponent p ===")
    audit: List[Dict[str, Any]] = []
    b8 = build_smearing_basis(R=HIRES_PARAMS["R"], p_ir=HIRES_PARAMS["p_ir"], p_max=HIRES_PARAMS["p_max"])

    # Cache high-res systems & eikonal vectors per (G_N, model)
    hires_sys: Dict[float, ResidualUVSystem] = {}
    hires_eik: Dict[Tuple[float, str], Dict[str, Any]] = {}
    g0max_cache: Dict[Tuple[float, str], float] = {}

    lam_stage2 = [0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0]
    for gn in lam_stage2:
        hires_sys[gn] = build_residual_uv_system(
            b8,
            G_N=gn,
            r_min=HIRES_PARAMS["r_min"],
            b_min=HIRES_PARAMS["b_min"],
            j_eik_min=HIRES_PARAMS["j_eik_min"],
            s_grid_max=HIRES_PARAMS["s_grid_max"],
            n_s_main=HIRES_PARAMS["n_s_main"],
            n_s_tail=HIRES_PARAMS["n_s_tail"],
            j_disc_cap=HIRES_PARAMS["j_disc_cap"],
            b_bins_per_s=HIRES_PARAMS["b_bins_per_s"],
        )
        for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
            if model == "ir_rs_plus_uv" and gn not in (0.1, 0.5, 1.0):
                continue
            ek = build_dynamical_eikonal_vector(
                b8, G_N=gn, r_min=HIRES_PARAMS["r_min"], b_min=HIRES_PARAMS["b_min"],
                j_eik_min=HIRES_PARAMS["j_eik_min"], phase_mode="k0", eik_model=model,
            )
            hires_eik[(gn, model)] = ek
            rm = solve_lp_certified(hires_sys[gn], b8.v_pole_l1 - ek["v_tot_l1"], obj_kind="g0_max")
            _record_audit(audit, f"s2_base_{model}_gn{gn}", "LP", rm)
            g0max_cache[(gn, model)] = float(rm["primal_val"])

    # ------------------------------------------------------------------
    # Method A1: Unconstrained Reflective Band vs L1/L2 Absorption Core
    # ------------------------------------------------------------------
    method_a1: List[Dict[str, Any]] = []
    heatmaps: Dict[str, Any] = {}
    s_hm_edges = np.geomspace(1.0, 280.0, 36)
    j_hm_edges = np.linspace(0.0, 100.0, 34)

    a1_targets = [(gn, "ir_full_plus_uv") for gn in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0)] + [
        (gn, "ir_rs_plus_uv") for gn in (0.1, 0.5, 1.0)
    ]
    for gn, model in a1_targets:
        su = hires_sys[gn]
        je = _j_eff_array(su)
        vr1 = b8.v_pole_l1 - hires_eik[(gn, model)]["v_tot_l1"]
        vr2 = b8.v_pole_l2 - hires_eik[(gn, model)]["v_tot_l2"]
        g0_ref = g0max_cache[(gn, model)]

        # Unconstrained extremal spectrum
        r_ext = solve_lp_certified(su, vr1, obj_kind="g0_max")
        traj_ext = _extract_core_trajectories(su, r_ext["rho"], je)

        # Windows: grav (b <= 2.5*R_S), unbiased fixed_b8 (b <= 8), unbiased fixed_b14 (b <= 14)
        # Note weights: convergent dimensionless dispersive measure within s <= 400
        cw_base = su.W_rho * su.G_N
        l1_runs: Dict[str, Any] = {}
        for wname, cmask in (
            ("grav_2p5rs", (su.s_arr <= 400.0) & (su.b_over_rs <= 2.5)),
            ("fixed_b8", (su.s_arr <= 400.0) & (su.b_arr <= 8.0)),
            ("fixed_b14", (su.s_arr <= 400.0) & (su.b_arr <= 14.0)),
        ):
            for eps in (0.005, 0.01, 0.05):
                if wname == "fixed_b14" and eps != 0.01:
                    continue
                rl1 = solve_lp_certified(
                    su, vr1, obj_kind="l1_absorption_core", g0_floor=(1.0 - eps) * g0_ref, core_mask=cmask, core_weights=cw_base
                )
                key = f"{wname}_eps{eps}"
                if rl1["feasible"]:
                    traj = _extract_core_trajectories(su, rl1["rho"], je)
                    l1_runs[key] = {
                        "g0_val": float(rl1["g0_val"]),
                        "rel_eq_res": float(rl1["rel_eq_res"]),
                        "fits": traj["fits"],
                        "s_vals": traj["s_vals"] if (eps == 0.01 and wname in ("grav_2p5rs", "fixed_b8")) else None,
                        "all_series": traj["series"]["all"] if (eps == 0.01 and wname in ("grav_2p5rs", "fixed_b8")) else None,
                    }
                    if model == "ir_full_plus_uv" and gn in (0.5, 1.0) and eps == 0.01 and wname == "grav_2p5rs":
                        hm_key = f"{model}_gn{gn}"
                        heatmaps[hm_key] = {
                            "s_edges": [float(x) for x in s_hm_edges],
                            "j_edges": [float(x) for x in j_hm_edges],
                            "rho_ext": _bin_2d_heatmap(su, r_ext["rho"], je, s_hm_edges, j_hm_edges),
                            "a0_ext": _bin_2d_heatmap(su, r_ext["rho"] * (2.0 - r_ext["rho"]), je, s_hm_edges, j_hm_edges),
                            "a0_l1_core": _bin_2d_heatmap(su, rl1["rho"] * (2.0 - rl1["rho"]), je, s_hm_edges, j_hm_edges),
                        }

        # CLARABEL L2 coupled 2x2 PSD QP verification at eps=0.01 (grav_2p5rs & fixed_b8)
        l2_runs: Dict[str, Any] = {}
        if model == "ir_full_plus_uv" and gn in (0.1, 0.5, 1.0):
            # Use compact SDP system for fast CLARABEL L2 QP
            su_sdp = build_residual_uv_system(
                b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=SDP_PARAMS["s_grid_max"], n_s_main=SDP_PARAMS["n_s_main"], n_s_tail=SDP_PARAMS["n_s_tail"],
                j_disc_cap=SDP_PARAMS["j_disc_cap"], b_bins_per_s=SDP_PARAMS["b_bins_per_s"],
            )
            je_sdp = _j_eff_array(su_sdp)
            cw_sdp = su_sdp.W_rho * su_sdp.G_N
            sm_sdp = solve_sdp_2x2_clarabel(su_sdp, vr2, obj_kind="g0_max", k_zero_max=3)
            _record_audit(audit, f"s2_l2ref_{model}_gn{gn}", "SDP", sm_sdp)
            for wname, cmask in (
                ("grav_2p5rs", (su_sdp.s_arr <= 300.0) & (su_sdp.b_over_rs <= 2.5)),
                ("fixed_b8", (su_sdp.s_arr <= 300.0) & (su_sdp.b_arr <= 8.0)),
            ):
                sl2 = solve_sdp_2x2_clarabel(
                    su_sdp, vr2, obj_kind="l2_absorption_core", k_zero_max=3, g0_floor=0.99 * sm_sdp["primal_val"], core_mask=cmask, core_weights=cw_sdp
                )
                _record_audit(audit, f"s2_l2_{wname}_{model}_gn{gn}", "SDP", sl2)
                if sl2["feasible"]:
                    tl2 = _extract_core_trajectories(su_sdp, sl2["rho"], je_sdp, s_grid_hi=260.0)
                    l2_runs[wname] = {
                        "g0_val": float(sl2["g0_val"]),
                        "rel_dual_gap": float(sl2["rel_dual_gap"]),
                        "worst_psd_eig": float(sl2["worst_psd_eig"]),
                        "max_rho_mix": float(sl2["max_rho_mix"]),
                        "fits": tl2["fits"],
                    }

        method_a1.append(
            {
                "lambda_pl": gn,
                "model": model,
                "g0_max": g0_ref,
                "ext_fits": traj_ext["fits"],
                "l1_runs": l1_runs,
                "l2_runs": l2_runs,
            }
        )
        p_ext_a = traj_ext["fits"]["all"]["j_ref"]["p"]
        p_l1_g = l1_runs.get("grav_2p5rs_eps0.01", {}).get("fits", {}).get("all", {}).get("j_area", {}).get("p")
        p_l1_fb = l1_runs.get("fixed_b8_eps0.01", {}).get("fits", {}).get("all", {}).get("j_area", {}).get("p")
        print(f"  [A1 {model} gn={gn}] g0max={g0_ref:.2f} | p_ref={p_ext_a} | p_grav_area={p_l1_g} | p_fixb8_area={p_l1_fb}")

    # ------------------------------------------------------------------
    # Method A2: Certified Uniformly Absorptive Black Disk beta* = B*/R_S
    # ------------------------------------------------------------------
    def _bisect_beta(su: ResidualUVSystem, vr1: np.ndarray, g0_ref: float, eta: float, eps: Optional[float], E_min: float) -> Dict[str, Any]:
        hi_cap = 3.0
        def _is_ok(beta: float) -> Tuple[bool, float]:
            rlo, rhi, n_lk = _bh_disk_bounds(su, beta, eta, E_min)
            res = solve_lp_certified(su, vr1, obj_kind="g0_max" if eps is not None else "feasibility", rho_lo=rlo, rho_hi=rhi, compute_farkas=False)
            _record_audit(audit, f"s2_a2_eta{eta}_eps{eps}", "LP", res)
            if not res["feasible"]:
                return False, 0.0
            if eps is None:
                return True, float(res.get("g0_val", 0.0))
            return float(res["primal_val"]) >= (1.0 - eps) * g0_ref, float(res["primal_val"])

        ok_top, g_top = _is_ok(hi_cap)
        if ok_top:
            return {"beta_star": hi_cap, "capped_at_r_min": True, "g0_at_star": g_top}
        lo, hi, g_lo = 0.0, hi_cap, g0_ref
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            ok, gm = _is_ok(mid)
            if ok:
                lo, g_lo = mid, gm
            else:
                hi = mid
        return {"beta_star": 0.5 * (lo + hi), "beta_lo": lo, "beta_hi": hi, "capped_at_r_min": False, "g0_at_star": g_lo}

    method_a2: List[Dict[str, Any]] = []
    for gn in lam_stage2:
        for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
            if model == "ir_rs_plus_uv" and gn not in (0.1, 0.5, 1.0):
                continue
            su = hires_sys[gn]
            vr1 = b8.v_pole_l1 - hires_eik[(gn, model)]["v_tot_l1"]
            g0_ref = g0max_cache[(gn, model)]
            for eta in (0.5, 0.9):
                for eps in (0.005, 0.01, 0.05, 0.10, None):
                    if eta == 0.5 and eps not in (0.01, 0.05):
                        continue
                    if eps is None and eta == 0.5:
                        continue
                    b_res = _bisect_beta(su, vr1, g0_ref, eta, eps, E_min=2.0)
                    method_a2.append({"lambda_pl": gn, "model": model, "eta": eta, "eps": eps, "E_min": 2.0, **b_res})
            print(
                f"  [A2 {model} gn={gn}] beta*(eta=0.9,eps=0.01)={method_a2[-4]['beta_star']:.3f}, "
                f"eps=0.05 -> {method_a2[-3]['beta_star']:.3f}, feas -> {method_a2[-1]['beta_star']:.3f}"
            )

    # E_min scan & fixed-beta fractional g0 loss vs (E_min * R_S)
    emin_scan: List[Dict[str, Any]] = []
    for gn in (0.1, 0.5, 1.0):
        su = hires_sys[gn]
        vr1 = b8.v_pole_l1 - hires_eik[(gn, "ir_full_plus_uv")]["v_tot_l1"]
        g0_ref = g0max_cache[(gn, "ir_full_plus_uv")]
        for Emin in (1.0, 2.0, 4.0, 8.0):
            rs_min = 2.0 * gn * Emin
            b_res_01 = _bisect_beta(su, vr1, g0_ref, 0.9, 0.01, E_min=Emin)
            b_res_05 = _bisect_beta(su, vr1, g0_ref, 0.9, 0.05, E_min=Emin)
            fixed_losses = {}
            for beta_t in (0.50, 0.80, 0.84, 1.00):
                rlo, rhi, _ = _bh_disk_bounds(su, beta_t, 0.9, Emin)
                rf = solve_lp_certified(su, vr1, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi)
                _record_audit(audit, f"s2_emin_{Emin}_b{beta_t}_gn{gn}", "LP", rf)
                fixed_losses[f"b{beta_t}"] = {
                    "feasible": bool(rf["feasible"]),
                    "g0_max": float(rf["primal_val"]) if rf["feasible"] else None,
                    "frac_loss": float(1.0 - rf["primal_val"] / g0_ref) if rf["feasible"] else None,
                }
            emin_scan.append(
                {
                    "lambda_pl": gn,
                    "E_min": Emin,
                    "Emin_times_RS": Emin * rs_min,
                    "beta_star_eps01": b_res_01["beta_star"],
                    "beta_star_eps05": b_res_05["beta_star"],
                    "fixed_losses": fixed_losses,
                }
            )

    # ------------------------------------------------------------------
    # Method A3: Unbiased Power-Law Envelope C*(p) & Single-Slice J_BH,max(s_k)
    # ------------------------------------------------------------------
    p_env_scan: List[Dict[str, Any]] = []
    single_slice_scan: List[Dict[str, Any]] = []
    slice_targets = [4.0, 6.5, 10.0, 15.0, 22.0, 32.0, 48.0, 72.0, 105.0, 150.0, 200.0, 250.0]

    for gn, model in ((0.1, "ir_full_plus_uv"), (0.5, "ir_full_plus_uv"), (1.0, "ir_full_plus_uv"), (0.5, "ir_rs_plus_uv")):
        su = hires_sys[gn]
        je = _j_eff_array(su)
        vr1 = b8.v_pole_l1 - hires_eik[(gn, model)]["v_tot_l1"]
        g0_ref = g0max_cache[(gn, model)]
        sq_9 = math.sqrt(0.1)

        # A3a. Power-law envelope scan J + 0.5 <= C * s^p
        for p_exp in (0.50, 0.65, 0.80, 1.00, 1.15):
            # Max possible C on s >= 4 inside b <= b_trans(s)
            m4 = su.s_arr >= 4.0 - 1e-9
            c_hi = min(15.0, float(np.max((je[m4] + 0.5) / (su.s_arr[m4] ** p_exp))))
            lo_c, hi_c = 0.0, c_hi
            best_weight = 0.0
            for _ in range(10):
                mid_c = 0.5 * (lo_c + hi_c)
                msk = m4 & (je + 0.5 <= mid_c * (su.s_arr ** p_exp) + 1e-12)
                rlo = np.zeros(len(su.W_rho)); rhi = np.full(len(su.W_rho), 2.0)
                rlo[msk] = 1.0 - sq_9; rhi[msk] = 1.0 + sq_9
                rc = solve_lp_certified(su, vr1, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, compute_farkas=False)
                _record_audit(audit, f"s2_penv_{p_exp}_{model}_gn{gn}", "LP", rc)
                if rc["feasible"] and float(rc["primal_val"]) >= 0.99 * g0_ref:
                    lo_c = mid_c
                    best_weight = float(np.sum((su.W_rho * su.G_N)[msk]))
                else:
                    hi_c = mid_c
            p_env_scan.append(
                {
                    "lambda_pl": gn,
                    "model": model,
                    "p_exp": p_exp,
                    "C_star": 0.5 * (lo_c + hi_c),
                    "abs_disp_weight": best_weight,
                }
            )

        # A3b. Single-slice unbiased J_BH,max(s_k) bisection across 12 energy slices
        s_unique = np.sort(np.unique(su.s_arr[su.s_arr <= 280.0]))
        chosen_s = sorted(list({float(s_unique[int(np.argmin(np.abs(s_unique - st)))]) for st in slice_targets}))
        for eps in (0.01, 0.05):
            if model == "ir_rs_plus_uv" and eps != 0.01:
                continue
            pts_k = []
            for sk in chosen_s:
                smask = np.abs(su.s_arr - sk) < 1e-12 * max(sk, 1.0)
                j_cap_k = float(np.max(je[smask]))
                lo_j, hi_j = 0.0, j_cap_k
                for _ in range(10):
                    mid_j = 0.5 * (lo_j + hi_j)
                    msk = smask & (je <= mid_j + 1e-12)
                    if not np.any(msk):
                        lo_j = mid_j
                        continue
                    rlo = np.zeros(len(su.W_rho)); rhi = np.full(len(su.W_rho), 2.0)
                    rlo[msk] = 1.0 - sq_9; rhi[msk] = 1.0 + sq_9
                    rk = solve_lp_certified(su, vr1, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, compute_farkas=False)
                    _record_audit(audit, f"s2_slice_{model}_gn{gn}", "LP", rk)
                    if rk["feasible"] and float(rk["primal_val"]) >= (1.0 - eps) * g0_ref:
                        lo_j = mid_j
                    else:
                        hi_j = mid_j
                pts_k.append(
                    {
                        "s_k": sk,
                        "j_bh_max": 0.5 * (lo_j + hi_j),
                        "j_domain_cap": j_cap_k,
                        "j_schwarzschild": gn * sk,
                    }
                )
            fit_sl = _ols_log_fit(np.array([q["s_k"] for q in pts_k]), np.array([q["j_bh_max"] for q in pts_k]))
            single_slice_scan.append(
                {
                    "lambda_pl": gn,
                    "model": model,
                    "eps": eps,
                    "slices": pts_k,
                    "ols_fit": fit_sl,
                }
            )
            print(
                f"  [A3 slice {model} gn={gn} eps={eps}] p_slice={fit_sl['p']:.3f} +/- {fit_sl['p_se']:.3f} (R2={fit_sl['r2']:.4f})"
            )

    max_gap = max(a["rel_dual_gap"] for a in audit)
    out = {
        "hires_params": HIRES_PARAMS,
        "method_a1": method_a1,
        "heatmaps": heatmaps,
        "method_a2": method_a2,
        "emin_scan": emin_scan,
        "method_a3_penv": p_env_scan,
        "method_a3_single_slice": single_slice_scan,
        "audit": audit,
        "max_rel_dual_gap": max_gap,
        "elapsed_s": time.time() - t0,
    }
    _save_json(_stage_path("stage2_bh_core.json"), out)
    # Grab flagship gn=0.5 metrics for decisions.tsv
    sl_05 = [x for x in single_slice_scan if x["model"] == "ir_full_plus_uv" and abs(x["lambda_pl"] - 0.5) < 1e-9 and x["eps"] == 0.01][0]
    a2_05 = [x for x in method_a2 if x["model"] == "ir_full_plus_uv" and abs(x["lambda_pl"] - 0.5) < 1e-9 and x["eta"] == 0.9 and x["eps"] == 0.01][0]
    append_decision(
        "Stage2_BH_Core_2a",
        "Measure J_BH(s) ~ s^p across Methods A1/A2/A3 and compare B*/R_S against 4D Schwarzschild/Eardley-Giddings/Kerr",
        f"gn0.5_p_slice={sl_05['ols_fit']['p']:.3f}+-{sl_05['ols_fit']['p_se']:.3f}(R2={sl_05['ols_fit']['r2']:.3f}), beta*_eta0.9_eps0.01={a2_05['beta_star']:.3f}, max_gap={max_gap:.2e}, t={out['elapsed_s']:.1f}s",
        "COMPLETE_STAGE2",
        "Proceed to Stage 3 (2D (g_0, a_3^2) islands and coupled 2x2 PSD CLARABEL SDP)",
    )
    print(f"=== Stage 2 DONE in {out['elapsed_s']:.1f}s | max_rel_dual_gap={max_gap:.2e} ===")
    return out


# ==============================================================================
# STAGE 3 (Deliverable 2b): 2D (g_0, a_3^2) Islands & Coupled 2x2 PSD SDP
# ==============================================================================
def _map_2d_island_lp(
    sys_uv: ResidualUVSystem,
    v_rhs_l1: np.ndarray,
    keep_mask: np.ndarray,
    rho_lo: Optional[np.ndarray],
    rho_hi: Optional[np.ndarray],
    n_slices: int,
    audit: List[Dict[str, Any]],
    tag: str,
) -> Dict[str, Any]:
    r_gmax = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_max", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "LP", r_gmax)
    if not r_gmax["feasible"]:
        return {
            "feasible": False,
            "farkas_certified": bool((r_gmax.get("farkas") or {}).get("certified_infeasible", False)),
        }
    r_gmin = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_min", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    r_a3max = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="a3sq_max", keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "LP", r_gmin)
    _record_audit(audit, tag, "LP", r_a3max)

    g0_max = float(r_gmax["primal_val"])
    g0_min = float(r_gmin["primal_val"])
    a3_max = float(r_a3max["primal_val"])

    a3_grid = np.linspace(0.0, a3_max * 0.9999, n_slices)
    slices = []
    for a3v in a3_grid:
        rm = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_max_at_a3sq", fixed_a3sq=float(a3v), keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
        rn = solve_lp_certified(sys_uv, v_rhs_l1, obj_kind="g0_min_at_a3sq", fixed_a3sq=float(a3v), keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
        _record_audit(audit, tag, "LP", rm)
        _record_audit(audit, tag, "LP", rn)
        if rm["feasible"] and rn["feasible"]:
            slices.append({"a3sq": float(a3v), "g0_lo": float(rn["primal_val"]), "g0_hi": float(rm["primal_val"])})

    return {
        "feasible": True,
        "g0_min": g0_min,
        "g0_max": g0_max,
        "a3sq_max": a3_max,
        "g0_max_over_vs": g0_max / G0_VS,
        "closes_below_2zeta3": bool(g0_max < G0_VS),
        "slices": slices,
    }


def _map_2d_island_sdp(
    sys_uv: ResidualUVSystem,
    v_rhs_l2: np.ndarray,
    keep_mask: np.ndarray,
    rho_lo: Optional[np.ndarray],
    rho_hi: Optional[np.ndarray],
    n_slices: int,
    audit: List[Dict[str, Any]],
    tag: str,
) -> Dict[str, Any]:
    sm = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="g0_max", k_zero_max=3, keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "SDP", sm)
    if not sm["feasible"]:
        return {"feasible": False, "status": sm.get("status")}
    sn = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="g0_min", k_zero_max=3, keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    sa = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="a3sq_max", k_zero_max=3, keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    sal = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="a3_max_lin", k_zero_max=3, keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
    _record_audit(audit, tag, "SDP", sn)
    _record_audit(audit, tag, "SDP", sa)
    _record_audit(audit, tag, "SDP", sal)

    a3_max = float(sa["primal_val"])
    slices = []
    if n_slices > 0:
        for a3v in np.linspace(0.0, a3_max * 0.9999, n_slices):
            rm = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="g0_max_at_a3sq", k_zero_max=3, fixed_a3sq=float(a3v), keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
            rn = solve_sdp_2x2_clarabel(sys_uv, v_rhs_l2, obj_kind="g0_min_at_a3sq", k_zero_max=3, fixed_a3sq=float(a3v), keep_mask=keep_mask, rho_lo=rho_lo, rho_hi=rho_hi)
            _record_audit(audit, tag, "SDP", rm)
            _record_audit(audit, tag, "SDP", rn)
            if rm["feasible"] and rn["feasible"]:
                slices.append({"a3sq": float(a3v), "g0_lo": float(rn["primal_val"]), "g0_hi": float(rm["primal_val"])})

    return {
        "feasible": True,
        "g0_min": float(sn["primal_val"]),
        "g0_max": float(sm["primal_val"]),
        "a3sq_max": a3_max,
        "a3_max_lin": float(sal["primal_val"]),
        "g0_max_over_vs": float(sm["primal_val"]) / G0_VS,
        "closes_below_2zeta3": bool(sm["primal_val"] < G0_VS),
        "worst_psd_eig": float(min(sm["worst_psd_eig"], sn["worst_psd_eig"], sa["worst_psd_eig"], sal["worst_psd_eig"])),
        "max_rel_dual_gap": float(max(sm["rel_dual_gap"], sn["rel_dual_gap"], sa["rel_dual_gap"], sal["rel_dual_gap"])),
        "slices": slices,
    }


def run_stage3() -> Dict[str, Any]:
    t0 = time.time()
    print("=== Running Stage 3 (Deliverable 2b): 2D (g_0, a_3^2) Islands & 2x2 PSD CLARABEL SDP ===")
    audit: List[Dict[str, Any]] = []
    b8 = build_smearing_basis(R=BASE_PARAMS["R"], p_ir=BASE_PARAMS["p_ir"], p_max=BASE_PARAMS["p_max"])

    # Determine ir_rs_plus_uv critical wall from stage1 if available
    lam_near_wall = 1.15
    s1_path = _stage_path("stage1_sweeps.json")
    if os.path.exists(s1_path):
        s1_d = _load_json(s1_path)
        w_rs = s1_d.get("planck_walls", {}).get("ir_rs_plus_uv", {}).get("std", {}).get("lam_crit_mid")
        if w_rs:
            lam_near_wall = round(0.95 * float(w_rs), 4)

    lp_islands: List[Dict[str, Any]] = []
    lp_targets = [("ir_full_plus_uv", gn) for gn in (0.01, 0.1, 0.5, 1.0, 2.0)] + [
        ("ir_rs_plus_uv", gn) for gn in (0.1, 0.5, 1.0, lam_near_wall)
    ]

    sys_lp_cache: Dict[float, ResidualUVSystem] = {}
    for model, gn in lp_targets:
        if gn not in sys_lp_cache:
            sys_lp_cache[gn] = build_residual_uv_system(
                b8,
                G_N=gn,
                r_min=BASE_PARAMS["r_min"],
                b_min=BASE_PARAMS["b_min"],
                j_eik_min=BASE_PARAMS["j_eik_min"],
                s_grid_max=BASE_PARAMS["s_grid_max"],
                n_s_main=BASE_PARAMS["n_s_main"],
                n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"],
                b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
        su = sys_lp_cache[gn]
        ek = build_dynamical_eikonal_vector(
            b8, G_N=gn, r_min=BASE_PARAMS["r_min"], b_min=BASE_PARAMS["b_min"], j_eik_min=BASE_PARAMS["j_eik_min"], phase_mode="k0", eik_model=model
        )
        vr1 = b8.v_pole_l1 - ek["v_tot_l1"]

        variants: Dict[str, Any] = {}
        rlo08, rhi08, _ = _bh_disk_bounds(su, beta=0.80, eta=0.9, E_min=2.0)
        rlo10, rhi10, _ = _bh_disk_bounds(su, beta=1.00, eta=0.9, E_min=2.0)

        for vname, gname, rlo, rhi in (
            ("std", "std", None, None),
            ("pg_gap4", "pg_gap4", None, None),
            ("no_j0", "no_j0", None, None),
            ("std_bh080", "std", rlo08, rhi08),
            ("pg_gap4_bh080", "pg_gap4", rlo08, rhi08),
            ("std_bh100", "std", rlo10, rhi10),
            ("pg_gap4_bh100", "pg_gap4", rlo10, rhi10),
        ):
            km = _gap_keep_mask(su, gname)
            isl = _map_2d_island_lp(su, vr1, km, rlo, rhi, n_slices=15, audit=audit, tag=f"s3_lp_{model}_{vname}_gn{gn}")
            variants[vname] = isl

        lp_islands.append({"model": model, "lambda_pl": gn, "variants": variants})
        print(
            f"  [LP Island {model} gn={gn}] std={variants['std'].get('g0_max', 'INF')} | "
            f"gap4={variants['pg_gap4'].get('g0_max', 'INF')} | "
            f"noj0={variants['no_j0'].get('g0_max', 'INF')} | "
            f"gap4+bh1.0={variants['pg_gap4_bh100'].get('g0_max', 'INF')}"
        )

    # Extra strong-coupling wall scan for ir_rs_plus_uv near wall to map exact behavior of closes_below_2zeta3!
    near_wall_scan: List[Dict[str, Any]] = []
    if os.path.exists(s1_path):
        w_rs_std = float(_load_json(s1_path)["planck_walls"]["ir_rs_plus_uv"]["std"]["lam_crit_mid"])
        for frac in (0.85, 0.90, 0.95, 0.98, 0.995):
            gn = round(frac * w_rs_std, 5)
            su = build_residual_uv_system(
                b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model="ir_rs_plus_uv")
            vr1 = b8.v_pole_l1 - ek["v_tot_l1"]
            row = {"frac_of_wall": frac, "lambda_pl": gn}
            for gname in ("std", "pg_gap4", "no_j0"):
                row[gname] = _solve_interval_lp(su, vr1, _gap_keep_mask(su, gname), None, None, audit, f"s3_nw_{gname}_{frac}")
            near_wall_scan.append(row)

    # Coupled 2x2 PSD CLARABEL SDP (k_zero_max=3, IR-safe Curves 1, 2, 4, 5) + LP comparison on identical grid
    sdp_results: List[Dict[str, Any]] = []
    for gn in (0.01, 0.1, 0.5, 1.0):
        su_s = build_residual_uv_system(
            b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
            s_grid_max=SDP_PARAMS["s_grid_max"], n_s_main=SDP_PARAMS["n_s_main"], n_s_tail=SDP_PARAMS["n_s_tail"],
            j_disc_cap=SDP_PARAMS["j_disc_cap"], b_bins_per_s=SDP_PARAMS["b_bins_per_s"],
        )
        rlo08_s, rhi08_s, _ = _bh_disk_bounds(su_s, beta=0.80, eta=0.9, E_min=2.0)
        for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
            ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
            vr1 = b8.v_pole_l1 - ek["v_tot_l1"]
            vr2 = b8.v_pole_l2 - ek["v_tot_l2"]
            n_sl_sdp = 7 if gn in (0.1, 1.0) else 0
            model_out: Dict[str, Any] = {}
            for vname, gname, rlo, rhi in (
                ("std", "std", None, None),
                ("pg_gap4", "pg_gap4", None, None),
                ("pg_gap4_bh080", "pg_gap4", rlo08_s, rhi08_s),
            ):
                km = _gap_keep_mask(su_s, gname)
                lp_cmp = _solve_interval_lp(su_s, vr1, km, rlo, rhi, audit, f"s3_lpcmp_{model}_{vname}_gn{gn}")
                sl_use = n_sl_sdp if vname in ("std", "pg_gap4") else 0
                sdp_res = _map_2d_island_sdp(su_s, vr2, km, rlo, rhi, n_slices=sl_use, audit=audit, tag=f"s3_sdp_{model}_{vname}_gn{gn}")
                ratio_g0 = (sdp_res["g0_max"] / lp_cmp["g0_max"]) if (sdp_res.get("feasible") and lp_cmp.get("feasible") and lp_cmp["g0_max"] > 1e-12) else None
                ratio_a3 = (sdp_res["a3sq_max"] / lp_cmp["a3sq_max"]) if (sdp_res.get("feasible") and lp_cmp.get("feasible") and lp_cmp["a3sq_max"] > 1e-12) else None
                model_out[vname] = {"lp_same_grid": lp_cmp, "sdp_2x2": sdp_res, "sdp_over_lp_g0": ratio_g0, "sdp_over_lp_a3sq": ratio_a3}
            sdp_results.append({"model": model, "lambda_pl": gn, "variants": model_out})
            print(
                f"  [SDP {model} gn={gn}] std: LP={model_out['std']['lp_same_grid']['g0_max']:.3f} "
                f"SDP={model_out['std']['sdp_2x2']['g0_max']:.3f} a3lin={model_out['std']['sdp_2x2']['a3_max_lin']:.3f} | "
                f"gap4_bh08: SDP={model_out['pg_gap4_bh080']['sdp_2x2'].get('g0_max', 'INF')}"
            )

    # Check global minimum g0_max across Stage 3 (separating smooth ir_full_plus_uv vs sharp RS wall pinch)
    all_g0max_vals = []
    ir_full_g0max_vals = []
    any_closed = False
    for row in lp_islands:
        for vn, vd in row["variants"].items():
            if vd.get("feasible"):
                all_g0max_vals.append((vd["g0_max"], f"LP_{row['model']}_{vn}_gn{row['lambda_pl']}"))
                if row["model"] == "ir_full_plus_uv":
                    ir_full_g0max_vals.append((vd["g0_max"], f"LP_{row['model']}_{vn}_gn{row['lambda_pl']}"))
                if vd["g0_max"] < G0_VS:
                    any_closed = True
    for row in sdp_results:
        for vn, vd in row["variants"].items():
            sd = vd["sdp_2x2"]
            if sd.get("feasible"):
                all_g0max_vals.append((sd["g0_max"], f"SDP_{row['model']}_{vn}_gn{row['lambda_pl']}"))
                if row["model"] == "ir_full_plus_uv":
                    ir_full_g0max_vals.append((sd["g0_max"], f"SDP_{row['model']}_{vn}_gn{row['lambda_pl']}"))
                if sd["g0_max"] < G0_VS:
                    any_closed = True
    nw_pinch = []
    for r in near_wall_scan:
        for gname in ("std", "pg_gap4", "no_j0"):
            vd = r.get(gname, {})
            if vd.get("feasible") and vd["g0_max"] < G0_VS:
                nw_pinch.append(
                    {
                        "frac_of_wall": r["frac_of_wall"],
                        "lambda_pl": r["lambda_pl"],
                        "gap": gname,
                        "g0_min": vd["g0_min"],
                        "g0_max": vd["g0_max"],
                        "over_2zeta3": vd["g0_max"] / G0_VS,
                        "gr_contained": bool(vd["g0_min"] <= 1e-8),
                    }
                )
    min_g0_val, min_g0_label = min(all_g0max_vals, key=lambda x: x[0])
    min_full_val, min_full_label = min(ir_full_g0max_vals, key=lambda x: x[0])

    max_gap = max(a["rel_dual_gap"] for a in audit)
    worst_eig = min((a.get("worst_psd_eig", 0.0) for a in audit), default=0.0)
    out = {
        "lam_near_wall": lam_near_wall,
        "lp_islands": lp_islands,
        "near_wall_scan": near_wall_scan,
        "sdp_results": sdp_results,
        "min_g0_max_overall": {"value": min_g0_val, "over_2zeta3": min_g0_val / G0_VS, "config": min_g0_label},
        "min_g0_max_ir_full": {"value": min_full_val, "over_2zeta3": min_full_val / G0_VS, "config": min_full_label},
        "near_wall_pinch_below_2zeta3": nw_pinch,
        "any_closed_below_2zeta3": any_closed,
        "any_near_wall_pinch_below_2zeta3": bool(len(nw_pinch) > 0),
        "audit": audit,
        "max_rel_dual_gap": max_gap,
        "worst_psd_eig": worst_eig,
        "elapsed_s": time.time() - t0,
    }
    _save_json(_stage_path("stage3_islands_sdp.json"), out)
    append_decision(
        "Stage3_Islands_SDP_2b",
        "Map finite-G_N 2D (g_0, a_3^2) islands across std/pg_gap4/no_j0/BH_core and exact 2x2 PSD CLARABEL SDP",
        f"min_g0max={min_g0_val:.4f} ({min_g0_val / G0_VS:.2f}x 2zeta3 at {min_g0_label}), any_closed={any_closed}, max_gap={max_gap:.2e}, worst_eig={worst_eig:.2e}, t={out['elapsed_s']:.1f}s",
        "COMPLETE_STAGE3",
        "Proceed to Stage 4 (anti-tautology controls, VS dual evaluation, global audit, and convergence matrix)",
    )
    print(f"=== Stage 3 DONE in {out['elapsed_s']:.1f}s | min_g0max={min_g0_val:.4f} | max_gap={max_gap:.2e} | worst_eig={worst_eig:.2e} ===")
    return out


# ==============================================================================
# STAGE 4 (Deliverable 2c): Explicit Anti-Tautology Controls & Grid Convergence
# ==============================================================================
def run_stage4() -> Dict[str, Any]:
    t0 = time.time()
    print("=== Running Stage 4 (Deliverable 2c): Anti-Tautology Controls & Grid Convergence ===")
    audit: List[Dict[str, Any]] = []
    b8 = build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)

    # 4A. kappa_phase = 1.0 vs 4.0 pole overshoot & infeasibility check
    eik_1x = build_dynamical_eikonal_vector(b8, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=1.0)
    eik_4x = build_dynamical_eikonal_vector(b8, G_N=1e-4, r_min=0.0, b_min=1e-4, j_eik_min=-1, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=4.0)
    vp_norm = float(np.linalg.norm(b8.v_pole_l1[:9]))
    kappa_diag = {
        "kappa1_pole_rel_err": float(np.linalg.norm(eik_1x["v_tot_l1"][:9] - b8.v_pole_l1[:9]) / vp_norm),
        "kappa4_pole_ratio": float(np.linalg.norm(eik_4x["v_tot_l1"][:9]) / vp_norm),
        "kappa4_finite_gn_checks": [],
    }
    for gn in (0.01, 0.1, 0.5, 1.0):
        su = build_residual_uv_system(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=250.0, n_s_main=50, n_s_tail=14, j_disc_cap=50, b_bins_per_s=16)
        ek4 = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model="ir_full_plus_uv", kappa_phase=4.0)
        rk4 = solve_lp_certified(su, b8.v_pole_l1 - ek4["v_tot_l1"], obj_kind="g0_max")
        kappa_diag["kappa4_finite_gn_checks"].append(
            {
                "lambda_pl": gn,
                "kappa4_tot_pole_frac": float(ek4["tot_pole_frac"]),
                "feasible": bool(rk4["feasible"]),
                "farkas_certified": bool((rk4.get("farkas") or {}).get("certified_infeasible", False)),
            }
        )

    # 4B. Exact 60-digit Type II Virasoro-Shapiro + Pure GR Containment & Dual Evaluation
    vs_mp = build_virasoro_shapiro_uv_mp(b8, n_terms=150, dps=60)
    vs_audit: List[Dict[str, Any]] = []
    for gn in (0.001, 0.01, 0.1, 0.5, 1.0, 2.0):
        su = build_residual_uv_system(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=300.0, n_s_main=60, n_s_tail=15, j_disc_cap=65, b_bins_per_s=18)
        for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
            if model == "ir_rs_plus_uv" and gn == 2.0:
                continue
            ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
            vr1 = b8.v_pole_l1 - ek["v_tot_l1"]
            vr2 = b8.v_pole_l2 - ek["v_tot_l2"]
            # Check slice a3sq = 0 directly for both GR (0,0) and VS (2*zeta(3), 0)
            rm0 = solve_lp_certified(su, vr1, obj_kind="g0_max_at_a3sq", fixed_a3sq=0.0)
            rn0 = solve_lp_certified(su, vr1, obj_kind="g0_min_at_a3sq", fixed_a3sq=0.0)
            rm_free = solve_lp_certified(su, vr1, obj_kind="g0_max")
            _record_audit(audit, f"s4_vs_lp_{model}_gn{gn}", "LP", rm0)
            _record_audit(audit, f"s4_vs_lpmin_{model}_gn{gn}", "LP", rn0)
            _record_audit(audit, f"s4_vs_lpfree_{model}_gn{gn}", "LP", rm_free)
            d_eval_lp = evaluate_dual_on_vs(rm0["c_func"], vs_mp["v_vs_uv_l1"], b8.v_g0_l1, v_rhs=vr1, cols=rm0["cols"])

            row = {
                "lambda_pl": gn,
                "model": model,
                "lp_a3sq0_g0_min": float(rn0["primal_val"]),
                "lp_a3sq0_g0_max": float(rm0["primal_val"]),
                "lp_free_g0_max": float(rm_free["primal_val"]),
                "gr_contained_lp": bool(rn0["primal_val"] <= 1e-8),
                "vs_contained_lp": bool(rn0["primal_val"] - 1e-8 <= G0_VS <= rm0["primal_val"] + 1e-8),
                "vs_dual_margin": float((rm0["dual_val"] - G0_VS) / G0_VS),
                "lp_c_dot_vs_sum_normed": d_eval_lp["c_dot_vs_sum_normed"],
                "lp_c_dot_vs_uv_normed": d_eval_lp["c_dot_vs_uv_normed"],
            }
            if gn in (0.01, 0.1, 0.5, 1.0):
                sm0 = solve_sdp_2x2_clarabel(su, vr2, obj_kind="g0_max_at_a3sq", k_zero_max=3, fixed_a3sq=0.0)
                sn0 = solve_sdp_2x2_clarabel(su, vr2, obj_kind="g0_min_at_a3sq", k_zero_max=3, fixed_a3sq=0.0)
                _record_audit(audit, f"s4_vs_sdp_{model}_gn{gn}", "SDP", sm0)
                _record_audit(audit, f"s4_vs_sdpmin_{model}_gn{gn}", "SDP", sn0)
                d_eval_sdp = evaluate_dual_on_vs(sm0["c_func_l2"], vs_mp["v_vs_uv_l2"], b8.v_g0_l2, v_rhs=vr2)
                row.update(
                    {
                        "sdp_a3sq0_g0_min": float(sn0["primal_val"]),
                        "sdp_a3sq0_g0_max": float(sm0["primal_val"]),
                        "gr_contained_sdp": bool(sn0["primal_val"] <= 1e-7),
                        "vs_contained_sdp": bool(sn0["primal_val"] - 1e-7 <= G0_VS <= sm0["primal_val"] + 1e-7),
                        "sdp_c_dot_vs_sum_normed": d_eval_sdp["c_dot_vs_sum_normed"],
                    }
                )
            vs_audit.append(row)

    # 4C. Grid Convergence Matrix (R, p_max, discretization density, quad_mult)
    conv_R: List[Dict[str, Any]] = []
    for R_t in (6, 8, 10, 12):
        bR = build_smearing_basis(R=R_t, p_ir=0.01, p_max=0.85)
        for gn in (0.1, 1.0):
            su = build_residual_uv_system(
                bR, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(bR, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
                vr1 = bR.v_pole_l1 - ek["v_tot_l1"]
                for gname in ("std", "pg_gap4"):
                    res = _solve_interval_lp(su, vr1, _gap_keep_mask(su, gname), None, None, audit, f"convR_{R_t}_{model}_{gname}_gn{gn}")
                    conv_R.append({"R": R_t, "lambda_pl": gn, "model": model, "gap": gname, **res})
        print(f"  [Conv R={R_t}] full_gn0.1_std={conv_R[-8].get('g0_max')} | full_gn1.0_std={conv_R[-4].get('g0_max')}")

    conv_pmax: List[Dict[str, Any]] = []
    for pm_t in (0.85, 0.95, 0.99):
        bp = build_smearing_basis(R=8, p_ir=0.01, p_max=pm_t)
        for gn in (0.1, 1.0):
            su = build_residual_uv_system(
                bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20,
                s_grid_max=BASE_PARAMS["s_grid_max"], n_s_main=BASE_PARAMS["n_s_main"], n_s_tail=BASE_PARAMS["n_s_tail"],
                j_disc_cap=BASE_PARAMS["j_disc_cap"], b_bins_per_s=BASE_PARAMS["b_bins_per_s"],
            )
            for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                ek = build_dynamical_eikonal_vector(bp, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model)
                vr1 = bp.v_pole_l1 - ek["v_tot_l1"]
                res = _solve_interval_lp(su, vr1, _gap_keep_mask(su, "std"), None, None, audit, f"convP_{pm_t}_{model}_gn{gn}")
                conv_pmax.append({"p_max": pm_t, "lambda_pl": gn, "model": model, **res})

    conv_grid: List[Dict[str, Any]] = []
    presets = {
        "coarse": (250.0, 32, 10, 35, 12),
        "base": (300.0, 42, 12, 50, 16),
        "hires": (400.0, 56, 14, 70, 18),
        "fine": (400.0, 95, 22, 100, 26),
    }
    for pname, (sgm, nsm, nst, jdc, bbs) in presets.items():
        for gn in (0.1, 1.0):
            su = build_residual_uv_system(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=sgm, n_s_main=nsm, n_s_tail=nst, j_disc_cap=jdc, b_bins_per_s=bbs)
            for qm in (1, 2):
                if pname != "base" and qm == 2:
                    continue
                for model in ("ir_full_plus_uv", "ir_rs_plus_uv"):
                    ek = build_dynamical_eikonal_vector(b8, G_N=gn, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model, quad_mult=qm)
                    vr1 = b8.v_pole_l1 - ek["v_tot_l1"]
                    res = _solve_interval_lp(su, vr1, _gap_keep_mask(su, "std"), None, None, audit, f"convG_{pname}_q{qm}_{model}_gn{gn}")
                    # Also check beta*(eta=0.9, eps=0.01) stability on grid refinement (for qm==1)
                    bstar_v = None
                    if qm == 1 and model == "ir_full_plus_uv":
                        lo_b, hi_b = 0.0, 3.0
                        for _ in range(11):
                            mb = 0.5 * (lo_b + hi_b)
                            rlo, rhi, _ = _bh_disk_bounds(su, mb, 0.9, 2.0)
                            rb = solve_lp_certified(su, vr1, obj_kind="g0_max", rho_lo=rlo, rho_hi=rhi, compute_farkas=False)
                            _record_audit(audit, f"convG_beta_{pname}_gn{gn}", "LP", rb)
                            if rb["feasible"] and float(rb["primal_val"]) >= 0.99 * res["g0_max"]:
                                lo_b = mb
                            else:
                                hi_b = mb
                        bstar_v = 0.5 * (lo_b + hi_b)
                    conv_grid.append({"preset": pname, "quad_mult": qm, "lambda_pl": gn, "model": model, "beta_star_eta09_eps01": bstar_v, **res})
                    print(f"  [Conv Grid={pname} q={qm} {model} gn={gn}] g0max={res['g0_max']:.4f}, beta*={bstar_v}")

    # 4D. Aggregate global certification audit across Stage 1-4
    all_audit = list(audit)
    for st_file in ("stage1_sweeps.json", "stage2_bh_core.json", "stage3_islands_sdp.json"):
        p = _stage_path(st_file)
        if os.path.exists(p):
            all_audit.extend(_load_json(p).get("audit", []))

    lp_gaps = [a["rel_dual_gap"] for a in all_audit if a["kind"] == "LP"]
    sdp_gaps = [a["rel_dual_gap"] for a in all_audit if a["kind"] == "SDP"]
    all_gaps = lp_gaps + sdp_gaps
    all_res = [a["rel_eq_res"] for a in all_audit]
    sdp_eigs = [a["worst_psd_eig"] for a in all_audit if "worst_psd_eig" in a]
    n_viol_1e9 = sum(1 for g in all_gaps if g > 1e-9)

    global_summary = {
        "n_lp_solves": len(lp_gaps),
        "n_sdp_solves": len(sdp_gaps),
        "n_total_certified_solves": len(all_audit),
        "max_lp_dual_gap": max(lp_gaps) if lp_gaps else 0.0,
        "median_lp_dual_gap": float(np.median(lp_gaps)) if lp_gaps else 0.0,
        "max_sdp_dual_gap": max(sdp_gaps) if sdp_gaps else 0.0,
        "median_sdp_dual_gap": float(np.median(sdp_gaps)) if sdp_gaps else 0.0,
        "max_rel_dual_gap_overall": max(all_gaps) if all_gaps else 0.0,
        "max_rel_eq_res_overall": max(all_res) if all_res else 0.0,
        "worst_psd_eig_overall": min(sdp_eigs) if sdp_eigs else 0.0,
        "n_violations_1e9": n_viol_1e9,
    }
    assert n_viol_1e9 == 0, f"Dual gap certification violated in {n_viol_1e9} solves! max={global_summary['max_rel_dual_gap_overall']}"

    out = {
        "stage1c_tautology_ref": {"ratio": 0.963007, "g0": 0.0},
        "kappa_diag": kappa_diag,
        "vs_rel_pure_pole_err": float(vs_mp["rel_pure_pole_err"]),
        "vs_audit": vs_audit,
        "conv_R": conv_R,
        "conv_pmax": conv_pmax,
        "conv_grid": conv_grid,
        "audit": audit,
        "global_certification_summary": global_summary,
        "elapsed_s": time.time() - t0,
    }
    _save_json(_stage_path("stage4_controls.json"), out)
    append_decision(
        "Stage4_Controls_2c",
        "Run anti-tautology controls, 60-digit VS+GR containment, R/p_max/grid/quad convergence, and global <=1e-9 dual-gap audit",
        f"solves={global_summary['n_total_certified_solves']} (LP={global_summary['n_lp_solves']},SDP={global_summary['n_sdp_solves']}), max_gap={global_summary['max_rel_dual_gap_overall']:.2e}, worst_eig={global_summary['worst_psd_eig_overall']:.2e}, vs_pole_err={out['vs_rel_pure_pole_err']:.2e}, kappa4_ratio={kappa_diag['kappa4_pole_ratio']:.4f}, t={out['elapsed_s']:.1f}s",
        "COMPLETE_STAGE4_AUDIT_PASS",
        "Merge attack2_results.json and generate 4 publication figures",
    )
    print(
        f"=== Stage 4 DONE in {out['elapsed_s']:.1f}s | total_solves={global_summary['n_total_certified_solves']} | "
        f"max_gap={global_summary['max_rel_dual_gap_overall']:.2e} | violations={n_viol_1e9} ==="
    )
    return out


def merge_all() -> Dict[str, Any]:
    s1 = _load_json(_stage_path("stage1_sweeps.json"))
    s2 = _load_json(_stage_path("stage2_bh_core.json"))
    s3 = _load_json(_stage_path("stage3_islands_sdp.json"))
    s4 = _load_json(_stage_path("stage4_controls.json"))
    # Strip duplicate audit arrays from sub-stages in merged JSON, keeping full histogram values in audit_summary_vectors
    all_audit = s1.get("audit", []) + s2.get("audit", []) + s3.get("audit", []) + s4.get("audit", [])
    merged = {
        "meta": {
            "project": "fuzzy-null-cone-gravity",
            "attack": "Attack 2 — 4D Dynamical Finite-s Eikonal + Absorptive Black-Hole Core SDR Bootstrap",
            "G0_VS": G0_VS,
            "kappa_phase": 1.0,
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        },
        "stage1_sweeps": {k: v for k, v in s1.items() if k != "audit"},
        "stage2_bh_core": {k: v for k, v in s2.items() if k != "audit"},
        "stage3_islands_sdp": {k: v for k, v in s3.items() if k != "audit"},
        "stage4_controls": {k: v for k, v in s4.items() if k != "audit"},
        "audit_compact": {
            "lp_gaps": [a["rel_dual_gap"] for a in all_audit if a["kind"] == "LP"],
            "sdp_gaps": [a["rel_dual_gap"] for a in all_audit if a["kind"] == "SDP"],
            "lp_res": [a["rel_eq_res"] for a in all_audit if a["kind"] == "LP"],
            "sdp_res": [a["rel_eq_res"] for a in all_audit if a["kind"] == "SDP"],
            "sdp_eigs": [a["worst_psd_eig"] for a in all_audit if "worst_psd_eig" in a],
        },
    }
    out_p = _stage_path("attack2_results.json")
    _save_json(out_p, merged)
    print(f"=== Merged all stages -> {out_p} ({os.path.getsize(out_p) / 1024:.1f} KB) ===")
    return merged


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Attack 2 4D dynamical eikonal + BH core bootstrap campaign.")
    parser.add_argument("--stage", choices=["1", "2", "3", "4", "merge", "all"], default="all")
    args = parser.parse_args()
    if args.stage in ("1", "all"):
        run_stage1()
    if args.stage in ("2", "all"):
        run_stage2()
    if args.stage in ("3", "all"):
        run_stage3()
    if args.stage in ("4", "all"):
        run_stage4()
    if args.stage in ("merge", "all"):
        merge_all()


if __name__ == "__main__":
    main()
