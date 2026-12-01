#!/usr/bin/env python3
"""Experiment 1: Minimum Forced Spin Trajectory J_min(s), Regge Slope alpha_min,
Power-Law Exponents gamma in {0.5, 0.75, 1.0, 1.25, 1.5}, and Hard Spin Cutoffs J_max,grey.

Runs across BOTH:
  - Framework A (Attack 2): finite-s dynamical eikonal LP & 2x2 PSD SDP
      * ir_rs_plus_uv (r_min=0.84, p_ir=0.01 & p_ir=0.05 IR check, R=8, 10 LP + R=8 2x2 SDP)
      * ir_full_plus_uv (r_min=3.0 wide greyzone)
      * no-eikonal full_uv_free control (eik_model='none', exposing alpha_min ~ sqrt(G_N))
  - Framework B (Attack 4): non-projective 4D spinning LP & coupled 2x2 SOCP
      * Virasoro-Shapiro-compatible grids: vs64 (Jmax=64, Na=5,2), vs96 (Jmax=96, Na=6,3), vs_socp48 (Jmax=48, Na=5,2)
      * Standard high-resolution grids: lp48 (Jmax=48, Na=16,6), lp64 (Jmax=64, Na=20,8), socp32 (Jmax=32, Na=11,4)

Every feasible boundary logs primal-dual gap <= 1e-8; every infeasible boundary logs a verified non-NaN Farkas certificate.
"""

from __future__ import annotations

import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import common_moonshot1 as cm
import solvers_moonshot1 as sm


def _strip_heavy(info: Dict[str, Any]) -> Dict[str, Any]:
    drop = {"x", "rho", "y_orig", "c_func", "cols", "c_func_l2"}
    out = {}
    for k, v in info.items():
        if k in drop:
            continue
        if isinstance(v, dict):
            out[k] = _strip_heavy(v)
        else:
            out[k] = v
    return out


# ---------------------------------------------------------------------------
# Attack 2 Workers
# ---------------------------------------------------------------------------


def _a2_alpha_min_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    p_ir = float(task.get("p_ir", 0.01))
    basis = c2.build_smearing_basis(R=int(task["R"]), p_ir=p_ir, p_max=0.85)
    gn = float(task["G_N"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    j0 = float(task["j0"])
    use_sdp = bool(task.get("use_sdp", False))
    full_uv_free = bool(task.get("full_uv_free", False))

    sys_uv, _, vr1, vr2, geom = sm.build_attack2_system(
        ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
        s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16, full_uv_free=full_uv_free,
    )

    bm_free = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
    if use_sdp:
        r_free = sm.solve_attack2_sdp_general(ups, sys_uv, vr2, obj_kind="g0_max", rho_lo=bm_free["rho_lo"], rho_hi=bm_free["rho_hi"])
    else:
        r_free = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm_free["rho_lo"], rho_hi=bm_free["rho_hi"], compute_farkas=True)
    if not r_free["feasible"]:
        return {
            **task,
            "M_over_MPl_std": math.sqrt(gn),
            "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
            "unconstrained_feasible": False,
            "alpha_min_feas": None,
            "alpha_max_infeas": None,
            "farkas_unconstrained": _strip_heavy(r_free).get("farkas"),
        }

    def _run_alpha(alpha_v: float, cert_fk: bool) -> Tuple[bool, Dict[str, Any]]:
        env = sm.make_linear_regge_envelope(alpha_v, j0=j0)
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
        if use_sdp:
            r = sm.solve_attack2_sdp_general(
                ups, sys_uv, vr2, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"]
            )
        else:
            r = sm.solve_attack2_lp_general(
                ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk
            )
        info = _strip_heavy(r)
        info["n_grey_kept"] = bm["n_grey_kept"]
        info["n_bh_bins"] = bm["n_bh_bins"]
        return bool(r["feasible"]), info

    ok_zero, info_zero = _run_alpha(0.0, True)
    if ok_zero:
        return {
            **task,
            "M_over_MPl_std": math.sqrt(gn),
            "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
            "unconstrained_feasible": True,
            "status": "feasible_at_alpha_0",
            "alpha_min_feas": 0.0,
            "alpha_max_infeas": None,
            "alpha_bh_ref": 0.84 * gn,
            "feas_info": info_zero,
        }

    b_res = sm.bisect_monotone_threshold(
        lambda av: _run_alpha(av, False),
        x_lo=0.01,
        x_hi=4.0,
        feasible_at_low=False,
        log_mid=True,
        n_bisect=8 if use_sdp else 11,
        expand_hi_max=80.0,
        expand_lo_min=1e-4,
        certify_infeas_fn=lambda av: _run_alpha(av, True),
    )
    return {
        **task,
        "M_over_MPl_std": math.sqrt(gn),
        "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
        "unconstrained_feasible": True,
        "status": b_res["status"],
        "alpha_min_feas": b_res["x_feas"],
        "alpha_max_infeas": b_res["x_infeas"],
        "alpha_bh_ref": 0.84 * gn,
        "feas_info": b_res.get("feas_info"),
        "infeas_info": b_res.get("infeas_info"),
        "zero_slope_infeas": info_zero,
    }


def _a2_powerlaw_ceiling_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    basis = c2.build_smearing_basis(R=int(task["R"]), p_ir=0.01, p_max=0.85)
    gamma = float(task["gamma"])
    c_gamma = float(task["c_gamma"])
    j0 = float(task["j0"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    full_uv_free = bool(task.get("full_uv_free", False))
    env = sm.make_power_law_envelope(c_gamma, gamma, j0=j0)

    def _run_gn(gn: float, cert_fk: bool) -> Tuple[bool, Dict[str, Any]]:
        sys_uv, _, vr1, _, geom = sm.build_attack2_system(
            ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
            s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16, full_uv_free=full_uv_free,
        )
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
        r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
        info = _strip_heavy(r)
        info["n_grey_kept"] = bm["n_grey_kept"]
        return bool(r["feasible"]), info

    b_res = sm.bisect_monotone_threshold(
        lambda g: _run_gn(g, False), x_lo=0.002, x_hi=2.0, feasible_at_low=True, log_mid=True,
        n_bisect=11, expand_hi_max=32.0, expand_lo_min=1e-5, certify_infeas_fn=lambda g: _run_gn(g, True),
    )
    gn_f = b_res["x_feas"]
    return {
        **task,
        "status": b_res["status"],
        "gn_max_feas": gn_f,
        "gn_min_infeas": b_res["x_infeas"],
        "M_over_MPl_std_max": math.sqrt(gn_f) if gn_f is not None else 0.0,
        "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gn_f) if gn_f is not None else 0.0,
        "feas_info": b_res.get("feas_info"),
        "infeas_info": b_res.get("infeas_info"),
    }


def _a2_powerlaw_cmin_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    basis = c2.build_smearing_basis(R=int(task["R"]), p_ir=0.01, p_max=0.85)
    gn = float(task["G_N"])
    gamma = float(task["gamma"])
    j0 = float(task["j0"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    full_uv_free = bool(task.get("full_uv_free", False))

    sys_uv, _, vr1, _, geom = sm.build_attack2_system(
        ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
        s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16, full_uv_free=full_uv_free,
    )

    def _run_c(cv: float, cert_fk: bool) -> Tuple[bool, Dict[str, Any]]:
        env = sm.make_power_law_envelope(cv, gamma, j0=j0)
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
        r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
        return bool(r["feasible"]), _strip_heavy(r)

    b_res = sm.bisect_monotone_threshold(
        lambda cv: _run_c(cv, False), x_lo=0.05, x_hi=10.0, feasible_at_low=False, log_mid=True,
        n_bisect=11, expand_hi_max=500.0, expand_lo_min=1e-4, certify_infeas_fn=lambda cv: _run_c(cv, True),
    )
    return {
        **task,
        "M_over_MPl_std": math.sqrt(gn),
        "status": b_res["status"],
        "c_gamma_min_feas": b_res["x_feas"],
        "c_gamma_max_infeas": b_res["x_infeas"],
        "feas_info": b_res.get("feas_info"),
        "infeas_info": b_res.get("infeas_info"),
    }


def _a2_hard_spin_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    basis = c2.build_smearing_basis(R=int(task["R"]), p_ir=0.01, p_max=0.85)
    j_cut = int(task["j_max_grey"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    full_uv_free = bool(task.get("full_uv_free", False))
    env = sm.make_hard_spin_envelope(j_cut)

    gn_probes = [0.001, 0.01, 0.04, 0.10, 0.25, 0.50, 0.90, 1.50, 4.0]
    probes = []
    feas_gns = []
    for gn in gn_probes:
        sys_uv, _, vr1, _, geom = sm.build_attack2_system(
            ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
            s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16, full_uv_free=full_uv_free,
        )
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
        r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=(gn in (0.01, 0.10, 1.50)))
        info = _strip_heavy(r)
        probes.append({
            "G_N": gn, "M_over_MPl_std": math.sqrt(gn), "feasible": bool(r["feasible"]),
            "g0_max": info.get("g0_val"), "n_grey_kept": bm["n_grey_kept"], "farkas": info.get("farkas"),
        })
        if r["feasible"]:
            feas_gns.append(gn)

    ceil_res = None
    if feas_gns:
        gn_lo = max(feas_gns)
        above_inf = [p["G_N"] for p in probes if (not p["feasible"]) and p["G_N"] > gn_lo]
        gn_hi = min(above_inf) if above_inf else gn_lo * 4.0

        def _run_gn(gn: float, cert_fk: bool):
            sys_uv, _, vr1, _, geom = sm.build_attack2_system(
                ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
                s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16, full_uv_free=full_uv_free,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        ceil_res = sm.bisect_monotone_threshold(
            lambda g: _run_gn(g, False), gn_lo, gn_hi, feasible_at_low=True, log_mid=True, n_bisect=10,
            expand_hi_max=32.0, certify_infeas_fn=lambda g: _run_gn(g, True),
        )

    return {
        **task,
        "any_feasible": bool(len(feas_gns) > 0),
        "gn_max_feas": ceil_res["x_feas"] if ceil_res and ceil_res["x_feas"] is not None else None,
        "M_over_MPl_std_max": math.sqrt(ceil_res["x_feas"]) if ceil_res and ceil_res["x_feas"] is not None else 0.0,
        "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * ceil_res["x_feas"]) if ceil_res and ceil_res["x_feas"] is not None else 0.0,
        "ceil_status": ceil_res["status"] if ceil_res else "all_infeasible",
        "ceil_infeas": ceil_res.get("infeas_info") if ceil_res else None,
        "probes": probes,
    }


# ---------------------------------------------------------------------------
# Attack 4 Workers (VS-compatible + Standard high-resolution grids)
# ---------------------------------------------------------------------------


def _build_a4_sys(ups: Dict[str, Any], cfg_key: str) -> Any:
    g4 = ups["g4"]
    specs = {
        "vs64": g4.SamplingConfig(Jmax=64, Na_low=5, Na_mid=2, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        "vs96": g4.SamplingConfig(Jmax=96, Na_low=6, Na_mid=3, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        "vs_socp48": g4.SamplingConfig(
            Jmax=48, Na_low=5, Na_mid=2, Nmu=140, Na_high=0, min_j0_m2=1.0,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"), mode="coupled_socp", nonproj=True,
        ),
        "lp48": g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        "lp64": g4.SamplingConfig(Jmax=64, Na_low=20, Na_mid=8, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        "socp32": g4.SamplingConfig(
            Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"), mode="coupled_socp", nonproj=True,
        ),
    }
    return g4.build_4d_system(specs[cfg_key])


def _a4_alpha_min_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    cfg_key = task["cfg_key"]
    sys_obj = _build_a4_sys(ups, cfg_key)
    use_socp = "socp" in cfg_key
    j0 = float(task["j0"])

    rows = []
    for k2 in task["k2_list"]:
        def _run_a(av: float, cert_fk: bool):
            env = sm.make_linear_regge_envelope(av, j0=j0)
            if use_socp:
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env)
            else:
                r = sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b_res = sm.bisect_monotone_threshold(
            lambda av: _run_a(av, False), x_lo=0.05, x_hi=6.0, feasible_at_low=False, log_mid=True,
            n_bisect=11, expand_hi_max=80.0, expand_lo_min=1e-3, certify_infeas_fn=lambda av: _run_a(av, True),
        )
        rows.append({
            "cfg_key": cfg_key, "j0": j0, "k2": float(k2),
            "M_over_MPl_red": math.sqrt(k2), "M_over_MPl_std": math.sqrt(k2 / (8.0 * math.pi)),
            "alpha_bh_ref": 0.84 * k2 / (8.0 * math.pi),
            "status": b_res["status"], "alpha_min_feas": b_res["x_feas"], "alpha_max_infeas": b_res["x_infeas"],
            "feas_info": b_res.get("feas_info"), "infeas_info": b_res.get("infeas_info"),
        })
    return {"cfg_key": cfg_key, "j0": j0, "rows": rows}


def _a4_powerlaw_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    cfg_key = task["cfg_key"]
    sys_obj = _build_a4_sys(ups, cfg_key)
    use_socp = "socp" in cfg_key
    gamma = float(task["gamma"])
    j0 = float(task["j0"])

    k2_ceil_by_c = {}
    for c_val in task["c_vals_for_ceiling"]:
        env = sm.make_power_law_envelope(c_val, gamma, j0=j0)

        def _run_k2(kv: float, cert_fk: bool):
            if use_socp:
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env)
            else:
                r = sm.solve_attack4_lp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b_k2 = sm.bisect_monotone_threshold(
            lambda kv: _run_k2(kv, False), 0.05, 12.0, feasible_at_low=True, log_mid=False,
            n_bisect=11, expand_lo_min=1e-4, certify_infeas_fn=lambda kv: _run_k2(kv, True),
        )
        k2f = b_k2["x_feas"]
        k2_ceil_by_c[str(c_val)] = {
            "c_gamma": float(c_val), "status": b_k2["status"],
            "k2_max_feas": k2f, "k2_min_infeas": b_k2["x_infeas"],
            "M_over_MPl_red_max": math.sqrt(k2f) if k2f is not None else 0.0,
            "M_over_MPl_std_max": math.sqrt(k2f / (8.0 * math.pi)) if k2f is not None else 0.0,
            "feas_info": b_k2.get("feas_info"), "infeas_info": b_k2.get("infeas_info"),
        }

    cmin_by_k2 = {}
    for k2 in task["k2_vals_for_cmin"]:
        def _run_c(cv: float, cert_fk: bool):
            env = sm.make_power_law_envelope(cv, gamma, j0=j0)
            if use_socp:
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env)
            else:
                r = sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b_c = sm.bisect_monotone_threshold(
            lambda cv: _run_c(cv, False), 0.05, 10.0, feasible_at_low=False, log_mid=True,
            n_bisect=11, expand_hi_max=400.0, expand_lo_min=1e-3, certify_infeas_fn=lambda cv: _run_c(cv, True),
        )
        cmin_by_k2[str(k2)] = {
            "k2": float(k2), "M_over_MPl_red": math.sqrt(k2),
            "status": b_c["status"], "c_gamma_min_feas": b_c["x_feas"], "c_gamma_max_infeas": b_c["x_infeas"],
            "feas_info": b_c.get("feas_info"), "infeas_info": b_c.get("infeas_info"),
        }

    return {"cfg_key": cfg_key, "gamma": gamma, "j0": j0, "k2_ceil_by_c": k2_ceil_by_c, "cmin_by_k2": cmin_by_k2}


def _a4_hard_spin_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    cfg_key = task["cfg_key"]
    sys_obj = _build_a4_sys(ups, cfg_key)
    use_socp = "socp" in cfg_key

    rows = []
    for j_cut in task["j_cuts"]:
        env = sm.make_hard_spin_envelope(j_cut)
        probes = []
        feas_k2 = []
        for k2 in [0.01, 0.1, 0.5, 1.0, 2.0, 4.0, 6.0]:
            if use_socp:
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env)
            else:
                r = sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=(k2 in (0.1, 1.0, 4.0)))
            info = _strip_heavy(r)
            probes.append({"k2": k2, "feasible": bool(r["feasible"]), "g4_max": info["eft"]["g4"] if r["feasible"] else None, "farkas": info.get("farkas")})
            if r["feasible"]:
                feas_k2.append(k2)

        ceil_res = None
        if feas_k2:
            def _run_k2(kv: float, cert_fk: bool):
                if use_socp:
                    r = sm.solve_attack4_socp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env)
                else:
                    r = sm.solve_attack4_lp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
                return bool(r["feasible"]), _strip_heavy(r)

            ceil_res = sm.bisect_monotone_threshold(
                lambda kv: _run_k2(kv, False), max(feas_k2), 12.0, feasible_at_low=True, log_mid=False,
                n_bisect=11, certify_infeas_fn=lambda kv: _run_k2(kv, True),
            )

        k2f = ceil_res["x_feas"] if ceil_res else None
        rows.append({
            "cfg_key": cfg_key, "j_max_grey": int(j_cut), "any_feasible": bool(len(feas_k2) > 0),
            "k2_max_feas": k2f,
            "M_over_MPl_red_max": math.sqrt(k2f) if k2f is not None else 0.0,
            "M_over_MPl_std_max": math.sqrt(k2f / (8.0 * math.pi)) if k2f is not None else 0.0,
            "ceil_infeas": ceil_res.get("infeas_info") if ceil_res else None,
            "probes": probes,
        })
    return {"cfg_key": cfg_key, "rows": rows}


def main() -> None:
    cm.ensure_out_dirs()
    t0 = time.time()
    n_workers = min(14, max(2, (os.cpu_count() or 4) - 2))
    print(f"=== [Experiment 1] Spin Trajectories, Power Laws, and Hard Spin Cutoffs ({n_workers} CPU workers) ===", flush=True)

    # 1A. Attack 2 Linear Regge alpha_min(G_N)
    a2_alpha_tasks: List[Dict[str, Any]] = []
    for j0 in (2.0, 4.0):
        for gn in (0.002, 0.01, 0.04, 0.09, 0.16, 0.25, 0.36, 0.49, 0.64, 0.81):
            a2_alpha_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "j0": j0, "use_sdp": False})
    # No-eikonal full_uv_free control (exposing clean alpha_min ~ sqrt(G_N) law crossing VS alpha=2!)
    for gn in (1e-4, 1e-3, 5e-3, 0.01, 0.04, 0.09, 0.16, 0.36):
        a2_alpha_tasks.append({"R": 8, "G_N": gn, "eik_model": "none", "r_min": 0.84, "j0": 2.0, "use_sdp": False, "full_uv_free": True})
    # Wide greyzone r_min=3.0 ir_full_plus_uv across sub- & super-Planckian G_N
    for gn in (0.01, 0.04, 0.16, 0.36, 0.64, 1.0, 2.25, 4.0):
        a2_alpha_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_full_plus_uv", "r_min": 3.0, "j0": 2.0, "use_sdp": False})
    # p_ir sensitivity check (p_ir=0.05) on ir_rs_plus_uv
    for gn in (0.01, 0.05, 0.16, 0.49):
        a2_alpha_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "j0": 2.0, "p_ir": 0.05, "use_sdp": False})
    # R=10 convergence & R=8 2x2 PSD SDP parity
    for gn in (0.01, 0.04, 0.16, 0.36, 0.49, 0.64):
        a2_alpha_tasks.append({"R": 10, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "j0": 2.0, "use_sdp": False})
    for gn in (0.04, 0.16, 0.36, 0.64):
        a2_alpha_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "j0": 2.0, "use_sdp": True})

    # 1B. Attack 2 Power-Law Ceilings & c_gamma_min
    gammas = [0.5, 0.75, 1.0, 1.25, 1.5]
    a2_pl_ceil_tasks: List[Dict[str, Any]] = []
    for emod, rmin, fuv in (("ir_rs_plus_uv", 0.84, False), ("ir_full_plus_uv", 3.0, False), ("none", 0.84, True)):
        for gam in gammas:
            for c_g in (1.0, 2.0):
                a2_pl_ceil_tasks.append({"R": 8, "gamma": gam, "c_gamma": c_g, "j0": 2.0, "eik_model": emod, "r_min": rmin, "full_uv_free": fuv})
    a2_pl_cmin_tasks: List[Dict[str, Any]] = []
    for gam in gammas:
        for gn in (0.04, 0.16, 0.36, 0.64):
            a2_pl_cmin_tasks.append({"R": 8, "G_N": gn, "gamma": gam, "j0": 2.0, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for gn in (0.005, 0.05, 0.16):
            a2_pl_cmin_tasks.append({"R": 8, "G_N": gn, "gamma": gam, "j0": 2.0, "eik_model": "none", "r_min": 0.84, "full_uv_free": True})

    # 1C. Attack 2 Hard Spin Cutoffs
    j_cuts = [0, 2, 4, 6, 8, 12, 16, 24]
    a2_hard_tasks: List[Dict[str, Any]] = []
    for emod, rmin, fuv in (("ir_rs_plus_uv", 0.84, False), ("ir_full_plus_uv", 3.0, False), ("none", 0.84, True), ("uv_only", 0.84, False)):
        for jc in j_cuts:
            a2_hard_tasks.append({"R": 8, "j_max_grey": jc, "eik_model": emod, "r_min": rmin, "full_uv_free": fuv})

    # 1D. Attack 4 (VS-compatible vs64, vs96, vs_socp48 + high-res lp48, lp64, socp32)
    k2_vs = [0.01, 0.10, 0.25, 0.50, 1.0, 2.0, 3.5, 5.0, 6.5, 7.5]
    k2_hi = [0.05, 0.25, 1.0, 2.0, 4.0, 6.0, 6.8]
    a4_alpha_tasks = [
        {"cfg_key": "vs64", "j0": 2.0, "k2_list": k2_vs},
        {"cfg_key": "vs64", "j0": 4.0, "k2_list": k2_vs},
        {"cfg_key": "vs96", "j0": 2.0, "k2_list": k2_vs},
        {"cfg_key": "vs_socp48", "j0": 2.0, "k2_list": [0.05, 0.5, 1.0, 2.0, 4.0, 6.0]},
        {"cfg_key": "lp48", "j0": 2.0, "k2_list": k2_hi},
        {"cfg_key": "lp64", "j0": 2.0, "k2_list": [0.1, 1.0, 4.0, 6.5]},
        {"cfg_key": "socp32", "j0": 2.0, "k2_list": [0.25, 1.0, 4.0, 6.0]},
    ]
    a4_pl_tasks = []
    for ck in ("vs64", "vs96", "lp48"):
        for gam in gammas:
            a4_pl_tasks.append({
                "cfg_key": ck, "gamma": gam, "j0": 2.0,
                "c_vals_for_ceiling": [1.0, 2.0, 4.0],
                "k2_vals_for_cmin": [0.05, 0.5, 1.0, 3.0, 6.0],
            })
    a4_hard_tasks = [
        {"cfg_key": "vs64", "j_cuts": [2, 4, 6, 8, 12, 16, 24]},
        {"cfg_key": "vs96", "j_cuts": [2, 4, 6, 8, 12, 16, 24]},
        {"cfg_key": "vs_socp48", "j_cuts": [4, 8, 12, 16, 24]},
        {"cfg_key": "lp48", "j_cuts": [2, 4, 6, 8, 12, 16, 24]},
        {"cfg_key": "lp64", "j_cuts": [4, 8, 12, 16, 24]},
    ]

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        print(f"  [1/6] Running {len(a2_alpha_tasks)} Attack 2 linear-Regge tasks...", flush=True)
        a2_alpha_res = list(ex.map(_a2_alpha_min_worker, a2_alpha_tasks))
        print(f"  [2/6] Done ({time.time()-t0:.1f}s). Running {len(a2_pl_ceil_tasks)+len(a2_pl_cmin_tasks)} Attack 2 power-law tasks...", flush=True)
        a2_pl_ceil_res = list(ex.map(_a2_powerlaw_ceiling_worker, a2_pl_ceil_tasks))
        a2_pl_cmin_res = list(ex.map(_a2_powerlaw_cmin_worker, a2_pl_cmin_tasks))
        print(f"  [3/6] Done ({time.time()-t0:.1f}s). Running {len(a2_hard_tasks)} Attack 2 hard-spin tasks...", flush=True)
        a2_hard_res = list(ex.map(_a2_hard_spin_worker, a2_hard_tasks))
        print(f"  [4/6] Done ({time.time()-t0:.1f}s). Running Attack 4 linear-Regge tasks...", flush=True)
        a4_alpha_res = list(ex.map(_a4_alpha_min_worker, a4_alpha_tasks))
        print(f"  [5/6] Done ({time.time()-t0:.1f}s). Running Attack 4 power-law tasks...", flush=True)
        a4_pl_res = list(ex.map(_a4_powerlaw_worker, a4_pl_tasks))
        print(f"  [6/6] Done ({time.time()-t0:.1f}s). Running Attack 4 hard-spin tasks...", flush=True)
        a4_hard_res = list(ex.map(_a4_hard_spin_worker, a4_hard_tasks))

    # Print crisp summaries
    print("\n=== [Exp 1 Key Results] ===", flush=True)
    print("Attack 2 none (full_uv_free, R=8, j0=2) alpha_min vs M/MPl_std:")
    for r in a2_alpha_res:
        if r.get("full_uv_free") and r["eik_model"] == "none":
            print(f"  M/MPl_std={r['M_over_MPl_std']:.4f}: alpha_min={r['alpha_min_feas']}")
    print("Attack 2 ir_rs_plus_uv (R=8, r_min=0.84, j0=2) alpha_min vs M/MPl_std:")
    for r in a2_alpha_res:
        if r["R"] == 8 and r["eik_model"] == "ir_rs_plus_uv" and r["j0"] == 2.0 and not r["use_sdp"] and r.get("p_ir", 0.01) == 0.01:
            print(f"  M/MPl_std={r['M_over_MPl_std']:.3f}: alpha_min={r['alpha_min_feas']}, alpha_BH={r['alpha_bh_ref']:.4f}")
    print("Attack 4 vs64 (Jmax=64, Na=5,2) & vs96 (Jmax=96, Na=6,3) alpha_min vs k2:")
    for ck in ("vs64", "vs96"):
        block = next(x for x in a4_alpha_res if x["cfg_key"] == ck and x["j0"] == 2.0)
        vals = ", ".join(f"k2={row['k2']}:{row['alpha_min_feas']:.2f}" for row in block["rows"] if row["alpha_min_feas"] is not None)
        print(f"  {ck}: {vals}")
    print("Attack 4 vs64 Hard Spin Cutoff J_max,grey:")
    for row in next(x for x in a4_hard_res if x["cfg_key"] == "vs64")["rows"]:
        print(f"  J_max,grey={row['j_max_grey']:2d}: any_feas={row['any_feasible']}, M/MPl_red_max={row['M_over_MPl_red_max']:.4f}")

    payload = {
        "meta": {"timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "elapsed_sec": round(time.time() - t0, 2)},
        "attack2_linear_regge": a2_alpha_res,
        "attack2_powerlaw_ceilings": a2_pl_ceil_res,
        "attack2_powerlaw_cmin": a2_pl_cmin_res,
        "attack2_hard_spin": a2_hard_res,
        "attack4_linear_regge": a4_alpha_res,
        "attack4_powerlaw": a4_pl_res,
        "attack4_hard_spin": a4_hard_res,
    }
    out_p = cm.save_json("exp1_spin_trajectories.json", payload)
    cm.append_decision(
        "exp1_spin_trajectories",
        "Complete Experiment 1 spin trajectory, power-law, and hard-spin sweeps across Attack 2 & Attack 4 (VS-compatible + high-res)",
        "Column-sliced LP/SOCP solvers + fast bisection with final Farkas certification after isolating finite-Jmax vs Na_low truncation law.",
        f"{out_p}",
        f"Completed in {payload['meta']['elapsed_sec']}s",
    )
    print(f"Saved Experiment 1 to {out_p} in {payload['meta']['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
