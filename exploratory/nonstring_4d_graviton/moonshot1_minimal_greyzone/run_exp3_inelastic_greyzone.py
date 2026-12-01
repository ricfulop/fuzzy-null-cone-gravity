#!/usr/bin/env python3
"""Experiment 3: Broad / Strongly Coupled Inelastic Greyzone Test (rho_max < 2).

Tests whether a purely absorptive / maximally inelastic greyzone (rho_max = 1.0, zero elastic reflectivity)
is feasible or Farkas-infeasible across both Attack 2 (LP & 2x2 SDP) and Attack 4 (LP48, LP64 & 2x2 SOCP),
under BOTH:
  - greyzone-only cap (BH disk stays [1-delta_BH, 1+delta_BH]) and global non-reflective cap (cap_bh_too=True)
  - 2x2 PSD box_psd (0 <= P_J <= rho_max I_2) AND diag_cap_unitarity_circle (|rho_mix| <= sqrt(rho(2-rho)))

Maps exact Farkas-certified M_new(rho_max)/M_Pl ceilings AND full (g0, a3) / (g4, |g3|) EFT islands across
rho_max in {0.5, 0.75, 1.0, 1.05, 1.1, 1.25, 1.5, 1.75, 2.0}.
"""

from __future__ import annotations

import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import numpy as np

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


def _a2_inelastic_ceiling_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    R = int(task["R"])
    rho_max = float(task["rho_max"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    cap_bh_too = bool(task["cap_bh_too"])
    use_sdp = bool(task.get("use_sdp", False))
    inelastic_mode = str(task.get("inelastic_mode", "box_psd"))

    basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85)

    def _run_gn(gn: float, cert_fk: bool) -> Tuple[bool, Dict[str, Any]]:
        sys_uv, _, vr1, vr2, geom = sm.build_attack2_system(
            ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20,
            eik_model=eik_model, s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
        )
        bm = sm.build_attack2_bounds_and_masks(
            sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0,
            rho_max_grey=rho_max, cap_bh_too=cap_bh_too,
        )
        if use_sdp:
            r = sm.solve_attack2_sdp_general(
                ups, sys_uv, vr2, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"],
                bh_mask=bm["bh_mask"], inelastic_mode=inelastic_mode,
            )
        else:
            r = sm.solve_attack2_lp_general(
                ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"],
                compute_farkas=cert_fk,
            )
        return bool(r["feasible"]), _strip_heavy(r)

    b_res = sm.bisect_monotone_threshold(
        lambda g: _run_gn(g, False), x_lo=0.005, x_hi=2.0, feasible_at_low=True, log_mid=True,
        n_bisect=9 if use_sdp else 11, expand_hi_max=32.0, expand_lo_min=1e-4,
        certify_infeas_fn=lambda g: _run_gn(g, True),
    )
    gn_f = b_res["x_feas"]
    gn_i = b_res["x_infeas"]
    return {
        **task,
        "status": b_res["status"],
        "gn_max_feas": gn_f,
        "gn_min_infeas": gn_i,
        "M_over_MPl_std_max": math.sqrt(gn_f) if gn_f is not None else 0.0,
        "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gn_f) if gn_f is not None else 0.0,
        "feas_info": b_res.get("feas_info"),
        "infeas_info": b_res.get("infeas_info"),
    }


def _a2_inelastic_island_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    gn = float(task["G_N"])
    rho_max = float(task["rho_max"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    cap_bh_too = bool(task["cap_bh_too"])
    inelastic_mode = str(task.get("inelastic_mode", "box_psd"))

    basis = c2.build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    sys_uv, _, vr1, vr2, geom = sm.build_attack2_system(
        ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20,
        eik_model=eik_model, s_grid_max=320.0, n_s_main=65, n_s_tail=15, j_disc_cap=64, b_bins_per_s=16,
    )
    bm = sm.build_attack2_bounds_and_masks(
        sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0,
        rho_max_grey=rho_max, cap_bh_too=cap_bh_too,
    )

    lp_gmax = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
    if not lp_gmax["feasible"]:
        return {**task, "M_over_MPl_std": math.sqrt(gn), "feasible": False, "farkas": _strip_heavy(lp_gmax).get("farkas")}

    lp_gmin = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
    lp_a3sq = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="a3sq_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])

    # Trace 8-point (|a3|, [g0_min, g0_max]) island curve via LP!
    a3sq_m = float(lp_a3sq["a3sq_val"])
    curve_pts = []
    for frac in (0.0, 0.25, 0.50, 0.70, 0.85, 0.95, 0.99):
        a3_sq_fix = (frac ** 2) * a3sq_m
        r_hi = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max_at_a3sq", fixed_a3sq=a3_sq_fix, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
        r_lo = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min_at_a3sq", fixed_a3sq=a3_sq_fix, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
        if r_hi["feasible"] and r_lo["feasible"]:
            curve_pts.append({
                "a3_abs": math.sqrt(a3_sq_fix),
                "a3sq": a3_sq_fix,
                "g0_min": float(r_lo["g0_val"]),
                "g0_max": float(r_hi["g0_val"]),
            })

    # Also 2x2 SDP g0_max & a3_max_lin (both box_psd and diag_cap_unitarity_circle if requested)
    sdp_gmax = sm.solve_attack2_sdp_general(
        ups, sys_uv, vr2, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"],
        bh_mask=bm["bh_mask"], inelastic_mode=inelastic_mode,
    )
    sdp_a3 = sm.solve_attack2_sdp_general(
        ups, sys_uv, vr2, obj_kind="a3_max_lin", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"],
        bh_mask=bm["bh_mask"], inelastic_mode=inelastic_mode,
    )

    return {
        **task,
        "M_over_MPl_std": math.sqrt(gn),
        "feasible": True,
        "lp_g0_min": float(lp_gmin["g0_val"]),
        "lp_g0_max": float(lp_gmax["g0_val"]),
        "lp_a3sq_max": a3sq_m,
        "lp_a3_abs_max": math.sqrt(max(0.0, a3sq_m)),
        "lp_gap": float(lp_gmax["rel_dual_gap"]),
        "sdp_feasible": bool(sdp_gmax["feasible"]),
        "sdp_g0_max": float(sdp_gmax["g0_val"]) if sdp_gmax["feasible"] else None,
        "sdp_a3_lin_max": float(sdp_a3["a3_val"]) if sdp_a3["feasible"] else None,
        "sdp_gap": float(sdp_gmax["rel_dual_gap"]) if sdp_gmax["feasible"] else None,
        "sdp_worst_psd_eig": float(sdp_gmax["worst_psd_eig"]) if sdp_gmax["feasible"] else None,
        "sdp_worst_circle_viol": float(sdp_gmax.get("worst_circle_viol", 0.0)) if sdp_gmax["feasible"] else None,
        "island_curve_lp": curve_pts,
    }


def _a4_inelastic_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    g4 = ups["g4"]
    cfg_key = task["cfg_key"]
    if cfg_key == "lp48":
        cfg = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    elif cfg_key == "lp64":
        cfg = g4.SamplingConfig(Jmax=64, Na_low=20, Na_mid=8, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    elif cfg_key == "socp32":
        cfg = g4.SamplingConfig(
            Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
            mode="coupled_socp", nonproj=True,
        )
    else:
        raise ValueError(f"Unknown cfg_key={cfg_key}")

    sys_obj = g4.build_4d_system(cfg)
    use_socp = cfg_key.startswith("socp")
    rho_max = float(task["rho_max"])
    cap_bh_too = bool(task["cap_bh_too"])
    inelastic_mode = str(task.get("inelastic_mode", "box_psd"))
    beta_v = task["beta"]
    c_bh_v = task["c_BH"]

    def _run_k2(kv: float, cert_fk: bool):
        if use_socp:
            r = sm.solve_attack4_socp_general(
                sys_obj, "g4_max", kv, beta=beta_v, c_BH=c_bh_v,
                rho_max_grey=rho_max, cap_bh_too=cap_bh_too, inelastic_mode=inelastic_mode,
            )
        else:
            r = sm.solve_attack4_lp_general(
                sys_obj, "g4_max", kv, beta=beta_v, c_BH=c_bh_v,
                rho_max_grey=rho_max, cap_bh_too=cap_bh_too, compute_farkas=cert_fk,
            )
        return bool(r["feasible"]), _strip_heavy(r)

    b_k2 = sm.bisect_monotone_threshold(
        lambda kv: _run_k2(kv, False), 0.05, 10.0, feasible_at_low=True, log_mid=False, n_bisect=12,
        expand_lo_min=1e-4, certify_infeas_fn=lambda kv: _run_k2(kv, True),
    )

    # Island probes at fixed k2 in {1.0, 2.5, 3.4}
    islands = {}
    for kv in task.get("island_k2s", []):
        if use_socp:
            rg_max = sm.solve_attack4_socp_general(sys_obj, "g4_max", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too, inelastic_mode=inelastic_mode)
            rg_min = sm.solve_attack4_socp_general(sys_obj, "g4_min", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too, inelastic_mode=inelastic_mode)
            rq_max = sm.solve_attack4_socp_general(sys_obj, "q3_max", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too, inelastic_mode=inelastic_mode)
        else:
            rg_max = sm.solve_attack4_lp_general(sys_obj, "g4_max", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too)
            rg_min = sm.solve_attack4_lp_general(sys_obj, "g4_min", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too)
            rq_max = sm.solve_attack4_lp_general(sys_obj, "q3_max", kv, beta=beta_v, c_BH=c_bh_v, rho_max_grey=rho_max, cap_bh_too=cap_bh_too)
        islands[str(kv)] = {
            "feasible": bool(rg_max["feasible"]),
            "g4_min": float(rg_min["eft"]["g4"]) if rg_min["feasible"] else None,
            "g4_max": float(rg_max["eft"]["g4"]) if rg_max["feasible"] else None,
            "g0_equiv_max": float(rg_max["eft"]["g4"] / kv) if rg_max["feasible"] else None,
            "g3_abs_max": float(rq_max["g3_abs"]) if rq_max["feasible"] else None,
            "gap": float(rg_max["rel_dual_gap"]) if rg_max["feasible"] else None,
            "farkas": rg_max.get("farkas") if not rg_max["feasible"] else None,
        }

    k2_f = b_k2["x_feas"]
    return {
        **task,
        "status": b_k2["status"],
        "k2_max_feas": k2_f,
        "k2_min_infeas": b_k2["x_infeas"],
        "M_over_MPl_red_max": math.sqrt(k2_f) if k2_f is not None else 0.0,
        "M_over_MPl_std_max": math.sqrt(k2_f / (8.0 * math.pi)) if k2_f is not None else 0.0,
        "feas_info": b_k2.get("feas_info"),
        "infeas_info": b_k2.get("infeas_info"),
        "islands": islands,
    }


def main() -> None:
    cm.ensure_out_dirs()
    t0 = time.time()
    n_workers = min(14, max(2, (os.cpu_count() or 4) - 2))
    print(f"=== [Experiment 3] Broad / Strongly Coupled Inelastic Greyzone Sweep ({n_workers} CPU workers) ===", flush=True)

    rho_grid = [0.50, 0.75, 1.00, 1.05, 1.10, 1.25, 1.50, 1.75, 2.00]
    rho_sdp_grid = [1.00, 1.10, 1.25, 1.50, 2.00]

    # 3A. Attack 2 Ceilings vs rho_max
    a2_ceil_tasks: List[Dict[str, Any]] = []
    # Main physical ir_rs_plus_uv (r_min=0.84): grey-only cap & global cap (R=8 LP, R=10 LP, R=8 SDP both modes)
    for rm in rho_grid:
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "use_sdp": False})
        if rm >= 1.0:
            a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": True, "use_sdp": False})
    for rm in rho_sdp_grid:
        a2_ceil_tasks.append({"R": 10, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "use_sdp": False})
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "use_sdp": True, "inelastic_mode": "box_psd"})
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "use_sdp": True, "inelastic_mode": "diag_cap_unitarity_circle"})
    # Critical test: does rho_max = 1.0 kill the ir_full_plus_uv r_min=3.0 super-Planckian loophole? And ir_full r_min=0.84 + uv_only!
    for rm in rho_sdp_grid:
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_full_plus_uv", "r_min": 3.0, "cap_bh_too": False, "use_sdp": False})
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "ir_full_plus_uv", "r_min": 0.84, "cap_bh_too": False, "use_sdp": False})
        a2_ceil_tasks.append({"R": 8, "rho_max": rm, "eik_model": "uv_only", "r_min": 0.84, "cap_bh_too": False, "use_sdp": False})

    # 3B. Attack 2 (g0, a3) Islands vs rho_max at G_N in {0.04, 0.10, 0.25}
    a2_isl_tasks: List[Dict[str, Any]] = []
    for gn in (0.04, 0.10, 0.25):
        for rm in rho_sdp_grid:
            a2_isl_tasks.append({"G_N": gn, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "inelastic_mode": "box_psd"})
            if rm in (1.00, 1.25):
                a2_isl_tasks.append({"G_N": gn, "rho_max": rm, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "cap_bh_too": False, "inelastic_mode": "diag_cap_unitarity_circle"})

    # 3C. Attack 4 Ceilings & (g4, |g3|) Islands vs rho_max (LP48 BH & no-BH, LP64 BH, SOCP32 both modes)
    a4_tasks: List[Dict[str, Any]] = []
    for rm in [0.75, 1.00, 1.05, 1.10, 1.25, 1.50, 1.75, 2.00]:
        a4_tasks.append({"cfg_key": "lp48", "rho_max": rm, "beta": 0.84, "c_BH": 0.5, "cap_bh_too": False, "island_k2s": [1.0, 2.5, 3.4]})
        if rm >= 1.0:
            a4_tasks.append({"cfg_key": "lp48", "rho_max": rm, "beta": 0.84, "c_BH": 0.5, "cap_bh_too": True, "island_k2s": [1.0, 2.5]})
    for rm in rho_sdp_grid:
        a4_tasks.append({"cfg_key": "lp48", "rho_max": rm, "beta": None, "c_BH": None, "cap_bh_too": False, "island_k2s": [1.0]})
        a4_tasks.append({"cfg_key": "lp64", "rho_max": rm, "beta": 0.84, "c_BH": 0.5, "cap_bh_too": False, "island_k2s": [1.0, 3.4]})
        a4_tasks.append({"cfg_key": "socp32", "rho_max": rm, "beta": 0.84, "c_BH": 0.5, "cap_bh_too": False, "inelastic_mode": "box_psd", "island_k2s": [1.0, 2.5]})
        a4_tasks.append({"cfg_key": "socp32", "rho_max": rm, "beta": 0.84, "c_BH": 0.5, "cap_bh_too": False, "inelastic_mode": "diag_cap_unitarity_circle", "island_k2s": [1.0, 2.5]})

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        print(f"  Running {len(a2_ceil_tasks)} Attack 2 inelastic ceiling tasks...", flush=True)
        a2_ceil_res = list(ex.map(_a2_inelastic_ceiling_worker, a2_ceil_tasks))
        print(f"  Done Attack 2 ceilings ({time.time()-t0:.1f}s). Running {len(a2_isl_tasks)} Attack 2 island tasks...", flush=True)
        a2_isl_res = list(ex.map(_a2_inelastic_island_worker, a2_isl_tasks))
        print(f"  Done Attack 2 islands ({time.time()-t0:.1f}s). Running {len(a4_tasks)} Attack 4 inelastic tasks...", flush=True)
        a4_res = list(ex.map(_a4_inelastic_worker, a4_tasks))

    print("\n=== [Exp 3 Summary] ===", flush=True)
    print("Attack 2 R=8 ir_rs_plus_uv (r_min=0.84, grey-only cap) M/MPl_std ceiling vs rho_max:")
    for r in a2_ceil_res:
        if r["R"] == 8 and r["eik_model"] == "ir_rs_plus_uv" and (not r["cap_bh_too"]) and (not r["use_sdp"]):
            print(f"  rho_max={r['rho_max']:.2f}: M/MPl_std<={r['M_over_MPl_std_max']:.4f} (red<={r['M_over_MPl_red_max']:.4f}), status={r['status']}")
    print("Attack 2 R=8 ir_full_plus_uv (r_min=3.0 wide greyzone!) M/MPl_std ceiling vs rho_max:")
    for r in a2_ceil_res:
        if r["R"] == 8 and r["eik_model"] == "ir_full_plus_uv" and r["r_min"] == 3.0:
            print(f"  rho_max={r['rho_max']:.2f}: M/MPl_std<={r['M_over_MPl_std_max']:.4f}, status={r['status']}")
    print("Attack 4 LP48 BH (beta=0.84) M/MPl_red ceiling vs rho_max:")
    for r in a4_res:
        if r["cfg_key"] == "lp48" and r["beta"] == 0.84 and not r["cap_bh_too"]:
            print(f"  rho_max={r['rho_max']:.2f}: M/MPl_red<={r['M_over_MPl_red_max']:.4f} (std<={r['M_over_MPl_std_max']:.4f})")

    payload = {
        "meta": {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "attack2_inelastic_ceilings": a2_ceil_res,
        "attack2_inelastic_islands": a2_isl_res,
        "attack4_inelastic": a4_res,
    }
    out_p = cm.save_json("exp3_inelastic_greyzone.json", payload)
    cm.append_decision(
        "exp3_inelastic_greyzone",
        "Sweep broad/inelastic greyzone cap rho_max in [0.5, 2.0] (both box_psd and unitarity_circle) across Attack 2 & Attack 4",
        "Test feasibility of purely absorptive greyzone (rho_max=1.0) and measure M_new/M_Pl ceiling & (g0, a3, g4) island contraction.",
        f"{out_p}",
        f"Completed in {payload['meta']['elapsed_sec']}s",
    )
    print(f"Saved Experiment 3 to {out_p} in {payload['meta']['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
