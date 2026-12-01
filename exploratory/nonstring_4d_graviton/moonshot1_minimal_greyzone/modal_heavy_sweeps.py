#!/usr/bin/env python3
"""Modal parallel cloud CPU sweeps for Moonshot 1 heavy convergence tasks:
  - Attack 2 refined R=12 (npts_scale=2, n_s_main=110, j_disc_cap=90, b_bins_per_s=22) across Exp 1, 2, 3
  - Attack 4 Jmax=96 LP (Na=28,10), Jmax=48 Coupled 2x2 SOCP (Na=16,6), and VS-compatible vs128 (Jmax=128, Na=6,3)

Usage:
  modal run exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone/modal_heavy_sweeps.py --mode smoke
  modal run exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone/modal_heavy_sweeps.py --mode full
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import modal

LOCAL_M1_DIR = Path(__file__).resolve().parent
LOCAL_UPSTREAM_DIR = LOCAL_M1_DIR.parent / "sprint2_as_bh_entropy" / "upstream"
LOCAL_OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot1-minimal-greyzone-2026-12-01"
)

app = modal.App("moonshot1-minimal-greyzone-sweeps")

image = (
    modal.Image.debian_slim(python_version="3.12")
    .uv_pip_install("numpy==2.2.4", "scipy==1.15.2", "clarabel==0.11.1", "mpmath==1.3.0")
    .add_local_dir(str(LOCAL_UPSTREAM_DIR), remote_path="/root/upstream")
    .add_local_dir(str(LOCAL_M1_DIR), remote_path="/root/m1")
)


def _setup_container_imports():
    os.environ["OMP_NUM_THREADS"] = "2"
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    for p in ("/root/m1", "/root/upstream"):
        if p not in sys.path:
            sys.path.insert(0, p)
    import common_moonshot1 as cm
    import solvers_moonshot1 as sm
    import run_exp2_minimal_greyzone as e2

    ups = cm.load_upstream_modules(Path("/root/upstream"))
    return cm, sm, e2, ups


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


def _to_json_safe(obj: Any) -> Any:
    import numpy as np

    if isinstance(obj, dict):
        return {
            str(k): _to_json_safe(v)
            for k, v in obj.items()
            if k not in {"x", "rho", "y_orig", "c_func", "cols", "c_func_l2"}
        }
    if isinstance(obj, (list, tuple)):
        return [_to_json_safe(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


@app.function(image=image, cpu=4.0, memory=8192, timeout=1200, max_containers=28)
def run_heavy_task(task: Dict[str, Any]) -> str:
    return json.dumps(_to_json_safe(_run_heavy_task_impl(task)))


def _run_heavy_task_impl(task: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.time()
    _, sm, e2, ups = _setup_container_imports()
    c2, g4 = ups["c2"], ups["g4"]
    kind = task["kind"]

    if kind == "a2_r12_alpha_min":
        R = int(task.get("R", 12))
        gn = float(task["G_N"])
        j0 = float(task["j0"])
        eik_model = task.get("eik_model", "ir_rs_plus_uv")
        r_min = float(task.get("r_min", 0.84))
        full_uv_free = bool(task.get("full_uv_free", False))
        refined = (R >= 12)
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)
        sys_uv, _, vr1, _, geom = sm.build_attack2_system(
            ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
            s_grid_max=450.0 if refined else 320.0,
            n_s_main=110 if refined else 60,
            n_s_tail=20 if refined else 14,
            j_disc_cap=90 if refined else 60,
            b_bins_per_s=22 if refined else 16,
            full_uv_free=full_uv_free,
        )

        def _run_a(av: float, cert_fk: bool):
            env = sm.make_linear_regge_envelope(av, j0=j0)
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        ok0, info0 = _run_a(0.0, True)
        if ok0:
            return {**task, "M_over_MPl_std": math.sqrt(gn), "status": "feasible_at_alpha_0", "alpha_min_feas": 0.0, "feas_info": info0, "elapsed_sec": round(time.time() - t0, 2)}
        b = sm.bisect_monotone_threshold(
            lambda av: _run_a(av, False), 0.01, 4.0, feasible_at_low=False, log_mid=True, n_bisect=11,
            expand_hi_max=60.0, expand_lo_min=1e-4, certify_infeas_fn=lambda av: _run_a(av, True),
        )
        return {**task, "M_over_MPl_std": math.sqrt(gn), "status": b["status"], "alpha_min_feas": b["x_feas"], "alpha_max_infeas": b["x_infeas"], "alpha_bh_ref": 0.84 * gn, "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

    if kind == "a2_r12_powerlaw_ceil":
        R = int(task.get("R", 12))
        gamma = float(task["gamma"])
        c_gamma = float(task["c_gamma"])
        j0 = float(task["j0"])
        eik_model = task.get("eik_model", "ir_rs_plus_uv")
        r_min = float(task.get("r_min", 0.84))
        refined = (R >= 12)
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)
        env = sm.make_power_law_envelope(c_gamma, gamma, j0=j0)

        def _run_gn(gn: float, cert_fk: bool):
            sys_uv, _, vr1, _, geom = sm.build_attack2_system(
                ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
                s_grid_max=450.0 if refined else 320.0, n_s_main=110 if refined else 60,
                n_s_tail=20 if refined else 14, j_disc_cap=90 if refined else 60, b_bins_per_s=22 if refined else 16,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b = sm.bisect_monotone_threshold(
            lambda g: _run_gn(g, False), 0.005, 0.70, feasible_at_low=True, log_mid=True, n_bisect=9,
            expand_hi_max=8.0, expand_lo_min=1e-4, certify_infeas_fn=lambda g: _run_gn(g, True),
        )
        gf = b["x_feas"]
        return {**task, "status": b["status"], "gn_max_feas": gf, "gn_min_infeas": b["x_infeas"], "M_over_MPl_std_max": math.sqrt(gf) if gf else 0.0, "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gf) if gf else 0.0, "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

    if kind == "a2_r12_hard_spin":
        R = int(task.get("R", 12))
        j_cut = int(task["j_max_grey"])
        eik_model = task.get("eik_model", "ir_rs_plus_uv")
        r_min = float(task.get("r_min", 0.84))
        refined = (R >= 12)
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)
        env = sm.make_hard_spin_envelope(j_cut)

        def _run_gn(gn: float, cert_fk: bool):
            sys_uv, _, vr1, _, geom = sm.build_attack2_system(
                ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
                s_grid_max=450.0 if refined else 320.0, n_s_main=110 if refined else 60,
                n_s_tail=20 if refined else 14, j_disc_cap=90 if refined else 60, b_bins_per_s=22 if refined else 16,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, envelope_fn=env)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], keep_mask=bm["keep_mask"], compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b = sm.bisect_monotone_threshold(
            lambda g: _run_gn(g, False), 0.005, 0.70, feasible_at_low=True, log_mid=True, n_bisect=9,
            expand_hi_max=4.0, expand_lo_min=1e-4, certify_infeas_fn=lambda g: _run_gn(g, True),
        )
        gf = b["x_feas"]
        return {**task, "status": b["status"], "gn_max_feas": gf, "gn_min_infeas": b["x_infeas"], "M_over_MPl_std_max": math.sqrt(gf) if gf else 0.0, "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gf) if gf else 0.0, "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

    if kind == "a2_r12_min_grey":
        R = int(task.get("R", 12))
        gn = float(task["G_N"])
        eik_model = task.get("eik_model", "ir_rs_plus_uv")
        r_min = float(task.get("r_min", 0.84))
        refined = (R >= 12)
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)
        sys_uv, _, vr1, _, geom = sm.build_attack2_system(
            ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
            s_grid_max=450.0 if refined else 320.0, n_s_main=110 if refined else 60,
            n_s_tail=20 if refined else 14, j_disc_cap=90 if refined else 60, b_bins_per_s=22 if refined else 16,
        )
        bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)
        by_w = {}
        for wk in ("l1", "unweighted", "spin", "highE"):
            c_rho = sm.build_attack2_grey_weights(sys_uv, geom, bm["grey_mask"], wk)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="min_weighted_rho", c_rho=c_rho, rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
            if r["feasible"]:
                by_w[wk] = {
                    "feasible": True,
                    "obj_val": float(r["primal_val"]),
                    "rel_dual_gap": float(r["rel_dual_gap"]),
                    "g0": float(r["g0_val"]),
                    "a3_abs": math.sqrt(max(0.0, float(r["a3sq_val"]))),
                    "spectrum": e2.analyze_attack2_spectrum(sys_uv, geom, bm, r["rho"], gn),
                }
            else:
                by_w[wk] = {"feasible": False, "farkas": _strip_heavy(r).get("farkas")}
        return {**task, "M_over_MPl_std": math.sqrt(gn), "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn), "by_weight": by_w, "elapsed_sec": round(time.time() - t0, 2)}

    if kind == "a2_r12_inelastic_ceil":
        R = int(task.get("R", 12))
        rho_max = float(task["rho_max"])
        cap_bh_too = bool(task.get("cap_bh_too", False))
        eik_model = task.get("eik_model", "ir_rs_plus_uv")
        r_min = float(task.get("r_min", 0.84))
        refined = (R >= 12)
        basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85, npts_scale=2 if refined else 1)

        def _run_gn(gn: float, cert_fk: bool):
            sys_uv, _, vr1, _, geom = sm.build_attack2_system(
                ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20, eik_model=eik_model,
                s_grid_max=450.0 if refined else 320.0, n_s_main=110 if refined else 60,
                n_s_tail=20 if refined else 14, j_disc_cap=90 if refined else 60, b_bins_per_s=22 if refined else 16,
            )
            bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0, rho_max_grey=rho_max, cap_bh_too=cap_bh_too)
            r = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], compute_farkas=cert_fk)
            return bool(r["feasible"]), _strip_heavy(r)

        b = sm.bisect_monotone_threshold(
            lambda g: _run_gn(g, False), 0.005, 0.70, feasible_at_low=True, log_mid=True, n_bisect=9,
            expand_hi_max=4.0, expand_lo_min=1e-4, certify_infeas_fn=lambda g: _run_gn(g, True),
        )
        gf = b["x_feas"]
        return {**task, "status": b["status"], "gn_max_feas": gf, "gn_min_infeas": b["x_infeas"], "M_over_MPl_std_max": math.sqrt(gf) if gf else 0.0, "M_over_MPl_red_max": math.sqrt(8.0 * math.pi * gf) if gf else 0.0, "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

    if kind.startswith("a4_heavy_"):
        cfg_key = task["cfg_key"]
        specs = {
            "lp96": g4.SamplingConfig(Jmax=96, Na_low=28, Na_mid=10, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
            "vs128": g4.SamplingConfig(Jmax=128, Na_low=6, Na_mid=3, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
            "socp48": g4.SamplingConfig(
                Jmax=48, Na_low=16, Na_mid=6, Nmu=140, Na_high=0, min_j0_m2=1.0,
                rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
                mode="coupled_socp", nonproj=True,
            ),
            "lp32_smoke": g4.SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=120, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True),
        }
        sys_obj = g4.build_4d_system(specs[cfg_key])
        use_socp = cfg_key.startswith("socp")

        if kind == "a4_heavy_alpha_min":
            k2 = float(task["k2"])
            j0 = float(task["j0"])

            def _run_a(av: float, cert_fk: bool):
                env = sm.make_linear_regge_envelope(av, j0=j0)
                if use_socp:
                    r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env)
                else:
                    r = sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
                return bool(r["feasible"]), _strip_heavy(r)

            b = sm.bisect_monotone_threshold(
                lambda av: _run_a(av, False), 0.05, 6.0, feasible_at_low=False, log_mid=True, n_bisect=11,
                expand_hi_max=80.0, expand_lo_min=1e-3, certify_infeas_fn=lambda av: _run_a(av, True),
            )
            return {**task, "M_over_MPl_red": math.sqrt(k2), "alpha_bh_ref": 0.84 * k2 / (8.0 * math.pi), "status": b["status"], "alpha_min_feas": b["x_feas"], "alpha_max_infeas": b["x_infeas"], "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

        if kind == "a4_heavy_powerlaw":
            gamma = float(task["gamma"])
            j0 = float(task["j0"])
            env2 = sm.make_power_law_envelope(2.0, gamma, j0=j0)

            def _run_k2(kv: float, cert_fk: bool):
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env2) if use_socp else sm.solve_attack4_lp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, envelope_fn=env2, compute_farkas=cert_fk)
                return bool(r["feasible"]), _strip_heavy(r)

            bk2 = sm.bisect_monotone_threshold(
                lambda kv: _run_k2(kv, False), 0.05, 12.0, feasible_at_low=True, log_mid=False, n_bisect=11,
                expand_lo_min=1e-4, certify_infeas_fn=lambda kv: _run_k2(kv, True),
            )
            cmins = {}
            for k2 in (0.1, 1.0, 3.0):
                def _run_c(cv: float, cert_fk: bool):
                    env = sm.make_power_law_envelope(cv, gamma, j0=j0)
                    r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env) if use_socp else sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=cert_fk)
                    return bool(r["feasible"]), _strip_heavy(r)
                bc = sm.bisect_monotone_threshold(
                    lambda cv: _run_c(cv, False), 0.05, 10.0, feasible_at_low=False, log_mid=True, n_bisect=11,
                    expand_hi_max=400.0, expand_lo_min=1e-3, certify_infeas_fn=lambda cv: _run_c(cv, True),
                )
                cmins[str(k2)] = {"status": bc["status"], "c_gamma_min_feas": bc["x_feas"], "c_gamma_max_infeas": bc["x_infeas"], "infeas_info": bc.get("infeas_info")}
            k2f = bk2["x_feas"]
            return {**task, "c2_k2_max_feas": k2f, "c2_M_over_MPl_red_max": math.sqrt(k2f) if k2f else 0.0, "c2_infeas": bk2.get("infeas_info"), "cmin_by_k2": cmins, "elapsed_sec": round(time.time() - t0, 2)}

        if kind == "a4_heavy_hard_spin":
            j_cut = int(task["j_max_grey"])
            env = sm.make_hard_spin_envelope(j_cut)
            probes = []
            feas_k2 = []
            for k2 in (0.1, 1.0, 3.0, 6.0):
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env) if use_socp else sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5, envelope_fn=env, compute_farkas=True)
                info = _strip_heavy(r)
                probes.append({"k2": k2, "feasible": bool(r["feasible"]), "farkas": info.get("farkas")})
                if r["feasible"]:
                    feas_k2.append(k2)
            return {**task, "any_feasible": bool(len(feas_k2) > 0), "probes": probes, "elapsed_sec": round(time.time() - t0, 2)}

        if kind == "a4_heavy_min_grey":
            k2 = float(task["k2"])
            by_w = {}
            for obj in ("min_grey_l1", "min_grey_spin", "min_grey_highE"):
                r = sm.solve_attack4_socp_general(sys_obj, obj, k2, beta=0.84, c_BH=0.5) if use_socp else sm.solve_attack4_lp_general(sys_obj, obj, k2, beta=0.84, c_BH=0.5)
                if r["feasible"]:
                    diag, _ = e2.analyze_attack4_spectrum(g4, sys_obj, r["x"], k2, beta=0.84)
                    by_w[obj] = {"feasible": True, "obj_val": float(r["obj_val"]), "rel_dual_gap": float(r["rel_dual_gap"]), "eft": r["eft"], "g0_equiv": float(r["eft"]["g4"] / k2), "g3_abs": float(r["g3_abs"]), "spectrum": diag}
                else:
                    by_w[obj] = {"feasible": False, "farkas": r.get("farkas")}
            return {**task, "M_over_MPl_red": math.sqrt(k2), "by_weight": by_w, "elapsed_sec": round(time.time() - t0, 2)}

        if kind == "a4_heavy_inelastic":
            rho_max = float(task["rho_max"])
            cap_bh_too = bool(task.get("cap_bh_too", False))
            inelastic_mode = str(task.get("inelastic_mode", "box_psd"))

            def _run_k2(kv: float, cert_fk: bool):
                r = sm.solve_attack4_socp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, rho_max_grey=rho_max, cap_bh_too=cap_bh_too, inelastic_mode=inelastic_mode) if use_socp else sm.solve_attack4_lp_general(sys_obj, "g4_max", kv, beta=0.84, c_BH=0.5, rho_max_grey=rho_max, cap_bh_too=cap_bh_too, compute_farkas=cert_fk)
                return bool(r["feasible"]), _strip_heavy(r)

            b = sm.bisect_monotone_threshold(
                lambda kv: _run_k2(kv, False),
                float(task.get("k2_lo", 0.05)),
                float(task.get("k2_hi", 10.0)),
                feasible_at_low=True,
                log_mid=False,
                n_bisect=int(task.get("n_bisect", 11)),
                expand_lo_min=1e-4,
                certify_infeas_fn=lambda kv: _run_k2(kv, True),
            )
            k2f = b["x_feas"]
            return {**task, "status": b["status"], "k2_max_feas": k2f, "k2_min_infeas": b["x_infeas"], "M_over_MPl_red_max": math.sqrt(k2f) if k2f else 0.0, "M_over_MPl_std_max": math.sqrt(k2f / (8.0 * math.pi)) if k2f else 0.0, "feas_info": b.get("feas_info"), "infeas_info": b.get("infeas_info"), "elapsed_sec": round(time.time() - t0, 2)}

    raise ValueError(f"Unknown task kind={kind}")


@app.local_entrypoint()
def main(mode: str = "smoke") -> None:
    t0 = time.time()
    if mode == "smoke":
        tasks = [
            {"kind": "a2_r12_alpha_min", "R": 8, "G_N": 0.16, "j0": 2.0, "eik_model": "ir_rs_plus_uv", "r_min": 0.84},
            {"kind": "a4_heavy_inelastic", "cfg_key": "lp32_smoke", "rho_max": 1.0, "cap_bh_too": False},
        ]
        res = [json.loads(s) for s in run_heavy_task.map(tasks)]
        print("=== MODAL SMOKE PASS ===", json.dumps(res, indent=2))
        return

    tasks: List[Dict[str, Any]] = []
    if mode in ("r12", "full"):
        # 1. Refined R=12 Attack 2 Exp 1 (alpha_min, power-law ceilings, hard spin cutoffs)
        for gn in (0.01, 0.04, 0.09, 0.16, 0.25, 0.30, 0.35):
            tasks.append({"kind": "a2_r12_alpha_min", "R": 12, "G_N": gn, "j0": 2.0, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for gn in (0.04, 0.16, 0.30):
            tasks.append({"kind": "a2_r12_alpha_min", "R": 12, "G_N": gn, "j0": 4.0, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for gam in (0.5, 0.75, 1.0, 1.25, 1.5):
            tasks.append({"kind": "a2_r12_powerlaw_ceil", "R": 12, "gamma": gam, "c_gamma": 2.0, "j0": 2.0, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for jc in (2, 4, 6, 8, 12, 16, 24):
            tasks.append({"kind": "a2_r12_hard_spin", "R": 12, "j_max_grey": jc, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        # 2. Refined R=12 Attack 2 Exp 2 (minimal greyzone weight & spectra)
        for gn in (0.01, 0.05, 0.10, 0.20, 0.30, 0.35):
            tasks.append({"kind": "a2_r12_min_grey", "R": 12, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for gn in (0.05, 0.20, 0.35):
            tasks.append({"kind": "a2_r12_min_grey", "R": 12, "G_N": gn, "eik_model": "ir_full_plus_uv", "r_min": 0.84})
        # 3. Refined R=12 Attack 2 Exp 3 (inelastic rho_max ceilings)
        for rm in (0.75, 1.00, 1.05, 1.10, 1.25, 1.50, 1.75, 2.00):
            tasks.append({"kind": "a2_r12_inelastic_ceil", "R": 12, "rho_max": rm, "cap_bh_too": False, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})
        for rm in (1.00, 1.25, 1.50):
            tasks.append({"kind": "a2_r12_inelastic_ceil", "R": 12, "rho_max": rm, "cap_bh_too": True, "eik_model": "ir_rs_plus_uv", "r_min": 0.84})

    if mode in ("a4_heavy", "full"):
        # 4. Attack 4 vs128 (Jmax=128, Na=6,3), LP96 (Jmax=96, Na=28,10), & SOCP48 (Jmax=48, Na=16,6)
        for k2 in (0.01, 0.10, 0.50, 1.0, 2.0, 4.0, 6.0, 7.0):
            tasks.append({"kind": "a4_heavy_alpha_min", "cfg_key": "vs128", "k2": k2, "j0": 2.0})
        for gam in (0.5, 0.75, 1.0, 1.25, 1.5):
            tasks.append({"kind": "a4_heavy_powerlaw", "cfg_key": "vs128", "gamma": gam, "j0": 2.0})
        for k2 in (0.25, 1.0, 3.0, 6.0):
            tasks.append({"kind": "a4_heavy_min_grey", "cfg_key": "lp96", "k2": k2})
            tasks.append({"kind": "a4_heavy_min_grey", "cfg_key": "socp48", "k2": k2})
        for rm in (1.00, 1.10, 1.25, 1.50, 2.00):
            tasks.append({"kind": "a4_heavy_inelastic", "cfg_key": "lp96", "rho_max": rm, "cap_bh_too": False})
        for rm in (1.00, 1.25, 1.50, 2.00):
            tasks.append({"kind": "a4_heavy_inelastic", "cfg_key": "socp48", "rho_max": rm, "cap_bh_too": False, "inelastic_mode": "box_psd"})
        for jc in (4, 8, 12, 16, 24):
            tasks.append({"kind": "a4_heavy_hard_spin", "cfg_key": "lp96", "j_max_grey": jc})

    if mode == "lp96_inelastic":
        # Tight brackets around expected sqrt(rho_max/2)*k2_max(2) ~ 4*rho_max so 9 bisections -> 0.004 M_red precision!
        for rm, lo, hi in ((1.00, 3.0, 5.0), (1.10, 3.5, 5.5), (1.25, 4.0, 6.2), (1.50, 5.0, 7.2), (2.00, 6.8, 9.2)):
            tasks.append({"kind": "a4_heavy_inelastic", "cfg_key": "lp96", "rho_max": rm, "cap_bh_too": False, "k2_lo": lo, "k2_hi": hi, "n_bisect": 9})

    if not tasks:
        raise ValueError(f"Unknown mode={mode}")

    print(f"=== Launching {len(tasks)} heavy convergence tasks on Modal [mode={mode}] (up to 28 containers, return_exceptions=True) ===", flush=True)
    results = []
    errors = []
    for task, raw in zip(tasks, run_heavy_task.map(tasks, return_exceptions=True)):
        if isinstance(raw, Exception):
            errors.append({"task": task, "error": repr(raw)})
            print(f"  [WARN] task failed: {task} -> {raw!r}", flush=True)
        else:
            results.append(json.loads(raw))

    LOCAL_OUT_DIR.mkdir(parents=True, exist_ok=True)
    fname = f"heavy_{mode}_modal.json" if mode != "full" else "heavy_convergence_modal.json"
    out_path = LOCAL_OUT_DIR / fname
    payload = {
        "meta": {
            "mode": mode,
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
            "n_tasks": len(tasks),
            "n_ok": len(results),
            "n_errors": len(errors),
        },
        "results": results,
        "errors": errors,
    }
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"=== Saved {len(results)}/{len(tasks)} Modal results to {out_path} in {payload['meta']['elapsed_sec']}s (errors={len(errors)}) ===", flush=True)
