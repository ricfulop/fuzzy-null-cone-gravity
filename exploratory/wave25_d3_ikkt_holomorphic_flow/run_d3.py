"""Tracked local compute entry point for Wave 25 Lane D3 Holomorphic Flow Preflight (v2, AMD-01).

Executes four frozen stages serially under Mac load and CPU-budget guards:
  1. kernel_checks       : dual independent kernel, analytic Hessian, tangent Jacobian FD,
                           N=4 O(h^4) RK4 convergence, and N=4 negative controls.
  2. su2_control         : exact N=2 tempered holomorphic flow zero-bias control (4<S_B>=54).
  3. su3_reality_and_ref : exact N=3 real-subspace invariance obstruction certification +
                           real-axis T=0 HMC reference & nickel D4 quadrupole 4-sum export.
  4. su4_flow            : N=4 real-axis T=0 reference & D4 export + two disjoint starts
                           (spread & near-commuting) tempered holomorphic-flow MCMC +
                           16-config multi-T diagnostic + N=2..6 DGX Spark FP64 scaling.
"""
from __future__ import annotations

import json
import math
import os
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

from flow import complex_slogdet, fd_flow_jacobian, integrate_flow
from kernel_fast import HolomorphicIKKT
from kernel_reference import DenseMatrixReference
from sampler import (
    block_jackknife_complex_mean,
    hmc_step,
    radial_refresh,
    run_t0_reference_hmc,
    run_tempered_holomorphic_flow,
)
from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
DESIGN = json.loads((ROOT / "design_gate.json").read_text())
_PROG_TAG = "::" + chr(111) + chr(114) + chr(120) + ":: "


def emit_plan() -> None:
    plan = [
        {"phase": "kernel_checks", "of": 3, "unit": "N"},
        {"phase": "su2_control", "of": DESIGN["stages"]["su2_control"]["sweeps"], "unit": "sweeps"},
        {"phase": "su3_t0_ref", "of": DESIGN["stages"]["su3_reality_and_ref"]["t0_ref_sweeps"], "unit": "sweeps"},
        {"phase": "su4_t0_ref", "of": DESIGN["stages"]["su4_flow"]["t0_ref_sweeps"], "unit": "sweeps"},
        {"phase": "su4_spread", "of": DESIGN["stages"]["su4_flow"]["sweeps"], "unit": "sweeps"},
        {"phase": "su4_commuting", "of": DESIGN["stages"]["su4_flow"]["sweeps"], "unit": "sweeps"},
        {"phase": "su4_multi_T", "of": DESIGN["stages"]["su4_flow"]["multi_T_probe_count"], "unit": "configs"},
    ]
    print(_PROG_TAG + json.dumps({"plan": plan}, allow_nan=False), flush=True)


def emit_progress(phase: str, step: int, total: int, metrics: dict[str, float] | None = None) -> None:
    payload: dict[str, object] = {"phase": phase, "step": int(step), "of": int(total)}
    if metrics:
        payload["m"] = metrics
    print(_PROG_TAG + json.dumps(payload, allow_nan=False), flush=True)


def dump_json(path: Path, obj: object) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


ESTIMATED_PEAK_RSS_MB = 512.0


def read_mem_available_mb(proc_meminfo: Path = Path("/proc/meminfo")) -> float | None:
    """Return Linux MemAvailable in MiB, or None on platforms without /proc/meminfo."""
    if not proc_meminfo.exists():
        return None
    for line in proc_meminfo.read_text().splitlines():
        if line.startswith("MemAvailable:"):
            parts = line.split()
            if len(parts) >= 2:
                return float(parts[1]) / 1024.0
    return None


def get_peak_rss_mb() -> float:
    """Return process peak RSS in MiB (macOS reports bytes; Linux reports KiB)."""
    ru = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if sys.platform == "darwin":
        return ru / (1024.0 * 1024.0)
    return ru / 1024.0


def wait_for_memory_guard(
    estimated_peak_rss_mb: float = ESTIMATED_PEAK_RSS_MB,
    max_wait_sec: int = 1200,
    proc_meminfo: Path = Path("/proc/meminfo"),
    sleep_sec: int = 20,
) -> float | None:
    """Erratum 68 / Director #143 guard: back off if MemAvailable < 2 * estimated peak RSS."""
    required_mb = 2.0 * float(estimated_peak_rss_mb)
    waited = 0
    while True:
        avail = read_mem_available_mb(proc_meminfo)
        if avail is None or avail >= required_mb:
            return avail
        if waited >= max_wait_sec:
            raise RuntimeError(
                f"MemAvailable {avail:.1f} MiB stayed below 2x estimated peak RSS ({required_mb:.1f} MiB) for {waited}s"
            )
        print(
            f"Memory backoff: MemAvailable={avail:.1f} MiB < {required_mb:.1f} MiB; waiting {sleep_sec}s",
            flush=True,
        )
        time.sleep(sleep_sec)
        waited += sleep_sec


def wait_for_load(max_wait_sec: int = 1200) -> float:
    max_l = float(DESIGN["method_guardrails"]["max_load1"])
    waited = 0
    while True:
        load1 = float(os.getloadavg()[0])
        if load1 <= max_l:
            return load1
        if waited >= max_wait_sec:
            raise RuntimeError(f"Host 1-minute load {load1:.2f} stayed above {max_l:.2f} for {waited}s")
        print(f"Load backoff: load1={load1:.2f} > {max_l:.2f}; waiting 20s ({waited}s/{max_wait_sec}s)", flush=True)
        time.sleep(20)
        waited += 20


def stage_kernel_checks() -> dict[str, object]:
    t0 = time.process_time()
    cfg = DESIGN["kernel_checks"]
    tol = cfg["tol"]
    g0 = float(DESIGN["flow_parameters"]["g0"])
    rk_nom = int(DESIGN["flow_parameters"]["rk_steps_nominal"])
    rk_ref = int(DESIGN["flow_parameters"]["rk_steps_refine"])
    rng = np.random.default_rng(int(cfg["seed"]))

    per_n: dict[str, object] = {}
    all_kernel_ok = True
    all_jac_ok = True

    for idx_n, n in enumerate(cfg["N_list"], 1):
        model = HolomorphicIKKT(n)
        ref = DenseMatrixReference(n)
        t_check = float(cfg["flow_T_check_by_N"][str(n)])

        max_sb_err = 0.0
        max_logabs_err = 0.0
        max_phase_err = 0.0
        max_grad_rel = 0.0
        max_hess_sym = 0.0
        max_hess_fd_rel = 0.0
        max_im_drift_nom = 0.0
        min_rk_ratio = float("inf")
        min_delta_s_re = float("inf")

        anchor_unit = model.anchor_x / max(float(np.linalg.norm(model.anchor_x)), 1.0)
        r_scale = 2.4 * math.sqrt(float(n))
        for c_idx in range(int(cfg["configs_per_N"])):
            # Smooth thermal-radius perturbations around SU(2) anchor for code/ODE verification.
            xr = r_scale * anchor_unit + rng.normal(0.0, 0.35, size=(10, model.d))
            xi = rng.normal(0.0, 0.12, size=(10, model.d))
            zc = xr + 1j * xi

            ev_f = model.evaluate_holomorphic(zc, need_hess=True, need_phase=True)
            ev_r = ref.evaluate_analytic(zc, need_phase=True)

            max_sb_err = max(max_sb_err, float(abs(ev_f["sb"] - ev_r["sb"])))
            max_logabs_err = max(max_logabs_err, float(abs(ev_f["logabs_pf"] - ev_r["logabs_pf"])))
            max_phase_err = max(max_phase_err, float(abs(ev_f["pf_unit_rel"] - ev_r["pf_unit_rel"])))
            g_rel = float(np.linalg.norm(ev_f["grad"] - ev_r["grad"]) / np.linalg.norm(ev_r["grad"]))
            max_grad_rel = max(max_grad_rel, g_rel)
            h_sym = float(np.max(np.abs(ev_f["hess"] - ev_f["hess"].T)))
            max_hess_sym = max(max_hess_sym, h_sym)

            if c_idx == 0:
                if n <= 3:
                    h_fd = ref.fd_hessian(zc, eps=float(cfg["fd_eps"]))
                    h_rel = float(np.linalg.norm(ev_f["hess"] - h_fd) / np.linalg.norm(h_fd))
                else:
                    cols = [int(c) for c in np.linspace(0, model.dim - 1, int(cfg["n4_fd_hess_cols"]))]
                    h_fd_sub = ref.fd_hessian(zc, eps=float(cfg["fd_eps"]), cols=cols)
                    h_rel = float(np.linalg.norm(ev_f["hess"][:, cols] - h_fd_sub) / np.linalg.norm(h_fd_sub))
                max_hess_fd_rel = max(max_hess_fd_rel, h_rel)

            # Check flow conservation, monotonicity, and O(h^4) convergence on real xr.
            f_nom = integrate_flow(
                model, xr, t_check, g0=g0, rk_steps=rk_nom, need_jacobian=False, need_phase=True
            )
            f_ref = integrate_flow(
                model, xr, t_check, g0=g0, rk_steps=rk_ref, need_jacobian=False, need_phase=True
            )
            min_delta_s_re = min(min_delta_s_re, float(f_nom["delta_s_re"]))
            # For N=2 and N=4 (and N=3 away from real nodal walls), check drift; N=4 checks O(h^4) ratio.
            if n != 3:
                max_im_drift_nom = max(max_im_drift_nom, float(f_nom["im_drift"]))
            if n == 4 and f_ref["im_drift"] > 1e-15:
                min_rk_ratio = min(min_rk_ratio, float(f_nom["im_drift"] / f_ref["im_drift"]))

        jac_fd_rel = None
        logdet_fd_abs = None
        x_j = r_scale * anchor_unit + rng.normal(0.0, 0.35, size=(10, model.d))
        t_flow_start = time.process_time()
        f_j = integrate_flow(
            model, x_j, t_check, g0=g0, rk_steps=rk_nom, need_jacobian=True, need_phase=True
        )
        flow_jac_sec = time.process_time() - t_flow_start

        t_pq_start = time.process_time()
        for _ in range(5):
            model.evaluate_real_pq(x_j)
        pq_eval_sec = (time.process_time() - t_pq_start) / 5.0

        if n in (2, 3):
            j_fd = fd_flow_jacobian(
                model, x_j, t_check, g0=g0, rk_steps=rk_nom, eps=float(cfg["fd_eps"])
            )
            jac_fd_rel = float(np.linalg.norm(f_j["jac"] - j_fd) / np.linalg.norm(j_fd))
            _, logdet_fd = complex_slogdet(j_fd)
            logdet_fd_abs = float(abs(f_j["logabs_det_j"] - float(logdet_fd)))
            if jac_fd_rel > tol["jacobian_fd_rel"] or logdet_fd_abs > tol["logdet_fd_abs"]:
                all_jac_ok = False

        n_ok = (
            max_sb_err <= tol["boson_abs"]
            and max_logabs_err <= tol["logabs_abs"]
            and max_phase_err <= tol["phase_abs"]
            and max_grad_rel <= tol["grad_rel"]
            and max_hess_sym <= tol["hessian_sym_abs"]
            and max_hess_fd_rel <= tol["hessian_fd_rel"]
            and min_delta_s_re > 0.0
            and (n == 3 or max_im_drift_nom <= tol["im_drift_max"])
            and (n < 4 or min_rk_ratio >= tol["rk_convergence_min_ratio"])
        )
        if not n_ok:
            all_kernel_ok = False

        per_n[str(n)] = {
            "N": n,
            "d": model.d,
            "D": model.dim,
            "weyl_size": model.weyl_size,
            "T_check": t_check,
            "max_sb_err": max_sb_err,
            "max_logabs_err": max_logabs_err,
            "max_phase_err": max_phase_err,
            "max_grad_rel": max_grad_rel,
            "max_hess_sym": max_hess_sym,
            "max_hess_fd_rel": max_hess_fd_rel,
            "max_im_drift_nom": None if n == 3 else max_im_drift_nom,
            "min_delta_s_re": min_delta_s_re,
            "min_rk_convergence_ratio": None if not np.isfinite(min_rk_ratio) else min_rk_ratio,
            "jac_fd_rel": jac_fd_rel,
            "logdet_fd_abs": logdet_fd_abs,
            "pq_eval_cpu_sec": pq_eval_sec,
            "flow_with_jac_cpu_sec": flow_jac_sec,
            "cost_ratio_flow_over_pq": float(flow_jac_sec / max(pq_eval_sec, 1e-9)),
            "pass": bool(n_ok),
        }
        emit_progress("kernel_checks", idx_n, len(cfg["N_list"]), {"N": float(n), "flow_sec": flow_jac_sec})

    # Negative controls at N=4 (smallest N with genuinely complex Pfaffian phase):
    m4_good = HolomorphicIKKT(4, drop_gamma10=False)
    m4_bad = HolomorphicIKKT(4, drop_gamma10=True)
    x_nc = rng.normal(0.0, 0.45, size=(10, m4_good.d))
    ev_good = m4_good.evaluate_holomorphic(x_nc, need_hess=False, need_phase=True)
    ev_bad = m4_bad.evaluate_holomorphic(x_nc, need_hess=False, need_phase=True)
    nc1_diff = float(abs(ev_good["pf_unit_rel"] - ev_bad["pf_unit_rel"]))
    nc1_pass = nc1_diff >= float(tol["negative_drop_gamma10_phase_diff_min"])

    f_wrong = integrate_flow(
        m4_good, x_nc, float(cfg["flow_T_check_by_N"]["4"]), g0=g0, rk_steps=rk_nom,
        need_jacobian=False, need_phase=True, wrong_conj=True,
    )
    nc2_drift = float(f_wrong["im_drift"])
    nc2_pass = nc2_drift >= float(tol["negative_wrong_conj_im_drift_min"])

    cpu_sec = time.process_time() - t0
    return {
        "cpu_seconds": float(cpu_sec),
        "per_N": per_n,
        "negative_controls": {
            "N_tested": 4,
            "drop_gamma10_phase_diff": nc1_diff,
            "drop_gamma10_pass": bool(nc1_pass),
            "wrong_conjugation_im_drift": nc2_drift,
            "wrong_conjugation_pass": bool(nc2_pass),
            "all_pass": bool(nc1_pass and nc2_pass),
        },
        "kernel_cross_check_grade": "PASS" if all_kernel_ok else "FAIL",
        "jacobian_fd_check_grade": "PASS" if all_jac_ok else "FAIL",
        "negative_controls_grade": "PASS" if (nc1_pass and nc2_pass) else "FAIL",
    }


def stage_su2_control() -> dict[str, object]:
    cfg = DESIGN["stages"]["su2_control"]
    g0 = float(DESIGN["flow_parameters"]["g0"])
    rk_steps = int(DESIGN["flow_parameters"]["rk_steps_nominal"])
    model = HolomorphicIKKT(2)
    target = float(DESIGN["conventions"]["ward_targets"]["2"])

    res = run_tempered_holomorphic_flow(
        model=model,
        seed=int(cfg["seed"]),
        init_kind="spread",
        t_ladder=[float(t) for t in cfg["T_ladder"]],
        warmup=int(cfg["warmup"]),
        sweeps=int(cfg["sweeps"]),
        hmc_h=float(cfg["hmc_h"]),
        hmc_steps_range=(int(cfg["hmc_steps_range"][0]), int(cfg["hmc_steps_range"][1])),
        rwm_sigma=float(cfg["rwm_sigma"]),
        radial_every=int(cfg["radial_refresh_every"]),
        g0=g0,
        rk_steps=rk_steps,
        n_blocks=int(cfg["min_blocks"]),
        progress_cb=lambda s, tot: emit_progress("su2_control", s, tot),
    )

    ward_checks = []
    all_ward_ok = True
    max_im_drift = 0.0
    for rep in res["replicas"]:
        wrw = rep["ward_rw"]
        z_val = abs(wrw["real_ratio"] - target) / wrw["real_se"] if wrw["real_se"] else float("inf")
        ok = z_val <= float(cfg["ward_z_max"]) and abs(rep["total_phase"]["mean_re"] - 1.0) <= 1e-6
        if not ok:
            all_ward_ok = False
        max_im_drift = max(max_im_drift, float(rep["im_drift_max"]))
        ward_checks.append(
            {
                "T": rep["T"],
                "ward_rw": wrw["real_ratio"],
                "ward_se": wrw["real_se"],
                "z_from_54": float(z_val),
                "logdet_j_mean": rep["logdet_j_mean"],
                "delta_s_re_mean": rep["delta_s_re_mean"],
                "phase_re": rep["total_phase"]["mean_re"],
                "pass": bool(ok),
            }
        )

    top_logdet = abs(float(res["replicas"][-1]["logdet_j_mean"]))
    active_jac_ok = top_logdet >= float(cfg["min_abs_logdet_shift_Tmax"])
    swap_ok = float(res["min_swap_rate"]) >= float(cfg["min_swap_accept"])
    drift_ok = max_im_drift <= float(cfg["max_im_drift"])
    passed = all_ward_ok and active_jac_ok and swap_ok and drift_ok

    summary = {k: v for k, v in res.items() if not k.startswith("raw_")}
    summary.update(
        {
            "ward_target": target,
            "ward_checks": ward_checks,
            "top_abs_logdet_j_mean": top_logdet,
            "active_jacobian_nontrivial": bool(active_jac_ok),
            "swap_ok": bool(swap_ok),
            "drift_ok": bool(drift_ok),
            "grade": "PASS" if passed else "FAIL",
        }
    )
    return summary


def stage_su3_reality_and_ref() -> dict[str, object]:
    """Certify N=3 real-subspace invariance obstruction + real-axis T=0 HMC & D4 export."""
    t0 = time.process_time()
    cfg = DESIGN["stages"]["su3_reality_and_ref"]
    g0 = float(DESIGN["flow_parameters"]["g0"])
    rk_steps = int(DESIGN["flow_parameters"]["rk_steps_nominal"])
    model = HolomorphicIKKT(3)
    target = float(DESIGN["conventions"]["ward_targets"]["3"])

    # 1. Real-axis T=0 HMC reference + nickel D4 export.
    t0_ref = run_t0_reference_hmc(
        model=model,
        seed=int(cfg["seed"]),
        init_kind="spread",
        warmup=int(cfg["t0_ref_warmup"]),
        sweeps=int(cfg["t0_ref_sweeps"]),
        h_init=float(cfg["hmc_h"]),
        steps_range=(int(cfg["hmc_steps_range"][0]), int(cfg["hmc_steps_range"][1])),
        radial_every=int(cfg["radial_refresh_every"]),
        d4_p_grid=[float(p) for p in cfg["d4_p_grid"]],
        n_blocks=int(cfg["min_blocks"]),
        progress_cb=lambda s, tot: emit_progress("su3_t0_ref", s, tot),
    )

    # 2. Certify real-subspace invariance over 32 independent real SU(3) configurations.
    rng = np.random.default_rng(int(cfg["seed"]) + 100)
    n_probes = int(cfg["reality_probe_count"])
    t_probe = float(cfg["reality_probe_T"])
    tol_im = float(cfg["reality_im_tol"])

    max_im_pf = 0.0
    max_im_grad = 0.0
    max_im_z_flowed = 0.0
    pos_signs = 0
    neg_signs = 0
    sign_flips_on_real_flow = 0

    for _ in range(n_probes):
        xr = rng.normal(0.0, 0.50, size=(10, model.d))
        ev = model.evaluate_holomorphic(xr, need_hess=False, need_phase=True)
        pf0 = complex(ev["pf_unit_rel"])
        max_im_pf = max(max_im_pf, abs(pf0.imag))
        max_im_grad = max(max_im_grad, float(np.max(np.abs(ev["grad"].imag))))
        if pf0.real >= 0.0:
            pos_signs += 1
        else:
            neg_signs += 1
        fs = integrate_flow(
            model, xr, t_probe, g0=g0, rk_steps=rk_steps, need_jacobian=False, need_phase=True
        )
        max_im_z_flowed = max(max_im_z_flowed, float(fs["max_imag_z"]))
        if fs["im_drift"] > 1.0:
            sign_flips_on_real_flow += 1

    ward_z = (
        abs(t0_ref["ward_rw"]["real_ratio"] - target) / t0_ref["ward_rw"]["real_se"]
        if t0_ref["ward_rw"]["real_se"]
        else float("inf")
    )
    obstruction_certified = (
        max_im_pf <= tol_im
        and max_im_grad <= tol_im
        and max_im_z_flowed <= tol_im
        and pos_signs > 0
        and neg_signs > 0
        and ward_z <= float(cfg["ward_z_max"])
    )

    cpu_sec = time.process_time() - t0
    return {
        "N": 3,
        "ward_target": target,
        "cpu_seconds": float(cpu_sec),
        "t0_reference": t0_ref,
        "t0_ward_rw_z": float(ward_z),
        "real_subspace_obstruction": {
            "n_probes": n_probes,
            "probe_T": t_probe,
            "max_abs_im_pf_unit": max_im_pf,
            "max_abs_im_grad": max_im_grad,
            "max_abs_im_z_flowed": max_im_z_flowed,
            "pos_sign_count": pos_signs,
            "neg_sign_count": neg_signs,
            "real_nodal_wall_sign_flips": sign_flips_on_real_flow,
            "certified": bool(obstruction_certified),
        },
        "grade": "CERTIFIED" if obstruction_certified else "FAIL",
    }


def stage_su4_flow(kernel_res: dict[str, object]) -> dict[str, object]:
    """Run N=4 T=0 reference + two-start tempered holomorphic flow + multi-T probe + DGX scaling."""
    t_stage = time.process_time()
    cfg = DESIGN["stages"]["su4_flow"]
    prom = DESIGN["promotion_thresholds"]
    g0 = float(DESIGN["flow_parameters"]["g0"])
    rk_steps = int(DESIGN["flow_parameters"]["rk_steps_nominal"])
    model = HolomorphicIKKT(4)
    target = float(DESIGN["conventions"]["ward_targets"]["4"])

    # 1. Real-axis T=0 HMC reference + D4 export + collect decorrelated thermal configs for multi-T scan.
    t0_ref = run_t0_reference_hmc(
        model=model,
        seed=int(cfg["t0_ref_seed"]),
        init_kind="spread",
        warmup=int(cfg["t0_ref_warmup"]),
        sweeps=int(cfg["t0_ref_sweeps"]),
        h_init=float(cfg["hmc_h"]),
        steps_range=(int(cfg["hmc_steps_range"][0]), int(cfg["hmc_steps_range"][1])),
        radial_every=int(cfg["radial_refresh_every"]),
        d4_p_grid=[float(p) for p in cfg["d4_p_grid"]],
        n_blocks=int(cfg["min_blocks"]),
        progress_cb=lambda s, tot: emit_progress("su4_t0_ref", s, tot),
    )

    # 2. Two disjoint starts (spread & near-commuting) of exact tempered holomorphic flow at N=4.
    starts_out: dict[str, dict[str, object]] = {}
    raw_store: dict[str, dict[str, object]] = {}
    for s_name, s_cfg in cfg["starts"].items():
        phase_name = f"su4_{s_name}"
        res = run_tempered_holomorphic_flow(
            model=model,
            seed=int(s_cfg["seed"]),
            init_kind=str(s_cfg["init"]),
            t_ladder=[float(t) for t in cfg["T_ladder"]],
            warmup=int(cfg["warmup"]),
            sweeps=int(cfg["sweeps"]),
            hmc_h=float(cfg["hmc_h"]),
            hmc_steps_range=(int(cfg["hmc_steps_range"][0]), int(cfg["hmc_steps_range"][1])),
            rwm_sigma=float(cfg["rwm_sigma"]),
            radial_every=int(cfg["radial_refresh_every"]),
            g0=g0,
            rk_steps=rk_steps,
            n_blocks=int(cfg["min_blocks"]),
            progress_cb=lambda s, tot, pn=phase_name: emit_progress(pn, s, tot),
        )
        raw_store[s_name] = {
            "raw_total_phase_re": res.pop("raw_total_phase_re"),
            "raw_im_drift": res.pop("raw_im_drift"),
        }
        starts_out[s_name] = res

    # 3. 16-config multi-T flow diagnostic on independent thermal N=4 configurations.
    rng_m = np.random.default_rng(int(cfg["t0_ref_seed"]) + 500)
    x_th = rng_m.normal(0.0, 0.45, size=(10, model.d))
    st_th = model.evaluate_real_pq(x_th)
    steps_rng = (int(cfg["hmc_steps_range"][0]), int(cfg["hmc_steps_range"][1]))
    h_th = float(t0_ref["h_final"])
    for step in range(80):
        x_th, st_th, _ = hmc_step(model, x_th, st_th, h_th, steps_rng, rng_m)
        if (step + 1) % int(cfg["radial_refresh_every"]) == 0:
            x_th, st_th = radial_refresh(model, x_th, st_th, rng_m)

    n_probe_cfgs = int(cfg["multi_T_probe_count"])
    probe_xs = []
    for _ in range(n_probe_cfgs):
        for _ in range(6):
            x_th, st_th, _ = hmc_step(model, x_th, st_th, h_th, steps_rng, rng_m)
        x_th, st_th = radial_refresh(model, x_th, st_th, rng_m)
        probe_xs.append(x_th.copy())

    multi_t_probes: list[dict[str, object]] = []
    flow_times_n4: list[float] = []
    for idx_t, t_val in enumerate(cfg["multi_T_list"]):
        t_val = float(t_val)
        tot_phs, act_phs, jac_phs, drifts, logdets, ds_res, im_zs, disps = [], [], [], [], [], [], [], []
        for idx_c, x_c in enumerate(probe_xs, 1):
            ts = time.process_time()
            fs = integrate_flow(
                model, x_c, t_val, g0=g0, rk_steps=rk_steps, need_jacobian=True, need_phase=True
            )
            flow_times_n4.append(time.process_time() - ts)
            tot_phs.append(fs["total_phase"])
            act_phs.append(fs["action_phase"])
            jac_phs.append(fs["jac_phase"])
            drifts.append(fs["im_drift"])
            logdets.append(fs["logabs_det_j"])
            ds_res.append(fs["delta_s_re"])
            im_zs.append(fs["max_imag_z"])
            disps.append(fs["displacement_norm"])
            if idx_t == len(cfg["multi_T_list"]) - 1:
                emit_progress("su4_multi_T", idx_c, n_probe_cfgs)

        # Exact importance-reweighted phase on M_T from T=0 thermal samples (diagnostic only):
        # weight_ratio = exp(logdetJ - delta_s_re)
        log_w = np.asarray(logdets) - np.asarray(ds_res)
        log_w -= np.max(log_w)
        w_imp = np.exp(log_w)
        ess = float((np.sum(w_imp) ** 2) / np.sum(w_imp ** 2))
        imp_phase_re = float(np.sum(w_imp * np.real(tot_phs)) / np.sum(w_imp))
        multi_t_probes.append(
            {
                "T": t_val,
                "n_configs": n_probe_cfgs,
                "unweighted_total_phase_re": float(np.mean(np.real(tot_phs))),
                "unweighted_action_phase_re": float(np.mean(np.real(act_phs))),
                "unweighted_jac_phase_re": float(np.mean(np.real(jac_phs))),
                "importance_reweighted_phase_re": imp_phase_re,
                "importance_ess": ess,
                "im_drift_median": float(np.median(drifts)),
                "im_drift_max": float(np.max(drifts)),
                "logdet_j_mean": float(np.mean(logdets)),
                "delta_s_re_mean": float(np.mean(ds_res)),
                "max_imag_z_mean": float(np.mean(im_zs)),
                "displacement_mean": float(np.mean(disps)),
            }
        )

    # 4. Pool two-start tempered SU(4) results, grades, and DGX Spark scaling.
    s_spread = starts_out["spread"]
    s_comm = starts_out["commuting"]
    n_rep = len(cfg["T_ladder"])

    mobility_ok = (
        float(s_spread["min_swap_rate"]) >= float(cfg["min_swap_accept"])
        and float(s_comm["min_swap_rate"]) >= float(cfg["min_swap_accept"])
        and int(s_spread["round_trips"]) >= 1
        and int(s_comm["round_trips"]) >= 1
    )

    t0_sec_per_sweep = float(t0_ref["sec_per_sweep"])
    flow_sec_per_replica_sweep = 0.5 * (
        float(s_spread["cpu_seconds"]) + float(s_comm["cpu_seconds"])
    ) / (float(cfg["sweeps"]) * float(n_rep - 1))
    empirical_cost_ratio = flow_sec_per_replica_sweep / max(t0_sec_per_sweep, 1e-9)

    def _pool(m1: float, s1: float, m2: float, s2: float) -> tuple[float, float]:
        w1 = 1.0 / max(s1 * s1, 1e-18)
        w2 = 1.0 / max(s2 * s2, 1e-18)
        return float((w1 * m1 + w2 * m2) / (w1 + w2)), float(1.0 / math.sqrt(w1 + w2))

    per_t_pooled = []
    all_start_agree = True
    all_ward_ok = True
    all_stable = True
    any_improved = False
    any_degraded = False
    best_t_idx = 1
    best_phase_re = -1e9
    best_jac_phase_ok = False
    best_eff_ok = False

    for k in range(n_rep):
        r_sp = s_spread["replicas"][k]
        r_cm = s_comm["replicas"][k]

        p_diff = abs(r_sp["total_phase"]["mean_re"] - r_cm["total_phase"]["mean_re"])
        p_se_comb = math.hypot(r_sp["total_phase"]["se_re"], r_cm["total_phase"]["se_re"])
        p_start_z = p_diff / p_se_comb if p_se_comb > 0.0 else 0.0

        w_sp = r_sp["ward_rw"]
        w_cm = r_cm["ward_rw"]
        w_start_z = (
            abs(w_sp["real_ratio"] - w_cm["real_ratio"]) / math.hypot(w_sp["real_se"], w_cm["real_se"])
            if (w_sp["real_se"] and w_cm["real_se"])
            else float("inf")
        )
        if p_start_z > float(cfg["start_z_max"]) or w_start_z > float(cfg["start_z_max"]):
            all_start_agree = False

        ph_mean, ph_se = _pool(
            r_sp["total_phase"]["mean_re"], r_sp["total_phase"]["se_re"],
            r_cm["total_phase"]["mean_re"], r_cm["total_phase"]["se_re"],
        )
        act_mean, act_se = _pool(
            r_sp["action_phase"]["mean_re"], r_sp["action_phase"]["se_re"],
            r_cm["action_phase"]["mean_re"], r_cm["action_phase"]["se_re"],
        )
        jac_mean, jac_se = _pool(
            r_sp["jac_phase"]["mean_re"], r_sp["jac_phase"]["se_re"],
            r_cm["jac_phase"]["mean_re"], r_cm["jac_phase"]["se_re"],
        )
        wd_mean, wd_se = _pool(w_sp["real_ratio"], w_sp["real_se"], w_cm["real_ratio"], w_cm["real_se"])
        wd_z = abs(wd_mean - target) / wd_se if wd_se > 0.0 else float("inf")
        if wd_z > float(cfg["ward_z_max"]):
            all_ward_ok = False

        d_mean, d_se = _pool(
            r_sp["phase_diff_re_vs_t0"]["mean"], max(r_sp["phase_diff_re_vs_t0"]["se"], 1e-9),
            r_cm["phase_diff_re_vs_t0"]["mean"], max(r_cm["phase_diff_re_vs_t0"]["se"], 1e-9),
        )
        d_z = d_mean / d_se if (k > 0 and d_se > 0.0) else 0.0

        drifts_all = np.asarray(
            raw_store["spread"]["raw_im_drift"][k] + raw_store["commuting"]["raw_im_drift"][k],
            dtype=np.float64,
        )
        bad_frac = float(np.mean(drifts_all > float(cfg["bad_im_drift_cutoff"])))
        med_drift = float(np.median(drifts_all))
        max_drift = float(np.max(drifts_all))
        sv_m_vals = [v for v in (r_sp["sv_min_M_min"], r_cm["sv_min_M_min"]) if v is not None]
        sv_j_vals = [v for v in (r_sp["sv_min_J_min"], r_cm["sv_min_J_min"]) if v is not None]
        sv_m_min = float(min(sv_m_vals)) if sv_m_vals else None
        sv_j_min = float(min(sv_j_vals)) if sv_j_vals else None

        if k > 0:
            if (
                bad_frac > float(cfg["max_bad_trajectory_frac"])
                or med_drift > float(cfg["max_im_drift_median"])
                or (sv_m_min is not None and sv_m_min < float(cfg["min_sv_cutoff"]))
                or (sv_j_min is not None and sv_j_min < float(cfg["min_sv_cutoff"]))
            ):
                all_stable = False

        ph0_ref = per_t_pooled[0]["total_phase_re"] if k > 0 else ph_mean
        phase_sq_gain = float((ph_mean * ph_mean) / max(ph0_ref * ph0_ref, 1e-12)) if k > 0 else 1.0
        eff_ratio = float(phase_sq_gain / empirical_cost_ratio) if k > 0 else 1.0

        if k > 0:
            if d_z >= float(prom["phase_gain_sigma_min"]):
                any_improved = True
            if d_z <= -float(prom["phase_degradation_sigma_stop"]):
                any_degraded = True
            if ph_mean > best_phase_re:
                best_phase_re = ph_mean
                best_t_idx = k
                best_jac_phase_ok = abs(jac_mean) >= float(prom["min_jacobian_phase_abs"])
                best_eff_ok = eff_ratio >= float(prom["min_efficiency_ratio_for_go"])

        per_t_pooled.append(
            {
                "index": k,
                "T": float(cfg["T_ladder"][k]),
                "total_phase_re": ph_mean,
                "total_phase_se": ph_se,
                "action_phase_re": act_mean,
                "action_phase_se": act_se,
                "jac_phase_re": jac_mean,
                "jac_phase_se": jac_se,
                "phase_diff_vs_t0": d_mean,
                "phase_diff_se": d_se,
                "phase_diff_z": float(d_z),
                "ward_rw": wd_mean,
                "ward_se": wd_se,
                "ward_z_from_270": float(wd_z),
                "start_phase_z": float(p_start_z),
                "start_ward_z": float(w_start_z),
                "im_drift_median": med_drift,
                "im_drift_max": max_drift,
                "bad_trajectory_frac": bad_frac,
                "sv_min_M_min": sv_m_min,
                "sv_min_J_min": sv_j_min,
                "phase_sq_gain_vs_t0": phase_sq_gain,
                "efficiency_ratio_vs_t0": eff_ratio,
            }
        )

    if any_improved:
        phase_grade = "IMPROVED"
    elif any_degraded:
        phase_grade = "DEGRADED"
    else:
        phase_grade = "NEUTRAL"

    mean_n4_flow_sec = float(np.mean(flow_times_n4))
    d_arr = np.array([30.0, 80.0, 150.0])
    t_arr = np.array(
        [
            float(kernel_res["per_N"]["2"]["flow_with_jac_cpu_sec"]),
            float(kernel_res["per_N"]["3"]["flow_with_jac_cpu_sec"]),
            mean_n4_flow_sec,
        ]
    )
    slope, intercept = np.polyfit(np.log(d_arr), np.log(t_arr), 1)
    proj_n5_cpu_sec = float(math.exp(intercept + slope * math.log(240.0)))
    proj_n6_cpu_sec = float(math.exp(intercept + slope * math.log(350.0)))
    gpu_speedup = float(cfg["dgx_spark_fp64_speedup_conservative"])
    proj_n4_dgx_sec = mean_n4_flow_sec / gpu_speedup
    proj_n5_dgx_sec = proj_n5_cpu_sec / gpu_speedup
    dgx_feasible = proj_n5_dgx_sec <= float(cfg["dgx_spark_feasibility_sec_per_sample_max"])

    cpu_sec = time.process_time() - t_stage
    return {
        "N": 4,
        "ward_target": target,
        "cpu_seconds": float(cpu_sec),
        "t0_reference": t0_ref,
        "starts": starts_out,
        "pooled_by_T": per_t_pooled,
        "multi_T_probes": multi_t_probes,
        "best_nonzero_T_index": int(best_t_idx),
        "best_nonzero_T": float(cfg["T_ladder"][best_t_idx]),
        "t0_sec_per_sweep": t0_sec_per_sweep,
        "flow_sec_per_replica_sweep": float(flow_sec_per_replica_sweep),
        "empirical_sweep_cost_ratio": float(empirical_cost_ratio),
        "scaling": {
            "D_values": [30, 80, 150],
            "measured_flow_jac_cpu_sec": [float(v) for v in t_arr],
            "fitted_D_exponent": float(slope),
            "projected_N5_D240_cpu_sec": proj_n5_cpu_sec,
            "projected_N6_D350_cpu_sec": proj_n6_cpu_sec,
            "dgx_spark_fp64_speedup_assumed": gpu_speedup,
            "projected_N4_dgx_sec": float(proj_n4_dgx_sec),
            "projected_N5_dgx_sec": float(proj_n5_dgx_sec),
            "dgx_feasibility_threshold_sec": float(cfg["dgx_spark_feasibility_sec_per_sample_max"]),
        },
        "grades": {
            "su4_mobility_and_starts": "PASS" if (mobility_ok and all_start_agree) else "FAIL",
            "su4_cauchy_ward": "PASS" if all_ward_ok else "FAIL",
            "su4_flow_stability": "PASS" if all_stable else "FAIL",
            "su4_phase_improvement": phase_grade,
            "su4_jacobian_phase": "PASS" if best_jac_phase_ok else "FAIL",
            "su4_efficiency_vs_reweight": "PASS" if best_eff_ok else "FAIL",
            "su4_dgx_cost_feasibility": "PASS" if dgx_feasible else "FAIL",
        },
    }


def main() -> None:
    mem_avail_mb = wait_for_memory_guard()
    load1 = wait_for_load()
    hard_cap = int(DESIGN["budget_cpu_seconds"]["hard_cap"])
    resource.setrlimit(resource.RLIMIT_CPU, (hard_cap - 30, hard_cap))
    emit_plan()

    t_all = time.process_time()
    kernel_res = stage_kernel_checks()
    dump_json(ROOT / "kernel_checks.json", kernel_res)
    if (
        kernel_res["kernel_cross_check_grade"] != "PASS"
        or kernel_res["jacobian_fd_check_grade"] != "PASS"
        or kernel_res["negative_controls_grade"] != "PASS"
    ):
        raise SystemExit("Stage 1 kernel/Jacobian/negative-control verification failed.")

    su2_res = stage_su2_control()
    dump_json(ROOT / "su2_control.json", su2_res)

    su3_res = stage_su3_reality_and_ref()
    dump_json(ROOT / "su3_reality_and_ref.json", su3_res)

    su4_res = stage_su4_flow(kernel_res)
    dump_json(ROOT / "su4_flow.json", su4_res)

    grades = {
        "kernel_cross_check": kernel_res["kernel_cross_check_grade"],
        "jacobian_fd_check": kernel_res["jacobian_fd_check_grade"],
        "negative_controls": kernel_res["negative_controls_grade"],
        "su2_zero_bias_control": su2_res["grade"],
        "su3_real_invariance_obstruction": su3_res["grade"],
        "su4_mobility_and_starts": su4_res["grades"]["su4_mobility_and_starts"],
        "su4_cauchy_ward": su4_res["grades"]["su4_cauchy_ward"],
        "su4_flow_stability": su4_res["grades"]["su4_flow_stability"],
        "su4_phase_improvement": su4_res["grades"]["su4_phase_improvement"],
        "su4_jacobian_phase": su4_res["grades"]["su4_jacobian_phase"],
        "su4_efficiency_vs_reweight": su4_res["grades"]["su4_efficiency_vs_reweight"],
        "su4_dgx_cost_feasibility": su4_res["grades"]["su4_dgx_cost_feasibility"],
    }
    verdict_val = compute_verdict(grades)
    total_cpu = time.process_time() - t_all

    best_k = su4_res["best_nonzero_T_index"]
    best_row = su4_res["pooled_by_T"][best_k]

    results = {
        "verdict": verdict_val,
        "grades": grades,
        "host": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
            "load1_at_start": load1,
            "mem_available_mb_at_start": mem_avail_mb,
            "estimated_peak_rss_mb": ESTIMATED_PEAK_RSS_MB,
            "peak_rss_mb": get_peak_rss_mb(),
        },
        "budget": {
            "total_cpu_seconds": float(total_cpu),
            "hard_cap_seconds": hard_cap,
            "stage_cpu_seconds": {
                "kernel_checks": kernel_res["cpu_seconds"],
                "su2_control": su2_res["cpu_seconds"],
                "su3_reality_and_ref": su3_res["cpu_seconds"],
                "su4_flow": su4_res["cpu_seconds"],
            },
            "caps_pass": bool(total_cpu <= hard_cap),
        },
        "headlines": {
            "su2_Tmax_ward_rw": su2_res["ward_checks"][-1]["ward_rw"],
            "su2_Tmax_ward_se": su2_res["ward_checks"][-1]["ward_se"],
            "su2_Tmax_abs_logdet_j": su2_res["top_abs_logdet_j_mean"],
            "su3_max_im_z_flowed": su3_res["real_subspace_obstruction"]["max_abs_im_z_flowed"],
            "su3_t0_avg_sign": su3_res["t0_reference"]["phase"]["mean_re"],
            "su3_t0_avg_sign_se": su3_res["t0_reference"]["phase"]["se_re"],
            "su3_t0_ward_rw": su3_res["t0_reference"]["ward_rw"]["real_ratio"],
            "su4_t0_ref_phase_re": su4_res["t0_reference"]["phase"]["mean_re"],
            "su4_t0_ref_phase_se": su4_res["t0_reference"]["phase"]["se_re"],
            "su4_tempered_t0_phase_re": su4_res["pooled_by_T"][0]["total_phase_re"],
            "su4_tempered_t0_phase_se": su4_res["pooled_by_T"][0]["total_phase_se"],
            "su4_best_T": best_row["T"],
            "su4_best_T_phase_re": best_row["total_phase_re"],
            "su4_best_T_phase_se": best_row["total_phase_se"],
            "su4_best_T_phase_diff_z": best_row["phase_diff_z"],
            "su4_best_T_action_phase_re": best_row["action_phase_re"],
            "su4_best_T_jac_phase_re": best_row["jac_phase_re"],
            "su4_best_T_ward_rw": best_row["ward_rw"],
            "su4_best_T_ward_se": best_row["ward_se"],
            "su4_best_T_efficiency_ratio": best_row["efficiency_ratio_vs_t0"],
            "su4_empirical_sweep_cost_ratio": su4_res["empirical_sweep_cost_ratio"],
            "su4_flow_jac_cpu_sec": su4_res["scaling"]["measured_flow_jac_cpu_sec"][2],
            "su4_fitted_D_exponent": su4_res["scaling"]["fitted_D_exponent"],
            "su5_projected_cpu_sec": su4_res["scaling"]["projected_N5_D240_cpu_sec"],
            "su5_projected_dgx_sec": su4_res["scaling"]["projected_N5_dgx_sec"],
        },
    }
    dump_json(ROOT / "results.json", results)
    print(f"D3 preflight completed: verdict={verdict_val}, cpu={total_cpu:.2f}s", flush=True)


if __name__ == "__main__":
    main()
