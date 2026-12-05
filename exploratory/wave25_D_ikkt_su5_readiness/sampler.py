"""Phase-quenched HMC chain runner with synchronized D4 (@nickel) and D5 (@pumice) exporters."""
from __future__ import annotations

import math
import time
from typing import Any, Callable, Dict, List, Optional, Sequence
import numpy as np

from exporters import D4BlockAccumulator, D5PhaseBinAccumulator
from kernel import MasslessIKKTKernel
from stats import analyze_chain, geyer_iat

OBS_KEYS = (
    "ward",
    "radius",
    "radius2",
    "commutator_ratio",
    "gap3",
    "gap4",
    "lambda1",
    "lambda2",
    "lambda3",
    "lambda4",
    "lambda5",
    "lambda6",
    "lambda7",
    "lambda8",
    "lambda9",
    "lambda10",
)


def run_hmc_chain(
    N: int,
    chain_name: str,
    start_kind: str,
    seed: int,
    burn: int,
    target_rows: int,
    h_init: float,
    min_steps: int = 7,
    max_steps: int = 15,
    radial_refresh_every: int = 8,
    d4_momenta: Sequence[float] = (0.0, 0.5, 1.0, 1.5),
    export_block_size: int = 200,
    max_wall_seconds: Optional[float] = None,
    checkpoint_40pct_tau_stop: Optional[float] = None,
    progress_cb: Optional[Callable[[int, int, Dict[str, float]], None]] = None,
) -> Dict[str, Any]:
    """Run one phase-quenched massless Euclidean IKKT HMC chain and return stats + D4/D5 exports."""
    ker = MasslessIKKTKernel(N)
    rng = np.random.default_rng(seed)
    x = ker.make_initial_config(start_kind, rng)
    S_pq, _, _ = ker.pq_action_only(x)

    h = float(h_init)
    h_min, h_max = 0.010, 0.120
    adapt_until = min(burn, 500)
    adapt_win_acc = 0
    adapt_win_cnt = 0

    t0_wall = time.perf_counter()
    t0_cpu = time.process_time()

    # Warmup phase (step size adapted every 50 sweeps during first adapt_until sweeps, then frozen)
    burn_acc = 0
    burn_err = 0
    for sweep in range(1, burn + 1):
        n_steps = int(rng.integers(min_steps, max_steps + 1))
        h_eff = h * float(rng.uniform(0.9, 1.1))
        x, S_pq, acc, err = ker.hmc_sweep(x, h_eff, n_steps, rng, S_pq_curr=S_pq)
        burn_acc += int(acc)
        burn_err += int(err)
        if sweep <= adapt_until:
            adapt_win_acc += int(acc)
            adapt_win_cnt += 1
            if adapt_win_cnt == 50:
                rate = adapt_win_acc / 50.0
                h = float(np.clip(h * math.exp(0.5 * (rate - 0.78)), h_min, h_max))
                adapt_win_acc = 0
                adapt_win_cnt = 0
        if sweep % radial_refresh_every == 0:
            x = ker.conditional_radial_refresh(x, rng)
            S_pq, _, _ = ker.pq_action_only(x)

    burn_wall = time.perf_counter() - t0_wall
    burn_cpu = time.process_time() - t0_cpu

    # Production measurement phase
    obs_buf: Dict[str, List[float]] = {k: [] for k in OBS_KEYS}
    w_re_list: List[float] = []
    w_im_list: List[float] = []
    prod_acc = 0
    prod_err = 0

    d4_blocks: List[Dict[str, Any]] = []
    d5_blocks: List[Dict[str, Any]] = []
    cur_d4 = D4BlockAccumulator(d4_momenta)
    cur_d5 = D5PhaseBinAccumulator(n_bins=16)
    block_id = 0

    checkpoint_triggered = False
    checkpoint_tau_max: Optional[float] = None
    checkpoint_row = int(0.4 * target_rows)
    stopped_by_budget = False

    t_prod_wall = time.perf_counter()
    t_prod_cpu = time.process_time()

    for row in range(1, target_rows + 1):
        if max_wall_seconds is not None and (time.perf_counter() - t0_wall) >= max_wall_seconds:
            stopped_by_budget = True
            break

        n_steps = int(rng.integers(min_steps, max_steps + 1))
        h_eff = h * float(rng.uniform(0.9, 1.1))
        x, S_pq, acc, err = ker.hmc_sweep(x, h_eff, n_steps, rng, S_pq_curr=S_pq)
        prod_acc += int(acc)
        prod_err += int(err)

        # Measure PRE-REFRESH observables (so Ward 4<S_B> is never mechanically enforced by radial refresh)
        obs = ker.compute_observables(x)
        log_pf, w = ker.fermion_logabs_and_unit_phase(x, engine="parlett_reid")

        for k in OBS_KEYS:
            obs_buf[k].append(obs[k])
        w_re_list.append(float(w.real))
        w_im_list.append(float(w.imag))

        # Feed synchronized D4 (@nickel) and D5 (@pumice) accumulators
        X_mats = ker.coords_to_matrices(x)
        cur_d4.add_matrix_config(w, X_mats)
        cur_d5.add_phase(w, log_abs=log_pf)

        if cur_d4.count >= export_block_size:
            d4_blocks.append(cur_d4.to_record(N=N, start=start_kind, chain=chain_name, block_id=block_id))
            d5_blocks.append(cur_d5.to_record(N=N, start=start_kind, chain=chain_name, block_id=block_id))
            block_id += 1
            cur_d4 = D4BlockAccumulator(d4_momenta)
            cur_d5 = D5PhaseBinAccumulator(n_bins=16)

        # Exact conditional radial refresh AFTER recording pre-refresh Ward & observables
        if row % radial_refresh_every == 0:
            x = ker.conditional_radial_refresh(x, rng)
            S_pq, _, _ = ker.pq_action_only(x)

        # Optional 40% mixing checkpoint (per @swift-quartz #96)
        if checkpoint_40pct_tau_stop is not None and row == checkpoint_row and row >= 200:
            tau_chk = max(
                geyer_iat(np.array(w_re_list)),
                geyer_iat(np.array(obs_buf["radius"])),
                geyer_iat(np.array(obs_buf["ward"])),
            )
            checkpoint_tau_max = float(tau_chk)
            if tau_chk > checkpoint_40pct_tau_stop:
                checkpoint_triggered = True
                break

        if progress_cb is not None and (row % 200 == 0 or row == target_rows):
            progress_cb(
                row,
                target_rows,
                {
                    "acc": prod_acc / row,
                    "phase_re_mean": float(np.mean(w_re_list)),
                    "ward_pq_mean": float(np.mean(obs_buf["ward"])),
                },
            )

    # Flush partial trailing export block only if non-empty
    if cur_d4.count > 0:
        d4_blocks.append(cur_d4.to_record(N=N, start=start_kind, chain=chain_name, block_id=block_id))
        d5_blocks.append(cur_d5.to_record(N=N, start=start_kind, chain=chain_name, block_id=block_id))

    prod_wall = time.perf_counter() - t_prod_wall
    prod_cpu = time.process_time() - t_prod_cpu
    n_measured = len(w_re_list)

    obs_arrays = {k: np.array(obs_buf[k], dtype=np.float64) for k in OBS_KEYS}
    w_re_arr = np.array(w_re_list, dtype=np.float64)
    w_im_arr = np.array(w_im_list, dtype=np.float64)

    stats = analyze_chain(
        N=N,
        obs_rows=obs_arrays,
        w_re=w_re_arr,
        w_im=w_im_arr,
        acceptance=(prod_acc / max(1, n_measured)),
        numeric_error_rate=(prod_err / max(1, n_measured)),
    )

    # Truncated-prefix negative control check (first 100 rows must fail block qualification)
    trunc_check = None
    if n_measured >= 100:
        trunc_obs = {k: obs_arrays[k][:100] for k in OBS_KEYS}
        t_stats = analyze_chain(
            N=N,
            obs_rows=trunc_obs,
            w_re=w_re_arr[:100],
            w_im=w_im_arr[:100],
            acceptance=(prod_acc / max(1, n_measured)),
            numeric_error_rate=(prod_err / max(1, n_measured)),
        )
        trunc_check = {"qualified_blocks": t_stats["qualified_blocks"], "rejected_as_expected": not t_stats["qualified_blocks"]}

    return {
        "chain_name": chain_name,
        "N": N,
        "start_kind": start_kind,
        "seed": seed,
        "burn": burn,
        "h_init": h_init,
        "h_frozen": h,
        "min_steps": min_steps,
        "max_steps": max_steps,
        "burn_acceptance": burn_acc / max(1, burn),
        "burn_wall_s": float(burn_wall),
        "burn_cpu_s": float(burn_cpu),
        "prod_rows": int(n_measured),
        "prod_wall_s": float(prod_wall),
        "prod_cpu_s": float(prod_cpu),
        "wall_ms_per_prod_sweep": float(1000.0 * prod_wall / max(1, n_measured)),
        "cpu_ms_per_prod_sweep": float(1000.0 * prod_cpu / max(1, n_measured)),
        "stopped_by_budget": stopped_by_budget,
        "checkpoint_40pct_tau_max": checkpoint_tau_max,
        "checkpoint_40pct_triggered": checkpoint_triggered,
        "truncated_100_control": trunc_check,
        "stats": stats,
        "d4_blocks": d4_blocks,
        "d5_blocks": d5_blocks,
    }
