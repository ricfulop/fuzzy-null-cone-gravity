"""Portable DGX Spark (spark-0808 / GB10 Blackwell) FP64 GPU vs CPU throughput & parity benchmark.

Implements:
- Erratum 68 memory guard (reads /proc/meminfo MemAvailable on Linux; backs off if
  MemAvailable < 2 * estimated_peak_rss_mb) and peak RSS reporting.
- Exact batched PyTorch FP64 (float64 / complex128) massless IKKT fermion matrix assembly,
  bosonic action/grad, and LU-solve fermion force for N = 2, 3, 4, 5, 6 and batch sizes B = 1, 4, 8, 16.
- Strict <= 1e-11 numerical parity check between GB10 GPU FP64 and independent CPU kernel.
"""
from __future__ import annotations

import math
import os
import platform
import resource
import sys
import time
from typing import Any, Dict, List, Optional, Sequence
import numpy as np

from kernel import MasslessIKKTKernel


def get_mem_available_mb() -> Optional[float]:
    """Return available system memory in MiB from /proc/meminfo on Linux, else None."""
    meminfo = "/proc/meminfo"
    if os.path.isfile(meminfo):
        with open(meminfo, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    parts = line.split()
                    if len(parts) >= 2:
                        return float(parts[1]) / 1024.0
    return None


def get_peak_rss_mb() -> float:
    """Return process peak RSS in MiB (handles macOS bytes vs Linux KiB)."""
    ru = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if sys.platform == "darwin":
        return ru / (1024.0 * 1024.0)
    return ru / 1024.0


def get_host_telemetry() -> Dict[str, Any]:
    load1, load5, load15 = os.getloadavg()
    return {
        "hostname": platform.node(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python_version": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "loadavg_1_5_15": [float(load1), float(load5), float(load15)],
        "mem_available_mb": get_mem_available_mb(),
        "peak_rss_mb": get_peak_rss_mb(),
    }


def _torch_batched_pq_action_and_grad(
    torch_mod: Any,
    x_b: Any,  # (B, 10, d) float64
    T_c: Any,  # (d, N, N) complex128
    L_c_ab: Any,  # (d, d*d) float64
    L_ab_c: Any,  # (d*d, d) complex128
    neg_i_gbar: Any,  # (10, 16, 16) complex128
    gbar_flat: Any,  # (10, 256) complex128
    eye_M: Any,  # (1, dim_M, dim_M) complex128
    d: int,
    dim_M: int,
) -> tuple[Any, Any, Any, Any]:
    """Exact batched FP64 (complex128) bosonic + fermionic action & gradient on GPU/CPU."""
    B = x_b.shape[0]
    # 1. Bosonic action and gradient in N x N matrices (use 'm' for batch index)
    # X: (B, 10, N, N) complex128
    X = torch_mod.einsum("mia,ajk->mijk", x_b.to(torch_mod.complex128), T_c)
    prod = torch_mod.einsum("miak,mjkb->mijab", X, X)
    comm = prod - prod.transpose(1, 2)
    S_B = 0.25 * torch_mod.sum(comm.real * comm.real + comm.imag * comm.imag, dim=(1, 2, 3, 4))

    term1 = torch_mod.einsum("mjak,mijkb->miab", X, comm)
    term2 = torch_mod.einsum("mijak,mjkb->miab", comm, X)
    dS_dX = -(term1 - term2)
    grad_B = torch_mod.einsum("aij,mkji->mka", T_c, dS_dX).real

    # 2. Fermion matrix assembly: F_real (B, 10, d, d)
    F_real = torch_mod.matmul(x_b, L_c_ab).reshape(B, 10, d, d)
    # M_4d: (B, 16, d, 16, d) -> (B, dim_M, dim_M)
    M_4d = torch_mod.einsum("iab,micd->macbd", neg_i_gbar, F_real.to(torch_mod.complex128))
    M = M_4d.reshape(B, dim_M, dim_M)

    # 3. Single batched LU factorization + solve for log|Pf| and W = M^{-1}
    lu, pivots = torch_mod.linalg.lu_factor(M)
    diag = torch_mod.diagonal(lu, dim1=-2, dim2=-1)
    log_abs_pf = 0.5 * torch_mod.sum(torch_mod.log(torch_mod.abs(diag)), dim=-1)
    rhs = eye_M.expand(B, dim_M, dim_M)
    W = torch_mod.linalg.lu_solve(lu, pivots, rhs)

    # 4. Spin-first force contraction
    W4 = W.reshape(B, 16, d, 16, d)
    W_sc = W4.permute(0, 1, 3, 2, 4).reshape(B, 256, d * d)
    K_flat = torch_mod.matmul(gbar_flat.unsqueeze(0), W_sc)  # (B, 10, d*d)
    tr_term = torch_mod.matmul(K_flat, L_ab_c.unsqueeze(0))  # (B, 10, d)
    grad_F = -0.5 * tr_term.imag  # Re(1j * z) = -Im(z)
    return S_B - log_abs_pf, S_B, log_abs_pf, grad_B + grad_F


def run_spark_fp64_benchmark(
    N_values: Sequence[int] = (2, 3, 4, 5, 6),
    batch_sizes: Sequence[int] = (1, 4, 8, 16),
    est_gpu_peak_mb: float = 2500.0,
    seed: int = 25099,
) -> Dict[str, Any]:
    """Benchmark CPU (SciPy LAPACK) vs GB10 GPU (PyTorch FP64) with parity and memory guard."""
    tele_before = get_host_telemetry()
    mem_avail = tele_before["mem_available_mb"]

    # Check whether PyTorch + CUDA are available and memory guard allows GPU allocation
    torch_info: Dict[str, Any] = {
        "torch_installed": False,
        "cuda_available": False,
        "device_name": None,
        "gpu_skipped_by_mem_guard": False,
    }
    torch_mod = None
    allow_gpu = mem_avail is None or (mem_avail >= 2.0 * est_gpu_peak_mb)
    if not allow_gpu:
        torch_info["gpu_skipped_by_mem_guard"] = True
    else:
        try:
            import torch as _torch  # type: ignore

            torch_mod = _torch
            torch_info["torch_installed"] = True
            torch_info["torch_version"] = str(_torch.__version__)
            torch_info["cuda_version"] = str(_torch.version.cuda)
            if _torch.cuda.is_available():
                torch_info["cuda_available"] = True
                torch_info["device_name"] = str(_torch.cuda.get_device_name(0))
                props = _torch.cuda.get_device_properties(0)
                torch_info["gpu_total_mem_mb"] = float(props.total_memory / (1024.0 * 1024.0))
        except Exception as exc:
            torch_info["import_error"] = str(exc)

    rng = np.random.default_rng(seed)
    per_N: Dict[str, Any] = {}
    all_parity_pass = True
    gpu_beats_cpu_at_n5 = False

    for N in N_values:
        ker = MasslessIKKTKernel(N)
        x_single = rng.normal(0.0, 0.45, size=(10, ker.d))
        p_single = rng.standard_normal(x_single.shape)

        # CPU reference parity + timing (11-step leapfrog without phase, plus 1 full force+action)
        S_pq_cpu, grad_cpu = ker.pq_action_and_grad(x_single)
        S_B_cpu = ker.bosonic_action_only(x_single)
        log_pf_cpu = S_B_cpu - S_pq_cpu

        # Time 11 force evaluations on CPU (matching 11-step leapfrog cost)
        reps_cpu = 4 if N <= 4 else (2 if N == 5 else 1)
        cpu_step_times = []
        for _ in range(reps_cpu):
            t0 = time.perf_counter()
            for _s in range(11):
                _ = ker.pq_grad_only(x_single)
            cpu_step_times.append(time.perf_counter() - t0)
        cpu_11step_ms = float(1000.0 * np.median(cpu_step_times))

        # Also time 1 Parlett-Reid phase evaluation on CPU
        t0_pr = time.perf_counter()
        _ = ker.fermion_logabs_and_unit_phase(x_single, engine="parlett_reid")
        cpu_pf_ms = float(1000.0 * (time.perf_counter() - t0_pr))

        gpu_entry: Dict[str, Any] = {"available": False}
        if torch_mod is not None and torch_info["cuda_available"]:
            dev = torch_mod.device("cuda:0")
            T_c = torch_mod.tensor(ker.T, dtype=torch_mod.complex128, device=dev)
            L_c_ab = torch_mod.tensor(ker._L_c_ab, dtype=torch_mod.float64, device=dev)
            L_ab_c = torch_mod.tensor(ker._L_ab_c, dtype=torch_mod.complex128, device=dev)
            neg_i_gbar = torch_mod.tensor(-1j * ker.gbar, dtype=torch_mod.complex128, device=dev)
            gbar_flat = torch_mod.tensor(ker._gbar_flat, dtype=torch_mod.complex128, device=dev)
            eye_M = torch_mod.eye(ker.dim_M, dtype=torch_mod.complex128, device=dev).unsqueeze(0)

            # 1. Exact FP64 parity check on B=1
            x_t = torch_mod.tensor(x_single[None, :, :], dtype=torch_mod.float64, device=dev)
            with torch_mod.no_grad():
                S_pq_g, S_B_g, log_pf_g, grad_g = _torch_batched_pq_action_and_grad(
                    torch_mod, x_t, T_c, L_c_ab, L_ab_c, neg_i_gbar, gbar_flat, eye_M, ker.d, ker.dim_M
                )
            torch_mod.cuda.synchronize()

            sb_err = abs(float(S_B_g[0].item()) - S_B_cpu) / max(1.0, abs(S_B_cpu))
            lp_err = abs(float(log_pf_g[0].item()) - log_pf_cpu) / max(1.0, abs(log_pf_cpu))
            gr_np = grad_g[0].cpu().numpy()
            gr_err = float(np.linalg.norm(gr_np - grad_cpu) / max(1.0, float(np.linalg.norm(grad_cpu))))
            parity_ok = bool(max(sb_err, lp_err, gr_err) < 1e-11)
            all_parity_pass = all_parity_pass and parity_ok

            # 2. Batched 11-step throughput benchmark for B in batch_sizes
            batch_timings: Dict[str, Any] = {}
            best_gpu_ms_per_chain = float("inf")
            for B in batch_sizes:
                x_batch = torch_mod.tensor(
                    rng.normal(0.0, 0.45, size=(B, 10, ker.d)),
                    dtype=torch_mod.float64,
                    device=dev,
                )
                # Warmup GPU kernels
                with torch_mod.no_grad():
                    _ = _torch_batched_pq_action_and_grad(
                        torch_mod, x_batch, T_c, L_c_ab, L_ab_c, neg_i_gbar, gbar_flat, eye_M, ker.d, ker.dim_M
                    )
                torch_mod.cuda.synchronize()

                reps_g = 3 if N <= 5 else 2
                times_g = []
                for _ in range(reps_g):
                    torch_mod.cuda.synchronize()
                    t0_g = time.perf_counter()
                    with torch_mod.no_grad():
                        for _s in range(11):
                            _ = _torch_batched_pq_action_and_grad(
                                torch_mod, x_batch, T_c, L_c_ab, L_ab_c, neg_i_gbar, gbar_flat, eye_M, ker.d, ker.dim_M
                            )
                    torch_mod.cuda.synchronize()
                    times_g.append(time.perf_counter() - t0_g)
                wall_ms_batch = float(1000.0 * np.median(times_g))
                ms_per_chain = wall_ms_batch / float(B)
                best_gpu_ms_per_chain = min(best_gpu_ms_per_chain, ms_per_chain)
                batch_timings[str(B)] = {
                    "batch_size": B,
                    "wall_ms_11step_batch": wall_ms_batch,
                    "wall_ms_11step_per_chain": ms_per_chain,
                    "speedup_vs_cpu_force_11step": float(cpu_11step_ms / ms_per_chain),
                    "speedup_vs_cpu_total_with_cpu_pf": float((cpu_11step_ms + cpu_pf_ms) / (ms_per_chain + cpu_pf_ms)),
                }

            torch_mod.cuda.empty_cache()
            if N == 5 and best_gpu_ms_per_chain < cpu_11step_ms:
                gpu_beats_cpu_at_n5 = True

            gpu_entry = {
                "available": True,
                "parity_sb_rel_err": sb_err,
                "parity_logpf_rel_err": lp_err,
                "parity_grad_rel_err": gr_err,
                "parity_pass": parity_ok,
                "batches": batch_timings,
                "best_ms_11step_per_chain": best_gpu_ms_per_chain,
                "best_speedup_force_vs_cpu": float(cpu_11step_ms / best_gpu_ms_per_chain),
            }

        per_N[str(N)] = {
            "N": N,
            "d": ker.d,
            "dim_M": ker.dim_M,
            "cpu_11step_force_ms": cpu_11step_ms,
            "cpu_pfaffian_pr_ms": cpu_pf_ms,
            "cpu_total_11step_plus_pf_ms": cpu_11step_ms + cpu_pf_ms,
            "gpu_fp64": gpu_entry,
        }

    tele_after = get_host_telemetry()
    gpu_ran = bool(torch_info["cuda_available"] and not torch_info["gpu_skipped_by_mem_guard"])

    return {
        "telemetry_before": tele_before,
        "telemetry_after": tele_after,
        "mem_guard": {
            "est_gpu_peak_mb": est_gpu_peak_mb,
            "mem_available_before_mb": mem_avail,
            "mem_guard_passed_for_gpu": allow_gpu,
        },
        "torch_info": torch_info,
        "per_N": per_N,
        "grades": {
            "spark_run_completed": "PASS" if gpu_ran else "INCOMPLETE",
            "spark_fp64_parity": ("PASS" if all_parity_pass else "FAIL") if gpu_ran else "INCOMPLETE",
            "spark_gpu_beats_cpu_at_n5": ("PASS" if gpu_beats_cpu_at_n5 else "FAIL") if gpu_ran else "INCOMPLETE",
        },
    }
