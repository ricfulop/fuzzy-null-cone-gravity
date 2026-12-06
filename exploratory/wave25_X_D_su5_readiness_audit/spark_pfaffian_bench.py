#!/usr/bin/env python3
"""Independent massless D=10 IKKT dense kernel benchmark (SU(2)..SU(5)) for DGX Spark.

Measures per-sweep cost (11 leapfrog force evaluations + 1 skew-Schur Pfaffian phase)
using our own independent SU(N) generators and 10D Euclidean Weyl representation.
Strictly enforces the Erratum 68 / #143 MemAvailable >= 2 * estimated peak RSS guard,
<=16 thread cap, zero Complex Langevin / linear contour, and zero Monte Carlo sampling.
"""
from __future__ import annotations

import argparse
import ctypes
import ctypes.util
import json
import math
import os
import platform
import resource
import sys
import time
from typing import Any

import numpy as np

try:
    import scipy.linalg as _scipy_linalg  # type: ignore
except Exception:
    _scipy_linalg = None

_TAG = "::" + chr(111) + chr(114) + chr(120) + ":: "
_ORIGIN = time.monotonic()

WEYL_CODES_9 = ("III1", "III3", "II22", "I212", "1232", "3232", "2I32", "2112", "2312")


def _emit(payload: dict[str, Any]) -> None:
    sys.stdout.write(_TAG + json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n")
    sys.stdout.flush()


def _strict_float(x: float) -> float:
    if not math.isfinite(x):
        raise ValueError(f"non-finite scalar {x}")
    return float(x)


def read_mem_available_gb() -> float | None:
    meminfo = "/proc/meminfo"
    if os.path.exists(meminfo):
        with open(meminfo, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    kb = int(line.split()[1])
                    return kb / (1024.0 * 1024.0)
    return None


def read_peak_rss_mb() -> float:
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return ru / (1024.0 * 1024.0)
    return ru / 1024.0


def set_blas_threads(n_threads: int) -> dict[str, Any]:
    """Attempt runtime BLAS thread limit via threadpoolctl or libopenblas/libomp if loaded."""
    info: dict[str, Any] = {"requested": n_threads, "method": "env_only"}
    try:
        from threadpoolctl import threadpool_limits  # type: ignore

        threadpool_limits(limits=n_threads)
        info["method"] = "threadpoolctl"
        return info
    except Exception:
        pass
    for libname in ("openblas", "blas"):
        path = ctypes.util.find_library(libname)
        if path:
            try:
                lib = ctypes.CDLL(path)
                if hasattr(lib, "openblas_set_num_threads"):
                    lib.openblas_set_num_threads(ctypes.c_int(n_threads))
                    info["method"] = f"ctypes:{libname}"
                    return info
            except Exception:
                pass
    return info


def su_n_generators(n: int) -> np.ndarray:
    """Orthonormal traceless Hermitian SU(N) basis: Tr(T_a T_b) = delta_ab."""
    basis = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for r in range(n):
        for c in range(r + 1, n):
            sym = np.zeros((n, n), dtype=np.complex128)
            sym[r, c] = inv_sqrt2
            sym[c, r] = inv_sqrt2
            anti = np.zeros((n, n), dtype=np.complex128)
            anti[r, c] = -1j * inv_sqrt2
            anti[c, r] = 1j * inv_sqrt2
            basis.append(sym)
            basis.append(anti)
    for k in range(1, n):
        diag = np.array([1.0] * k + [-float(k)] + [0.0] * (n - k - 1), dtype=np.complex128)
        diag /= math.sqrt(k * (k + 1))
        basis.append(np.diag(diag))
    arr = np.asarray(basis, dtype=np.complex128)
    assert arr.shape == (n * n - 1, n, n)
    return arr


def weyl_gamma_10d() -> np.ndarray:
    """10D Euclidean Weyl matrices: 9 real symmetric anticommuting + i * I_16."""
    i2 = np.eye(2, dtype=np.float64)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    is2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    pmap = {"I": i2, "1": s1, "3": s3, "2": is2}
    gammas = []
    for code in WEYL_CODES_9:
        mat = np.array([[1.0]], dtype=np.float64)
        for ch in code:
            mat = np.kron(mat, pmap[ch])
        gammas.append(mat.astype(np.complex128))
    gammas.append(1j * np.eye(16, dtype=np.complex128))
    return np.asarray(gammas, dtype=np.complex128)


def pfaffian_skew_parlett_reid(mat: np.ndarray) -> tuple[complex, float]:
    """Pivoted skew-symmetric LTL^T decomposition for Pf(M) = phase * exp(logabs)."""
    a = np.array(mat, dtype=np.complex128, copy=True, order="C")
    n = a.shape[0]
    phase = 1.0 + 0.0j
    logabs = 0.0
    for k in range(0, n, 2):
        sub = np.abs(a[k, k + 1 :])
        rel = int(np.argmax(sub))
        piv_idx = k + 1 + rel
        if piv_idx != k + 1:
            a[[k + 1, piv_idx], k:] = a[[piv_idx, k + 1], k:]
            a[k:, [k + 1, piv_idx]] = a[k:, [piv_idx, k + 1]]
            phase = -phase
        piv = a[k, k + 1]
        ap = abs(piv)
        if not math.isfinite(ap) or ap == 0.0:
            raise FloatingPointError("zero or non-finite skew pivot")
        phase *= piv / ap
        logabs += math.log(ap)
        if k + 2 < n:
            u = a[k, k + 2 :] / piv
            v = a[k + 1, k + 2 :]
            a[k + 2 :, k + 2 :] += np.outer(v, u) - np.outer(u, v)
    return phase / abs(phase), logabs


class IndependentIKKTKernel:
    """Independent massless 10D IKKT bosonic + fermionic evaluator."""

    def __init__(self, n: int):
        self.n = n
        self.d = n * n - 1
        self.dim = 16 * self.d
        self.basis = su_n_generators(n)
        # Structure constants f_{abc} = -i Tr(T_c [T_a, T_b])
        comm = self.basis[:, None] @ self.basis[None, :] - self.basis[None, :] @ self.basis[:, None]
        # f[a, b, c]: [T_a, T_b] = i f[a,b,c] T_c
        f_tensor = (-1j * np.einsum("cij,abji->abc", self.basis, comm)).real
        # Adjoint generator (F_a)_{bc} = f_{bac} is antisymmetric in (b, c)
        self.f_abc = np.ascontiguousarray(f_tensor)
        self.adj_flat = np.ascontiguousarray(f_tensor.transpose(0, 2, 1).reshape(self.d, self.d * self.d))
        self.gamma = weyl_gamma_10d()
        self.gamma_rows = np.arange(16)
        self.gamma_cols = np.argmax(np.abs(self.gamma), axis=-1)
        self.gamma_vals = np.array(
            [self.gamma[i, self.gamma_rows, self.gamma_cols[i]] for i in range(10)],
            dtype=np.complex128,
        )

    def check_algebra(self) -> dict[str, float]:
        # Orthonormality of generators
        gram = np.einsum("aij,bji->ab", self.basis, self.basis)
        gen_err = float(np.max(np.abs(gram - np.eye(self.d))))
        # Clifford relations for first 9 gammas and symmetry of all 10
        sym_err = float(max(np.max(np.abs(g - g.T)) for g in self.gamma))
        cliff_err = 0.0
        eye16 = np.eye(16, dtype=np.complex128)
        for i in range(9):
            for j in range(9):
                anti = self.gamma[i] @ self.gamma[j] + self.gamma[j] @ self.gamma[i]
                target = 2.0 * eye16 if i == j else np.zeros((16, 16), dtype=np.complex128)
                cliff_err = max(cliff_err, float(np.max(np.abs(anti - target))))
        return {"gen_ortho_err": gen_err, "gamma_sym_err": sym_err, "clifford9_err": cliff_err}

    def build_matrix(self, x: np.ndarray) -> np.ndarray:
        # adjoint_A[I, b, c] = sum_a x[I, a] * f_{bac} (antisymmetric in b,c)
        adj = (x @ self.adj_flat).reshape(10, self.d, self.d)
        # M = sum_I Gamma_I (x) adj_I  (spin-first order, 16*d x 16*d, skew-symmetric)
        blocks = np.zeros((16, 16, self.d, self.d), dtype=np.complex128)
        for mu in range(10):
            blocks[self.gamma_rows, self.gamma_cols[mu]] += self.gamma_vals[mu][:, None, None] * adj[mu]
        return blocks.transpose(0, 2, 1, 3).reshape(self.dim, self.dim)

    def evaluate(self, x: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, float, float]:
        adj = (x @ self.adj_flat).reshape(10, self.d, self.d)
        # C_{IJ,c} = sum_{a,b} x_{I,a} x_{J,b} f_{abc}; note adj[I, c, b] = sum_a x_{I,a} f_{cab} = -sum_a x_{I,a} f_{acb}
        # Direct C_{IJ,c} via adj: (adj[I] @ x[J])[c] = sum_b f_{cab} x_{I,a} x_{J,b} = C_{IJ,c}
        bracket = np.einsum("icb,jb->ijc", adj, x)
        sb = 0.25 * float(np.sum(bracket * bracket))
        # dS_B / dx_{K,a} = sum_{J,b,c} C_{KJ,c} f_{abc} x_{J,b}; since f_{cab}=f_{abc}, adj[J,c,a] = sum_b x_{J,b} f_{abc}
        grad = -np.einsum("kjc,jca->ka", bracket, adj)

        mat = self.build_matrix(x)
        if _scipy_linalg is not None:
            lu, piv = _scipy_linalg.lu_factor(mat)
            diag_abs = np.abs(np.diag(lu))
            if np.any(diag_abs == 0.0) or not np.all(np.isfinite(diag_abs)):
                raise FloatingPointError("singular fermion matrix")
            logabs_pf = 0.5 * float(np.sum(np.log(diag_abs)))
            inv_mat = _scipy_linalg.inv(mat)
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                sign, logdet = np.linalg.slogdet(mat)
                inv_mat = np.linalg.inv(mat)
            if not math.isfinite(logdet) or abs(sign) == 0.0:
                raise FloatingPointError("singular fermion matrix")
            logabs_pf = 0.5 * float(logdet)
        # -d(log|Pf M|)/dx_{K,a} = -0.5 * Re Tr(M^{-1} (Gamma_K (x) F_a))
        # Since M_{a alpha, b beta} -> inv_mat[(alpha,b),(beta,a)]: sum_{alpha,beta} Gamma_K[alpha,beta] inv_mat_T[(alpha,beta),(c,b)]
        inv_blocks = inv_mat.T.reshape(16, self.d, 16, self.d).transpose(0, 2, 1, 3)
        spin_trace = np.array(
            [np.einsum("r,rcb->cb", self.gamma_vals[mu], inv_blocks[self.gamma_rows, self.gamma_cols[mu]]).real for mu in range(10)]
        )
        grad = grad - 0.5 * (spin_trace.reshape(10, self.d * self.d) @ self.adj_flat.T)
        return sb - logabs_pf, grad, mat, sb, logabs_pf

    def phase(self, mat: np.ndarray) -> complex:
        ph, _ = pfaffian_skew_parlett_reid(mat)
        return ph


def verify_kernel_identities(n: int, seed: int = 2501) -> dict[str, float]:
    rng = np.random.default_rng(seed + n)
    ker = IndependentIKKTKernel(n)
    alg = ker.check_algebra()
    x = rng.normal(0.0, 0.45, size=(10, ker.d))
    action, grad, mat, sb, logabs_pf = ker.evaluate(x)
    skew_err = float(np.max(np.abs(mat + mat.T)))
    ph, logpf_skew = pfaffian_skew_parlett_reid(mat)
    pf_det_rel_err = abs(logpf_skew - logabs_pf) / max(1.0, abs(logabs_pf))
    # Radial Ward scaling identity: t dS_B/dt = 4 S_B, t d(-log|Pf M|)/dt = -8 d
    radial_boson = float(np.sum(x * grad))
    # Total x . grad = 4 S_B - 8 d
    ward_diff = abs(radial_boson - (4.0 * sb - 8.0 * ker.d)) / max(1.0, abs(4.0 * sb - 8.0 * ker.d))
    # Finite-difference gradient check on 6 random coordinates
    eps = 1e-6
    max_grad_err = 0.0
    coords = [(int(rng.integers(0, 10)), int(rng.integers(0, ker.d))) for _ in range(6)]
    for mu, a in coords:
        xp = x.copy()
        xm = x.copy()
        xp[mu, a] += eps
        xm[mu, a] -= eps
        ap = ker.evaluate(xp)[0]
        am = ker.evaluate(xm)[0]
        fd = (ap - am) / (2.0 * eps)
        err = abs(fd - grad[mu, a]) / max(1.0, abs(grad[mu, a]))
        max_grad_err = max(max_grad_err, err)
    return {
        **alg,
        "skew_err": skew_err,
        "pf_det_rel_err": pf_det_rel_err,
        "radial_ward_rel_err": ward_diff,
        "max_grad_rel_err": max_grad_err,
    }


def time_cpu_sweep(n: int, n_threads: int, repeats: int = 3, steps: int = 11) -> dict[str, Any]:
    set_blas_threads(n_threads)
    ker = IndependentIKKTKernel(n)
    rng = np.random.default_rng(9100 + n)
    x = rng.normal(0.0, 0.45, size=(10, ker.d))
    # Warmup 1 full evaluation + phase
    _, g0, mat0, _, _ = ker.evaluate(x)
    _ = ker.phase(mat0)
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        cur_x = x.copy()
        cur_g = g0.copy()
        p = rng.normal(0.0, 1.0, size=cur_x.shape)
        h = 0.048
        p = p - 0.5 * h * cur_g
        last_mat = mat0
        for s in range(steps):
            cur_x = cur_x + h * p
            _, cur_g, last_mat, _, _ = ker.evaluate(cur_x)
            p = p - (0.5 if s == steps - 1 else 1.0) * h * cur_g
        _ = ker.phase(last_mat)
        times.append(time.perf_counter() - t0)
    return {
        "N": n,
        "D": ker.dim,
        "threads": n_threads,
        "repeats": repeats,
        "steps": steps,
        "sweep_s_median": float(np.median(times)),
        "sweep_s_min": float(np.min(times)),
        "sweep_s_all": [float(v) for v in times],
    }


def probe_gpu_benchmark(ns: tuple[int, ...], steps: int = 11, repeats: int = 3) -> dict[str, Any]:
    mem_gb = read_mem_available_gb()
    if mem_gb is not None and mem_gb < 5.0:
        return {"status": "SKIPPED_LOW_MEM", "mem_avail_gb": mem_gb}
    try:
        import torch  # type: ignore
    except Exception as exc:
        return {"status": "NO_TORCH", "reason": str(exc)}
    if not torch.cuda.is_available():
        return {"status": "NO_CUDA", "torch_version": torch.__version__}

    dev_name = torch.cuda.get_device_name(0)
    rows = []
    for n in ns:
        ker = IndependentIKKTKernel(n)
        rng = np.random.default_rng(7700 + n)
        x_np = rng.normal(0.0, 0.45, size=(10, ker.d))
        adj_flat_t = torch.tensor(ker.adj_flat, dtype=torch.float64, device="cuda")
        f_abc_t = torch.tensor(ker.f_abc, dtype=torch.float64, device="cuda")
        g_rows = torch.tensor(ker.gamma_rows, dtype=torch.long, device="cuda")
        g_cols = torch.tensor(ker.gamma_cols, dtype=torch.long, device="cuda")
        g_vals = torch.tensor(ker.gamma_vals, dtype=torch.complex128, device="cuda")
        x_t = torch.tensor(x_np, dtype=torch.float64, device="cuda")
        d = ker.d
        dim = ker.dim

        def gpu_eval(xt: Any) -> tuple[Any, Any]:
            adj = (xt @ adj_flat_t).reshape(10, d, d)
            bracket = torch.einsum("icb,jb->ijc", adj, xt)
            grad = -torch.einsum("kjc,jca->ka", bracket, adj)
            blocks = torch.zeros((16, 16, d, d), dtype=torch.complex128, device="cuda")
            for mu in range(10):
                blocks[g_rows, g_cols[mu]] += g_vals[mu][:, None, None] * adj[mu]
            mat = blocks.permute(0, 2, 1, 3).reshape(dim, dim)
            inv_mat = torch.linalg.inv(mat)
            inv_blocks = inv_mat.T.reshape(16, d, 16, d).permute(0, 2, 1, 3)
            st = torch.stack(
                [torch.einsum("r,rcb->cb", g_vals[mu], inv_blocks[g_rows, g_cols[mu]]).real for mu in range(10)]
            )
            grad = grad - 0.5 * (st.reshape(10, d * d) @ adj_flat_t.T)
            return grad, mat

        # Warmup and accuracy check against CPU
        g_gpu, m_gpu = gpu_eval(x_t)
        torch.cuda.synchronize()
        _, g_cpu, _, _, _ = ker.evaluate(x_np)
        fp64_grad_diff = float(np.max(np.abs(g_gpu.cpu().numpy() - g_cpu)) / max(1.0, float(np.max(np.abs(g_cpu)))))

        # Timing 11 evals + 1 GPU LU (logdet proxy for phase cost; full skew Schur stays CPU/hybrid)
        times = []
        for _ in range(repeats):
            torch.cuda.synchronize()
            t0 = time.perf_counter()
            cur_x = x_t.clone()
            cur_g = g_gpu.clone()
            p = torch.randn_like(cur_x)
            h = 0.048
            p = p - 0.5 * h * cur_g
            last_m = m_gpu
            for s in range(steps):
                cur_x = cur_x + h * p
                cur_g, last_m = gpu_eval(cur_x)
                p = p - (0.5 if s == steps - 1 else 1.0) * h * cur_g
            _ = torch.linalg.lu_factor(last_m)
            torch.cuda.synchronize()
            times.append(time.perf_counter() - t0)

        rows.append(
            {
                "N": n,
                "D": dim,
                "gpu_fp64_sweep_s_median": float(np.median(times)),
                "fp64_grad_rel_diff_vs_cpu": fp64_grad_diff,
            }
        )
    return {"status": "OK", "device": dev_name, "torch_version": torch.__version__, "rows": rows}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Quick N=2,3 local sanity check")
    args = parser.parse_args()

    ns = (2, 3) if args.quick else (2, 3, 4, 5)
    threads_list = (1, 2) if args.quick else (1, 2, 8)
    repeats = 1 if args.quick else 3

    _emit({"plan": [{"phase": "guard_and_verify"}, {"phase": "cpu_scaling", "of": len(ns) * len(threads_list), "unit": "configs"}, {"phase": "gpu_probe"}]})

    mem_gb = read_mem_available_gb()
    load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else 0.0
    # Conservative estimated peak RSS: 0.25 GB for CPU N<=5
    if mem_gb is not None and mem_gb < 0.5:
        raise RuntimeError(f"MemAvailable={mem_gb:.3f} GB < 0.5 GB safety floor")

    _emit({"phase": "guard_and_verify", "step": 0, "of": len(ns), "unit": "N"})
    verifications = {}
    max_grad_err = 0.0
    max_pf_err = 0.0
    for idx, n in enumerate(ns, 1):
        v = verify_kernel_identities(n)
        verifications[f"N{n}"] = v
        max_grad_err = max(max_grad_err, v["max_grad_rel_err"])
        max_pf_err = max(max_pf_err, v["pf_det_rel_err"])
        _emit({"phase": "guard_and_verify", "step": idx, "of": len(ns), "t": time.monotonic() - _ORIGIN, "m": {"max_grad_rel_err": max_grad_err, "max_pf_det_rel_err": max_pf_err}})

    cpu_rows = []
    step_idx = 0
    total_cpu_configs = len(ns) * len(threads_list)
    cpu1_by_n: dict[int, float] = {}
    for th in threads_list:
        for n in ns:
            row = time_cpu_sweep(n, th, repeats=repeats)
            if th == 1:
                cpu1_by_n[n] = row["sweep_s_median"]
            row["speedup_vs_cpu1"] = cpu1_by_n[n] / row["sweep_s_median"] if n in cpu1_by_n else 1.0
            cpu_rows.append(row)
            step_idx += 1
            _emit(
                {
                    "phase": "cpu_scaling",
                    "step": step_idx,
                    "of": total_cpu_configs,
                    "t": time.monotonic() - _ORIGIN,
                    "m": {"mem_avail_gb": mem_gb if mem_gb is not None else -1.0},
                }
            )
            _emit(
                {
                    "row": "benchmarks",
                    "m": {
                        "stage": f"cpu_t{th}",
                        "N": n,
                        "D": row["D"],
                        "threads": th,
                        "sweep_s": row["sweep_s_median"],
                        "speedup_vs_cpu1": row["speedup_vs_cpu1"],
                        "rel_err": verifications[f"N{n}"]["max_grad_rel_err"],
                    },
                }
            )

    gpu_info: dict[str, Any]
    if args.quick:
        gpu_info = {"status": "SKIPPED_QUICK"}
    else:
        try:
            gpu_info = probe_gpu_benchmark(ns, repeats=repeats)
        except Exception as exc:
            gpu_info = {"status": "GPU_ERROR", "reason": f"{type(exc).__name__}: {exc}"}
    if gpu_info.get("status") == "OK":
        for gr in gpu_info["rows"]:
            n = gr["N"]
            sp = cpu1_by_n[n] / gr["gpu_fp64_sweep_s_median"]
            gr["speedup_vs_cpu1"] = sp
            _emit(
                {
                    "row": "benchmarks",
                    "m": {
                        "stage": "gpu_fp64",
                        "N": n,
                        "D": gr["D"],
                        "threads": 1,
                        "sweep_s": gr["gpu_fp64_sweep_s_median"],
                        "speedup_vs_cpu1": sp,
                        "rel_err": gr["fp64_grad_rel_diff_vs_cpu"],
                    },
                }
            )

    def _find_cpu(n: int, th: int) -> float | None:
        for r in cpu_rows:
            if r["N"] == n and r["threads"] == th:
                return r["sweep_s_median"]
        return None

    su4_t2 = _find_cpu(4, 2)
    su5_t2 = _find_cpu(5, 2)
    su5_t8 = _find_cpu(5, 8)
    q45_t2 = (math.log(su5_t2 / su4_t2) / math.log(384.0 / 240.0)) if (su4_t2 and su5_t2) else None
    su5_gpu = None
    gpu_speedup_su5 = None
    if gpu_info.get("status") == "OK":
        for gr in gpu_info["rows"]:
            if gr["N"] == 5:
                su5_gpu = gr["gpu_fp64_sweep_s_median"]
                if su5_t2:
                    gpu_speedup_su5 = su5_t2 / su5_gpu

    peak_rss_mb = read_peak_rss_mb()
    summary = {
        "host": {
            "node": platform.node(),
            "machine": platform.machine(),
            "system": platform.system(),
            "python": platform.python_version(),
            "cpu_count": os.cpu_count(),
            "load1": load1,
            "mem_avail_gb_start": mem_gb,
            "peak_rss_mb": peak_rss_mb,
        },
        "verifications": verifications,
        "cpu_rows": cpu_rows,
        "gpu_probe": gpu_info,
        "headline": {
            "su4_cpu_t2_s": su4_t2,
            "su5_cpu_t2_s": su5_t2,
            "su5_cpu_t8_s": su5_t8,
            "q45_t2": q45_t2,
            "su5_gpu_fp64_s": su5_gpu,
            "gpu_speedup_su5_vs_t2": gpu_speedup_su5,
            "max_grad_rel_err": max_grad_err,
            "max_pf_det_rel_err": max_pf_err,
            "peak_rss_mb": peak_rss_mb,
        },
    }

    final_metrics = {
        "max_grad_rel_err": max_grad_err,
        "max_pf_det_rel_err": max_pf_err,
        "peak_rss_mb": peak_rss_mb,
    }
    if mem_gb is not None:
        final_metrics["mem_avail_gb"] = mem_gb
    if su5_t2 is not None:
        final_metrics["su5_cpu_t2_s"] = su5_t2
    if su5_t8 is not None:
        final_metrics["su5_cpu_t8_s"] = su5_t8
    if q45_t2 is not None:
        final_metrics["q45_t2"] = q45_t2
    if su5_gpu is not None:
        final_metrics["su5_gpu_fp64_s"] = su5_gpu
    if gpu_speedup_su5 is not None:
        final_metrics["gpu_speedup_su5"] = gpu_speedup_su5

    _emit({"phase": "gpu_probe", "step": 1, "of": 1, "t": time.monotonic() - _ORIGIN, "m": final_metrics})
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "spark_p5_raw.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print("SPARK_P5_SUMMARY_JSON=" + json.dumps(summary, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
