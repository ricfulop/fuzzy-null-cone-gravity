"""Batched Euclidean IKKT matrix, Pfaffian and phase-quenched force."""
import importlib
import json
import time
from pathlib import Path

import numpy as np
from scipy.linalg.lapack import cgetrf, cgetri, zgetrf, zgetri

from reference_model import Model, pf_skew

SIZES = (3, 4, 5, 6, 8)


class Backend:
    def __init__(self, name, bits):
        self.name = name
        self.xp = importlib.import_module(name)
        self.real = getattr(self.xp, f"float{bits}")
        self.complex = getattr(self.xp, f"complex{bits * 2}")

    def array(self, data, dtype):
        if self.name == "torch":
            return self.xp.as_tensor(data, dtype=dtype, device="cuda")
        return self.xp.asarray(data, dtype=dtype)

    def arange(self, length):
        if self.name == "torch":
            return self.xp.arange(length, device="cuda")
        return self.xp.arange(length)

    def host(self, data):
        if self.name == "torch":
            return data.detach().resolve_conj().cpu().numpy()
        if self.name == "cupy":
            return self.xp.asnumpy(data)
        return data

    def sync(self):
        if self.name == "torch":
            self.xp.cuda.synchronize()
        elif self.name == "cupy":
            self.xp.cuda.get_current_stream().synchronize()

    def inverse_and_logpf(self, matrix):
        xp = self.xp
        if self.name == "numpy":
            lu_fn, inv_fn = ((zgetrf, zgetri) if matrix.dtype == np.complex128
                             else (cgetrf, cgetri))
            logs, inverses = [], []
            for entry in matrix:
                lu, pivots, info = lu_fn(entry)
                if info:
                    raise FloatingPointError(f"LU info {info}")
                logs.append(np.log(np.abs(lu.diagonal())).sum() / 2)
                inverse, info = inv_fn(lu, pivots, lwork=64 * len(lu), overwrite_lu=True)
                if info:
                    raise FloatingPointError(f"inverse info {info}")
                inverses.append(inverse)
            return np.stack(inverses), np.array(logs)
        if self.name == "torch":
            lu, pivots, _ = xp.linalg.lu_factor_ex(matrix, check_errors=False)
            ident = xp.eye(matrix.shape[-1], dtype=self.complex, device=matrix.device)
            inverse = xp.linalg.lu_solve(lu, pivots, ident.expand_as(matrix).contiguous())
            diagonal = xp.diagonal(lu, dim1=-2, dim2=-1)
        else:
            # The same input enters both factorizations. This backend timings include both.
            inverse = xp.linalg.inv(matrix)
            return inverse, xp.linalg.slogdet(matrix)[1] / 2
        return inverse, xp.log(xp.abs(diagonal)).sum(axis=-1) / 2


def pf_batch(matrix, backend):
    """Pivoted skew Schur elimination, vectorized over matrix entries and batches."""
    if backend.name == "numpy":
        pairs = [pf_skew(a) for a in matrix]
        return np.array([pair[0] for pair in pairs]), np.array([pair[1] for pair in pairs])
    return pf_batched_elimination(matrix, backend)


def pf_batched_elimination(matrix, backend):
    """Run pivot search, swaps and trailing update without a host transfer."""
    xp = backend.xp
    batch, size, _ = matrix.shape
    rows = backend.arange(batch)
    indices = backend.arange(size)
    phase = matrix[:, 0, 0] * 0 + 1
    logabs = phase.real * 0
    active = matrix
    for width in range(size, 1, -2):
        partner = xp.argmax(xp.abs(active[:, 0, 1:]), 1) + 1
        axis = indices[:width][None, :]
        permutation = xp.where(axis == 1, partner[:, None],
                               xp.where(axis == partner[:, None], 1, axis))
        active = active[rows[:, None, None], permutation[:, :, None], permutation[:, None, :]]
        pivot = active[:, 0, 1]
        magnitude = xp.abs(pivot)
        phase = phase * (pivot / magnitude) * xp.where(partner == 1, 1, -1)
        logabs = logabs + xp.log(magnitude)
        u = active[:, 0, 2:] / pivot[:, None]
        v = active[:, 1, 2:]
        active = active[:, 2:, 2:] + v[:, :, None] * u[:, None, :] - u[:, :, None] * v[:, None, :]
    return phase / xp.abs(phase), logabs


class VectorModel:
    def __init__(self, ancestral, backend):
        self.backend = backend
        self.d = ancestral.d
        self.flat = backend.array(ancestral.flat, backend.real)
        spins = np.zeros((10, 16, 16), dtype=complex)
        spins[np.arange(10)[:, None], ancestral.rows, ancestral.cols] = ancestral.spin
        self.spin_real = backend.array(spins.real.reshape(10, 256), backend.real)
        self.spin_imag = backend.array(spins.imag.reshape(10, 256), backend.real)
        matrix = self.dirac(self.adjoint(backend.array(ancestral.reference[None], backend.real)))
        self.anchor_phase = pf_batch(matrix, backend)[0]

    def adjoint(self, x):
        return (x @ self.flat).reshape(-1, 10, self.d, self.d)

    def dirac(self, adj):
        batch, d = len(adj), self.d
        flat = adj.reshape(batch, 10, d*d)
        generated = self.spin_real.T @ flat + 1j * (self.spin_imag.T @ flat)
        return generated.reshape(batch, 16, 16, d, d).swapaxes(2, 3).reshape(batch, 16*d, 16*d)

    def evaluate(self, x):
        xp, d = self.backend.xp, self.d
        adj = self.adjoint(x)
        bracket = xp.einsum("biac,bjc->bija", adj, x)
        sb = xp.einsum("bija,bija->b", bracket, bracket) / 4
        boson_grad = xp.einsum("bjak,bijk->bia", adj, bracket)
        matrix = self.dirac(adj)
        inverse, logpf = self.backend.inverse_and_logpf(matrix)
        blocks = inverse.swapaxes(1, 2).reshape(-1, 16, d, 16, d).swapaxes(2, 3)
        blocks = blocks.reshape(-1, 256, d*d)
        trace = self.spin_real @ blocks.real - self.spin_imag @ blocks.imag
        grad = boson_grad - 0.5 * (trace @ self.flat.T)
        return matrix, sb, boson_grad, grad, logpf

    def phase(self, matrix):
        unit, logpf = pf_batch(matrix, self.backend)
        return unit / self.anchor_phase, logpf

    def sweep(self, x, p, step=.012, n_steps=11):
        matrix, _, _, grad, _ = self.evaluate(x)
        self.phase(matrix)
        p = p - .5 * step * grad
        for k in range(n_steps):
            x = x + step * p
            matrix, _, _, grad, _ = self.evaluate(x)
            self.phase(matrix)
            p = p - (.5 if k == n_steps - 1 else 1) * step * grad
        return x


def scaled(a, b):
    return float(np.linalg.norm(a-b) / max(1, np.linalg.norm(b)))


def fixed_cases(model, ancestral, cases):
    backend = model.backend
    configs = np.array([case["coords"] for case in cases])
    matrix, sb, boson_force, grad, logpf_lu = model.evaluate(backend.array(configs, backend.real))
    phase, logpf = model.phase(matrix)
    m, s, bg, g, lp, w, ll = map(backend.host, (matrix, sb, boson_force, grad, logpf, phase, logpf_lu))
    result = []
    for i, reference in enumerate(cases):
        target_matrix = ancestral.matrix(ancestral.adjoint(configs[i]))
        errors = {
            "dirac_scaled_max": float(np.max(np.abs(m[i] - target_matrix))
                                      / max(1, np.max(np.abs(target_matrix)))),
            "skew_scaled_max": float(np.max(np.abs(m[i] + m[i].T))
                                     / max(1, np.max(np.abs(target_matrix)))),
            "action_relative": abs(float(s[i]) - reference["action"]) / max(1, abs(reference["action"])),
            "phase_absolute": abs(complex(w[i]) - complex(*reference["phase"])),
            "logpf_scaled": abs(float(lp[i]) - reference["logpf"]) / max(1, abs(reference["logpf"])),
            "logpf_absolute": abs(float(lp[i]) - reference["logpf"]),
            "lu_logpf_scaled": abs(float(ll[i]) - reference["logpf"]) / max(1, abs(reference["logpf"])),
            "force_relative": scaled(g[i], reference["force"]),
            "boson_force_relative": scaled(bg[i], reference["boson_force"]),
        }
        if not all(np.isfinite(v) for v in errors.values()):
            raise FloatingPointError(f"Non-finite parity result for {reference['source']}")
        criteria = [v for field, v in errors.items() if field != "logpf_absolute"]
        result.append({"source": reference["source"], "max_scaled_residual": max(criteria), **errors})
    return result


def sweep_timings(model, size, count):
    backend = model.backend
    rng = np.random.default_rng(26020 + size)
    d = model.d
    x = backend.array(rng.normal(0, .42, (1, 10, d)), backend.real)
    p = [backend.array(rng.standard_normal((1, 10, d)), backend.real) for _ in range(count)]
    model.sweep(x, p[0], n_steps=2)
    backend.sync()
    times = []
    for momentum in p:
        start = time.perf_counter()
        out = model.sweep(x, momentum)
        backend.sync()
        times.append(time.perf_counter() - start)
        if not np.all(np.isfinite(backend.host(out))):
            raise FloatingPointError(f"Non-finite sweep at SU({size})")
    return times


def run(device=None, count=3, tick=lambda _: None):
    fixtures = json.loads(Path(__file__).with_name("kernel_fixtures.json").read_text())
    rows, residuals = [], {}
    gpu_error = None
    for mode, bits in [("numpy", 64), ("numpy", 32)] + (
            [(device, 64), (device, 32)] if device else []):
        try:
            backend = Backend(mode, bits)
            for size in SIZES:
                ancestral = Model(size)
                model = VectorModel(ancestral, backend)
                times = sweep_timings(model, size, count)
                row = {"backend": mode, "bits": bits, "N": size, "timings_s": times,
                       "median_s": float(np.median(times))}
                if str(size) in fixtures:
                    cases = fixed_cases(model, ancestral, fixtures[str(size)])
                    row["fixed_cases"] = cases
                    key = f"{mode}-{bits}"
                    residuals[key] = max(residuals.get(key, 0),
                                         max(case["max_scaled_residual"] for case in cases))
                rows.append(row)
                tick(row)

        except (FloatingPointError, RuntimeError, ImportError, ValueError, OSError) as error:
            if mode == "numpy":
                raise
            gpu_error = {"backend": mode, "bits": bits, "type": type(error).__name__,
                         "message": str(error)}
            break
    return {
        "cuda_completed": device is not None and gpu_error is None,
        "device_backend": device, "gpu_error": gpu_error, "sizes": list(SIZES),
        "fixed_case_counts": {n: len(cases) for n, cases in fixtures.items()},
        "fp64_max_scaled_residual": residuals.get(f"{device}-64", residuals["numpy-64"]),
        "residuals": residuals, "rows": rows,
    }
