"""Two independent dense complex skew-symmetric Pfaffian engines (log-modulus and unit phase).

Engine 1: Unitary Householder skew-tridiagonal congruence H A H^T = A + v w^T - w v^T
          (Wimmer, ACM TOMS 38(4), arXiv:1102.3440).
Engine 2: Parlett-Reid P A P^T = L T L^T with partial pivoting.
Engine 3: Independent slogdet consistency check (2 log|Pf| == log|det|, unit_pf^2 == unit_det).

All computations accumulate log-modulus and unit phase separately to prevent overflow/underflow
for large skew-symmetric matrices (up to N=6, dim 560x560).
"""
from __future__ import annotations

import math
from typing import Tuple
import numpy as np
from scipy.linalg import lu_factor


def _validate_skew(A: np.ndarray, tol: float = 1e-11) -> np.ndarray:
    arr = np.asarray(A, dtype=np.complex128)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1]:
        raise ValueError(f"Expected square matrix, got shape {arr.shape}")
    n = arr.shape[0]
    if n % 2 != 0:
        raise ValueError(f"Skew-symmetric Pfaffian requires even dimension, got {n}")
    scale = max(1.0, float(np.max(np.abs(arr)))) if n > 0 else 1.0
    skew_err = float(np.max(np.abs(arr + arr.T))) if n > 0 else 0.0
    if skew_err > tol * scale:
        raise ValueError(f"Matrix is not skew-symmetric: max|A + A^T| = {skew_err:.3e} (scale {scale:.3e})")
    return arr


def pfaffian_householder_log_unit(A: np.ndarray) -> Tuple[float, complex]:
    """Compute (log|Pf(A)|, Pf(A)/|Pf(A)|) via unitary Householder tridiagonalization.

    Uses Hermitian unitary reflections H = I - tau v v^dagger (tau = 2/||v||^2, det(H) = -1)
    under congruence H A H^T = A + v w^T - w v^T where w = tau A v^*.
    Since Pf(H A H^T) = det(H) Pf(A) = -Pf(A), each active reflection flips the sign.
    """
    M = _validate_skew(A).copy()
    n = M.shape[0]
    if n == 0:
        return 0.0, 1.0 + 0.0j

    log_abs = 0.0
    unit_pf = 1.0 + 0.0j

    for i in range(n - 2):
        # Column vector below diagonal: a = M[i+1:, i]
        a = M[i + 1 :, i].copy()
        norm_a = float(np.linalg.norm(a))
        if norm_a == 0.0:
            if i % 2 == 0:
                return float("-inf"), 0.0 + 0.0j
            continue

        # Phase choice avoiding catastrophic cancellation in v[0] = a[0] - alpha
        if abs(a[0]) > 0.0:
            phase0 = a[0] / abs(a[0])
        else:
            phase0 = 1.0 + 0.0j
        alpha = -phase0 * norm_a

        v = a.copy()
        v[0] -= alpha
        norm_v2 = float(np.vdot(v, v).real)

        if norm_v2 > 0.0:
            tau = 2.0 / norm_v2
            # Congruence H M[i+1:, i+1:] H^T = B + v w^T - w v^T, w = tau * B @ conj(v)
            B = M[i + 1 :, i + 1 :]
            w = tau * (B @ np.conj(v))
            B += np.outer(v, w) - np.outer(w, v)
            # det(H) = -1 -> Pf(H M H^T) = -Pf(M)
            unit_pf = -unit_pf
            # New entry M'[i+1, i] = alpha, so M'[i, i+1] = -alpha
            superdiag = -alpha
        else:
            superdiag = M[i, i + 1]

        if i % 2 == 0:
            mag = abs(superdiag)
            if mag == 0.0:
                return float("-inf"), 0.0 + 0.0j
            log_abs += math.log(mag)
            unit_pf *= superdiag / mag

    # Final 2x2 block entry M[n-2, n-1]
    last = M[n - 2, n - 1]
    mag_last = abs(last)
    if mag_last == 0.0:
        return float("-inf"), 0.0 + 0.0j
    log_abs += math.log(mag_last)
    unit_pf *= last / mag_last
    # Normalize unit_pf to eliminate floating drift
    unit_pf /= abs(unit_pf)
    return float(log_abs), complex(unit_pf)


def pfaffian_parlett_reid_log_unit(A: np.ndarray) -> Tuple[float, complex]:
    """Compute (log|Pf(A)|, Pf(A)/|Pf(A)|) via Parlett-Reid P A P^T = L T L^T with pivoting.

    Completely independent algorithm from Householder tridiagonalization.
    Eliminates two rows/columns per step using unit-determinant Gauss transforms.
    """
    M = _validate_skew(A).copy()
    n = M.shape[0]
    if n == 0:
        return 0.0, 1.0 + 0.0j

    log_abs = 0.0
    unit_pf = 1.0 + 0.0j

    for i in range(0, n - 1, 2):
        # Partial pivot on row i, columns i+1 .. n-1
        rel_p = int(np.argmax(np.abs(M[i, i + 1 :])))
        p = i + 1 + rel_p
        if p != i + 1:
            # Swap rows (i+1, p) and columns (i+1, p): det(P) = -1
            M[[i + 1, p], :] = M[[p, i + 1], :]
            M[:, [i + 1, p]] = M[:, [p, i + 1]]
            unit_pf = -unit_pf

        piv = M[i, i + 1]
        mag = abs(piv)
        if mag == 0.0:
            return float("-inf"), 0.0 + 0.0j
        log_abs += math.log(mag)
        unit_pf *= piv / mag

        if i + 2 < n:
            g = M[i, i + 2 :] / piv
            u = M[i + 2 :, i + 1]
            # Schur update: M' = M + g u^T - u g^T (exact since M[i+1, i+1] = 0 and M[i+1, j] = -M[j, i+1])
            M[i + 2 :, i + 2 :] += np.outer(g, u) - np.outer(u, g)

    unit_pf /= abs(unit_pf)
    return float(log_abs), complex(unit_pf)


def lu_logabs_unit_det(A: np.ndarray) -> Tuple[float, complex]:
    """Compute (log|det(A)|, det(A)/|det(A)|) directly from LAPACK LU factorization.

    Avoids NumPy's macOS Accelerate slogdet ufunc spurious FP flag warnings on zero-diagonal
    complex skew-symmetric matrices while remaining portable to Linux aarch64.
    """
    arr = np.asarray(A, dtype=np.complex128)
    n = arr.shape[0]
    lu, piv = lu_factor(arr, overwrite_a=False, check_finite=False)
    diag = np.diag(lu)
    mags = np.abs(diag)
    if np.any(mags == 0.0) or not np.all(np.isfinite(mags)):
        return float("-inf"), 0.0 + 0.0j
    logabs_det = float(np.sum(np.log(mags)))
    n_swaps = int(np.sum(piv != np.arange(n)))
    phases = diag / mags
    unit_det = complex(np.prod(phases))
    if n_swaps % 2 == 1:
        unit_det = -unit_det
    unit_det /= abs(unit_det)
    return logabs_det, unit_det


def slogdet_consistency(A: np.ndarray, log_abs: float, unit_pf: complex) -> Tuple[float, float]:
    """Return (rel_err_logabs, abs_err_unit_square) against independent LAPACK LU determinant."""
    logabs_det, sign_det = lu_logabs_unit_det(A)
    denom = max(1.0, abs(float(logabs_det)))
    rel_err_log = abs(2.0 * log_abs - float(logabs_det)) / denom
    abs_err_sq = abs((unit_pf * unit_pf) - complex(sign_det))
    return float(rel_err_log), float(abs_err_sq)
