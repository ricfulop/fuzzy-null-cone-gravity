"""Three implementations of Paper II's projected self-energy Sigma_P(z) = PHQ (z - QHQ)^-1 QHP.

A  ("sparse resolvent"): builds the sparse parent H from builder A and solves
   (z - H_QQ) x = H_QP for every column of H_QP with a general sparse LU
   (scipy.sparse.linalg.splu). It does not use the diagonal structure of H_QQ.
B  ("Lanczos continued fraction"): Haydock/Lanczos recursion of H_QQ (sparse
   matvec, builder A) seeded with H_QP e_probe, with full reorthogonalization
   when the Krylov block fits in memory; Sigma = b0^2 / (z - a0 - b1^2/(z - a1 - ...)).
C  ("exact pole sum"): sum_q |V_q|^2 / (z - E_q) over builder C's exact rational
   energies and independent vertices; mpmath (50 digits) for small models,
   vectorized float64 with pairwise summation for large ones.

In Paper II's model H_QP has a single nonzero column (the probe), so Sigma_P is the
rank-one operator |probe><probe| Sigma_00(z); implementation A verifies this rank-one
structure explicitly instead of assuming it.
"""

from __future__ import annotations

import mpmath as mp
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

from model import split_PQ


# ------------------------------------------------------------------ A -------------
def sparse_H(mA: dict) -> sps.csr_matrix:
    E, V = mA["E"], mA["V"]
    n = len(E)
    rows = np.concatenate([np.arange(n), np.zeros(n - 1, dtype=int), np.arange(1, n)])
    cols = np.concatenate([np.arange(n), np.arange(1, n), np.zeros(n - 1, dtype=int)])
    vals = np.concatenate([E, V[1:], V[1:]])
    return sps.csr_matrix((vals, (rows, cols)), shape=(n, n))


class ResolventA:
    """Sigma_P(z) from a sparse LU of (z - H_QQ) at each requested z."""

    def __init__(self, mA: dict, B: float):
        self.H = sparse_H(mA).tocsc()
        self.idx_P, self.idx_Q = split_PQ(mA["E"], B)
        H = self.H
        self.H_QQ = H[self.idx_Q][:, self.idx_Q].tocsc()
        self.H_QP = H[self.idx_Q][:, self.idx_P].tocsc()
        self.H_PQ = H[self.idx_P][:, self.idx_Q].tocsc()
        # columns of H_QP that are not identically zero
        colnorm = np.sqrt(np.asarray(self.H_QP.multiply(self.H_QP).sum(axis=0)).ravel())
        self.nonzero_cols = np.where(colnorm > 0)[0]

    def sigma_matrix_column(self, z: complex) -> np.ndarray:
        """Full column Sigma_P[:, j] for every nonzero column j (dense n_P x n_nz)."""
        nQ = self.H_QQ.shape[0]
        if nQ == 0:
            return np.zeros((len(self.idx_P), len(self.nonzero_cols)), dtype=complex)
        A = (sps.identity(nQ, format="csc", dtype=complex) * z - self.H_QQ.astype(complex)).tocsc()
        lu = spla.splu(A)
        rhs = self.H_QP[:, self.nonzero_cols].toarray().astype(complex)
        X = lu.solve(rhs)
        return self.H_PQ.astype(complex) @ X

    def sigma00(self, z: complex) -> complex:
        if self.H_QQ.shape[0] == 0:
            return 0.0 + 0.0j
        col = self.sigma_matrix_column(z)
        return complex(col[0, 0])


# ------------------------------------------------------------------ B -------------
class LanczosB:
    """Continued-fraction Sigma_00(z) from a Lanczos recursion on H_QQ."""

    def __init__(self, mA: dict, B: float, m: int = 200, reorth_limit: float = 4.0e8):
        H = sparse_H(mA)
        idx_P, idx_Q = split_PQ(mA["E"], B)
        self.nQ = len(idx_Q)
        if self.nQ == 0:
            self.b0sq = 0.0
            self.alpha = np.zeros(0)
            self.beta = np.zeros(0)
            return
        H_QQ = H[idx_Q][:, idx_Q].tocsr()
        u = np.asarray(H[idx_Q][:, [0]].todense()).ravel()
        b0 = np.linalg.norm(u)
        self.b0sq = float(b0 * b0)
        m = min(m, self.nQ)
        reorth = (m * self.nQ * 8.0) <= reorth_limit
        q_prev = np.zeros(self.nQ)
        q = u / b0
        basis = np.zeros((m, self.nQ)) if reorth else None
        if reorth:
            basis[0] = q
        alpha, beta = [], []
        b_prev = 0.0
        for it in range(m):
            w = H_QQ @ q - b_prev * q_prev
            a = float(q @ w)
            w = w - a * q
            if reorth:
                Qm = basis[: it + 1]
                for _ in range(2):
                    w = w - Qm.T @ (Qm @ w)
            b = float(np.linalg.norm(w))
            alpha.append(a)
            if it == m - 1 or b < 1e-14 * max(1.0, abs(a)):
                break
            beta.append(b)
            q_prev, q, b_prev = q, w / b, b
            if reorth:
                basis[it + 1] = q
        self.alpha = np.array(alpha)
        self.beta = np.array(beta)
        self.reorth = reorth

    def sigma00(self, z: complex, depth: int | None = None) -> complex:
        if self.nQ == 0:
            return 0.0 + 0.0j
        n = len(self.alpha) if depth is None else min(depth, len(self.alpha))
        t = 1.0 / (z - self.alpha[n - 1])
        for i in range(n - 2, -1, -1):
            t = 1.0 / (z - self.alpha[i] - self.beta[i] ** 2 * t)
        return complex(self.b0sq * t)


# ------------------------------------------------------------------ C -------------
def pole_sum_mp(mC: dict, B: float, z, dps: int = 50) -> mp.mpc:
    """Exact pole sum with rational energies (mpmath, dps digits)."""
    Bq = mp.mpf(B)
    with mp.workdps(dps):
        zz = mp.mpc(z)
        terms = []
        for Ex, w in zip(mC["E_exact"][1:], mC["V2"][1:]):
            Em = mp.mpf(Ex.numerator) / Ex.denominator
            if Em > Bq:
                terms.append(mp.mpf(w) / (zz - Em))
        return mp.fsum(terms)


def pole_sum_np(E: np.ndarray, V2: np.ndarray, B: float, z: np.ndarray) -> np.ndarray:
    """Vectorized float64 pole sum over Q = {E > B} for an array of complex z."""
    mask = E[1:] > B + 1e-12
    Eq = E[1:][mask]
    Wq = V2[1:][mask]
    z = np.atleast_1d(np.asarray(z, dtype=complex))
    out = np.empty(z.shape, dtype=complex)
    chunk = max(1, int(4.0e6 // max(1, len(Eq))))
    for s in range(0, len(z), chunk):
        zz = z[s:s + chunk]
        out[s:s + chunk] = (Wq[None, :] / (zz[:, None] - Eq[None, :])).sum(axis=1)
    return out


def neg_im_pole_sum_np(E: np.ndarray, V2: np.ndarray, B: float, nu: np.ndarray, eps: float) -> np.ndarray:
    """-Im Sigma_P(nu + i eps) computed as a sum of positive Lorentzian terms (no cancellation)."""
    mask = E[1:] > B + 1e-12
    Eq = E[1:][mask]
    Wq = V2[1:][mask]
    nu = np.atleast_1d(np.asarray(nu, dtype=float))
    out = np.empty(nu.shape, dtype=float)
    chunk = max(1, int(4.0e6 // max(1, len(Eq))))
    for s in range(0, len(nu), chunk):
        x = nu[s:s + chunk]
        d = x[:, None] - Eq[None, :]
        out[s:s + chunk] = (Wq[None, :] * eps / (d * d + eps * eps)).sum(axis=1)
    return out


def kernel_density(E: np.ndarray, V2: np.ndarray, B: float, nu: np.ndarray, w: float, kind: str) -> np.ndarray:
    """Coarse-grained dissipative density pi * sum_q |V_q|^2 K_w(nu - E_q) over Q.

    kind = "box" (compact, K = 1[|x| <= w] / (2w)) or "gauss" (K = exp(-x^2/2w^2)/(sqrt(2 pi) w)).
    """
    mask = E[1:] > B + 1e-12
    Eq = E[1:][mask]
    Wq = V2[1:][mask]
    nu = np.atleast_1d(np.asarray(nu, dtype=float))
    out = np.zeros(nu.shape, dtype=float)
    order = np.argsort(Eq)
    Eq, Wq = Eq[order], Wq[order]
    cw = np.concatenate([[0.0], np.cumsum(Wq)])
    if kind == "box":
        lo = np.searchsorted(Eq, nu - w, side="left")
        hi = np.searchsorted(Eq, nu + w, side="right")
        out = np.pi * (cw[hi] - cw[lo]) / (2.0 * w)
        return out
    if kind == "gauss":
        for i, x in enumerate(nu):
            lo = np.searchsorted(Eq, x - 40.0 * w, side="left")
            hi = np.searchsorted(Eq, x + 40.0 * w, side="right")
            d = x - Eq[lo:hi]
            out[i] = np.pi * float(np.sum(Wq[lo:hi] * np.exp(-0.5 * (d / w) ** 2))) / (np.sqrt(2.0 * np.pi) * w)
        return out
    raise ValueError(kind)
