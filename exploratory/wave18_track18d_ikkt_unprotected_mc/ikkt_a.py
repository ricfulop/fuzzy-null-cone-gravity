"""Sampler A model: Euclidean polarized IKKT, SU(N), structure-constant route.

Source: Komatsu, Martina, Penedones, Vuignier, Zhao, arXiv:2411.18678 v2
(PDF sha256 b26c0228...5f846), Eq. (3.4) for the 16-component action,
Eqs. (A.1)-(A.2) for the gamma matrices, Eq. (3.9) for phi = X3 - i X10.

    S = Tr[ -1/4 [X_I,X_J]^2 - 1/2 psi^T gbar^I [X_I, psi]
            + 3 Omega^2/64 X_i X_i + Omega^2/64 X_p X_p
            + i Omega/3 eps_ijk X_i X_j X_k + i Omega/8 psi^T gbar^123 psi ]

with X_I = X_I^A T^A, Tr T^A T^B = delta^AB, traceless (SU(N)).
Integrating the 16 (N^2-1) Grassmann components with weight exp(-1/2 Psi^T M Psi)
gives Pf(M), where, with G(X)_{AC} = Tr(T^A [X, T^C]),

    M = - sum_I gbar^I (x) G(X_I) + (i Omega/4) gbar^123 (x) 1.

Sampler A: hybrid Monte Carlo on the 10 (N^2-1) real bosonic coordinates with the
phase-quenched weight exp(-S_B) |Pf M| = exp(-S_B) |det M|^(1/2); the Pfaffian phase
is measured with a Householder skew-tridiagonalization and reweighted.

Written for Wave 18 Track 18D; shares no code with sampler B (ikkt_b.py).
"""
from __future__ import annotations

import math

import numpy as np
import scipy.linalg as sla

# ---------------------------------------------------------------------------
# Gamma matrices, Eq. (A.1)-(A.2) of 2411.18678 v2
# ---------------------------------------------------------------------------
_S1 = np.array([[0, 1], [1, 0]], dtype=complex)
_S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
_S3 = np.array([[1, 0], [0, -1]], dtype=complex)
_I2 = np.eye(2, dtype=complex)


def _k4(a, b, c, d):
    return np.kron(np.kron(np.kron(a, b), c), d)


def gamma9():
    """The nine real symmetric 16x16 SO(9) gamma matrices of Eq. (A.1)."""
    g = [
        _k4(_S2, _S2, _S1, _I2),
        _k4(_S2, _S3, _I2, _S2),
        -_k4(_S3, _I2, _I2, _I2),
        -_k4(_S2, _S1, _I2, _S2),
        _k4(_S2, _I2, _S2, _S3),
        _k4(_S1, _I2, _I2, _I2),
        _k4(_S2, _S2, _S2, _S2),
        -_k4(_S2, _I2, _S2, _S1),
        _k4(_S2, _S2, _S3, _I2),
    ]
    out = np.array(g)
    assert np.max(np.abs(out.imag)) == 0.0
    return out.real.copy()


GAM9 = gamma9()                                  # (9,16,16) real symmetric
GBAR = np.concatenate([GAM9.astype(complex), 1j * np.eye(16)[None]], axis=0)  # gbar^I, I=1..10
G123 = GAM9[0] @ GAM9[1] @ GAM9[2]               # gbar^{123} = gamma^1 gamma^2 gamma^3 (real antisymmetric)

# ---------------------------------------------------------------------------
# SU(N) generators, Tr T^A T^B = delta^AB (generalized Gell-Mann / sqrt 2)
# ---------------------------------------------------------------------------

def su_basis(N: int) -> np.ndarray:
    mats = []
    for j in range(N):
        for k in range(j + 1, N):
            m = np.zeros((N, N), complex)
            m[j, k] = m[k, j] = 1.0
            mats.append(m / math.sqrt(2))
            m = np.zeros((N, N), complex)
            m[j, k] = -1j
            m[k, j] = 1j
            mats.append(m / math.sqrt(2))
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for j in range(l):
            m[j, j] = 1.0
        m[l, l] = -l
        mats.append(m / math.sqrt(l * (l + 1)))
    return np.array(mats)


def su2_irrep(j2: int) -> np.ndarray:
    """Spin j = j2/2 generators L_1, L_2, L_3 (dimension j2+1), [L_i,L_j] = i eps L_k."""
    d = j2 + 1
    j = j2 / 2
    m = j - np.arange(d)
    Lp = np.zeros((d, d), complex)
    for a in range(1, d):
        Lp[a - 1, a] = math.sqrt(j * (j + 1) - m[a] * (m[a] + 1))
    Lm = Lp.conj().T
    return np.array([(Lp + Lm) / 2, (Lp - Lm) / (2j), np.diag(m).astype(complex)])


def block_diag_rep(sizes) -> np.ndarray:
    """Direct sum of SU(2) irreps of the given dimensions (fuzzy-sphere saddle shape)."""
    N = sum(sizes)
    L = np.zeros((3, N, N), complex)
    o = 0
    for s in sizes:
        L[:, o:o + s, o:o + s] = su2_irrep(s - 1)
        o += s
    return L


class Model:
    """Polarized IKKT, SU(N), parameter Omega, Sampler-A conventions."""

    def __init__(self, N: int, Omega: float, fermion_mass_factor: float = 1.0, myers_factor: float = 1.0):
        self.N = N
        self.Om = float(Omega)
        self.T = su_basis(N)                      # (D,N,N), D = N^2-1
        self.D = self.T.shape[0]
        T = self.T
        comm = np.einsum('bij,cjk->bcik', T, T) - np.einsum('cij,bjk->bcik', T, T)
        # Gt[A,B,C] = Tr(T^A [T^B, T^C])  (purely imaginary, totally antisymmetric)
        self.Gt = np.einsum('aji,bcij->abc', T, comm)
        self.mass2 = np.array([3.0] * 3 + [1.0] * 7) * self.Om ** 2 / 64.0
        self.fmf = fermion_mass_factor            # mutation hook (1.0 = paper)
        self.myf = myers_factor                   # mutation hook (1.0 = paper)
        self.nf = 16 * self.D
        self.Mmass = (1j * self.Om / 4.0) * self.fmf * np.kron(G123, np.eye(self.D))
        # dM/dX^B_I = -gbar^I (x) Gt[:,B,:]
        self._GB = GBAR.reshape(10, 256)                      # [I, (a,b)]
        self._GtBCA = self.Gt.transpose(1, 2, 0).reshape(self.D, self.D * self.D)   # [B, (C,A)]

    # -- coordinates ------------------------------------------------------
    def to_mats(self, X):
        return np.einsum('IA,Aij->Iij', X, self.T)

    def from_mats(self, Xm):
        return np.einsum('Aji,Iij->IA', self.T, Xm).real

    def saddle(self, sizes):
        X = np.zeros((10, self.D))
        L = block_diag_rep(sizes)
        X[:3] = self.from_mats(3 * self.Om / 8 * L)
        return X

    # -- bosonic action --------------------------------------------------
    def action_parts(self, X):
        Xm = self.to_mats(X)
        P = np.einsum('Iij,Jjk->IJik', Xm, Xm)
        C = P - P.transpose(1, 0, 2, 3)
        S4 = 0.25 * float(np.sum(np.abs(C) ** 2))            # -1/4 Tr[X,X]^2 = 1/4 ||[X,X]||^2
        S2 = float(np.sum(self.mass2[:, None] * X ** 2))
        S3 = self.myf * (1j * self.Om * np.trace(Xm[0] @ (Xm[1] @ Xm[2] - Xm[2] @ Xm[1])))
        return S4, S2, float(S3.real)

    def SB(self, X):
        return sum(self.action_parts(X))

    def grad_SB(self, X):
        Xm = self.to_mats(X)
        P = np.einsum('Iij,Jjk->IJik', Xm, Xm)
        C = P - P.transpose(1, 0, 2, 3)                        # C[I,J] = [X_I, X_J]
        # dS4/dX_I = -sum_J [X_J, [X_I, X_J]]
        G = -(np.einsum('Jij,IJjk->Iik', Xm, C) - np.einsum('IJij,Jjk->Iik', C, Xm))
        my = 1j * self.Om * self.myf
        G[0] += my * (Xm[1] @ Xm[2] - Xm[2] @ Xm[1])
        G[1] += my * (Xm[2] @ Xm[0] - Xm[0] @ Xm[2])
        G[2] += my * (Xm[0] @ Xm[1] - Xm[1] @ Xm[0])
        g = self.from_mats(G)
        return g + 2.0 * self.mass2[:, None] * X

    # -- fermion matrix --------------------------------------------------
    def Gmat(self, X):
        """G(X_I)_{AC} = Tr(T^A [X_I, T^C]) for all I: shape (10, D, D)."""
        D = self.D
        return (X @ self.Gt.transpose(1, 0, 2).reshape(D, D * D)).reshape(10, D, D)

    def fermion_matrix(self, X):
        D = self.D
        GX = self.Gmat(X).reshape(10, D * D)
        Y = (self._GB.T @ GX).reshape(16, 16, D, D).transpose(0, 2, 1, 3)   # [a,A,b,C]
        return self.Mmass - Y.reshape(self.nf, self.nf)

    def logabs_pf_and_inv(self, M):
        lu, piv = sla.lu_factor(M, check_finite=False)
        logabsdet = float(np.sum(np.log(np.abs(np.diag(lu)))))
        W = sla.lu_solve((lu, piv), np.eye(self.nf), check_finite=False)
        return 0.5 * logabsdet, W

    def logabs_pf(self, M):
        lu, _ = sla.lu_factor(M, check_finite=False)
        return 0.5 * float(np.sum(np.log(np.abs(np.diag(lu)))))

    def grad_logpf(self, W):
        """Complex gradient of log Pf M: d log Pf / dX^B_I = 1/2 Tr(W dM/dX^B_I)."""
        D = self.D
        W4 = W.reshape(16, D, 16, D)                           # W[(b,C),(a,A)]
        Wt = W4.transpose(2, 0, 1, 3).reshape(256, D * D)      # [(a,b),(C,A)]
        U = self._GB @ Wt                                      # U[I,(C,A)] = sum_ab gbar^I_ab W[(b,C),(a,A)]
        return -0.5 * (U @ self._GtBCA.T)

    # -- effective (phase-quenched) action -------------------------------
    def S_eff_and_grad(self, X):
        M = self.fermion_matrix(X)
        lp, W = self.logabs_pf_and_inv(M)
        S = self.SB(X) - lp
        g = self.grad_SB(X) - self.grad_logpf(W).real
        return S, g

    def S_eff(self, X):
        return self.SB(X) - self.logabs_pf(self.fermion_matrix(X))


# ---------------------------------------------------------------------------
# Pfaffian by Householder skew-tridiagonalization (complex skew-symmetric)
# ---------------------------------------------------------------------------

def pfaffian_householder(A: np.ndarray):
    """Return (phase, log|Pf A|) for an even-dimensional complex skew-symmetric A.

    Each step applies a Householder reflection H = 1 - 2 v v^dagger (det H = -1) as
    A -> H^T A H... in the form used by Wimmer, ACM TOMS 38 (2012) 30, Alg. 1.
    """
    A = np.array(A, dtype=complex, copy=True)
    n = A.shape[0]
    if n % 2:
        return 0.0 + 0.0j, -np.inf
    phase = 1.0 + 0.0j
    logabs = 0.0
    for i in range(n - 2):
        x = A[i + 1:, i].copy()
        sigma = np.vdot(x[1:], x[1:]).real
        if sigma == 0.0:
            alpha = x[0]
            tau_applied = False
        else:
            norm_x = math.sqrt(abs(x[0]) ** 2 + sigma)
            ph = x[0] / abs(x[0]) if x[0] != 0 else 1.0 + 0.0j
            v = x.copy()
            v[0] += ph * norm_x
            v /= np.linalg.norm(v)
            alpha = -ph * norm_x
            tau_applied = True
        A[i + 1, i] = alpha
        A[i, i + 1] = -alpha
        A[i + 2:, i] = 0.0
        A[i, i + 2:] = 0.0
        if tau_applied:
            w = 2.0 * (A[i + 1:, i + 1:] @ v.conj())
            A[i + 1:, i + 1:] += np.outer(v, w) - np.outer(w, v)
            phase = -phase                                     # det of the reflection
        if i % 2 == 0:
            z = -alpha
            if z == 0:
                return 0.0 + 0.0j, -np.inf
            phase *= z / abs(z)
            logabs += math.log(abs(z))
    z = A[n - 2, n - 1]
    if z == 0:
        return 0.0 + 0.0j, -np.inf
    phase *= z / abs(z)
    logabs += math.log(abs(z))
    return complex(phase), float(logabs)


# ---------------------------------------------------------------------------
# HMC
# ---------------------------------------------------------------------------
LAMBDA_OMELYAN = 0.1931833275037836


class HMC:
    """Phase-quenched HMC with an Omelyan 2MN (velocity form) integrator."""

    def __init__(self, model: Model, X0: np.ndarray, eps: float, traj_len: float, seed: int):
        self.m = model
        self.X = np.array(X0, float, copy=True)
        self.eps = float(eps)
        self.tl = float(traj_len)
        self.rng = np.random.default_rng(seed)
        self.S, self.g = model.S_eff_and_grad(self.X)
        self.n_acc = 0
        self.n_traj = 0
        self.last_dH = 0.0

    def trajectory(self):
        m = self.m
        lam = LAMBDA_OMELYAN
        # randomized trajectory length in [0.5, 1.5] x traj_len
        tl = self.tl * (0.5 + self.rng.random())
        nsteps = max(1, int(round(tl / self.eps)))
        eps = tl / nsteps
        P = self.rng.standard_normal(self.X.shape)
        H0 = 0.5 * float(np.sum(P * P)) + self.S
        X = self.X.copy()
        g = self.g.copy()
        S = self.S
        for _ in range(nsteps):
            P -= lam * eps * g
            X += 0.5 * eps * P
            S, g = m.S_eff_and_grad(X)
            P -= (1.0 - 2.0 * lam) * eps * g
            X += 0.5 * eps * P
            S, g = m.S_eff_and_grad(X)
            P -= lam * eps * g
        H1 = 0.5 * float(np.sum(P * P)) + S
        dH = H1 - H0
        self.last_dH = dH
        self.n_traj += 1
        if not np.isfinite(dH):
            return False
        if dH <= 0 or self.rng.random() < math.exp(-dH):
            self.X, self.S, self.g = X, S, g
            self.n_acc += 1
            return True
        return False
