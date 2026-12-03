"""Sampler B: Metropolis-within-Gibbs with bosonic-conditional Gaussian proposals.

Independent of ikkt_a.py (no shared code). Same physical model, 2411.18678 v2 Eq. (3.4):
the bosonic action is quadratic in any single matrix X_I when the other nine are held
fixed (the commutator-squared term is quadratic in X_I, the mass term is quadratic and
the Myers term is linear in X_i). So the bosonic conditional of X_I is an exact
Gaussian N(mu_I, Q_I^-1). Sampler B updates one matrix at a time with a proposal that
is reversible with respect to that Gaussian,

    x' = mu + rho (x - mu) + sqrt(1 - rho^2) L xi,    L L^T = Q^-1,

(rho = 0 is a pure heat-bath draw; rho is drawn from a fixed set, independently of the
state), and accepts with min(1, |Pf M(x')| / |Pf M(x)|). A global SO(3)/SO(7) dilatation
move with the exact Jacobian follows every sweep. The stationary density is therefore
exp(-S_B) |Pf M|, the phase-quenched weight.

The fermion matrix is built from the adjoint action on vec(3x3) (Kronecker form) in a
different orthonormal su(N) basis, and the Pfaffian (modulus and phase) comes from a
Parlett-Reid elimination with pivoting, not from LU or Householder.
"""
from __future__ import annotations

import cmath
import math

import numpy as np

# Pauli matrices; each SO(9) gamma of Eq. (A.1) is a signed 4-fold tensor product.
_PAULI = {
    0: np.eye(2, dtype=complex),
    1: np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex),
    2: np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex),
    3: np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex),
}
# (sign, factors) transcribed from Eq. (A.1), gamma^1 ... gamma^9
_A1_TABLE = [
    (+1, (2, 2, 1, 0)),
    (+1, (2, 3, 0, 2)),
    (-1, (3, 0, 0, 0)),
    (-1, (2, 1, 0, 2)),
    (+1, (2, 0, 2, 3)),
    (+1, (1, 0, 0, 0)),
    (+1, (2, 2, 2, 2)),
    (-1, (2, 0, 2, 1)),
    (+1, (2, 2, 3, 0)),
]


def gammas_b():
    out = []
    for sign, f in _A1_TABLE:
        g = np.ones((1, 1), dtype=complex)
        for k in f:
            g = np.kron(g, _PAULI[k])
        out.append(sign * g)
    g = np.array(out)
    assert np.allclose(g.imag, 0.0)
    return g.real


def gbar_b():
    g9 = gammas_b()
    gb = np.zeros((10, 16, 16), dtype=complex)
    gb[:9] = g9
    gb[9] = 1.0j * np.eye(16)
    return gb


def su_basis_b(N: int) -> np.ndarray:
    """Orthonormal (Tr T^A T^B = delta) Hermitian traceless basis, different from sampler A's.

    Cartan part first, built from consecutive differences; then off-diagonal pairs in
    reverse order with the opposite sign of the antisymmetric generator.
    """
    mats = []
    for l in range(1, N):
        d = np.zeros(N)
        d[N - l:] = 1.0
        d[N - l - 1] = -float(l)
        mats.append(np.diag(d).astype(complex) / math.sqrt(l * (l + 1)))
    for j in reversed(range(N)):
        for k in reversed(range(j + 1, N)):
            s = np.zeros((N, N), complex)
            s[j, k] = 1.0
            s[k, j] = 1.0
            a = np.zeros((N, N), complex)
            a[j, k] = 1.0j
            a[k, j] = -1.0j
            mats.append(s / math.sqrt(2.0))
            mats.append(a / math.sqrt(2.0))
    return np.array(mats)


def pfaffian_parlett_reid(A: np.ndarray):
    """(phase, log|Pf A|) by Parlett-Reid elimination with partial pivoting."""
    A = np.array(A, dtype=complex, copy=True)
    n = A.shape[0]
    if n % 2:
        return 0.0j, -math.inf
    ph = 1.0 + 0.0j
    lg = 0.0
    for k in range(0, n - 1, 2):
        col = np.abs(A[k + 1:, k])
        kp = k + 1 + int(np.argmax(col))
        if kp != k + 1:
            A[[k + 1, kp], k:] = A[[kp, k + 1], k:]
            A[k:, [k + 1, kp]] = A[k:, [kp, k + 1]]
            ph = -ph
        piv = A[k, k + 1]
        if piv == 0:
            return 0.0j, -math.inf
        ph *= piv / abs(piv)
        lg += math.log(abs(piv))
        if k + 2 < n:
            tau = A[k, k + 2:] / piv
            c = A[k + 2:, k + 1].copy()
            A[k + 2:, k + 2:] += np.outer(tau, c) - np.outer(c, tau)
    return complex(ph), lg


class ModelB:
    def __init__(self, N: int, Omega: float, fermion_mass_factor: float = 1.0):
        self.N = N
        self.Om = float(Omega)
        self.B = su_basis_b(N)
        self.D = len(self.B)
        self.E = np.array([b.reshape(-1) for b in self.B]).T          # (N^2, D) columns vec(T^C)
        self.gb = gbar_b()
        g = gammas_b()
        self.g123 = g[0] @ g[1] @ g[2]
        self.mass_coef = np.array([3.0, 3.0, 3.0] + [1.0] * 7) * self.Om ** 2 / 64.0
        self.fmf = fermion_mass_factor
        self.nf = 16 * self.D
        self.Mm = (0.25j * self.Om * self.fmf) * np.kron(self.g123, np.eye(self.D))

    # coordinates in B's basis <-> Hermitian matrices
    def mats(self, c):
        return np.tensordot(c, self.B, axes=(1, 0))

    def coords(self, Xm):
        return np.real(np.einsum('aij,Iji->Ia', self.B, Xm))

    def ad(self, Y):
        """Real antisymmetric R with [Y, T^C] = i sum_A R_AC T^A."""
        n = self.N
        adk = np.kron(Y, np.eye(n)) - np.kron(np.eye(n), Y.T)
        G = self.E.conj().T @ adk @ self.E                           # Tr(T^A [Y, T^C])
        return G.imag, G

    def fermion_matrix(self, Xm):
        D = self.D
        M = self.Mm.copy()
        for I in range(10):
            _, G = self.ad(Xm[I])
            M -= np.kron(self.gb[I], G)
        return M

    def bosonic_action(self, Xm):
        s4 = 0.0
        for I in range(10):
            for J in range(I + 1, 10):
                c = Xm[I] @ Xm[J] - Xm[J] @ Xm[I]
                s4 += float(np.sum(np.abs(c) ** 2))
        s4 *= 0.5                                                    # -1/4 sum_{I,J} Tr[,]^2 = 1/2 sum_{I<J} ||[,]||^2
        s2 = float(sum(self.mass_coef[I] * np.real(np.trace(Xm[I] @ Xm[I])) for I in range(10)))
        s3 = float(np.real((1.0j * self.Om / 3.0) * 3.0 * np.trace(Xm[0] @ Xm[1] @ Xm[2] - Xm[0] @ Xm[2] @ Xm[1])))
        return s4, s2, s3

    def conditional(self, Xm, I):
        """Precision Q and linear coefficient b of the bosonic action as a function of X_I."""
        Q = 2.0 * self.mass_coef[I] * np.eye(self.D)
        for J in range(10):
            if J == I:
                continue
            R, _ = self.ad(Xm[J])
            Q += R.T @ R
        b = np.zeros(self.D)
        if I < 3:
            j, k = (I + 1) % 3, (I + 2) % 3
            comm = Xm[j] @ Xm[k] - Xm[k] @ Xm[j]
            b = np.real(1.0j * self.Om * np.einsum('aij,ji->a', self.B, comm))
        return Q, b


RHO_SET = (0.0, 0.5, 0.8, 0.95)


class GibbsSampler:
    """Random-scan single-matrix updates plus a global dilatation move.

    Each single-matrix update draws its memory rho uniformly from the fixed set RHO_SET,
    independently of the state; every component kernel is reversible with respect to the
    bosonic conditional times |Pf|, so the mixture is too. The dilatation move proposes
    X_i -> e^{s3} X_i, X_p -> e^{s7} X_p with (s3, s7) uniform in [-delta, delta]^2 and
    accepts with exp(-dS_B) |Pf'|/|Pf| e^{3D s3 + 7D s7} (Jacobian of the 3D + 7D coordinates,
    D = N^2 - 1; 24 and 56 for SU(3)).
    """

    def __init__(self, model: ModelB, c0: np.ndarray, delta: float, seed: int):
        self.m = model
        self.c = np.array(c0, float, copy=True)
        self.Xm = model.mats(self.c)
        self.delta = float(delta)
        self.rng = np.random.default_rng(seed)
        self.M = model.fermion_matrix(self.Xm)
        self.pf_phase, self.pf_log = pfaffian_parlett_reid(self.M)
        self.SB = sum(model.bosonic_action(self.Xm))
        self.acc = np.zeros((10, len(RHO_SET)))
        self.tries = np.zeros((10, len(RHO_SET)))
        self.dil_acc = 0
        self.dil_tries = 0

    def update(self, I):
        m = self.m
        Q, b = m.conditional(self.Xm, I)
        Lc = np.linalg.cholesky(Q)                                   # Q = Lc Lc^T
        mu = -np.linalg.solve(Q, b)
        xi = self.rng.standard_normal(m.D)
        z = np.linalg.solve(Lc.T, xi)                                 # z ~ N(0, Q^-1)
        x = self.c[I]
        kr = int(self.rng.integers(len(RHO_SET)))
        r = RHO_SET[kr]
        xn = mu + r * (x - mu) + math.sqrt(1.0 - r * r) * z
        Xn = self.Xm.copy()
        Xn[I] = np.tensordot(xn, m.B, axes=(0, 0))
        _, dG = m.ad(Xn[I] - self.Xm[I])                              # ad is linear in its argument
        Mn = self.M - np.kron(m.gb[I], dG)
        ph, lg = pfaffian_parlett_reid(Mn)
        self.tries[I, kr] += 1
        dl = lg - self.pf_log
        if dl >= 0 or self.rng.random() < math.exp(dl):
            self.c[I] = xn
            self.Xm = Xn
            self.M = Mn
            self.pf_phase, self.pf_log = ph, lg
            self.acc[I, kr] += 1
            return True
        return False

    def dilatation(self):
        m = self.m
        s3, s7 = self.rng.uniform(-self.delta, self.delta, size=2)
        scale = np.array([math.exp(s3)] * 3 + [math.exp(s7)] * 7)
        Xn = self.Xm * scale[:, None, None]
        Mn = m.fermion_matrix(Xn)
        ph, lg = pfaffian_parlett_reid(Mn)
        SBn = sum(m.bosonic_action(Xn))
        dl = -(SBn - self.SB) + (lg - self.pf_log) + 3.0 * m.D * s3 + 7.0 * m.D * s7   # Jacobian: 3D + 7D coordinates
        self.dil_tries += 1
        if dl >= 0 or self.rng.random() < math.exp(dl):
            self.Xm = Xn
            self.c = self.c * scale[:, None]
            self.M = Mn
            self.SB = SBn
            self.pf_phase, self.pf_log = ph, lg
            self.dil_acc += 1

    def sweep(self):
        for I in self.rng.permutation(10):
            self.update(int(I))
        self.SB = sum(self.m.bosonic_action(self.Xm))
        if self.delta > 0:
            self.dilatation()

    def refresh(self, pf: bool = False):
        """Rebuild M from scratch (guards against rounding drift of the incremental update)."""
        self.M = self.m.fermion_matrix(self.Xm)
        self.SB = sum(self.m.bosonic_action(self.Xm))
        if pf:
            self.pf_phase, self.pf_log = pfaffian_parlett_reid(self.M)
