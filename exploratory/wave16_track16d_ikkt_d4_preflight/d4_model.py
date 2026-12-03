"""Core objects for the massive sign-free D = 4 type-I SYM matrix model.

Model (Martina, arXiv:2507.17813, Sec. 6.1, Eqs. (6.3), (6.5)-(6.8), p. 14-15), in
dimensionless units g_YM = 1, Omega = mu / sqrt(g_YM):

    Z = int [dX] Pf M(X) exp( 1/4 Tr [X_I, X_J]^2 - Omega^2 Tr X_I X_I ),

with X_I = x_I^A T^A (I = 1..4), Tr T^A T^B = delta^{AB}, [T^A, T^B] = i f_{ABC} T^C and the
adjoint matrices (X_I)_{AB} = f_{ABC} x_I^C (real antisymmetric, F x F with F = N^2 - 1).

Everything below is written from the paper's definitions; no code from earlier waves is used.
The Majorana fermion matrix is built from the gamma matrices of App. D.3 (Eq. (D.12)-(D.16)):
    M(X) = -(C Gamma^I) (x) X_I + 2 Omega C (x) 1_F,    (App. B, Eq. (B.4), p. 32)
and its Pfaffian is computed by an own Parlett-Reid elimination.  The Weyl-form block
    H(X) = [[X1 - i X2, -X3 - i X4], [-X3 + i X4, -X1 - i X2]]     (Eq. (6.8))
gives det M = det(H^dag H + 4 Omega^2) (Eq. (B.6)), which is used for HMC forces.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

# ---------------------------------------------------------------- gamma matrices
S0 = np.eye(2, dtype=complex)
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)


def gamma_matrices():
    """Euclidean SO(4) gammas Gamma^1..Gamma^4 and C, from Eq. (D.12)-(D.16).

    Lorentzian: Gamma^0 = i s2 (x) 1, Gamma^1 = s3 (x) 1, Gamma^2 = s1 (x) s3, Gamma^3 = s1 (x) s1.
    Wick rotation: Gamma^4 = i Gamma^0; conjugation matrix C = i Gamma^0 = Gamma^4.
    """
    g0 = np.kron(1j * S2, S0)
    g1 = np.kron(S3, S0)
    g2 = np.kron(S1, S3)
    g3 = np.kron(S1, S1)
    g4 = 1j * g0
    C = 1j * g0
    return [g1, g2, g3, g4], C


def check_clifford():
    gams, C = gamma_matrices()
    err = 0.0
    for a in range(4):
        for b in range(4):
            ac = gams[a] @ gams[b] + gams[b] @ gams[a]
            err = max(err, np.abs(ac - 2.0 * (a == b) * np.eye(4)).max())
    sym = max(np.abs(C @ g - (C @ g).T).max() for g in gams)
    antisym_c = np.abs(C + C.T).max()
    return {"clifford_defect": float(err), "CGamma_symmetry_defect": float(sym),
            "C_antisymmetry_defect": float(antisym_c)}


# ---------------------------------------------------------------- SU(N) algebra
def sun_generators(N: int):
    """Hermitian traceless generators with Tr T^A T^B = delta^{AB} (generalized Gell-Mann / sqrt 2)."""
    gens = []
    for j in range(N):
        for k in range(j + 1, N):
            m = np.zeros((N, N), dtype=complex)
            m[j, k] = m[k, j] = 1.0
            gens.append(m / math.sqrt(2.0))
            m = np.zeros((N, N), dtype=complex)
            m[j, k] = -1j
            m[k, j] = 1j
            gens.append(m / math.sqrt(2.0))
    for l in range(1, N):
        m = np.zeros((N, N), dtype=complex)
        for j in range(l):
            m[j, j] = 1.0
        m[l, l] = -float(l)
        m *= math.sqrt(2.0 / (l * (l + 1)))
        gens.append(m / math.sqrt(2.0))
    return np.array(gens)


def structure_constants(N: int):
    """f_{ABC} = -i Tr([T^A, T^B] T^C), real and totally antisymmetric."""
    T = sun_generators(N)
    F = len(T)
    comm = np.einsum("aij,bjk->abik", T, T) - np.einsum("bij,ajk->abik", T, T)
    f = -1j * np.einsum("abik,cki->abc", comm, T)
    assert np.abs(f.imag).max() < 1e-12
    f = f.real
    # total antisymmetry check
    assert np.abs(f + np.transpose(f, (1, 0, 2))).max() < 1e-12
    assert np.abs(f + np.transpose(f, (0, 2, 1))).max() < 1e-12
    return f


class D4Model:
    """Type-I massive D = 4 model for gauge group SU(N) at mass Omega."""

    def __init__(self, N: int, omega: float = 1.0):
        self.N = N
        self.F = N * N - 1
        self.omega = float(omega)
        self.f = structure_constants(N)
        self.gams, self.C = gamma_matrices()
        F = self.F
        # E[i] = dH/dx_i for the flattened coordinate x[I, C] (I-major), H is 2F x 2F
        self.dH = np.zeros((4, F, 2 * F, 2 * F), dtype=complex)
        blocks = {0: np.array([[1, 0], [0, -1]], dtype=complex),       # X1 coefficient
                  1: np.array([[-1j, 0], [0, -1j]], dtype=complex),    # X2
                  2: np.array([[0, -1], [-1, 0]], dtype=complex),      # X3
                  3: np.array([[0, -1j], [1j, 0]], dtype=complex)}     # X4
        self.eblocks = blocks
        for I in range(4):
            for c in range(F):
                self.dH[I, c] = np.kron(blocks[I], self.f[:, :, c])
        self.dH_flat = self.dH.reshape(4 * F, 2 * F, 2 * F)

    # -------------------------------------------------------------- matrices
    def adjoint(self, x):
        """x: (4, F) real -> (4, F, F) adjoint matrices (X_I)_{AB} = f_{ABC} x_I^C."""
        return np.einsum("abc,ic->iab", self.f, x)

    def majorana_matrix(self, x, omega=None):
        """Own Majorana fermion matrix M = -(C Gamma^I) (x) X_I + 2 Omega C (x) 1 (Eq. (B.4))."""
        om = self.omega if omega is None else omega
        Xa = self.adjoint(x)
        M = 2.0 * om * np.kron(self.C, np.eye(self.F))
        for I in range(4):
            M = M - np.kron(self.C @ self.gams[I], Xa[I])
        return M

    def H_matrix(self, x):
        Xa = self.adjoint(x)
        X1, X2, X3, X4 = Xa
        top = np.hstack([X1 - 1j * X2, -X3 - 1j * X4])
        bot = np.hstack([-X3 + 1j * X4, -X1 - 1j * X2])
        return np.vstack([top, bot])

    def A_matrix(self, x, omega=None):
        om = self.omega if omega is None else omega
        H = self.H_matrix(x)
        return H.conj().T @ H + 4.0 * om * om * np.eye(2 * self.F)

    # -------------------------------------------------------------- actions
    def bosonic_parts(self, x):
        """Return (S4, R2) with S4 = -1/4 sum_{IJ} Tr[X_I,X_J]^2 and R2 = sum_I Tr X_I^2."""
        Fij = np.einsum("abc,ia,jb->ijc", self.f, x, x)
        S4 = 0.25 * np.sum(Fij * Fij)
        R2 = float(np.sum(x * x))
        return float(S4), R2

    def bosonic_action(self, x):
        S4, R2 = self.bosonic_parts(x)
        return S4 + self.omega ** 2 * R2

    def bosonic_grad(self, x):
        Fij = np.einsum("abc,ia,jb->ijc", self.f, x, x)        # F_{IJ}^C
        # dS4/dx_K^A = sum_J F_{KJ}^C f_{A B C} x_J^B   (S4 = 1/4 sum_{IJ} |F_IJ|^2)
        g = np.einsum("kjc,abc,jb->ka", Fij, self.f, x)
        return g + 2.0 * self.omega ** 2 * x

    def logpf_and_grad(self, x):
        """log Pf = 1/2 log det(H^dag H + 4 Omega^2) and its gradient (uses Pf > 0, P1)."""
        H = self.H_matrix(x)
        A = H.conj().T @ H + 4.0 * self.omega ** 2 * np.eye(2 * self.F)
        L = np.linalg.cholesky(A)
        logdet = 2.0 * np.sum(np.log(np.real(np.diag(L))))
        Kinv = np.linalg.inv(A)
        # d/dx_i 1/2 log det A = 1/2 tr(K (dH^dag H + H^dag dH)) = Re tr(K H^dag dH_i)
        KHd = Kinv @ H.conj().T
        g = np.real(np.einsum("ab,iba->i", KHd, self.dH_flat))
        return 0.5 * logdet, g.reshape(4, self.F)


# ---------------------------------------------------------------- Pfaffian
def pfaffian(A):
    """Pfaffian of a complex skew-symmetric matrix by Parlett-Reid elimination with pivoting."""
    A = np.array(A, dtype=complex, copy=True)
    n = A.shape[0]
    if n % 2:
        return 0.0 + 0.0j
    pf = 1.0 + 0.0j
    for k in range(0, n - 1, 2):
        kp = k + 1 + int(np.argmax(np.abs(A[k + 1:, k])))
        if kp != k + 1:
            A[[k + 1, kp], :] = A[[kp, k + 1], :]
            A[:, [k + 1, kp]] = A[:, [kp, k + 1]]
            pf = -pf
        piv = A[k + 1, k]
        if piv == 0:
            return 0.0 + 0.0j
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k, k + 2:] / A[k, k + 1]
            # A[k+2:, k+2:] += outer(tau, A[k+2:, k+1]) - outer(A[k+2:, k+1], tau)
            col = A[k + 2:, k + 1].copy()
            A[k + 2:, k + 2:] += np.outer(tau, col) - np.outer(col, tau)
    return pf


class GaussInt:
    """Exact Gaussian integer a + b i with Python ints."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = int(a)
        self.b = int(b)

    def __add__(self, o):
        o = _gi(o)
        return GaussInt(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = _gi(o)
        return GaussInt(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return _gi(o) - self

    def __neg__(self):
        return GaussInt(-self.a, -self.b)

    def __mul__(self, o):
        o = _gi(o)
        return GaussInt(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __eq__(self, o):
        o = _gi(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __repr__(self):
        return f"({self.a}{'+' if self.b >= 0 else '-'}{abs(self.b)}i)"


def _gi(o):
    return o if isinstance(o, GaussInt) else GaussInt(int(o), 0)


def pfaffian_exact(rows):
    """Exact Pfaffian of a small skew matrix of GaussInt/int entries (expansion along the first row)."""
    n = len(rows)
    if n == 0:
        return GaussInt(1)
    if n % 2:
        return GaussInt(0)
    total = GaussInt(0)
    for j in range(1, n):
        if rows[0][j] == 0:
            continue
        keep = [k for k in range(n) if k not in (0, j)]
        sub = [[rows[a][b] for b in keep] for a in keep]
        term = rows[0][j] * pfaffian_exact(sub)
        total = total - term if (j - 1) % 2 else total + term
    return total


def random_configs(F: int, n: int, rng, scale: float = 1.0):
    return rng.normal(0.0, scale, size=(n, 4, F))


def su2_gram_eigs(x):
    """Color Gram eigenvalues g_i of the 3x4 SU(2) configuration x (columns x_I)."""
    G = x.T @ x if x.shape[0] == 4 else x @ x.T
    return np.linalg.eigvalsh(G)


if __name__ == "__main__":
    print(check_clifford())
    for N in (2, 3, 4):
        f = structure_constants(N)
        print(N, f.shape, float(np.abs(f).max()))
    _ = list(itertools.islice(itertools.count(), 1))
