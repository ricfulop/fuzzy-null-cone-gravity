"""Completely independent massless D=10 SU(N) IKKT, D4c quadrupole, and statistics engine.

Uses an explicit octonion multiplication table to build real symmetric 16x16 Majorana-Weyl
blocks (distinct from Pauli-word Kronecker products), SciPy LU factorization for log|Pf|
and force gradients, and Householder/Parlett-Reid skew tridiagonalization for Pfaffian phase.
Never imports any target code under audit.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.linalg import lu_factor, lu_solve

# Standard Fano-plane octonion triples (i, j, k) with e_i * e_j = +e_k (1-indexed 1..7)
_FANO_TRIPLES: tuple[tuple[int, int, int], ...] = (
    (1, 2, 3),
    (1, 4, 5),
    (1, 7, 6),
    (2, 4, 6),
    (2, 5, 7),
    (3, 4, 7),
    (3, 6, 5),
)


def octonion_gamma_blocks() -> tuple[np.ndarray, int]:
    """Build 10 complex 16x16 symmetric Weyl blocks from octonion left multiplication.

    Returns (blocks[10, 16, 16], chirality_sign) where blocks[0..8] are real symmetric
    SO(9) Clifford matrices and blocks[9] = i * I_16.
    """
    # Left multiplication matrices L_a (8x8 real) for e_a (a=1..7) on R^8 = span(1, e_1..e_7)
    # Wait: for Clifford algebra in 8D, take real skew-symmetric E_a (a=1..7) satisfying
    # E_a E_b + E_b E_a = -2 delta_{ab} I_8, and E_0 = I_8.
    e_mats: list[np.ndarray] = [np.eye(8, dtype=np.float64)]
    for a in range(1, 8):
        mat = np.zeros((8, 8), dtype=np.float64)
        mat[a, 0] = 1.0
        mat[0, a] = -1.0
        for i, j, k in _FANO_TRIPLES:
            if a == i:
                mat[k, j] = 1.0
                mat[j, k] = -1.0
            elif a == j:
                mat[i, k] = 1.0
                mat[k, i] = -1.0
            elif a == k:
                mat[j, i] = 1.0
                mat[i, j] = -1.0
        e_mats.append(mat)

    gammas: list[np.ndarray] = []
    # g_0..g_7 off-diagonal symmetric blocks [[0, E_m^T], [E_m, 0]]
    for m in range(8):
        blk = np.zeros((16, 16), dtype=np.complex128)
        blk[:8, 8:] = e_mats[m].T
        blk[8:, :8] = e_mats[m]
        gammas.append(blk)
    # g_8 = diag(I_8, -I_8)
    g8 = np.zeros((16, 16), dtype=np.complex128)
    g8[:8, :8] = np.eye(8)
    g8[8:, 8:] = -np.eye(8)
    gammas.append(g8)
    # g_9 = i * I_16
    gammas.append(1j * np.eye(16, dtype=np.complex128))
    arr = np.array(gammas, dtype=np.complex128)

    # Verify SO(9) Clifford algebra {g_a, g_b} = 2 delta_{ab} I_16 and symmetry
    eye16 = np.eye(16, dtype=np.complex128)
    for a in range(9):
        assert np.allclose(arr[a], arr[a].T, atol=1e-15)
        for b in range(9):
            expected = 2.0 * eye16 if a == b else np.zeros((16, 16), dtype=np.complex128)
            assert np.allclose(arr[a] @ arr[b] + arr[b] @ arr[a], expected, atol=1e-15)
    # Product of g_0..g_8 is +/- I_16; fix chirality to +I_16 (matching standard 10D Weyl)
    prod = np.eye(16, dtype=np.complex128)
    for a in range(9):
        prod = prod @ arr[a]
    sign = int(np.rint(prod[0, 0].real))
    assert abs(sign) == 1 and np.allclose(prod, sign * eye16, atol=1e-14)
    if sign < 0:
        arr[8] = -arr[8]
        sign = 1
    return arr, sign


def su_n_orthonormal_basis(n: int) -> np.ndarray:
    """Orthonormal Hermitian generators of su(N) with Tr(T_a T_b) = delta_{ab}."""
    gens: list[np.ndarray] = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for r in range(n):
        for c in range(r + 1, n):
            sym = np.zeros((n, n), dtype=np.complex128)
            sym[r, c] = inv_sqrt2
            sym[c, r] = inv_sqrt2
            gens.append(sym)
            anti = np.zeros((n, n), dtype=np.complex128)
            anti[r, c] = -1j * inv_sqrt2
            anti[c, r] = 1j * inv_sqrt2
            gens.append(anti)
    for k in range(1, n):
        diag = np.zeros(n, dtype=np.float64)
        diag[:k] = 1.0
        diag[k] = -float(k)
        diag /= math.sqrt(k * (k + 1))
        gens.append(np.diag(diag).astype(np.complex128))
    return np.array(gens, dtype=np.complex128)


def householder_pfaffian(matrix: np.ndarray) -> tuple[complex, float]:
    """Compute unit Pfaffian phase and log|Pf(A)| via Householder skew tridiagonalization.

    For complex skew-symmetric A (2m x 2m), unitary similarity A -> P^T A P where
    P = I - tau v v^H satisfies det(P) = 1 - tau v^H v = -1 when tau = 2 / ||v||^2.
    Using Householder vectors on columns, Pf(P^T A P) = det(P) Pf(A) = -Pf(A).
    """
    a = np.array(matrix, dtype=np.complex128, copy=True)
    dim = a.shape[0]
    assert a.ndim == 2 and a.shape[0] == a.shape[1] and dim % 2 == 0
    # Enforce exact skew-symmetry to prevent drift
    a = 0.5 * (a - a.T)
    phase = 1.0 + 0.0j
    logabs = 0.0
    for k in range(0, dim - 1, 2):
        col = a[k + 1 :, k]
        norm = float(np.linalg.norm(col))
        if not math.isfinite(norm) or norm == 0.0:
            raise FloatingPointError(f"singular skew column at k={k}")
        if col.size > 1:
            alpha = -np.exp(1j * np.angle(col[0])) * norm if abs(col[0]) > 0.0 else -norm
            v = col.copy()
            v[0] -= alpha
            v_norm2 = float(np.vdot(v, v).real)
            if v_norm2 > 0.0:
                tau = 2.0 / v_norm2
                # Apply unitary H = I - tau v v^H: A_sub -> H^T A_sub H
                # Note H^T = conj(H) = I - tau conj(v) v^T
                sub = a[k + 1 :, k + 1 :]
                w = sub @ v
                w2 = v.T @ w  # scalar; skew => 0
                _ = w2
                # With H_c = conj(H) = I - tau v^* v^T, H_c^T = H_c? No, H^T = I - tau v^* v^T
                # Wait: (H^T A H) where H = I - tau v v^H:
                # Let u = A_sub @ v. Then A_sub @ H = A_sub - tau u v^H.
                # Then H^T (A_sub H) = (I - tau conj(v) v^T) (A_sub - tau u v^H)
                # Let's compute explicitly via w = tau * (sub @ v.conj())? Be careful:
                # For P = I - tau v v^H (Hermitian, P^H = P, P^T = conj(P) = I - tau conj(v) v^T):
                # Wait: we want P^T col = alpha * e_1!
                # Since P^T = I - tau conj(v) v^T, P^T col = col - tau (v^T col) conj(v), which is NOT standard!
                # Instead use P = I - tau v^* v^T (complex symmetric? No, unitary H with H col = alpha e_1):
                # Standard unitary Householder H = I - tau v v^H satisfies H col = alpha e_1!
                # Then P = H^T = conj(H) = I - tau conj(v) v^T satisfies P^T = H, so:
                # (P^T A P)_{k+1:, k} = H col = alpha e_1, and det(P) = det(H) = -1!
                # Let's apply A_sub -> H A_sub H^T:
                # Since A_sub^T = -A_sub, (H A_sub H^T)^T = -H A_sub H^T (stays skew!).
                # Compute y = tau * (A_sub @ v.conj()) -> A_sub H^T = A_sub - y v^T
                # Wait: H^T = I - tau v^* v^T, so A_sub H^T = A_sub - tau (A_sub v^*) v^T.
                # Then H (A_sub H^T) = (I - tau v v^H)(A_sub - y v^T)
                # = A_sub - y v^T - tau v (v^H A_sub) + tau (v^H y) v v^T.
                # Since v^H A_sub = -(A_sub^T v^*)^T? Wait: (A_sub v^*)^T = -v^H A_sub!
                # Proof: ((A_sub v^*)^T)_j = sum_i A_{ji} v_i^* = -sum_i v_i^* A_{ij} = -(v^H A_sub)_j!
                # So -tau v (v^H A_sub) = + v y^T! And v^H y = tau v^H A_sub v^* = 0 (since A_sub skew => x^T A x = 0 for x = v^*!).
                # THEREFORE H A_sub H^T = A_sub + v y^T - y v^T !! (Exact, preserves skew-symmetry, O(n^2)!)
                y = tau * (sub @ v.conj())
                a[k + 1 :, k + 1 :] = sub + np.outer(v, y) - np.outer(y, v)
                a[k + 1, k] = alpha
                a[k, k + 1] = -alpha
                a[k + 2 :, k] = 0.0
                a[k, k + 2 :] = 0.0
                phase = -phase
        pivot = a[k, k + 1]
        abs_p = abs(pivot)
        if not math.isfinite(abs_p) or abs_p == 0.0:
            raise FloatingPointError(f"zero Householder pivot at k={k}")
        phase *= pivot / abs_p
        logabs += math.log(abs_p)
    return phase / abs(phase), logabs


def lu_logabs_pfaffian(matrix: np.ndarray) -> tuple[float, tuple[np.ndarray, np.ndarray]]:
    """Compute log|Pf(M)| = 0.5 * sum log|U_ii| via SciPy LU factorization (warning-free)."""
    lu, piv = lu_factor(matrix)
    diag = np.abs(np.diag(lu))
    if np.any(diag == 0.0) or not np.all(np.isfinite(diag)):
        raise FloatingPointError("singular matrix in LU factorization")
    return 0.5 * float(np.sum(np.log(diag))), (lu, piv)


class IndependentIKKTModel:
    """Representation-independent massless D=10 SU(N) IKKT evaluator."""

    def __init__(self, n: int) -> None:
        self.n = int(n)
        self.basis = su_n_orthonormal_basis(self.n)
        self.d = self.basis.shape[0]
        self.gammas, self.chirality = octonion_gamma_blocks()
        # Real antisymmetric structure constants f^{abc} with [T_a, T_b] = i f^{abc} T_c
        # so f^{abc} = -i Tr([T_a, T_b] T_c)
        f_tensor = np.zeros((self.d, self.d, self.d), dtype=np.float64)
        for a in range(self.d):
            for b in range(a + 1, self.d):
                comm = self.basis[a] @ self.basis[b] - self.basis[b] @ self.basis[a]
                proj = np.einsum("ij,cji->c", comm, self.basis)
                vals = (-1j * proj).real
                f_tensor[a, b, :] = vals
                f_tensor[b, a, :] = -vals
        self.f = f_tensor
        self.anchor_x = self._fuzzy_sphere_anchor()
        self.anchor_phase = self.raw_pfaffian_phase(self.anchor_x)

    def _fuzzy_sphere_anchor(self) -> np.ndarray:
        """Spin-(N-1)/2 SU(2) irrep embedded in X_0, X_1, X_2."""
        j_plus = np.diag(
            np.sqrt(np.arange(1, self.n) * np.arange(self.n - 1, 0, -1)), 1
        ).astype(np.complex128)
        j1 = 0.5 * (j_plus + j_plus.T)
        j2 = (j_plus - j_plus.T) / (2.0j)
        j3 = np.diag(np.arange(self.n - 1, -self.n, -2) / 2.0).astype(np.complex128)
        x = np.zeros((10, self.d), dtype=np.float64)
        for mu, mat in enumerate((j1, j2, j3)):
            x[mu] = np.einsum("aij,ji->a", self.basis, mat).real
        return x

    def boson_action_and_grad(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Compute S_B = -(1/4) sum_{mu,nu} Tr([A_mu, A_nu]^2) and dS_B/dx_{mu,a}."""
        # Bracket C_{mu,nu,c} = sum_{a,b} f_{abc} x_{mu,a} x_{nu,b}
        # Note [A_mu, A_nu] = i C_{mu,nu,c} T_c => -Tr([A_mu, A_nu]^2) = sum_c C_{mu,nu,c}^2
        ad_x = np.einsum("ma,abc->mbc", x, self.f)  # (10, d, d): (ad_x[m])[b, c] = sum_a x_{m,a} f_{abc}
        brackets = np.einsum("mbc,nb->mnc", ad_x, x)  # wait: sum_b x_{n,b} x_{m,a} f_{abc} = C_{m,n,c}
        sb = 0.25 * float(np.sum(brackets * brackets))
        # dS_B/dx_{mu,a} = sum_{nu,b,c} C_{mu,nu,c} f_{abc} x_{nu,b} = sum_{nu,b,c} C_{mu,nu,c} (-ad_x[nu, a, c])
        # Let's check directly: d/dx_{m,a} (1/4 sum_{p,q,c} C_{p,q,c}^2)
        # = (1/2) * 2 * sum_{n,c} C_{m,n,c} (sum_b f_{abc} x_{n,b}) = sum_{n,b,c} C_{m,n,c} f_{abc} x_{n,b}
        grad = np.einsum("mnc,nb,abc->ma", brackets, x, self.f)
        return sb, grad

    def fermion_matrix(self, x: np.ndarray) -> np.ndarray:
        """Build 16d x 16d skew-symmetric fermion operator M_{alpha a, beta b} = sum_mu Gamma^mu_{ab} (ad X_mu)_{cd}."""
        # Convention: M_{(alpha, a), (beta, b)} = i * sum_mu (Gamma^mu)_{alpha,beta} * (f_{acb} x_{mu, c})
        # Check symmetry: Gamma^mu is symmetric, f_{acb} is antisymmetric in (a,b) => M is skew-symmetric!
        ad = np.einsum("mc,acb->mab", x, self.f)  # antisymmetric in (a,b)
        m4 = 1j * np.einsum("mij,mab->iajb", self.gammas, ad)
        dim = 16 * self.d
        return m4.reshape(dim, dim)

    def raw_pfaffian_phase(self, x: np.ndarray) -> complex:
        mat = self.fermion_matrix(x)
        phase, _ = householder_pfaffian(mat)
        return phase

    def evaluate(self, x: np.ndarray) -> dict[str, Any]:
        sb, grad_b = self.boson_action_and_grad(x)
        mat = self.fermion_matrix(x)
        logabs, lu_piv = lu_logabs_pfaffian(mat)
        # Invert M via LU solve on identity columns: M^{-1}
        inv_m = lu_solve(lu_piv, np.eye(mat.shape[0], dtype=np.complex128))
        # d log|Pf(M)| / dx_{mu,c} = 0.5 Re Tr(M^{-1} dM/dx_{mu,c})
        # dM_{(i,a),(j,b)} / dx_{mu,c} = i * Gamma^mu_{ij} * f_{acb}
        # Tr(M^{-1} dM/dx_{mu,c}) = sum_{i,j,a,b} (M^{-1})_{(j,b),(i,a)} * i * Gamma^mu_{ij} * f_{acb}
        inv4 = inv_m.reshape(16, self.d, 16, self.d)
        # Contract (i,j) with Gamma^mu_{ij}: T_{mu, a, b} = i * sum_{i,j} inv4[j, b, i, a] * gammas[mu, i, j]
        t_mab = 1j * np.einsum("jbia,mij->mab", inv4, self.gammas)
        grad_f = 0.5 * np.einsum("mab,acb->mc", t_mab, self.f).real
        phase_raw, logabs_hh = householder_pfaffian(mat)
        phase_anchored = phase_raw / self.anchor_phase
        phase_anchored /= abs(phase_anchored)
        return {
            "S_B": sb,
            "logabs": logabs,
            "logabs_householder": logabs_hh,
            "S_eff": sb - logabs,
            "grad_B": grad_b,
            "grad_eff": grad_b - grad_f,
            "phase": phase_anchored,
        }


# ----------------------------------------------------------------- Independent D4c quadrupole


def independent_d4c_row(
    x: np.ndarray,
    basis: np.ndarray,
    phase: complex,
    grid: tuple[float, ...] = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0),
) -> np.ndarray:
    """Independent D4c quadrupole observable for arbitrary N = basis.shape[1]."""
    n_mat = int(basis.shape[1])
    mats = np.einsum("ma,aij->mij", x, basis)
    r2 = float(np.sum([np.trace(m @ m).real for m in mats])) / float(n_mat)
    if not math.isfinite(r2) or r2 <= 0.0:
        raise ValueError("configuration radius must be strictly positive and finite")
    big_x = mats / math.sqrt(r2)
    evals, evecs = np.linalg.eigh(big_x[3])
    pairs = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    out: list[complex] = [complex(phase)]
    for p in grid:
        u_p = (evecs * np.exp(1j * p * evals)) @ evecs.conj().T
        w = np.zeros((3, 3), dtype=np.complex128)
        for a in range(3):
            for b in range(3):
                anti = big_x[a] @ big_x[b] + big_x[b] @ big_x[a]
                w[a, b] = np.trace(u_p @ anti) / (2.0 * float(n_mat))
        tr_w = np.trace(w) / 3.0
        q = w - tr_w * np.eye(3, dtype=np.complex128)
        for a, b in pairs:
            out.append(complex(q[a, b]))
    return np.array(out, dtype=np.complex128)


# ----------------------------------------------------------------- Independent statistics


def independent_geyer_tau(series: np.ndarray) -> float:
    """Direct-sum O(n^2) / FFT-independent Geyer initial-positive monotone tau_int."""
    v = np.asarray(series, dtype=np.float64)
    v = v - np.mean(v)
    if v.size < 2 or float(np.max(np.abs(v))) < 1e-12:
        return 0.5
    c0 = float(np.dot(v, v))
    # Direct autocorrelation without FFT (exact cross-check of FFT acf!)
    acf = np.empty(v.size, dtype=np.float64)
    acf[0] = 1.0
    for lag in range(1, v.size):
        acf[lag] = float(np.dot(v[:-lag], v[lag:])) / c0
    n_pairs = v.size // 2
    gamma: list[float] = []
    for k in range(n_pairs):
        pair_sum = float(acf[2 * k] + acf[2 * k + 1])
        if pair_sum <= 0.0:
            break
        gamma.append(pair_sum)
    if not gamma:
        return 0.5
    # Monotone envelope
    monotone = []
    cur = gamma[0]
    for g in gamma:
        cur = min(cur, g)
        monotone.append(cur)
    return max(0.5, float(sum(monotone) - 0.5))


def independent_blocked_jackknife(
    phase: np.ndarray, ward: np.ndarray, size: int
) -> dict[str, Any] | None:
    """Direct delete-one jackknife over contiguous blocks of size B (dropping remainder < B)."""
    ph = np.asarray(phase, dtype=np.complex128)
    wd = np.asarray(ward, dtype=np.float64)
    count = len(ph) // size
    if count < 4:
        return None
    used = count * size
    ph = ph[:used]
    wd = wd[:used]
    b_ph = [np.sum(ph[k * size : (k + 1) * size]) for k in range(count)]
    b_wd = [float(np.sum(wd[k * size : (k + 1) * size])) for k in range(count)]
    tot_ph = sum(b_ph)
    tot_wd = sum(b_wd)
    rest = float(used - size)
    del_re = np.array([(tot_ph - s).real / rest for s in b_ph], dtype=np.float64)
    del_im = np.array([(tot_ph - s).imag / rest for s in b_ph], dtype=np.float64)
    del_wd = np.array([(tot_wd - s) / rest for s in b_wd], dtype=np.float64)

    def _jk(arr: np.ndarray) -> float:
        m = float(np.mean(arr))
        return math.sqrt((len(arr) - 1) * float(np.mean((arr - m) ** 2)))

    re_se = _jk(del_re)
    im_se = _jk(del_im)
    mean_ph = tot_ph / float(used)
    return {
        "size": int(size),
        "count": int(count),
        "used": int(used),
        "phase": [float(mean_ph.real), float(mean_ph.imag)],
        "phase_re_se": re_se,
        "phase_im_se": im_se,
        "phase_se": math.hypot(re_se, im_se),
        "ward": float(tot_wd / float(used)),
        "ward_se": _jk(del_wd),
    }
