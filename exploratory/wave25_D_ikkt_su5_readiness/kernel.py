"""Independent massless Euclidean D=10 SU(N) IKKT matrix model kernel.

Conventions (Komatsu et al. arXiv:2411.18678 Eq. (3.4) & App. A):
- Real traceless Hermitian coordinates X[I] = sum_{a=0}^{d-1} x[I, a] T[a], d = N^2 - 1,
  with Tr(T[a] T[b]) = delta[a, b], I = 0..9 (representing 1..10).
- Bosonic action: S_B = -(1/4) sum_{I,J} Tr([X_I, X_J]^2).
- Euclidean 10D Weyl matrices gammaBar[0..8] real symmetric 16x16 (from octonion Cl(0,7),
  oriented so prod_{i=0..8} gammaBar[i] = +I_16) and gammaBar[9] = i I_16.
- Fermion Dirac-Pfaffian matrix (spin-first order, size 16d x 16d, complex skew-symmetric):
    M_{(alpha,a),(beta,b)} = -sum_{I=0}^9 (gammaBar[I])_{alpha,beta} Tr(T[a] [X_I, T[b]]).
- Phase-quenched HMC action: S_pq = S_B - log|Pf(M)|.
- Exact Ward identity: 4 <S_B> = 18 d = 18 (N^2 - 1) in both pq and full ensembles.
- Absolute phase anchor: unit Pfaffian divided by unit Pfaffian at irreducible spin-(N-1)/2
  SU(2) configuration X_0=L_1, X_1=L_2, X_2=L_3, X_{3..9}=0.
"""
from __future__ import annotations

import math
from typing import Dict, Tuple
import numpy as np

from scipy.linalg import lu_factor, lu_solve

from pfaffian import lu_logabs_unit_det, pfaffian_parlett_reid_log_unit, pfaffian_householder_log_unit


def build_euclidean_10d_gammabar() -> np.ndarray:
    """Construct 10 complex symmetric 16x16 Euclidean Weyl matrices gammaBar[0..9].

    gammaBar[0..8] are exact real symmetric integer matrices satisfying
    {gammaBar[i], gammaBar[j]} = 2 delta_{ij} I_16 and prod_{i=0..8} gammaBar[i] = +I_16.
    gammaBar[9] = i I_16.
    """
    # Fano-plane oriented triples for octonion imaginary units e_1..e_7
    triples = [
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    ]
    # Left multiplication matrices L_a (8x8 real antisymmetric) on basis (e_0=1, e_1..e_7)
    L_mats = []
    for a in range(1, 8):
        L = np.zeros((8, 8), dtype=np.float64)
        L[a, 0] = 1.0
        L[0, a] = -1.0
        for (i, j, k) in triples:
            # Cyclic: e_i e_j = e_k, e_j e_k = e_i, e_k e_i = e_j
            if a == i:
                L[k, j] = 1.0
                L[j, k] = -1.0
            elif a == j:
                L[i, k] = 1.0
                L[k, i] = -1.0
            elif a == k:
                L[j, i] = 1.0
                L[i, j] = -1.0
        L_mats.append(L)

    e1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    e3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    I8 = np.eye(8, dtype=np.float64)

    g_real = [np.kron(e1, I8), np.kron(e3, I8)]
    for L in L_mats:
        g_real.append(np.kron(eps, L))

    # Fix Weyl chirality orientation so prod_{i=0..8} g_real[i] = +I_16
    prod9 = np.eye(16, dtype=np.float64)
    for g in g_real:
        prod9 = prod9 @ g
    if prod9[0, 0] < 0.0:
        g_real[-1] = -g_real[-1]

    gbar = np.zeros((10, 16, 16), dtype=np.complex128)
    for i in range(9):
        gbar[i] = g_real[i].astype(np.complex128)
    gbar[9] = 1j * np.eye(16, dtype=np.complex128)
    return gbar


def build_sun_basis(N: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (T, L_real, cartan_indices) for traceless Hermitian SU(N) generators.

    T has shape (d, N, N), d = N^2 - 1, with Tr(T[a] T[b]) = delta[a, b].
    Ordering: upper-pair real symmetric, upper-pair imag antisymmetric, then diagonal Cartan.
    L_real[c, a, b] = Im(Tr(T[a] [T[c], T[b]])) so Tr(T[a] [T[c], T[b]]) = 1j * L_real[c, a, b].
    """
    if N < 2:
        raise ValueError(f"N must be >= 2, got {N}")
    d = N * N - 1
    gens = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)

    # Off-diagonal real symmetric and imaginary antisymmetric pairs
    for j in range(N):
        for k in range(j + 1, N):
            re_m = np.zeros((N, N), dtype=np.complex128)
            re_m[j, k] = inv_sqrt2
            re_m[k, j] = inv_sqrt2
            gens.append(re_m)

            im_m = np.zeros((N, N), dtype=np.complex128)
            im_m[j, k] = -1j * inv_sqrt2
            im_m[k, j] = 1j * inv_sqrt2
            gens.append(im_m)

    # Cartan diagonal generators
    cartan_start = len(gens)
    for m in range(1, N):
        diag_m = np.zeros((N, N), dtype=np.complex128)
        scale = 1.0 / math.sqrt(float(m * (m + 1)))
        for idx in range(m):
            diag_m[idx, idx] = scale
        diag_m[m, m] = -float(m) * scale
        gens.append(diag_m)

    T = np.stack(gens, axis=0)
    assert T.shape == (d, N, N)
    cartan_indices = np.arange(cartan_start, d, dtype=np.int64)

    # Compute exact structure tensor Tr(T[a] [T[c], T[b]]) = 1j * L_real[c, a, b]
    # [T[c], T[b]] has shape (d, d, N, N)
    comm = np.einsum("cij,bjk->cbik", T, T) - np.einsum("bij,cjk->cbik", T, T)
    raw = np.einsum("aij,cbji->cab", T, comm)
    max_re = float(np.max(np.abs(raw.real)))
    if max_re > 1e-13:
        raise RuntimeError(f"Non-imaginary commutator trace residual {max_re:.3e}")
    L_real = raw.imag.copy()
    return T, L_real, cartan_indices


def build_irrep_su2_anchor(N: int, T: np.ndarray) -> np.ndarray:
    """Construct irreducible spin j=(N-1)/2 SU(2) coordinates x_ref of shape (10, d).

    Places X_0 = L_x, X_1 = L_y, X_2 = L_z and X_{3..9} = 0.
    """
    j = 0.5 * (N - 1)
    Lp = np.zeros((N, N), dtype=np.complex128)
    for idx in range(N - 1):
        m = j - (idx + 1)
        Lp[idx, idx + 1] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    Lm = Lp.conj().T
    Lx = 0.5 * (Lp + Lm)
    Ly = -0.5j * (Lp - Lm)
    Lz = np.diag(np.array([j - idx for idx in range(N)], dtype=np.complex128))

    d = N * N - 1
    x_ref = np.zeros((10, d), dtype=np.float64)
    for I_idx, Xmat in enumerate((Lx, Ly, Lz)):
        # Coordinate x[I, a] = Tr(T[a] X[I]) since Tr(T[a] T[b]) = delta[a, b]
        coords = np.einsum("aij,ji->a", T, Xmat)
        if float(np.max(np.abs(coords.imag))) > 1e-13:
            raise RuntimeError("Anchor SU(2) generator failed Hermiticity projection")
        x_ref[I_idx] = coords.real
    return x_ref


class MasslessIKKTKernel:
    """Fast, self-contained massless Euclidean D=10 SU(N) IKKT kernel."""

    def __init__(self, N: int, drop_gamma10: bool = False) -> None:
        self.N = int(N)
        self.d = self.N * self.N - 1
        self.dim_M = 16 * self.d
        self.ward_target = 18 * self.d
        self.gamma_shape = 18.0 * self.d / 4.0
        self.drop_gamma10 = bool(drop_gamma10)

        self.T, self.L_real, self.cartan_indices = build_sun_basis(self.N)
        self.gbar = build_euclidean_10d_gammabar()
        if self.drop_gamma10:
            self.gbar[9] = 0.0

        # Precompute reshaped structure tensor for fast BLAS contractions:
        # L_flat_c_ab: shape (d, d*d) where row c is L_real[c, :, :].reshape(d*d)
        self._L_c_ab = self.L_real.reshape(self.d, self.d * self.d)
        # For force contraction: L_ba_c has shape (d*d, d) with entry (a*d + b, c) = L_real[c, b, a]
        self._L_ab_c = np.transpose(self.L_real, (2, 1, 0)).reshape(self.d * self.d, self.d).copy()
        # Spin matrices reshaped for einsum / matmul: gbar_T[I, alpha, beta] = gbar[I, beta, alpha] == gbar[I, alpha, beta]
        self._gbar_flat = self.gbar.reshape(10, 256).copy()
        self._eye_M = np.eye(self.dim_M, dtype=np.complex128)

        # Reference anchor configuration and its unit Pfaffian
        self.x_ref = build_irrep_su2_anchor(self.N, self.T)
        M_ref = self.build_fermion_matrix(self.x_ref)
        log_ref, u_ref = pfaffian_parlett_reid_log_unit(M_ref)
        if not math.isfinite(log_ref):
            raise RuntimeError(f"Singular reference anchor at N={self.N}")
        self.ref_log_abs = float(log_ref)
        self.u_ref = complex(u_ref)

    def coords_to_matrices(self, x: np.ndarray) -> np.ndarray:
        """Return X of shape (10, N, N) from real coords x of shape (10, d)."""
        return np.tensordot(x, self.T, axes=([1], [0]))

    def bosonic_action_and_grad(self, x: np.ndarray) -> Tuple[float, np.ndarray]:
        """Compute S_B = -(1/4) sum_{I,J} Tr([X_I, X_J]^2) and dS_B/dx[I, a]."""
        # Using F_I[a, b] = i sum_c x[I, c] L_real[c, a, b]:
        # Note [X_I, X_J] = sum_{a,b} x[I,a] x[J,b] [T_a, T_b]
        # Directly in N x N matrices is tiny and ultra-fast for N <= 6!
        X = self.coords_to_matrices(x)  # (10, N, N)
        # (X_I @ X_J)_{ab} = sum_k X[I, a, k] X[J, k, b]
        prod = np.einsum("iak,jkb->ijab", X, X)
        comm = prod - np.swapaxes(prod, 0, 1)  # anti-Hermitian: C[I,J] = [X_I, X_J]
        # S_B = -(1/4) sum_{I,J} Tr(C[I,J]^2) = +(1/4) sum_{I,J} ||C[I,J]||_F^2
        S_B = 0.25 * float(np.sum(np.abs(comm) ** 2))

        # dS_B/dX_I = -sum_J [X_J, [X_I, X_J]] = -sum_J (X_J C[I,J] - C[I,J] X_J)
        term1 = np.einsum("jak,ijkb->iab", X, comm)
        term2 = np.einsum("ijak,jkb->iab", comm, X)
        dS_dX = -(term1 - term2)  # Hermitian (10, N, N)
        # Project onto T[a]: dS_B/dx[I,a] = Tr(T[a] dS_B/dX_I)
        grad = np.einsum("aij,kji->ka", self.T, dS_dX).real
        return float(S_B), grad

    def bosonic_action_only(self, x: np.ndarray) -> float:
        """Compute S_B without gradient."""
        X = self.coords_to_matrices(x)
        prod = np.einsum("iak,jkb->ijab", X, X)
        comm = prod - np.swapaxes(prod, 0, 1)
        return 0.25 * float(np.sum(np.abs(comm) ** 2))

    def build_fermion_matrix(self, x: np.ndarray) -> np.ndarray:
        """Assemble 16d x 16d complex skew-symmetric fermion matrix M in spin-first order."""
        # F_real[I, a, b] = sum_c x[I, c] L_real[c, a, b], so F_I = 1j * F_real[I]
        F_real = (x @ self._L_c_ab).reshape(10, self.d, self.d)
        # M[alpha, a, beta, b] = -sum_I gbar[I, alpha, beta] * (1j * F_real[I, a, b])
        # First 9 real gbar give purely imaginary M; 10th gbar = i I_16 gives +F_real[9] on spin diagonal!
        M_4d = np.einsum("Iab,Icd->acbd", -1j * self.gbar, F_real)
        return M_4d.reshape(self.dim_M, self.dim_M)

    def fermion_logabs_and_unit_phase(
        self, x: np.ndarray, engine: str = "parlett_reid"
    ) -> Tuple[float, complex]:
        """Return (log|Pf(M(x))|, anchored unit phase w(x) = u(x) / u_ref)."""
        M = self.build_fermion_matrix(x)
        if engine == "parlett_reid":
            log_abs, u = pfaffian_parlett_reid_log_unit(M)
        elif engine == "householder":
            log_abs, u = pfaffian_householder_log_unit(M)
        else:
            raise ValueError(f"Unknown Pfaffian engine: {engine}")
        if not math.isfinite(log_abs):
            return float("-inf"), 0.0 + 0.0j
        w = u / self.u_ref
        w /= abs(w)
        return float(log_abs), complex(w)

    def pq_action_only(self, x: np.ndarray) -> Tuple[float, float, float]:
        """Return (S_pq, S_B, log_abs_pf) via LAPACK LU factorization."""
        S_B = self.bosonic_action_only(x)
        M = self.build_fermion_matrix(x)
        logabs_det, sign_det = lu_logabs_unit_det(M)
        if sign_det == 0 or not math.isfinite(float(logabs_det)):
            return float("inf"), S_B, float("-inf")
        log_abs_pf = 0.5 * float(logabs_det)
        return float(S_B - log_abs_pf), float(S_B), float(log_abs_pf)

    def pq_action_and_grad(self, x: np.ndarray) -> Tuple[float, np.ndarray]:
        """Compute phase-quenched HMC action S_pq = S_B - log|Pf(M)| and exact gradient dS_pq/dx."""
        S_B, grad_B = self.bosonic_action_and_grad(x)
        M = self.build_fermion_matrix(x)
        lu, piv = lu_factor(M, overwrite_a=True, check_finite=False)
        mags = np.abs(np.diag(lu))
        if np.any(mags == 0.0) or not np.all(np.isfinite(mags)):
            return float("inf"), np.full_like(x, np.nan)
        log_abs_pf = 0.5 * float(np.sum(np.log(mags)))
        W = lu_solve((lu, piv), self._eye_M, overwrite_b=False, check_finite=False)
        W4 = W.reshape(16, self.d, 16, self.d)
        W_spin_color = np.transpose(W4, (0, 2, 1, 3)).reshape(256, self.d * self.d)
        K_flat = self._gbar_flat @ W_spin_color
        tr_term = K_flat @ self._L_ab_c
        grad_F = 0.5 * (1j * tr_term).real
        return float(S_B - log_abs_pf), (grad_B + grad_F)

    def pq_grad_only(self, x: np.ndarray) -> np.ndarray:
        """Compute exact gradient dS_pq/dx for inner leapfrog steps."""
        _, grad_B = self.bosonic_action_and_grad(x)
        M = self.build_fermion_matrix(x)
        lu, piv = lu_factor(M, overwrite_a=True, check_finite=False)
        W = lu_solve((lu, piv), self._eye_M, overwrite_b=False, check_finite=False)
        W4 = W.reshape(16, self.d, 16, self.d)
        W_spin_color = np.transpose(W4, (0, 2, 1, 3)).reshape(256, self.d * self.d)
        K_flat = self._gbar_flat @ W_spin_color
        tr_term = K_flat @ self._L_ab_c
        grad_F = 0.5 * (1j * tr_term).real
        return grad_B + grad_F

    def leapfrog(
        self, x0: np.ndarray, p0: np.ndarray, h: float, n_steps: int
    ) -> Tuple[np.ndarray, np.ndarray, bool]:
        """Symplectic leapfrog integration under phase-quenched action S_pq."""
        x = x0.copy()
        p = p0.copy()
        try:
            grad = self.pq_grad_only(x)
            if not np.all(np.isfinite(grad)):
                return x, p, False
            p -= 0.5 * h * grad
            for step in range(n_steps):
                x += h * p
                grad = self.pq_grad_only(x)
                if not np.all(np.isfinite(grad)):
                    return x, p, False
                if step < n_steps - 1:
                    p -= h * grad
                else:
                    p -= 0.5 * h * grad
        except np.linalg.LinAlgError:
            return x, p, False
        return x, p, True

    def hmc_sweep(
        self,
        x: np.ndarray,
        h: float,
        n_steps: int,
        rng: np.random.Generator,
        S_pq_curr: float | None = None,
    ) -> Tuple[np.ndarray, float, bool, bool]:
        """One phase-quenched HMC sweep. Returns (x_next, S_pq_next, accepted, numeric_err)."""
        if S_pq_curr is None:
            S_pq_curr, _, _ = self.pq_action_only(x)
        p0 = rng.standard_normal(x.shape)
        K0 = 0.5 * float(np.sum(p0 * p0))
        x_prop, p_prop, ok = self.leapfrog(x, p0, h, n_steps)
        if not ok:
            return x, S_pq_curr, False, True
        S_pq_prop, _, _ = self.pq_action_only(x_prop)
        if not math.isfinite(S_pq_prop):
            return x, S_pq_curr, False, True
        K_prop = 0.5 * float(np.sum(p_prop * p_prop))
        dH = (S_pq_prop + K_prop) - (S_pq_curr + K0)
        if dH <= 0.0 or rng.random() < math.exp(-dH):
            return x_prop, S_pq_prop, True, False
        return x, S_pq_curr, False, False

    def conditional_radial_refresh(
        self, x: np.ndarray, rng: np.random.Generator
    ) -> np.ndarray:
        """Exact radial update at fixed angle: S_B' ~ Gamma(18d/4, 1), X' = (S_B'/S_B)^(1/4) X."""
        S_B = self.bosonic_action_only(x)
        if S_B <= 0.0 or not math.isfinite(S_B):
            return x.copy()
        S_B_new = float(rng.gamma(self.gamma_shape, 1.0))
        scale = (S_B_new / S_B) ** 0.25
        return x * scale

    def make_initial_config(self, start_kind: str, rng: np.random.Generator) -> np.ndarray:
        """Generate 'spread' or 'near_commuting' initial configuration matching frozen gate."""
        if start_kind == "spread":
            return rng.normal(0.0, 0.45, size=(10, self.d))
        if start_kind == "near_commuting":
            x = rng.normal(0.0, 0.18, size=(10, self.d))
            x[:, self.cartan_indices] += rng.normal(0.0, 0.85, size=(10, len(self.cartan_indices)))
            return x
        raise ValueError(f"Unknown start_kind: {start_kind}")

    def compute_observables(self, x: np.ndarray) -> Dict[str, float]:
        """Compute radius, ordered inertia eigenvalues, gaps g3/g4, and commutator ratio."""
        # Inertia tensor T_IJ = (1/N) Tr(X_I X_J) = (1/N) (x @ x^T)_{IJ}
        T_mat = (x @ x.T) / float(self.N)
        evals = np.linalg.eigvalsh(T_mat)[::-1]  # descending lambda_1 >= ... >= lambda_10
        evals = np.maximum(evals, 0.0)
        R2 = float(np.sum(evals))
        R = math.sqrt(R2) if R2 > 0.0 else 0.0
        S_B = self.bosonic_action_only(x)
        ward = 4.0 * S_B
        gap3 = float((evals[2] - evals[3]) / evals[2]) if evals[2] > 0.0 else 0.0
        gap4 = float((evals[3] - evals[4]) / evals[3]) if evals[3] > 0.0 else 0.0
        denom_comm = (float(self.N) * R2) ** 2
        comm_ratio = float(S_B / denom_comm) if denom_comm > 0.0 else 0.0
        out: Dict[str, float] = {
            "ward": ward,
            "radius": R,
            "radius2": R2,
            "commutator_ratio": comm_ratio,
            "gap3": gap3,
            "gap4": gap4,
        }
        for idx in range(10):
            out[f"lambda{idx + 1}"] = float(evals[idx])
        return out
