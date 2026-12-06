"""Clean-room fast holomorphic massless 10D Euclidean IKKT kernel.

Implements complexified SU(N) bosonic action S_B(z), skew-symmetric Weyl
matrix M(z), exact Parlett-Reid Pfaffian, holomorphic gradient G(z), and
exact analytic holomorphic Hessian H(z) = d^2 S_full / (dz_A dz_B).
"""
from __future__ import annotations

import math
import warnings

import numpy as np
try:
    from scipy.linalg.lapack import zgetrf, zgetri
    _HAS_SCIPY_LAPACK = True
except Exception:
    zgetrf = None
    zgetri = None
    _HAS_SCIPY_LAPACK = False


def su_n_generators(n: int) -> np.ndarray:
    """Trace-orthonormal Hermitian SU(N) generators Tr(T_a T_b) = delta_{ab}."""
    mats: list[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for r in range(n):
        for c in range(r + 1, n):
            m_sym = np.zeros((n, n), dtype=np.complex128)
            m_sym[r, c] = inv_rt2
            m_sym[c, r] = inv_rt2
            mats.append(m_sym)
            m_anti = np.zeros((n, n), dtype=np.complex128)
            m_anti[r, c] = -1j * inv_rt2
            m_anti[c, r] = 1j * inv_rt2
            mats.append(m_anti)
    for k in range(1, n):
        diag = np.zeros(n, dtype=np.complex128)
        diag[:k] = 1.0
        diag[k] = -float(k)
        diag /= math.sqrt(float(k * (k + 1)))
        mats.append(np.diag(diag))
    return np.asarray(mats, dtype=np.complex128)


def komatsu_weyl_gammas() -> np.ndarray:
    """10D Euclidean Weyl matrices gammaBar^I (16x16 complex symmetric, gammaBar^10 = i I)."""
    paulis = (
        np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.complex128),
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128),
    )
    specs = (
        ((2, 2, 1, 0), 1.0),
        ((2, 3, 0, 2), 1.0),
        ((3, 0, 0, 0), -1.0),
        ((2, 1, 0, 2), -1.0),
        ((2, 0, 2, 3), 1.0),
        ((1, 0, 0, 0), 1.0),
        ((2, 2, 2, 2), 1.0),
        ((2, 0, 2, 1), -1.0),
        ((2, 2, 3, 0), 1.0),
    )
    out = []
    for idx, sgn in specs:
        g = np.array([[sgn]], dtype=np.complex128)
        for p in idx:
            g = np.kron(g, paulis[p])
        out.append(g)
    out.append(1j * np.eye(16, dtype=np.complex128))
    return np.asarray(out, dtype=np.complex128)


def su2_irrep_anchor(n: int, basis: np.ndarray) -> np.ndarray:
    """Irreducible spin-(N-1)/2 triplet on axes I=0,1,2; remaining axes zero."""
    j_vals = np.arange(1, n, dtype=np.float64)
    off = np.sqrt(j_vals * j_vals[::-1])
    jp = np.diag(off, 1)
    jx = 0.5 * (jp + jp.T)
    jy = -0.5j * (jp - jp.T)
    jz = np.diag(0.5 * np.arange(n - 1, -n, -2, dtype=np.float64))
    triplet = np.stack([jx, jy, jz], axis=0)
    coords = np.zeros((10, len(basis)), dtype=np.float64)
    coords[:3] = np.einsum("aij,mji->ma", basis, triplet).real
    return coords


def pfaffian_parlett_reid(mat: np.ndarray) -> tuple[complex, float]:
    """Exact unit phase and log-modulus of Pf(mat) for complex skew-symmetric mat."""
    a = np.array(mat, dtype=np.complex128, copy=True, order="C")
    m = a.shape[0]
    if m % 2 != 0:
        raise ValueError("Skew matrix dimension must be even")
    phase = 1.0 + 0.0j
    logabs = 0.0
    for k in range(0, m, 2):
        # Partial pivoting in row k over columns k+1..m-1.
        rel_idx = int(np.argmax(np.abs(a[k, k + 1 :])))
        piv_col = k + 1 + rel_idx
        if piv_col != k + 1:
            a[[k + 1, piv_col], k:] = a[[piv_col, k + 1], k:]
            a[k:, [k + 1, piv_col]] = a[k:, [piv_col, k + 1]]
            phase = -phase
        piv = a[k, k + 1]
        apiv = abs(piv)
        if not np.isfinite(apiv) or apiv == 0.0:
            raise FloatingPointError("Singular skew pivot in Parlett-Reid Pfaffian")
        phase *= piv / apiv
        logabs += math.log(apiv)
        if k + 2 < m:
            u = a[k, k + 2 :] / piv
            v = a[k + 1, k + 2 :]
            a[k + 2 :, k + 2 :] += np.outer(v, u) - np.outer(u, v)
    return phase / abs(phase), logabs


class HolomorphicIKKT:
    """Fast holomorphic massless 10D Euclidean SU(N) IKKT evaluator."""

    def __init__(self, n: int, drop_gamma10: bool = False):
        self.n = int(n)
        self.basis = su_n_generators(self.n)
        self.d = self.basis.shape[0]
        self.dim = 10 * self.d
        self.weyl_size = 16 * self.d

        # Real totally antisymmetric structure constants f[a,b,c] = -i Tr([T_a, T_b] T_c).
        prods = self.basis[:, None] @ self.basis[None, :]
        comms = prods - prods.swapaxes(0, 1)
        self.f = (-1j * np.einsum("abij,cji->abc", comms, self.basis)).real
        self.f_flat_a = self.f.reshape(self.d, self.d * self.d)
        # f_mat[b, a*d + e] = f[a, b, e] for BLAS3 Hessian contraction.
        self.f_mat_b_ae = np.ascontiguousarray(self.f.transpose(1, 0, 2).reshape(self.d, self.d * self.d))

        gammas = komatsu_weyl_gammas()
        if drop_gamma10:
            gammas[9] = 0.0
        self.gammas = gammas
        # i * gammaBar^I is symmetric and monomial (1 nonzero entry per row).
        i_gammas = 1j * gammas
        self.spin_rows = np.arange(16, dtype=np.int64)
        self.spin_cols = np.argmax(np.abs(i_gammas), axis=-1)
        self.spin_vals = np.take_along_axis(i_gammas, self.spin_cols[..., None], axis=-1)[..., 0]
        self.drop_gamma10 = bool(drop_gamma10)

        self.anchor_x = su2_irrep_anchor(self.n, self.basis)
        if not drop_gamma10:
            m_ref = self.weyl_matrix(self.adjoint_mats(self.anchor_x.astype(np.complex128)))
            self.phase0, self.anchor_logabs = pfaffian_parlett_reid(m_ref)
        else:
            self.phase0, self.anchor_logabs = 1.0 + 0.0j, 0.0

    def adjoint_mats(self, z: np.ndarray) -> np.ndarray:
        """A[I, b, c] = sum_a f[a, b, c] z[I, a], complex antisymmetric in (b, c)."""
        return (z @ self.f_flat_a).reshape(10, self.d, self.d)

    def weyl_matrix(self, adj: np.ndarray) -> np.ndarray:
        """Assemble 16d x 16d complex skew-symmetric Weyl matrix M(z) = sum_I (i gammaBar^I) x A_I."""
        d = self.d
        blocks = np.zeros((16, 16, d, d), dtype=np.complex128)
        for idx in range(10):
            blocks[self.spin_rows, self.spin_cols[idx]] += (
                self.spin_vals[idx][:, None, None] * adj[idx][None, :, :]
            )
        return np.ascontiguousarray(blocks.transpose(0, 2, 1, 3).reshape(16 * d, 16 * d))

    def boson_action_grad_hess(
        self, z: np.ndarray, adj: np.ndarray, need_hess: bool = False
    ) -> tuple[complex, np.ndarray, np.ndarray | None]:
        """Exact holomorphic S_B(z), gradient dS_B/dz, and optional Hessian d^2 S_B/dz^2."""
        # C[I, J, c] = sum_b A[I, b, c] z[J, b]
        c_ten = np.einsum("ibc,jb->ijc", adj, z)
        sb = 0.25 * complex(np.sum(c_ten * c_ten))
        grad_b = np.einsum("ijc,jca->ia", c_ten, adj)
        if not need_hess:
            return sb, grad_b, None

        # H_B[(I,a),(J,b)] = delta_{IJ} sum_{K,c} A[K,c,b] A[K,c,a]
        #                    - sum_c A[I,c,b] A[J,c,a] + sum_c C[I,J,c] f[b,c,a]
        d = self.d
        diag_block = np.einsum("kcb,kca->ab", adj, adj)
        cross_term = -np.einsum("icb,jca->iajb", adj, adj)
        comm_term = np.einsum("ijc,bca->iajb", c_ten, self.f)
        h_bos = cross_term + comm_term
        for i in range(10):
            h_bos[i, :, i, :] += diag_block
        return sb, grad_b, h_bos.reshape(10 * d, 10 * d)

    def _invert_weyl(self, mat: np.ndarray) -> tuple[np.ndarray, float]:
        if _HAS_SCIPY_LAPACK:
            lu, piv, info = zgetrf(mat)
            if info != 0:
                raise FloatingPointError(f"Singular Weyl matrix in zgetrf (info={info})")
            diag_abs = np.abs(lu.diagonal())
            if np.any(diag_abs == 0.0) or not np.all(np.isfinite(diag_abs)):
                raise FloatingPointError("Nonfinite or zero LU pivot in Weyl matrix")
            logabs_pf = 0.5 * float(np.sum(np.log(diag_abs)))
            inv, info2 = zgetri(lu, piv, lwork=64 * mat.shape[0], overwrite_lu=True)
            if info2 != 0:
                raise FloatingPointError(f"Failed zgetri inversion (info={info2})")
            return inv, logabs_pf
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            sign, logdet = np.linalg.slogdet(mat)
        if not np.isfinite(logdet) or abs(sign) == 0.0:
            raise FloatingPointError("Singular Weyl matrix in NumPy slogdet fallback")
        inv = np.linalg.inv(mat)
        if not np.all(np.isfinite(inv)):
            raise FloatingPointError("Nonfinite inverse in NumPy fallback")
        return inv, 0.5 * float(logdet)

    def evaluate_real_pq(self, x: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, float, float]:
        """Fast real-axis phase-quenched evaluation for T=0 HMC."""
        zc = np.asarray(x, dtype=np.complex128)
        adj = self.adjoint_mats(zc)
        sb_c, grad_b_c, _ = self.boson_action_grad_hess(zc, adj, need_hess=False)
        sb = float(sb_c.real)
        mat = self.weyl_matrix(adj)
        inv, logabs_pf = self._invert_weyl(mat)

        d = self.d
        # inv4[alpha, c, beta, b] = K[alpha c, beta b]
        inv4 = inv.reshape(16, d, 16, d)
        # Tr(K M_{I,a}) = sum_{beta, b, c} spin[I, beta] K[cols[I,beta], c, beta, b] f[a, b, c]
        grad_f_re = np.empty((10, d), dtype=np.float64)
        for idx in range(10):
            # s_mat[c, b] = sum_beta spin[I, beta] K[cols[I,beta], c, beta, b]
            s_mat = np.einsum(
                "r,rcb->cb",
                self.spin_vals[idx],
                inv4[self.spin_cols[idx], :, self.spin_rows, :],
            )
            grad_f_re[idx] = -0.5 * np.einsum("cb,abc->a", s_mat, self.f).real

        grad_pq = grad_b_c.real + grad_f_re
        action_pq = sb - logabs_pf
        if not np.isfinite(action_pq) or not np.all(np.isfinite(grad_pq)):
            raise FloatingPointError("Nonfinite phase-quenched action or gradient")
        return action_pq, grad_pq, mat, sb, logabs_pf

    def evaluate_holomorphic(
        self, z: np.ndarray, need_hess: bool = True, need_phase: bool = False
    ) -> dict[str, object]:
        """Full complexified holomorphic evaluation: S_B(z), log|Pf M|, G(z), optional H(z) and Pf phase."""
        zc = np.asarray(z, dtype=np.complex128).reshape(10, self.d)
        adj = self.adjoint_mats(zc)
        sb, grad_b, h_bos = self.boson_action_grad_hess(zc, adj, need_hess=need_hess)
        mat = self.weyl_matrix(adj)
        inv, logabs_pf = self._invert_weyl(mat)

        d = self.d
        inv4 = inv.reshape(16, d, 16, d)
        grad_f = np.empty((10, d), dtype=np.complex128)
        for idx in range(10):
            s_mat = np.einsum(
                "r,rcb->cb",
                self.spin_vals[idx],
                inv4[self.spin_cols[idx], :, self.spin_rows, :],
            )
            grad_f[idx] = -0.5 * np.einsum("cb,abc->a", s_mat, self.f)

        grad = (grad_b + grad_f).reshape(self.dim)
        hess = None
        if need_hess:
            # V[I, alpha, c, gamma, b] = K[alpha, c, cols[I,gamma], b] * spin[I, gamma]
            # (since i*gammaBar^I is symmetric monomial)
            v_arr = np.empty((10, 16, d, 16, d), dtype=np.complex128)
            for idx in range(10):
                v_arr[idx] = (
                    inv4[:, :, self.spin_cols[idx], :]
                    * self.spin_vals[idx][None, None, :, None]
                )
            # Right-multiply b by f[a, b, e] via BLAS3 GEMM:
            # (10*16*d*16, d) @ (d, d*d) -> (10, 16, d, 16, d_a, d_e)
            w_raw = (v_arr.reshape(-1, d) @ self.f_mat_b_ae).reshape(10, 16, d, 16, d, d)
            # Reorder to (I, a, alpha, c, gamma, e) -> (D, 16d, 16d)
            w_mat = w_raw.transpose(0, 4, 1, 2, 3, 5).reshape(self.dim, self.weyl_size, self.weyl_size)
            w_flat = np.ascontiguousarray(w_mat.reshape(self.dim, -1))
            w_t_flat = np.ascontiguousarray(w_mat.transpose(0, 2, 1).reshape(self.dim, -1))
            h_ferm = 0.5 * (w_flat @ w_t_flat.T)
            hess = h_bos + h_ferm

        pf_unit_rel = None
        if need_phase:
            pf_unit, _ = pfaffian_parlett_reid(mat)
            pf_unit_rel = pf_unit / self.phase0

        return {
            "sb": sb,
            "logabs_pf": logabs_pf,
            "s_full_re": float(sb.real) - logabs_pf,
            "grad": grad,
            "hess": hess,
            "matrix": mat,
            "pf_unit_rel": pf_unit_rel,
        }

    def pfaffian_unit_phase(self, mat: np.ndarray) -> complex:
        pf_unit, _ = pfaffian_parlett_reid(mat)
        return pf_unit / self.phase0
