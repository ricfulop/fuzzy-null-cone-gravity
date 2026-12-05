"""Strictly independent dense matrix-commutator + Householder Pfaffian reference kernel.

Constructs Z_I = sum_a z_{I,a} T_a as explicit N x N complex matrices, forms
M(z) = -sum_I kron(gammaBar^I, Tr(T_a [Z_I, T_b])) directly without structure
constants, evaluates Pf(M) via independent complex Householder skew
tridiagonalization, and computes independent finite-difference holomorphic
gradient and Hessian for Erratum 20 dual-implementation cross-checking.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import solve

from kernel_fast import komatsu_weyl_gammas, su2_irrep_anchor, su_n_generators


def pfaffian_householder(mat: np.ndarray) -> tuple[complex, float]:
    """Independent unitary-congruence Householder Pfaffian for skew-symmetric complex mat."""
    a = np.array(mat, dtype=np.complex128, copy=True)
    m = a.shape[0]
    phase = 1.0 + 0.0j
    logabs = 0.0
    for k in range(0, m, 2):
        col = a[k + 1 :, k].copy()
        first = col[0]
        if np.any(col[1:] != 0.0):
            norm = float(np.linalg.norm(col))
            unit = first / abs(first) if abs(first) > 0.0 else (1.0 + 0.0j)
            col[0] += unit * norm
            v = col / np.linalg.norm(col)
            sub = a[k + 1 :, k + 1 :]
            w = 2.0 * (sub @ v.conj())
            sub += np.outer(v, w) - np.outer(w, v)
            first = -unit * norm
            phase = -phase
        piv = -first
        apiv = abs(piv)
        if not np.isfinite(apiv) or apiv == 0.0:
            raise FloatingPointError("Singular pivot in Householder Pfaffian")
        phase *= piv / apiv
        logabs += math.log(apiv)
    return phase / abs(phase), logabs


class DenseMatrixReference:
    """Independent explicit-matrix reference evaluator for massless 10D IKKT."""

    def __init__(self, n: int):
        self.n = int(n)
        self.basis = su_n_generators(self.n)
        self.d = self.basis.shape[0]
        self.dim = 10 * self.d
        self.gammas = komatsu_weyl_gammas()
        self.anchor_x = su2_irrep_anchor(self.n, self.basis)
        m_ref = self.weyl_matrix_from_coords(self.anchor_x.astype(np.complex128))
        self.phase0, self.anchor_logabs = pfaffian_householder(m_ref)

    def to_matrices(self, z: np.ndarray) -> np.ndarray:
        return np.einsum("ia,abc->ibc", z.reshape(10, self.d), self.basis)

    def boson_action(self, z: np.ndarray) -> complex:
        x_mats = self.to_matrices(z)
        prods = x_mats[:, None] @ x_mats[None, :]
        comms = prods - prods.swapaxes(0, 1)
        # Holomorphic -1/4 sum_{I,J} Tr([Z_I, Z_J]^2)
        return -0.25 * complex(np.einsum("ijab,ijba->", comms, comms))

    def weyl_matrix_from_coords(self, z: np.ndarray) -> np.ndarray:
        x_mats = self.to_matrices(z)
        total = np.zeros((16 * self.d, 16 * self.d), dtype=np.complex128)
        for idx in range(10):
            zm = x_mats[idx]
            comms = zm @ self.basis - self.basis @ zm
            adj_mat = np.einsum("aij,bji->ab", self.basis, comms)
            total += np.kron(-self.gammas[idx], adj_mat)
        return total

    def evaluate_analytic(self, z: np.ndarray, need_phase: bool = True) -> dict[str, object]:
        zc = np.asarray(z, dtype=np.complex128).reshape(10, self.d)
        sb = self.boson_action(zc)
        mat = self.weyl_matrix_from_coords(zc)
        pf_unit_rel = None
        logabs_pf = None
        if need_phase:
            pf_unit, logabs_pf = pfaffian_householder(mat)
            pf_unit_rel = pf_unit / self.phase0

        # Direct explicit-matrix holomorphic gradient:
        x_mats = self.to_matrices(zc)
        prods = x_mats[:, None] @ x_mats[None, :]
        comms = prods - prods.swapaxes(0, 1)
        # d(-1/4 sum Tr([Z_I,Z_J]^2))/dZ_I = -sum_J [Z_J, [Z_I, Z_J]]
        bos_mat_grad = np.sum(comms @ x_mats[None, :] - x_mats[None, :] @ comms, axis=1)
        grad_b = np.einsum("ikl,alk->ia", bos_mat_grad, self.basis)

        inv = solve(mat, np.eye(mat.shape[0], dtype=np.complex128), check_finite=False)
        inv4 = inv.reshape(16, self.d, 16, self.d)
        # M_{I,a} = -gamma^I x Tr(T_b [T_a, T_c])
        b_prods = self.basis[:, None] @ self.basis[None, :]
        b_comms = b_prods - b_prods.swapaxes(0, 1)
        # ad_T[a, b, c] = Tr(T_b [T_a, T_c])
        ad_t = np.einsum("bij,acji->abc", self.basis, b_comms)
        spin_tr = np.einsum("ist,tbsa->iab", self.gammas, inv4)
        # G_F = -1/2 Tr(M^{-1} dM/dz) = +1/2 sum gamma^I_{st} K_{t b, s a} ad_T[c, a, b]
        grad_f = 0.5 * np.einsum("iab,cab->ic", spin_tr, ad_t)
        grad = (grad_b + grad_f).reshape(self.dim)
        return {
            "sb": sb,
            "logabs_pf": logabs_pf,
            "pf_unit_rel": pf_unit_rel,
            "grad": grad,
            "matrix": mat,
        }

    def fd_hessian(self, z: np.ndarray, eps: float = 1e-6, cols: list[int] | None = None) -> np.ndarray:
        """Central finite-difference holomorphic Hessian (full or column subset) from independent gradient."""
        z_flat = np.asarray(z, dtype=np.complex128).reshape(self.dim)
        col_list = list(range(self.dim)) if cols is None else [int(c) for c in cols]
        h_fd = np.empty((self.dim, len(col_list)), dtype=np.complex128)
        for out_idx, col in enumerate(col_list):
            zp = z_flat.copy()
            zm = z_flat.copy()
            zp[col] += eps
            zm[col] -= eps
            gp = self.evaluate_analytic(zp, need_phase=False)["grad"]
            gm = self.evaluate_analytic(zm, need_phase=False)["grad"]
            h_fd[:, out_idx] = (gp - gm) / (2.0 * eps)
        return h_fd
