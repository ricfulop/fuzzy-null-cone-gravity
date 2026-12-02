"""Pinned SU(N) and Clifford conventions from Wave 11 and Bridge D in main."""

import math
from typing import Any, Dict, List, Tuple

import numpy as np


def su_n_basis(N: int) -> np.ndarray:
    """Orthonormal Hermitian traceless basis of su(N) with Tr(T_a T_b) = delta_ab."""
    basis: List[np.ndarray] = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for i in range(N):
        for j in range(i + 1, N):
            a = np.zeros((N, N), dtype=np.complex128)
            a[i, j] = inv_sqrt2
            a[j, i] = inv_sqrt2
            basis.append(a)
            b = np.zeros((N, N), dtype=np.complex128)
            b[i, j] = -1j * inv_sqrt2
            b[j, i] = 1j * inv_sqrt2
            basis.append(b)
    for k in range(1, N):
        h = np.zeros((N, N), dtype=np.complex128)
        for m in range(k):
            h[m, m] = 1.0
        h[k, k] = -float(k)
        h /= math.sqrt(float(k * (k + 1)))
        basis.append(h)
    return np.stack(basis, axis=0)


def pauli_matrices() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    return s1, s2, s3


def build_so9_real_symmetric_gammas() -> List[np.ndarray]:
    """Construct 9 mutually anticommuting 16x16 REAL SYMMETRIC Clifford matrices
    gamma^1, ..., gamma^9 of SO(9) ({gamma^i, gamma^j} = 2 delta_{ij} I_16).
    """
    I2 = np.eye(2, dtype=np.float64)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)

    def k3(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(a, b), c)

    taus = [
        k3(eps, eps, eps),
        k3(I2, s1, eps),
        k3(I2, s3, eps),
        k3(s1, eps, I2),
        k3(s3, eps, I2),
        k3(eps, I2, s1),
        k3(eps, I2, s3),
    ]
    I8 = np.eye(8, dtype=np.float64)
    gammas = [np.kron(eps, t) for t in taus]
    gammas.append(np.kron(s1, I8))
    gammas.append(np.kron(s3, I8))
    return gammas


def build_clifford_algebra(D: int) -> Dict[str, Any]:
    """Build Euclidean D-dimensional Weyl/MW spinor matrices Sigma^mu (mu=0..D-1),
    spatial (D-1)-dimensional Hermitian Clifford matrices gamma_spatial^i (i=1..D-1),
    full Dirac matrices Gamma^mu, and chirality Gamma_star for D in {4, 6, 10}.
    """
    s1, s2, s3 = pauli_matrices()
    if D == 4:
        spatial = [s1, s2, s3]
        sigmas_weyl = [-np.eye(2, dtype=np.complex128), 1j * s1, 1j * s2, 1j * s3]
        s_real = 4
        symmetric_weyl = False
        spinor_zpe_weight = 0.5
        use_full_dirac_for_flux = True
    elif D == 6:
        I2 = np.eye(2, dtype=np.complex128)
        spatial = [
            np.kron(s1, s3),
            np.kron(s2, s3),
            np.kron(I2, s1),
            np.kron(I2, s2),
            np.kron(s3, s3),
        ]
        sigmas_weyl = [1j * np.eye(4, dtype=np.complex128)] + spatial
        s_real = 8
        symmetric_weyl = False
        spinor_zpe_weight = 0.5
        use_full_dirac_for_flux = True
    elif D == 10:
        spatial_real = build_so9_real_symmetric_gammas()
        spatial = [g.astype(np.complex128) for g in spatial_real]
        sigmas_weyl = [1j * np.eye(16, dtype=np.complex128)] + spatial
        s_real = 16
        symmetric_weyl = True
        spinor_zpe_weight = 0.25
        use_full_dirac_for_flux = False
    else:
        raise ValueError(f"Supported dimensions are 4, 6, 10; got D={D}")

    k_dim = sigmas_weyl[0].shape[0]
    Ik = np.eye(k_dim, dtype=np.complex128)
    Gammas = []
    for Sig in sigmas_weyl:
        G = np.zeros((2 * k_dim, 2 * k_dim), dtype=np.complex128)
        G[:k_dim, k_dim:] = Sig
        G[k_dim:, :k_dim] = Sig.conj().T
        Gammas.append(G)
    Gamma_star = np.block([
        [Ik, np.zeros((k_dim, k_dim), dtype=np.complex128)],
        [np.zeros((k_dim, k_dim), dtype=np.complex128), -Ik],
    ])

    return {
        "D": D,
        "s_real": s_real,
        "weyl_dim": k_dim,
        "symmetric_weyl": symmetric_weyl,
        "spinor_zpe_weight": spinor_zpe_weight,
        "use_full_dirac_for_flux": use_full_dirac_for_flux,
        "spatial_gammas": spatial,
        "sigmas_weyl": sigmas_weyl,
        "Gammas": Gammas,
        "Gamma_star": Gamma_star,
    }
