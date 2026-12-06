"""Exact finite-dimensional matrix algebras for 10D IKKT internal fuzzy spaces.

Provides exact su(2) representations, exact su(3) Gelfand-Tsetlin highest-weight
representations (p, q), exact 6D Euclidean Clifford algebra Delta^1..Delta^6 with
chirality operator Delta_chi, and exact complex <-> Hermitian conversions matching
1409.1440, 1504.05703, and 1803.07323.
"""

from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np


def su2_generators(k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return k x k Hermitian su(2) generators (L1, L2, L3) matching 1401.7848 Eq. (3.7).

    Satisfies [L_i, L_j] = i * eps_{ijk} L_k and L1^2 + L2^2 + L3^2 = ((k^2 - 1)/4) I_k.
    Eigenvalues of L3 are ordered from -(k-1)/2 (index 0) to +(k-1)/2 (index k-1).
    """
    if k < 1:
        raise ValueError("k must be >= 1")
    if k == 1:
        z = np.zeros((1, 1), dtype=np.complex128)
        return z, z.copy(), z.copy()

    L1 = np.zeros((k, k), dtype=np.complex128)
    L2 = np.zeros((k, k), dtype=np.complex128)
    L3 = np.zeros((k, k), dtype=np.complex128)
    for n in range(1, k + 1):
        L3[n - 1, n - 1] = n - 0.5 * (k + 1)
        if n < k:
            val = 0.5 * math.sqrt(n * (k - n))
            L1[n, n - 1] = val
            L1[n - 1, n] = val
            L2[n, n - 1] = val / 1j
            L2[n - 1, n] = -val / 1j
    return L1, L2, L3


def su2_radius(k: int) -> float:
    """Fuzzy sphere radius r = sqrt(k^2 - 1) / 2."""
    return 0.5 * math.sqrt(k * k - 1)


def gelfand_tsetlin_patterns(p: int, q: int) -> List[Tuple[int, int, int, int, int, int]]:
    """Enumerate all Gelfand-Tsetlin patterns for su(3) irrep (p, q).

    Top row (m13, m23, m33) = (p + q, q, 0).
    Betweenness: m13 >= m12 >= m23 >= m22 >= m33 and m12 >= m11 >= m22.
    Dimension equals (p + 1)(q + 1)(p + q + 2) / 2.
    """
    m13, m23, m33 = p + q, q, 0
    patterns: List[Tuple[int, int, int, int, int, int]] = []
    for m12 in range(m23, m13 + 1):
        for m22 in range(m33, m23 + 1):
            for m11 in range(m22, m12 + 1):
                patterns.append((m13, m23, m33, m12, m22, m11))
    expected_dim = (p + 1) * (q + 1) * (p + q + 2) // 2
    assert len(patterns) == expected_dim
    return patterns


def su3_root_generators(p: int, q: int) -> Dict[str, np.ndarray]:
    """Construct exact su(3) root & Cartan generators in irrep (p, q).

    Conventions match Sperling-Steinacker 1803.07323 Eq. (2.25)-(2.26):
      T1+ = E_12 (root +alpha_1), T1- = (T1+)^dagger = E_21
      T2+ = E_23 (root +alpha_2), T2- = (T2+)^dagger = E_32
      T3+ = E_31 (root alpha_3 = -(alpha_1 + alpha_2)), T3- = (T3+)^dagger = E_13
    Exact algebra satisfied on EVERY irrep (p, q):
      [T_i+, T_j+] = eps_{ijk} T_k-
      [T_i+, T_i-] = H_i,  H_1 + H_2 + H_3 = 0
      [H_i, T_i+] = +2 T_i+,  [T_i+, T_j-] = 0 for i != j.
    """
    patterns = gelfand_tsetlin_patterns(p, q)
    dim = len(patterns)
    idx = {pat: i for i, pat in enumerate(patterns)}

    E12 = np.zeros((dim, dim), dtype=np.complex128)
    E23 = np.zeros((dim, dim), dtype=np.complex128)

    for col, pat in enumerate(patterns):
        m13, m23, m33, m12, m22, m11 = pat

        # E12 raises m11 -> m11 + 1
        pat_12 = (m13, m23, m33, m12, m22, m11 + 1)
        if pat_12 in idx:
            val = math.sqrt((m12 - m11) * (m11 - m22 + 1))
            E12[idx[pat_12], col] = val

        # E23 raises m12 -> m12 + 1
        pat_23_a = (m13, m23, m33, m12 + 1, m22, m11)
        if pat_23_a in idx:
            num = (m13 - m12) * (m12 - m23 + 1) * (m12 - m33 + 2) * (m12 - m11 + 1)
            den = (m12 - m22 + 1) * (m12 - m22 + 2)
            E23[idx[pat_23_a], col] = math.sqrt(num / den)

        # E23 raises m22 -> m22 + 1
        pat_23_b = (m13, m23, m33, m12, m22 + 1, m11)
        if pat_23_b in idx:
            num = (m13 - m22 + 1) * (m23 - m22) * (m22 - m33 + 1) * (m11 - m22)
            den = (m12 - m22) * (m12 - m22 + 1)
            E23[idx[pat_23_b], col] = math.sqrt(num / den)

    T1p = E12
    T1m = T1p.conj().T
    T2p = E23
    T2m = T2p.conj().T
    # [E12, E23] = E13 = T3-; hence T3+ = (T3-)^dagger = E31
    T3m = T1p @ T2p - T2p @ T1p
    T3p = T3m.conj().T

    H1 = T1p @ T1m - T1m @ T1p
    H2 = T2p @ T2m - T2m @ T2p
    H3 = T3p @ T3m - T3m @ T3p

    # Weights (h1, h2, h3) for each basis state (diagonal entries of H1, H2, H3)
    weights = np.column_stack(
        [np.real(np.diag(H1)), np.real(np.diag(H2)), np.real(np.diag(H3))]
    )

    return {
        "T1p": T1p,
        "T1m": T1m,
        "T2p": T2p,
        "T2m": T2m,
        "T3p": T3p,
        "T3m": T3m,
        "H1": H1,
        "H2": H2,
        "H3": H3,
        "weights": weights,
        "dim": np.array(dim),
    }


def complex_to_hermitian_6(
    X1p: np.ndarray, X2p: np.ndarray, X3p: np.ndarray
) -> List[np.ndarray]:
    """Convert 3 complex matrices (X1+, X2+, X3+) to 6 Hermitian matrices.

    Matches 1803.07323 Eq. (2.2):
      X1+ = (phi_4 + i phi_5)/sqrt(2), X2+ = (phi_6 - i phi_7)/sqrt(2),
      X3+ = (phi_1 - i phi_2)/sqrt(2).
    Returned in order [phi_4, phi_5, phi_6, phi_7, phi_1, phi_2].
    """
    inv_s2 = 1.0 / math.sqrt(2.0)
    X1m, X2m, X3m = X1p.conj().T, X2p.conj().T, X3p.conj().T
    phi4 = inv_s2 * (X1p + X1m)
    phi5 = -1j * inv_s2 * (X1p - X1m)
    phi6 = inv_s2 * (X2p + X2m)
    phi7 = 1j * inv_s2 * (X2p - X2m)
    phi1 = inv_s2 * (X3p + X3m)
    phi2 = 1j * inv_s2 * (X3p - X3m)
    return [phi4, phi5, phi6, phi7, phi1, phi2]


def hermitian_6_to_complex(
    phis: List[np.ndarray],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Inverse of complex_to_hermitian_6."""
    phi4, phi5, phi6, phi7, phi1, phi2 = phis
    inv_s2 = 1.0 / math.sqrt(2.0)
    X1p = inv_s2 * (phi4 + 1j * phi5)
    X2p = inv_s2 * (phi6 - 1j * phi7)
    X3p = inv_s2 * (phi1 - 1j * phi2)
    return X1p, X2p, X3p


def clifford_6d() -> Tuple[List[np.ndarray], np.ndarray]:
    """Construct exact 8x8 Hermitian 6D Euclidean Clifford algebra and chirality.

    Returns (Deltas, Delta_chi) where:
      {Delta^a, Delta^b} = 2 delta^{ab} I_8  (a, b = 0..5)
      Delta_chi = -i Delta^0 Delta^1 Delta^2 Delta^3 Delta^4 Delta^5
      Delta_chi^dagger = Delta_chi, Delta_chi^2 = I_8, {Delta_chi, Delta^a} = 0.
    """
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    d0 = np.kron(s1, np.kron(I2, I2))
    d1 = np.kron(s2, np.kron(I2, I2))
    d2 = np.kron(s3, np.kron(s1, I2))
    d3 = np.kron(s3, np.kron(s2, I2))
    d4 = np.kron(s3, np.kron(s3, s1))
    d5 = np.kron(s3, np.kron(s3, s2))
    deltas = [d0, d1, d2, d3, d4, d5]

    d_chi = -1j * (d0 @ d1 @ d2 @ d3 @ d4 @ d5)
    return deltas, d_chi


def block_diag_list(blocks: List[np.ndarray]) -> np.ndarray:
    """Direct sum of square complex matrices."""
    sizes = [b.shape[0] for b in blocks]
    total = sum(sizes)
    out = np.zeros((total, total), dtype=np.complex128)
    offset = 0
    for b, n in zip(blocks, sizes):
        out[offset : offset + n, offset : offset + n] = b
        offset += n
    return out


def commutator(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Matrix commutator [A, B] = AB - BA."""
    return A @ B - B @ A
