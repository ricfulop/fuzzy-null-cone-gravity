"""Spin-2 word-preserving compression and an energy-intertwining control."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import dft, eigh
from scipy.sparse import csr_matrix, eye, kron

from certificates import protected_word_support
from verdict import DESIGN

PAPER = Path(__file__).resolve().parents[2] / "paper2" / "verification"


def gn():
    sys.path.insert(0, str(PAPER))
    try:
        from projection_and_constraint_defects import build_spin2_gelfand_naimark_generators
        return build_spin2_gelfand_naimark_generators(max(DESIGN["boost"]["shells"]))
    finally:
        sys.path.remove(str(PAPER))


def comm(x, y):
    return x @ y - y @ x


def norm(matrix):
    return float(np.linalg.norm(matrix))


def restrict(matrix, indices):
    return matrix[indices][:, indices]


def lift_to_fund(matrix, dimension):
    out = np.zeros((dimension, dimension), complex)
    size = len(matrix)
    out[:size, :size] = matrix
    return out


def protected_states(index, n):
    pair = np.eye(n*n, dtype=complex)[:, [
        index[(2, 2)] * n + index[(3, 3)],
        index[(2, -2)] * n + index[(3, -3)],
    ]]
    edge = np.eye(n*n, dtype=complex)[:, [
        index[(2, m)] * n + index[(3, 3)] for m in range(-2, 3)
    ]]
    superpositions = np.column_stack((pair[:, 0] + pair[:, 1], pair[:, 0] + 1j * pair[:, 1])) / np.sqrt(2)
    return pair, edge, np.column_stack((pair, edge, superpositions))


def run():
    basis, lookup, l, k = gn()
    n = len(basis)
    ident = eye(n, format="csr")
    one_x, one_y = [kron(csr_matrix(a), ident, format="csr") for a in k[:2]]
    j_first = kron(csr_matrix(l[2]), ident, format="csr")
    j_second = kron(ident, csr_matrix(l[2]), format="csr")
    x, y = [one + kron(ident, csr_matrix(a), format="csr") for one, a in zip((one_x, one_y), k[:2], strict=True)]
    jz = j_first + j_second
    modes = len(x.diagonal())
    pair, edge, probes = protected_states(lookup, n)
    cost = np.array([1 + (j-1)*(j+2)//2 for j, _m in basis])
    cost = (cost[:, None] + cost).ravel()
    h_x, h_y = comm(x, y), comm(one_x, one_y)
    budgets = []
    for ceiling in DESIGN["boost"]["budget_sweep"]:
        keep = np.flatnonzero(cost <= ceiling)
        ax, ay = [restrict(a, keep) for a in (x, y)]
        defect = comm(ax, ay) - restrict(h_x, keep)
        edge_x, edge_y = [restrict(a, keep) for a in (one_x, one_y)]
        edge_defect = comm(edge_x, edge_y) - restrict(h_y, keep)
        budgets.append({
            "budget": ceiling, "dimension": len(keep),
            "stretched_norms": np.linalg.norm(defect @ pair[keep], axis=0).tolist(),
            "stretched_diagonal_iD": np.real(np.sum(pair[keep].conj() * (1j*defect @ pair[keep]), axis=0)).tolist(),
            "edge_norms_fixed_spectator": np.linalg.norm(edge_defect @ edge[keep], axis=0).tolist(),
        })

    core_vectors = [probes, jz @ probes, j_first @ edge]
    for a, b, states in ((x, y, probes), (one_x, one_y, edge)):
        core_vectors += [a @ states, b @ states, a @ (b @ states), b @ (a @ states)]
    numerical_support = np.flatnonzero(np.any(np.abs(np.column_stack(core_vectors)) > 1e-13, axis=1))
    core = np.array(sorted(lookup[a]*n + lookup[b] for a, b in protected_word_support()))
    if not np.array_equal(core, numerical_support):
        raise ValueError("Exact and numerical boost-word supports disagree")
    rest = np.setdiff1d(np.arange(modes), core)
    keep = np.flatnonzero(cost <= 9)
    forbidden = np.flatnonzero(cost > 9)
    x_p, y_p, j_p, xf_p, yf_p, jf_p = [
        restrict(a, keep).toarray() for a in (x, y, jz, one_x, one_y, j_first)
    ]

    rows = []
    for d in DESIGN["boost"]["dimensions"]:
        v = np.zeros((d, modes), complex)
        v[:len(core), core] = np.eye(len(core))
        # A DFT projection on the complement makes V non-isometric and
        # leaves the two-word subspace exactly isometric.
        branches = np.arange(d - len(core))
        v[len(core):, rest] = np.exp(2j*np.pi * np.outer(branches, np.arange(len(rest))) / len(rest)) / np.sqrt(len(rest))
        def encoded(a):
            return v @ (a @ v.conj().T)

        operators = [encoded(a) for a in (x, y, jz, one_x, one_y, j_first)]
        ax, ay, j, e_x, e_y, e_j = operators
        bridge = dft(d, scale="sqrtn")
        def transported(a):
            return bridge @ a @ bridge.conj().T

        def max_norm(mat, states):
            return float(np.max(np.linalg.norm(mat @ states, axis=0)))

        def defect(a, b, rotation):
            return comm(a, b) + 1j * rotation

        v_pair, v_edge = v @ probes, v @ edge
        # Check exp(-i eta K) numerically for one dense generator. Exact
        # unitarity follows for all six generators from Hermiticity.
        eigenvalues, vectors = eigh(ax)
        unitary = (vectors * np.exp(-0.37j * eigenvalues)) @ vectors.conj().T
        ceiling = [
            transported(lift_to_fund(a, d)) for a in (x_p, y_p, j_p, xf_p, yf_p, jf_p)
        ]
        c_x, c_y, c_j, c_ex, c_ey, c_ej = ceiling
        w = np.zeros((d, modes), complex)
        w[:, keep] = bridge[:, :len(keep)]
        qfund = transported(np.diag(np.r_[cost[keep], np.repeat(9, d-len(keep))]))
        rows.append({
            "dimension": d, "effective_dimension": modes, "protected_dimension": len(core),
            "entropy_target": d**-0.5, "nullity": modes-d,
            "energy_mismatch_lower_bound_for_protected_forbidden_basis_ket": int(min(cost[core][cost[core]>9])-9),
            "coisometry_residual": norm(v @ v.conj().T - np.eye(d)),
            "nonisometry_projection_distance": float(np.sqrt(modes-d)),
            "unitarity_frobenius_residual": norm(unitary.conj().T @ unitary - np.eye(d)),
            "max_hermiticity_residual": max(norm(a - a.conj().T) for a in operators + ceiling),
            "retained_probe": max_norm(defect(ax, ay, j), v_pair),
            "retained_edge": max_norm(defect(e_x, e_y, e_j), v_edge),
            "fourier_probe": max_norm(defect(transported(ax), transported(ay), transported(j)), bridge @ v_pair),
            "fourier_edge": max_norm(defect(transported(e_x), transported(e_y), transported(e_j)), bridge @ v_edge),
            "ceiling_probe": max_norm(defect(c_x, c_y, c_j), w @ probes),
            "ceiling_edge": max_norm(defect(c_ex, c_ey, c_ej), w @ edge),
            "encoded_forbidden_first_step": max_norm(v[:, forbidden], (one_x @ edge)[forbidden]),
            "ceiling_forbidden_norm": norm(w[:, forbidden]),
            "energy_intertwining_residual": norm(qfund @ w - w * cost),
            "ceiling_boost_intertwining_residual": max(
                norm(encoded_a @ w[:, keep] - w[:, keep] @ a)
                for encoded_a, a in zip(ceiling, (x_p, y_p, j_p, xf_p, yf_p, jf_p), strict=True)
            ),
            "euclidean_target_metric_min_eigenvalue": 1,
        })
    return {"budget_profile": budgets, "codes": rows}
