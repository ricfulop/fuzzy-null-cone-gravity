# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/kernel/reference.py
# Source: eefeaf0b054e809864cac72757271c0107540127:exploratory/wave24_track24i_ikkt_unpolarized_reweighting_preflight/kernel/reference.py
"""Explicit matrix commutators, dense Kronecker assembly and Householder Pfaffian."""
import math

import numpy as np
from scipy.linalg import solve


def gamma_matrices():
    one = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])

    def tensor(a, b, c, d):
        return np.kron(np.kron(a, b), np.kron(c, d))

    return np.stack([tensor(y, y, x, one), tensor(y, z, one, y),
                     -tensor(z, one, one, one), -tensor(y, x, one, y),
                     tensor(y, one, y, z), tensor(x, one, one, one),
                     tensor(y, y, y, y), -tensor(y, one, y, x),
                     tensor(y, y, z, one), 1j * np.eye(16)])


def pf_householder(matrix):
    """Apply a unitary congruence at even columns only and track det(H)=-1."""
    a = matrix.copy()
    phase, logabs = 1 + 0j, 0.
    for k in range(0, len(a), 2):
        column = a[k + 1:, k].copy()
        first = column[0]
        if np.any(column[1:]):
            unit = first / abs(first) if first else 1 + 0j
            norm = np.linalg.norm(column)
            column[0] += unit * norm
            v = column / np.linalg.norm(column)
            trailing = a[k + 1:, k + 1:]
            w = 2 * (trailing @ v.conj())
            trailing += np.outer(v, w) - np.outer(w, v)
            first = -unit * norm
            phase = -phase
        pivot = -first
        if not abs(pivot):
            raise FloatingPointError("singular tridiagonal pivot")
        phase *= pivot / abs(pivot)
        logabs += math.log(abs(pivot))
    return phase / abs(phase), logabs


class DenseReference:
    def __init__(self, basis, reference):
        self.basis = basis
        self.gammas = gamma_matrices()
        self.phase0, self.anchor_logabs = pf_householder(self.matrix(self.to_matrices(reference)))

    def to_matrices(self, coords):
        return np.einsum("ia,abc->ibc", coords, self.basis)

    def matrix(self, x):
        parts = []
        for g, current in zip(self.gammas, x):
            brackets = current @ self.basis - self.basis @ current
            adj = np.einsum("aij,bji->ab", self.basis, brackets)
            parts.append(np.kron(-g, adj))
        return np.sum(parts, axis=0)

    def evaluate(self, coords, force=True):
        x = self.to_matrices(coords)
        prods = x[:, None] @ x[None, :]
        brackets = prods - prods.swapaxes(0, 1)
        action = np.linalg.norm(brackets.ravel())**2 / 4
        m = self.matrix(x)
        phase, logabs = pf_householder(m)
        grad = None
        if force:
            inverse = solve(m, np.eye(len(m)), check_finite=False)
            d = len(self.basis)
            blocks = inverse.reshape(16, d, 16, d)
            spin_trace = np.einsum("ist,tbsa->iab", self.gammas, blocks)
            comm = self.basis[:, None] @ self.basis[None, :]
            comm = comm - comm.swapaxes(0, 1)
            fermion = np.einsum("iab,abkl,clk->ic", spin_trace, comm, self.basis).real / 2
            matrix_grad = np.sum(brackets @ x[None, :] - x[None, :] @ brackets, axis=1)
            grad = np.einsum("ikl,alk->ia", matrix_grad, self.basis).real - fermion
        return action, logabs, phase / self.phase0, grad
