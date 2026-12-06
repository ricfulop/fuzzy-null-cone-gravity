# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/kernel/model.py
# Source: eefeaf0b054e809864cac72757271c0107540127:exploratory/wave24_track24i_ikkt_unpolarized_reweighting_preflight/kernel/model.py
"""Structure-constant/LAPACK massless evaluator and pivoted skew Schur phase.

Derived from X23H and X18D sampler.py, exact input hashes in provenance.json.
"""
import math

import numpy as np
from scipy.linalg.lapack import zgetrf, zgetri


def generators(n):
    basis = []
    for row in range(n):
        for col in range(row + 1, n):
            entry = np.zeros((n, n), complex)
            entry[row, col] = 1
            basis.extend([(entry + entry.T) / np.sqrt(2),
                          -1j * (entry - entry.T) / np.sqrt(2)])
    for k in range(1, n):
        diagonal = [1] * k + [-k] + [0] * (n - k - 1)
        basis.append(np.diag(diagonal) / np.sqrt(k * (k + 1)))
    return np.array(basis)


def weyl():
    pauli = [np.eye(2), np.array([[0, 1], [1, 0]]),
             np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    words = [('2210', 1), ('2302', 1), ('3000', -1), ('2102', -1),
             ('2023', 1), ('1000', 1), ('2222', 1), ('2021', -1),
             ('2230', 1)]
    result = []
    for word, sign in words:
        value = np.array([[sign]])
        for letter in word:
            value = np.kron(value, pauli[int(letter)])
        result.append(value)
    return np.array(result + [1j * np.eye(16)])


def anchor(n, basis):
    ladder = np.diag(np.sqrt(np.arange(1, n) * np.arange(n - 1, 0, -1)), 1)
    matrices = np.array([(ladder + ladder.T) / 2,
                         (ladder - ladder.T) / (2j),
                         np.diag(np.arange(n - 1, -n, -2) / 2)])
    x = np.zeros((10, len(basis)))
    x[:3] = np.einsum('aij,mji->ma', basis, matrices).real
    return x


def pf_skew(matrix):
    a = matrix.copy(order="C")
    phase, logabs = 1 + 0j, 0.0
    for k in range(0, len(a), 2):
        partner = k + 1 + np.argmax(np.abs(a[k, k + 1:]))
        if partner != k + 1:
            a[[k + 1, partner], k:] = a[[partner, k + 1], k:]
            a[k:, [k + 1, partner]] = a[k:, [partner, k + 1]]
            phase = -phase
        pivot = a[k, k + 1]
        if not np.isfinite(pivot) or not abs(pivot):
            raise FloatingPointError("singular skew pivot")
        phase *= pivot / abs(pivot)
        logabs += math.log(abs(pivot))
        u, v = a[k, k + 2:] / pivot, a[k + 1, k + 2:]
        a[k + 2:, k + 2:] += np.outer(v, u) - np.outer(u, v)
    return phase / abs(phase), logabs


class Model:
    def __init__(self, n, drop_last=False):
        self.n = n
        self.basis = generators(n)
        self.d = len(self.basis)
        products = self.basis[:, None] @ self.basis[None, :]
        comm = products - products.swapaxes(0, 1)
        self.flat = np.einsum('kij,acji->akc', self.basis, comm).imag.reshape(self.d, -1)
        gamma = weyl()
        self.rows = np.arange(16)
        self.cols = np.argmax(np.abs(gamma), axis=-1)
        self.spin = -1j * np.take_along_axis(gamma, self.cols[..., None], axis=-1)[..., 0]
        if drop_last:
            self.spin[-1] = 0
        self.reference = anchor(n, self.basis)
        self.phase0, self.anchor_logabs = pf_skew(self.matrix(self.adjoint(self.reference)))

    def adjoint(self, x):
        return (x @ self.flat).reshape(10, self.d, self.d)

    def matrix(self, adjoint):
        d = self.d
        blocks = np.zeros((16, d, 16, d), dtype=complex).transpose(0, 2, 1, 3)
        for cols, spin, factor in zip(self.cols, self.spin, adjoint):
            blocks[self.rows, cols] += spin[:, None, None] * factor
        return blocks.transpose(0, 2, 1, 3).reshape(16 * d, 16 * d)

    def boson(self, x, adjoint):
        bracket = np.einsum('iab,jb->ija', adjoint, x)
        return np.sum(bracket * bracket) / 4, np.einsum('jak,ijk->ia', adjoint, bracket)

    def evaluate(self, x):
        adjoint = self.adjoint(x)
        action, grad = self.boson(x, adjoint)
        matrix = self.matrix(adjoint)
        lu, piv, info = zgetrf(matrix)
        if info or not np.isfinite(action):
            raise FloatingPointError("invalid fermion matrix or action")
        logabs = np.log(np.abs(lu.diagonal())).sum() / 2
        inverse, info = zgetri(lu, piv, lwork=64 * len(lu), overwrite_lu=True)
        if info:
            raise FloatingPointError("singular fermion inverse")
        d = self.d
        blocks = inverse.T.reshape(16, d, 16, d).transpose(0, 2, 1, 3)
        spin_trace = np.array([
            np.einsum('r,rab->ab', spin, blocks[self.rows, cols]).real
            for cols, spin in zip(self.cols, self.spin)
        ])
        grad -= 0.5 * (spin_trace.reshape(10, d * d) @ self.flat.T)
        if not np.isfinite(logabs) or not np.all(np.isfinite(grad)):
            raise FloatingPointError("nonfinite log modulus or force")
        return action - logabs, grad, matrix, action, logabs

    def phase(self, matrix):
        return pf_skew(matrix)[0] / self.phase0


def verlet(model, x, p, state, h, steps, trace=None):
    p = p - 0.5 * h * state[1]
    for k in range(steps):
        x = x + h * p
        state = model.evaluate(x)
        if trace is not None:
            trace.append((x, state))
        p -= (0.5 if k == steps - 1 else 1) * h * state[1]
    return x, p, state
