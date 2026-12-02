"""Holomorphic finite-dimensional matrix integral in an orthonormal su(N) basis."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
import sys

import numpy as np
from scipy.linalg.lapack import zgetrf, zgetri
from scipy.sparse import csr_matrix, kron

EXPLORATORY = Path(__file__).resolve().parent.parent
sys.path.extend(str(p) for p in (
    EXPLORATORY / "wave11_pillar2_lorentzian_ikkt_emergent_corner",
    EXPLORATORY / "toe_bridges" / "bridgeD_critical_ikkt",
))
from pillar2_common import su_n_basis
from critical_ikkt_susy_branes import build_clifford_algebra


def comm(a, b):
    return a @ b - b @ a


def trace_product(a, b):
    return np.einsum("...ij,...ji->...", a, b)


def log_pfaffian(matrix):
    """Return unit phase and log magnitude by pivoted skew elimination."""
    work = np.array(matrix, dtype=np.complex128, copy=True)
    size = len(work)
    if work.shape != (size, size) or size % 2:
        raise ValueError("Pfaffian requires a square matrix of even order")
    phase, logabs = 1 + 0j, 0.0
    panel_size = 32
    for first in range(0, size, panel_size):
        stop = min(size, first + panel_size)
        forward = np.zeros((panel_size // 2, size), complex)
        backward = np.zeros_like(forward)

        def updated_row(k, previous):
            tail = slice(k + 1, None)
            return (
                work[k, tail]
                + forward[:previous, k] @ backward[:previous, tail]
                - backward[:previous, k] @ forward[:previous, tail]
            )

        for k in range(first, stop, 2):
            previous = (k - first) // 2
            first_row = updated_row(k, previous)
            j = k + 1 + int(np.argmax(np.abs(first_row)))
            pivot = first_row[j - k - 1]
            magnitude = abs(pivot)
            if magnitude == 0:
                return 0j, -np.inf
            if j != k + 1:
                swap = [j, k + 1]
                pair = [k + 1, j]
                work[pair, :] = work[swap, :]
                work[:, pair] = work[:, swap]
                forward[:, pair] = forward[:, swap]
                backward[:, pair] = backward[:, swap]
                first_row[[0, j - k - 1]] = first_row[[j - k - 1, 0]]
                phase = -phase
            phase *= pivot / magnitude
            logabs += np.log(magnitude)
            forward[previous, k + 2:] = updated_row(k + 1, previous)
            backward[previous, k + 2:] = first_row[1:] / pivot
        if stop < size:
            update = forward[:, stop:].T @ backward[:, stop:]
            work[stop:, stop:] += update - update.T
    return complex(phase), float(logabs)



def determinant_phase_log(matrix):
    lu, pivots, info = zgetrf(np.array(matrix, dtype=complex, order="F"), overwrite_a=1)
    if info < 0:
        raise ValueError(f"Invalid LU argument {-info}")
    if info > 0:
        return 0j, -np.inf
    diagonal = np.diag(lu)
    magnitudes = np.abs(diagonal)
    phase = (-1)**int(np.sum(pivots != np.arange(len(pivots))))
    return complex(phase*np.prod(diagonal/magnitudes)), float(np.log(magnitudes).sum())


@dataclass
class Model:
    n: int
    dimension: int = 10
    mass2: float = 1.0
    split: int = 4
    contrast: float = 0.0
    signature: str = "E"
    damping: float = 1.0
    omega: float = 0.0
    flux_axes: tuple[int, int, int] = (1, 2, 3)
    temporal_source: float = 0.0

    def __post_init__(self):
        if self.signature not in ("E", "L"):
            raise ValueError("signature must be E or L")
        if self.signature == "L" and self.dimension != 10:
            raise ValueError("Lorentzian spin matrices are implemented in D=10")
        if self.omega and self.dimension != 10:
            raise ValueError("Polarised deformation is implemented in D=10")
        self.rank = self.n**2 - 1
        self.generators = su_n_basis(self.n)
        self.flat_basis = self.generators.reshape(self.rank, -1)
        brackets = comm(self.generators[:, None], self.generators[None, :])
        self.adj = np.ascontiguousarray((-1j * self.coordinates(brackets)).real)
        # adj[c,a,b] = -i Tr(T_a [T_c,T_b]).
        self.adj = np.ascontiguousarray(self.adj.transpose(0, 2, 1))
        self.adj[np.abs(self.adj) < 1e-14] = 0
        self.sigmas = np.array(build_clifford_algebra(self.dimension)["sigmas_weyl"])
        if self.signature == "L":
            self.sigmas[0] = np.eye(len(self.sigmas[0]))
        self.spin = self.sigmas.shape[1]
        self.fermion_power = 0.5 if self.dimension == 10 else 1.0
        self.degree = int(self.fermion_power * self.spin * self.rank)
        self.contract_gamma = self.sigmas.transpose(0, 2, 1).reshape(self.dimension, -1)
        self.spin_nonzero = [
            (gamma.nonzero(), gamma[gamma.nonzero()]) for gamma in self.sigmas
        ]

        self.mass_diagonal = self.mass2 * np.ones(self.dimension, dtype=complex)
        self.mass_diagonal[:self.split] *= 1 - self.contrast
        self.mass_diagonal[self.split:] *= 1 + self.contrast
        self.quartic = np.ones((self.dimension, self.dimension), dtype=complex)
        if self.signature == "L":
            self.quartic[:] = self.damping - 1j
            self.quartic[0, :] = self.quartic[:, 0] = self.damping + 1j
        self.fermion_mass = None
        self.flux_coefficient = 0.0
        if self.omega:
            a, b, c = self.flux_axes
            if self.signature == "E":
                self.mass_diagonal += self.omega**2 / 32
                self.mass_diagonal[list(self.flux_axes)] += self.omega**2 / 16
                self.flux_coefficient = -self.omega
                spin_mass = -self.omega / 4 * (
                    self.sigmas[a] @ self.sigmas[b].conj().T @ self.sigmas[c]
                )
            else:
                if 0 in self.flux_axes:
                    raise ValueError("Lorentzian comparison uses a spatial flux triplet")
                # Appendix B of arXiv:2604.19836 sets gamma = -omega^2/32.
                # The optional damping and soft mass are separate regulators.
                self.mass_diagonal += -1j * self.omega**2 / 32
                self.mass_diagonal[0] += 1j * self.omega**2 / 16
                self.mass_diagonal[list(self.flux_axes)] += -1j * self.omega**2 / 16
                self.flux_coefficient = -1j * self.omega
                spin_mass = self.omega / 4 * (
                    self.sigmas[a] @ self.sigmas[b] @ self.sigmas[c]
                )
            self.fermion_mass = np.kron(spin_mass, np.eye(self.rank))

    def fields(self, x):
        return (x @ self.flat_basis).reshape(x.shape[:-1] + (self.n, self.n))

    def coordinates(self, x):
        transpose = x.swapaxes(-1, -2)
        return transpose.reshape(x.shape[:-2] + (self.n**2,)) @ self.flat_basis.T

    def fermion(self, x):
        adjoint = (x @ self.adj.reshape(self.rank, -1)).reshape(
            self.dimension, self.rank, self.rank
        )
        blocks = np.zeros((self.spin, self.spin, self.rank, self.rank), complex)
        for direction, (indices, values) in enumerate(self.spin_nonzero):
            blocks[indices] += values[:, None, None] * adjoint[direction]
        matrix = blocks.transpose(0, 2, 1, 3).reshape(self.spin * self.rank, -1)
        if self.fermion_mass is not None:
            matrix += self.fermion_mass
        return matrix

    def inverse(self, matrix):
        lu, pivots, info = zgetrf(np.asfortranarray(matrix), overwrite_a=1)
        if info != 0:
            raise np.linalg.LinAlgError(f"LU failed at pivot {info}")
        log_abs = float(np.log(np.abs(np.diag(lu))).sum())
        inverse, info = zgetri(lu, pivots, overwrite_lu=1)
        if info != 0:
            raise np.linalg.LinAlgError(f"inverse failed at pivot {info}")
        return inverse, self.fermion_power * log_abs

    def fermion_gradient(self, inverse):
        blocks = inverse.reshape(self.spin, self.rank, self.spin, self.rank)
        pairs = blocks.transpose(0, 2, 3, 1).reshape(self.spin**2, self.rank**2)
        return self.fermion_power * (
            (self.contract_gamma @ pairs) @ self.adj.reshape(self.rank, -1).T
        )

    @cached_property
    def adjoint_square(self):
        """Vectorized linear operator B -> sum_a F_a B F_a."""
        adj = [csr_matrix(block) for block in self.adj]
        return sum(kron(block, block.T, format="csr") for block in adj).astype(complex)

    def trace_mk2(self, inverse):
        """All directions of the exact color-summed unscaled trace."""
        sz = (self.spin, self.rank, self.spin, self.rank)
        blocks = inverse.reshape(sz).transpose(0, 2, 1, 3)
        pairs = blocks.reshape(self.spin**2, self.rank**2)
        contracted = (self.adjoint_square @ pairs.T).T.reshape(blocks.shape)
        values = []
        for (rows, cols), factors in self.spin_nonzero:
            perm = np.argsort(cols)
            rows, factors = rows[perm], factors[perm]
            right_a = blocks[:, rows] * factors[None, :, None, None]
            right_b = contracted[:, rows] * factors[None, :, None, None]
            values.append(np.einsum("ijab,jiba->", right_a, right_b))
        return np.asarray(values)

    def weight(self, matrix):
        if self.dimension == 10:
            return log_pfaffian(matrix)
        return determinant_phase_log(matrix)

    def boson(self, x, with_gradient=False):
        matrices = self.fields(x)
        brackets = comm(matrices[:, None], matrices[None, :])
        pairs = -self.n / 4 * trace_product(brackets, brackets)
        ym = np.sum(self.quartic * pairs)
        extent = np.sum(x**2, axis=1)
        quadratic = self.n / 2 * (self.mass_diagonal @ extent)
        a, b, c = self.flux_axes
        cubic = self.flux_coefficient * self.n * (
            -1j * trace_product(matrices[a], brackets[b, c])
        )
        if self.temporal_source:
            cubic += self.temporal_source * self.n * (
                -1j * trace_product(matrices[0], brackets[4, 5])
            )
        if not with_gradient:
            return ym, quadratic, cubic, pairs
        grad = -self.n * np.sum(
            self.quartic[..., None, None] * comm(matrices[None, :], brackets), axis=1
        )
        grad = self.coordinates(grad) + self.n * self.mass_diagonal[:, None] * x
        grad[[a, b, c]] += -1j * self.n * self.flux_coefficient * self.coordinates(
            brackets[[b, c, a], [c, a, b]]
        )
        if self.temporal_source:
            grad[[0, 4, 5]] += -1j * self.n * self.temporal_source * self.coordinates(
                brackets[[4, 5, 0], [5, 0, 4]]
            )
        return ym + quadratic + cubic, grad

    def score(self, x, quenched=False):
        boson, grad = self.boson(x, with_gradient=True)
        inv, log_abs = self.inverse(self.fermion(x))
        fermion_grad = self.fermion_gradient(inv)
        if quenched:
            return float(boson.real - log_abs), (grad - fermion_grad).real
        return grad - fermion_grad

    def observables(self, x):
        gram = x @ x.T / self.n
        diagonal = np.diag(gram)
        ym, quadratic, cubic, _ = self.boson(x)
        mat = self.fields(x)

        def triple(a, b, c):
            return -1j * trace_product(mat[a], comm(mat[b], mat[c])) / self.n

        cs = triple(0, 4, 5) if self.dimension >= 6 else 0j
        i3 = 3 * triple(1, 2, 3)
        return {
            "t2": diagonal.mean(), "sym": ym / self.n**2, "x0sq": diagonal[0],
            "te": diagonal[:self.split].mean(), "ti": diagonal[self.split:].mean(),
            "cs045": cs, "i3": i3,
            "radial": (4 * ym + 2 * quadratic + 3 * cubic) / self.n**2,
        }
