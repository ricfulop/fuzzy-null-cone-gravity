"""Independent pole sum and a bosonic lift of the published probe vertex."""

from functools import cache
from math import sqrt

import numpy as np
from scipy.linalg import eigvalsh, eigh
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from sympy import Rational, sqrt as exact_sqrt
from sympy.physics.wigner import wigner_3j, wigner_6j


PROBE_COST = 3.0
BUDGETS = (6, 8, 10, 12, 14, 16, 18, 20, 22, 24)
G = 0.08


@cache
def coefficient(rank, scalar_j, shear_j):
    """The real nonnegative reduced amplitude used in the benchmark."""
    angular = wigner_3j(scalar_j, 2, shear_j, 0, 0, 0)
    if not angular:
        return 0.0
    small, large = Rational(rank - 3, 2), Rational(rank + 1, 2)
    first = exact_sqrt(rank - 2) * wigner_6j(scalar_j, 2, shear_j, large, small, small)
    second = exact_sqrt(rank + 2) * wigner_6j(scalar_j, 2, shear_j, small, large, large)
    return abs(float(angular * exact_sqrt(5 * (2 * scalar_j + 1) * (2 * shear_j + 1))
                     * (first + second) / 2))


def modes(j_max, k_max, scalar):
    labels = [(j, k) for j in range(2, j_max + 1) for k in range(1, k_max + 1)]
    radial = np.array([k for _, k in labels])
    if scalar:
        angular = np.array([j * (j + 1) for j, _ in labels])
    else:
        angular = np.array([(j - 1) * (j + 2) for j, _ in labels])
    return radial + angular / (2 * radial), radial


def pairs(rank, cutoff, capped=False):
    j_max = min(6, rank - 1) if capped else min(rank - 1, int(cutoff))
    k_max = min(19, int(cutoff)) if capped else int(cutoff)
    f, fk = modes(j_max, k_max, True)
    z, zk = modes(j_max, k_max, False)
    energies = f[:, None] + z[None, :]
    scalar, shear = np.nonzero(energies <= cutoff + 1e-12)
    angular = np.array([
        coefficient(rank, scalar_index // k_max + 2, shear_index // k_max + 2)
        for scalar_index, shear_index in zip(scalar, shear)
    ])
    keep = angular > 1e-12
    scalar, shear, angular = scalar[keep], shear[keep], angular[keep]
    energy = energies[scalar, shear]
    vertex = angular * np.sqrt((fk[scalar] / f[scalar]) * (zk[shear] / z[shear]))
    return f, z, scalar, shear, energy, vertex


def published_replay():
    _, _, _, _, energy, vertex = pairs(32, 26, capped=True)
    weight = (G * vertex)**2

    def ground(keep):
        def secular(z):
            return z - PROBE_COST - np.sum(weight[keep] / (z - energy[keep]))
        return brentq(secular, 0.0, PROBE_COST, xtol=1e-14)

    full_ground = ground(energy > 0)
    rows = []
    for budget in BUDGETS:
        outside = energy > budget + 1e-12
        edge = float(energy[outside].min())
        norm = float(np.sum(weight[outside] / (energy[outside] - PROBE_COST)))
        rows.append({
            "B": budget, "n_P": int((~outside).sum()) + 1, "edge": edge,
            "norm": norm, "bound": float(weight[outside].sum() / (edge - PROBE_COST)),
            "missed_shift": ground(~outside) - full_ground,
        })
    return {"dimension": len(energy) + 1, "budgets": rows}


class Lift:
    """One shear, at most two bosonic F quanta, projected by the total cost.

    The sole annihilated shear mode in the number-raising interaction is p.
    Hence only pairs F_i p couple to triples. Each triple has at most two
    edges and is indexed once even when both splits lead back into Q.
    """

    def __init__(self, table, budget, cutoff):
        f, z, scalar, shear, energy, vertex = table
        outside = energy > budget + 1e-12
        active_all = np.flatnonzero(shear == 0)
        active = active_all[outside[active_all]]
        self.d2 = energy[active]
        self.probe = vertex[active]
        self.isolated = energy[outside & (shear != 0)]
        trip_keys, rows, entries = [], [], []
        for active_idx, pair_idx in enumerate(active_all):
            spectator = scalar[pair_idx]
            total = f[spectator] + energy
            include = (total > budget + 1e-12) & (total <= cutoff + 1e-12)
            created = scalar[include]
            low = np.minimum(created, spectator)
            high = np.maximum(created, spectator)
            trip_keys.append((low * len(f) + high) * len(z) + shear[include])
            rows.append(np.full(len(created), active_idx, dtype=int))
            entries.append(vertex[include] * np.sqrt(1 + (created == spectator)))

        keys, col = np.unique(np.concatenate(trip_keys), return_inverse=True)
        low, high = np.divmod(keys // len(z), len(f))
        self.d3 = f[low] + f[high] + z[keys % len(z)]
        all_edges = coo_matrix(
            (np.concatenate(entries), (np.concatenate(rows), col)),
            shape=(len(active_all), len(keys)),
        ).tocsr()
        self.edges = all_edges[outside[active_all]]
        seen_by_q_pair = np.asarray(self.edges.getnnz(axis=0)).ravel() > 0
        seen_by_p_pair = np.asarray(all_edges[~outside[active_all]].getnnz(axis=0)).ravel() > 0
        self.passive_triples = self.d3[~seen_by_q_pair]
        self.visible_passive_triples = self.d3[~seen_by_q_pair & seen_by_p_pair]
        self.connected_d3 = self.d3[seen_by_q_pair]
        self.connected_edges = self.edges[:, seen_by_q_pair]

    def schur(self, z, g):
        edges = self.connected_edges
        correction = edges.multiply(1 / (self.connected_d3 - z)) @ edges.T
        return np.diag(self.d2 - z) - g*g * correction.toarray()

    def edge(self, g):
        # The Schur minimum is strictly decreasing below the first triple.
        bare = min(np.min(self.d2, initial=np.inf), np.min(self.isolated, initial=np.inf),
                   np.min(self.d3, initial=np.inf))
        lowest = bare
        connected_edge = None
        residue = None
        if g != 0 and len(self.connected_d3):
            top = float(self.connected_d3.min())
            # A column with nonzero coupling guarantees a negative Schur
            # eigenvalue immediately below this diagonal pole.
            hi = top - 1e-9
            lo = min(-1., bare - 1)
            def minimum(z):
                return float(eigvalsh(self.schur(z, g), subset_by_index=(0, 0))[0])
            while minimum(lo) < 0:
                lo *= 2
            if minimum(hi) < 0:
                connected_edge = float(brentq(minimum, lo, hi, xtol=5e-12))
                lowest = min(bare, connected_edge)
                _, eigenvectors = eigh(self.schur(connected_edge, g), subset_by_index=(0, 0))
                x = eigenvectors[:, 0]
                y = -g * (self.connected_edges.T @ x) / (self.connected_d3 - connected_edge)
                # ||x||=1 before reconstructing the full eigenmode.
                residue = float((g * (self.probe @ x))**2 / (1 + np.dot(y, y)))
        return float(lowest), connected_edge, residue

    def inertia(self, z, g):
        # Use off-diagonal evaluation points, and count Q eigenvalues strictly
        # below the shifted endpoint. The counts are upper bounds on the
        # number of distinct visible frequencies.
        if np.any(abs(self.connected_d3 - z) < 1e-12):
            raise ValueError("Choose a point away from the bare triple diagonals.")
        low_triples = np.count_nonzero(self.d3 < z)
        low_isolated = np.count_nonzero(self.isolated < z)
        low_schur = np.count_nonzero(eigvalsh(self.schur(z, g)) < 0)
        return int(low_triples + low_isolated + low_schur)

    def full_matrix(self, g):
        """Independent direct matrix for small-cutoff cross-checks."""
        from scipy.sparse import bmat, diags
        d2 = diags(self.d2)
        d3 = diags(self.d3)
        return bmat([[d2, g * self.edges], [g * self.edges.T, d3]], format="csr")

class CondensedBudgetSix:
    """Evaluate the same Schur operator by summing over triples as needed."""

    def __init__(self, table, cutoff):
        f, z, scalar, shear, energy, vertex = table
        active = shear == 0
        spectator_modes = scalar[active]
        self.spectators = f[spectator_modes]
        self.diagonal = self.spectators + PROBE_COST
        self.probe = vertex[active]
        degree = len(self.spectators)
        amplitude = coo_matrix((vertex, (scalar, shear)), shape=(len(f), len(z))).tocsr()
        amplitude = amplitude[spectator_modes].tocsc()
        self.rows = []
        order = np.argsort(energy)
        energy, vertex, scalar = energy[order], vertex[order], scalar[order]
        for spectator_energy, spectator in zip(self.spectators, spectator_modes):
            limit = np.searchsorted(energy, cutoff - spectator_energy + 1e-12, side="right")
            row_weight = vertex[:limit]**2
            row_weight *= 1 + (scalar[:limit] == spectator)
            self.rows.append((energy[:limit] + spectator_energy, row_weight))

        shared = []
        for col in np.flatnonzero(amplitude.getnnz(axis=0) > 1):
            lo, hi = amplitude.indptr[col:col + 2]
            inds = amplitude.indices[lo:hi]
            rows, cols = np.triu_indices(len(inds), k=1)
            row_ix, col_ix = inds[rows], inds[cols]
            total = self.spectators[row_ix] + self.spectators[col_ix] + z[col]
            keep = total <= cutoff + 1e-12
            weight = amplitude.data[lo:hi][rows] * amplitude.data[lo:hi][cols]
            shared.append((row_ix[keep] * degree + col_ix[keep], total[keep], weight[keep]))
        self.shared_index, self.shared_energy, self.shared_weight = (
            np.concatenate(parts) for parts in zip(*shared)
        )

    def correction(self, z, power=1):
        diagonal = [np.sum(weight * (energy - z)**(-power)) for energy, weight in self.rows]
        degree = len(diagonal)
        cross = np.bincount(self.shared_index, weights=self.shared_weight * (self.shared_energy - z)**(-power),
                            minlength=degree*degree).reshape(degree, degree)
        return np.diag(diagonal) + cross + cross.T

    def lowest_bright(self, g):
        def schur(z):
            return np.diag(self.diagonal - z) - g*g * self.correction(z)

        def lowest(z):
            return float(eigvalsh(schur(z), subset_by_index=(0, 0))[0])

        lo = -10.0
        while lowest(lo) < 0:
            lo *= 2
        edge = brentq(lowest, lo, 6.5, xtol=5e-12)
        _, vectors = eigh(schur(edge), subset_by_index=(0, 0))
        x = vectors[:, 0]
        norm2 = 1 + g*g * (x @ self.correction(edge, power=2) @ x)
        return float(edge), float((g * (self.probe @ x))**2 / norm2)
