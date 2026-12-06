"""FI cone certificates on hidden-invariant coordinates."""
from functools import cache
from fractions import Fraction as F
from math import lcm
import numpy as np
from scipy.optimize import linprog
from model24 import dot
import exact as X


def integer_vector(values):
    scale = lcm(*(v.denominator for v in values))
    return tuple(int(scale * v) for v in values)


def rationalize(values):
    return tuple(F(float(v)).limit_denominator(100_000) for v in values)


class Cone:
    def __init__(self, model):
        self.rows = tuple(i.q for i in model.invariants)
        self.rhs = model.rhs
        self.n = model.n

    def check(self, indices, certificate):
        y = certificate["dual"]
        if len(y) != self.n:
            raise ValueError("Invalid dual dimension")
        signs = [dot(self.rows[i], y) for i in indices]
        pairing = dot(self.rhs, y)
        reduced = tuple(i for i, q in zip(indices, signs) if q == 0)
        if min(signs, default=0) < 0 or pairing > 0:
            raise ValueError("Invalid Farkas/face certificate")
        if pairing == 0 and len(indices) == len(reduced):
            raise ValueError("Face certificate removes no generators")
        return reduced if pairing == 0 else ()

    @cache
    def prune(self, indices):
        original = indices
        proofs = []
        if not indices:
            pivot = next(i for i, v in enumerate(self.rhs) if v)
            return (), [{"dual": tuple(-self.rhs[pivot] if i == pivot else 0 for i in range(self.n))}]
        while indices:
            rows = [self.rows[i] for i in indices]
            if X.rank_q(rows) < 8:
                return indices, proofs
            a = np.array(rows, dtype=np.float64)
            b = np.array(self.rhs, dtype=np.float64)
            norms = np.maximum(np.abs(a).max(axis=1), 1)
            aa = a / norms[:, None]
            # An exposing vector with y.b <= 0. Maximize total normalized
            # slack, including -y.b; any infeasible cone or proper minimal
            # face gives a strictly positive optimum in this bounded region.
            objective = -aa.sum(axis=0) + b
            sol = linprog(objective, A_ub=np.vstack([-aa, b]), b_ub=np.zeros(len(a) + 1),
                          bounds=[(-1, 1)] * self.n, method="highs")
            if sol.status != 0 or sol.fun >= -1e-7:
                break
            dual = {"dual": integer_vector(rationalize(sol.x))}
            try:
                reduced = self.check(indices, dual)
            except ValueError:
                break
            indices = reduced
            proofs.append(dual)
        assert set(indices) <= set(original)
        return indices, proofs

    @cache
    def positive(self, indices):
        """Return positive rational powers of every index whose weighted sum is rhs."""
        if not indices:
            return None
        a = np.array([self.rows[i] for i in indices], dtype=float).T
        n = len(indices)
        inequality = np.column_stack([-np.eye(n), np.ones(n)])
        result = linprog([0] * n + [-1], A_eq=np.column_stack([a, np.zeros(self.n)]),
                         b_eq=self.rhs, A_ub=inequality, b_ub=np.zeros(n),
                         bounds=[(0, None)] * n + [(0, 1)], method="highs")
        if result.status != 0 or result.x[-1] <= 1e-8:
            return None
        xs = rationalize(result.x[:-1])
        if min(xs) > 0 and all(dot(col, xs) == rhs for col, rhs in zip(a.astype(int).tolist(), self.rhs)):
            return xs
        # Correct a rational approximation exactly using a basis of columns.
        rows = tuple(self.rows[i] for i in indices)
        _, _, pivots = independent_columns(rows)
        residual = [v - dot(col, xs) for col, v in zip(zip(*rows), self.rhs)]
        from spectrum import exact_solve
        correction = exact_solve(list(zip(*(rows[i] for i in pivots))), residual)
        if correction is None:
            return None
        delta = dict(zip(pivots, correction))
        answer = tuple(x + delta.get(i, 0) for i, x in enumerate(xs))
        if min(answer) > 0 and all(dot(col, answer) == rhs for col, rhs in zip(zip(*rows), self.rhs)):
            return answer
        return None


def independent_columns(rows):
    return X.hnf_with_transform(tuple(zip(*rows)))
