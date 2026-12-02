"""A positive joint moment lift for a signed or complex matrix integral.

The finite-degree cone uses a positive sampling measure and the unit circle
phase. Full moments are the off-diagonal block, without a positivity premise.
"""

from __future__ import annotations

from itertools import product

import clarabel
import numpy as np
from scipy import sparse


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def extract_monoms(degrees, limit):
    return sorted(
        (powers for powers in product(*(range(limit//d+1) for d in degrees))
         if sum(d*p for d, p in zip(degrees, powers)) <= limit),
        key=lambda powers: (sum(d*p for d, p in zip(degrees, powers)), powers),
    )


def bounds_from_blocks(value, blocks):
    means = np.asarray(value).reshape(blocks, -1).mean(axis=1)
    mu = float(means.mean())
    se = float(means.std(ddof=1)/np.sqrt(blocks))
    width = max(5*se, 1e-8)
    return [mu-width, mu+width]


class PhaseMomentCone:
    def __init__(self, model, obs, weights, blocks, level):
        self.level = level
        self.real_only = model.signature == "E"
        self.model = model
        series = {
            "e": obs["te"].real, "i": obs["ti"].real,
            "c": obs["cs045"].real, "j": obs["i3"].real, "y": obs["sym"].real,
        }
        if not self.real_only:
            series["z"] = obs["sym"].imag
        self.size = len(series)
        degrees = (2, 2, 3, 3, 4) if self.real_only else (2, 2, 3, 3, 4, 4)
        self.series = series
        self.scale = {
            name: max(float(np.sqrt(np.mean(values**2))), 0.02)
            for name, values in series.items()
        }
        self.monomials = extract_monoms(degrees, level)
        self.index = {powers: index for index, powers in enumerate(self.monomials)}
        self.one = (0,)*self.size
        self.axes = {name: tuple(row) for name, row in zip(series, np.eye(self.size, dtype=int))}
        self.channels = ("pq", "cos") if self.real_only else ("pq", "cos", "sin")
        self.nvars = len(self.channels)*len(self.monomials)
        self.anchors = {}
        self.orientation = (
            (0.0 if weights.real.mean() >= 0 else np.pi) if self.real_only
            else float(np.angle(weights.mean()))
        )
        rotated = weights*np.exp(-1j*self.orientation)
        self.rotation = rotated
        self.raw_ward = {}
        self.rows_eq, self.rows_le, self.gram = [], [], []
        self.rhs_eq, self.rhs_le = [], []
        self.base = self.vec("pq", self.one)

        gram_features = extract_monoms(degrees, level//2)
        self.add_joint_gram(gram_features, self.one)
        for variable, degree in (("e", 2), ("i", 2), ("y", 4)):
            self.add_joint_gram(extract_monoms(degrees, (level-degree)//2), self.axes[variable])

        for powers in self.monomials:
            # Both triples admit proper rotations that reverse just that triple
            # and leave every other tracked scalar fixed at zero applied flux.
            if powers[2] % 2 or powers[3] % 2:
                for channel in self.channels:
                    self.add_eq(self.vec(channel, powers))
                continue
            monomial = np.ones(len(weights))
            for name, power in zip(series, powers):
                monomial *= (series[name]/self.scale[name])**power
            if powers != self.one:
                interval = bounds_from_blocks(monomial, blocks)
                self.anchor("pq", powers, interval)
            if powers == self.one:
                self.anchor("cos", powers, bounds_from_blocks(rotated.real, blocks))
                if not self.real_only:
                    self.anchor("sin", powers, bounds_from_blocks(rotated.imag, blocks))
            degree = sum(d*p for d, p in zip(degrees, powers))
            if degree <= level-4:
                self.raw_ward[powers] = self.ward(powers, degree)

    def vec(self, channel, powers):
        row = np.zeros(self.nvars)
        row[self.channels.index(channel)*len(self.monomials)+self.index[powers]] = 1
        return row

    def add_eq(self, row, rhs=0):
        self.rows_eq.append(row)
        self.rhs_eq.append(rhs)

    def add_le(self, row, rhs=0):
        self.rows_le.append(row)
        self.rhs_le.append(rhs)

    def anchor(self, channel, powers, interval):
        lo, hi = interval
        row = self.vec(channel, powers)
        self.add_le(row-hi*self.base)
        self.add_le(lo*self.base-row)
        self.anchors[(channel, powers)] = interval

    def add_joint_gram(self, features, shift):
        """Realification of [[P,W],[W*,P]], W=C+iS."""
        pairs = [[plus(plus(a, b), shift) for b in features] for a in features]
        p, c, s = (
            np.asarray([[self.vec(k, a) for a in row] for row in pairs])
            if k in self.channels else np.zeros((len(features), len(features), self.nvars))
            for k in ("pq", "cos", "sin")
        )
        re = np.concatenate((np.concatenate((p, c), axis=1), np.concatenate((c, p), axis=1)))
        if self.real_only:
            self.gram.append(re)
            return
        zero = np.zeros_like(s)
        im = np.concatenate((np.concatenate((zero, s), axis=1), np.concatenate((-s, zero), axis=1)))
        self.gram.append(np.concatenate((np.concatenate((re, -im), axis=1),
                                         np.concatenate((im, re), axis=1))))

    def ward(self, powers, degree):
        model = self.model
        constant = (model.dimension*model.rank + model.degree + degree)/model.n**2

        def dilation(channel):
            result = constant*self.vec(channel, powers)
            for k, factor in (
                ("y", 4.0),
                ("e", model.split*model.mass_diagonal[0].real),
                ("i", (model.dimension-model.split)*model.mass_diagonal[-1].real),
            ):
                result -= factor*self.scale[k]*self.vec(channel, plus(powers, self.axes[k]))
            return result

        cosine = dilation("cos")
        sine = None
        if not self.real_only:
            shifted = plus(powers, self.axes["z"])
            cosine += 4*self.scale["z"]*self.vec("sin", shifted)
            sine = dilation("sin") - 4*self.scale["z"]*self.vec("cos", shifted)
        return dilation("pq"), cosine, sine

    def solve(self, objective, normalization, use_ward, maximize=False):
        eq = [*self.rows_eq, normalization]
        rhs = [*self.rhs_eq, 1]
        for pq, cosine, sine in self.raw_ward.values():
            eq.append(pq)
            rhs.append(0)
            if use_ward:
                eq.append(cosine)
                rhs.append(0)
                if sine is not None:
                    eq.append(sine)
                    rhs.append(0)
        # Exclude exact duplicates from symmetry-projected Ward rows.
        full_eq = np.column_stack((np.asarray(eq), np.asarray(rhs)))
        _, indexes = np.unique(full_eq, axis=0, return_index=True)
        eq = np.asarray(eq)[indexes]
        rhs = np.asarray(rhs)[indexes]
        le = np.asarray(self.rows_le)
        le_rhs = np.asarray(self.rhs_le)
        linear = [eq, le]
        right = [rhs, le_rhs]
        cones = [clarabel.ZeroConeT(len(eq)), clarabel.NonnegativeConeT(len(le))]
        for tensor in self.gram:
            n = len(tensor)
            rows = np.asarray([
                (-1 if a == b else -np.sqrt(2))*tensor[a, b]
                for b in range(n) for a in range(b+1)
            ])
            linear.append(rows)
            right.append(np.zeros(len(rows)))
            cones.append(clarabel.PSDTriangleConeT(n))
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.max_iter = 150
        settings.max_threads = 2
        solution = clarabel.DefaultSolver(
            sparse.csc_matrix((self.nvars, self.nvars)), objective*(-1 if maximize else 1),
            sparse.csc_matrix(np.vstack(linear)), np.concatenate(right), cones, settings,
        ).solve()
        record = {"status": str(solution.status), "value": None}
        if solution.status not in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved):
            return record
        x = np.asarray(solution.x)
        eq_res = float(np.max(abs(eq@x-rhs)))
        le_res = max(0.0, float(np.max(le@x-le_rhs)))
        min_eig = min(float(np.linalg.eigvalsh(tensor@x)[0]) for tensor in self.gram)
        record.update(
            value=float(objective@x), equality_residual=eq_res, inequality_residual=le_res,
            min_gram_eigenvalue=min_eig,
            residual_check=bool(max(eq_res, le_res, -min_eig) < 5e-6),
        )
        return record

    def extent_bounds(self, channel, use_ward):
        ext = self.scale["e"] * self.vec(channel, self.axes["e"])
        internal = self.scale["i"] * self.vec(channel, self.axes["i"])
        lower_internal = self.solve(internal, self.base, use_ward)
        result = {"internal_lower": lower_internal, "ratio": None}
        if lower_internal.get("residual_check", False) and lower_internal["value"] > 1e-6:
            result["ratio"] = [self.solve(ext, internal, use_ward, maximize=sign)
                               for sign in (False, True)]
        return result


def bound_from_ensemble(model, obs, weights, blocks):
    rows = {}
    for level in (6, 8, 10):
        cone = PhaseMomentCone(model, obs, weights, blocks, level)
        phase_blind = cone.extent_bounds("pq", False)
        unconditioned_phase = cone.extent_bounds("cos", False)
        phase_ward = cone.extent_bounds("cos", True)
        c2 = plus(cone.axes["c"], cone.axes["c"])
        projected_susceptibility = cone.scale["c"]**2 * cone.vec("cos", c2)
        rows[str(level)] = {
            "phase_quenched": phase_blind, "joint_phase_lift": unconditioned_phase,
            "joint_phase_lift_and_full_wards": phase_ward,
            "projected_cs045_second_moment": [
                cone.solve(projected_susceptibility, cone.base, True, maximize=sign)
                for sign in (False, True)
            ],
            "phase_reference_angle": cone.orientation,
            "moments_per_channel": len(cone.monomials),
            "wards_per_channel": len(cone.raw_ward),
        }
    return rows
