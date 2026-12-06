"""Planar Gaussian expansion, from exact Wick coefficients to refined PMS roots."""
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
import math
import warnings

import mpmath as mp
import numpy as np
from scipy.optimize import root

from verdict import DESIGN

GATE = DESIGN["gem"]

from planar import mask, polynomial


@dataclass(frozen=True)
class Ansatz:
    label: str
    dimension: int
    spatial: int
    groups: tuple[int, ...]
    form: tuple[tuple[int, int, int], ...]
    # Log-Pfaffian terms weight * log(sum_j(b_j * u_j**2)).
    fermion_log: tuple
    spin: int
    observable_groups: tuple[int, ...] = ()


def form(*triples):
    return tuple((mask(*(j-1 for j in t)), 0, 1) for t in triples)


ONE = (((1,), 4),)
TWO = (((2,), 4),)
ANSAETZE = (
    Ansatz("SO2_Kawai", 10, 2, (2, 2, 6), form((5,6,7), (8,9,10)), TWO, 16),
    Ansatz("SO3_Kawai", 10, 3, (3, 1, 6), form((5,6,7), (8,9,10)), TWO, 16),
    # A.51: the 3-form lives in the 4-dimensional space of pair sums.
    # Its SO(4) Hodge dual is a vector, so a rotation makes it decomposable.
    Ansatz("SO2_A51", 10, 2, (2, 8), form((3,4,5)), ONE, 16, (2, 3, 5)),
    # A.37 of 1108.1293, rotated within the degenerate 6-axis block.
    Ansatz("SO3_A37", 10, 3, (3, 6, 1), form((4,5,6)), ONE, 16, (3, 3, 3, 1)),
    # A.55, after aligning the two three-axis normals and pair-sum axis.
    # The three commuting 3-blades yield the absolute fermion eigenvalues
    # |2a+t|, |2a-t| and |t|, with the multiplicities in fermion_log.
    Ansatz("SO2_A55", 10, 2, (2, 6, 2),
           ((mask(2,3,8), 0, 1), (mask(4,5,8), 0, 1), (mask(6,7,8), 1, 1)),
           (((4, -1), 2), ((0, 1), 2)), 16, (2, 4, 2, 1, 1)),
    # A.57 covariance chart in canonical six-axis form.
    Ansatz("SO2_A57", 10, 2, (2, 6, 2),
           ((mask(2,3,4), 0, 1), (mask(5,6,7), 1, 1)),
           (((1, 1), 4),), 16, (2, 3, 3, 2)),
    Ansatz("SO4_Kawai", 10, 4, (4, 6), form((5,6,7), (8,9,10)), TWO, 16),
    Ansatz("SO5_Kawai", 10, 5, (5, 2, 3), form((8,9,10)), ONE, 16),
    Ansatz("SO6_Kawai", 10, 6, (6, 1, 3), form((8,9,10)), ONE, 16),
    Ansatz("SO7_Kawai", 10, 7, (7, 3), form((8,9,10)), ONE, 16),
)


@lru_cache(maxsize=None)
def coefficients(spec, observable=False):
    groups = spec.observable_groups if observable and spec.observable_groups else spec.groups
    axes = tuple(i for i, size in enumerate(groups) for _ in range(size))
    return tuple(polynomial(k, axes, spec.form, spec.spin, spec.dimension != 10)
                 for k in (1, 2, 3, 4))


def improved_terms(coeffs, order, insertion=False):
    for k, (poly, _) in enumerate(coeffs[:order], start=1):
        for exponents, c in poly.items():
            degree = sum(exponents) + insertion
            yield exponents, c * math.comb(degree + order-k, order-k)


class Potential:
    """Float64 potential for the search, directional probes and continuation."""

    def __init__(self, spec, order):
        powers = Counter()
        for monomial, coefficient in improved_terms(coefficients(spec), order):
            powers[monomial] += coefficient
        self.exponents = np.array(list(powers), dtype=float)
        self.weights = np.array(list(powers.values()), dtype=float)
        self.nb = len(spec.groups)
        self.constant = np.array([-size/2 for size in spec.groups])
        self.shapes = [(np.asarray(b, float), weight) for b, weight in spec.fermion_log]

    def chamber(self, x):
        u2 = np.exp(2*x[..., self.nb:])
        return np.stack([u2 @ b for b, _ in self.shapes], axis=-1)

    def gradient(self, x):
        if not np.isfinite(x).all() or np.max(abs(x)) > 13:
            return np.full(len(x), 1e100)
        g = (self.weights * np.exp(self.exponents @ x)) @ self.exponents
        g[:self.nb] += self.constant
        u2 = np.exp(2*x[self.nb:])
        for b, weight in self.shapes:
            term = b*u2
            total = term.sum()
            if abs(total) < 1e-15:
                return np.full(len(x), 1e100)
            g[self.nb:] += 2*weight*term/total
        return g

    def plateau(self, point):
        from itertools import product

        n = len(point)
        directions = np.vstack((np.eye(n), -np.eye(n), list(product((-1, 1), repeat=n))))
        step = GATE["radius_increment"]
        radii = np.arange(1, round(GATE["radius_max"]/step)+1) * step
        delta = radii[:, None, None] * directions[None, :, :]
        baseline = self.chamber(point)
        target = self.chamber(point + delta)
        same_chamber = np.all(target * baseline > 0, axis=-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            change = (np.expm1(delta @ self.exponents.T)
                      @ (self.weights * np.exp(self.exponents @ point)))
            change += delta[..., :self.nb] @ self.constant
            for i, (_, weight) in enumerate(self.shapes):
                change += weight*np.log(abs(target[..., i]/baseline[i]))
        envelope = np.maximum.accumulate(
            np.max(np.where(same_chamber, abs(change), np.inf), axis=1)
        )
        count = int(np.count_nonzero(envelope <= GATE["f_tolerance"]))
        index = round(GATE["width_min"]/step)-1
        deviation = float(envelope[index])
        return dict(
            radius=round(count*step, 3), directions=len(directions),
            max_abs_delta_at_min_radius=round(deviation, 10) if math.isfinite(deviation) else None,
        )


def follow(spec, start):
    """Track the order-3 stationary branch under the order-4 correction."""
    p3, p4 = Potential(spec, 3), Potential(spec, 4)
    point = np.array([math.log(float(x)) for x in start])
    origin = point.copy()
    chamber = np.sign(p3.chamber(point))
    steps = GATE["continuation_steps"]
    for j in range(1, steps+1):
        weight = j / steps

        def gradient(x):
            return (1-weight)*p3.gradient(x) + weight*p4.gradient(x)

        candidate = root(gradient, point, options={"maxfev": 150}).x
        if (not np.isfinite(candidate).all()
                or np.max(abs(candidate-point)) > GATE["continuation_max_step"]
                or np.max(abs(gradient(candidate))) > 1e-7
                or np.any(np.sign(p4.chamber(candidate)) != chamber)):
            return {"last_step": j-1, "steps": steps, "endpoint": None}
        point = candidate
    return {"last_step": steps, "steps": steps,
            "endpoint": [format(v, ".14g") for v in np.exp(point)],
            "log_covariance_shift": round(float(np.max(abs(point-origin))), 9)}


def solve(spec, order, inherited=()):
    coeffs = coefficients(spec)
    nb = len(spec.groups)
    terms = tuple(improved_terms(coeffs, order))
    constant = [-size / 2 for size in spec.groups]
    nvar = nb + len(spec.fermion_log[0][0])
    potential = Potential(spec, order)

    def float_gradient(x):
        return potential.gradient(x)

    def gradient(*x):
        g = [mp.mpf(v) for v in constant] + [mp.mpf(0)]*(nvar-nb)
        for p, c in terms:
            val = c.numerator * mp.exp(sum(e*v for e, v in zip(p, x))) / c.denominator
            for i, e in enumerate(p):
                g[i] += val*e
        for b, weight in spec.fermion_log:
            term = [v*mp.exp(2*r) for v, r in zip(b, x[nb:])]
            for i, v in enumerate(term):
                g[nb+i] += 2*weight * v / sum(term)
        return tuple(g)

    def free_energy(params, truncation):
        c0 = mp.mpf(3) * (1+mp.log(2)) if spec.dimension == 10 else mp.mpf(0)
        log_degrees = sum(constant) + spec.spin/2
        f = c0 - log_degrees + (sum(mp.mpf(1)/i for i in range(1, truncation+1))) * log_degrees
        f += sum(v*x for v, x in zip(constant, params))
        for b, weight in spec.fermion_log:
            f += weight * mp.log(abs(sum(a*mp.exp(2*x) for a, x in zip(b, params[nb:]))))
        for p, c in improved_terms(coeffs, truncation):
            f += c.numerator * mp.exp(sum(e*v for e, v in zip(p, params))) / c.denominator
        return f

    def at_solution(params):
        f = free_energy(params, order)
        x = tuple(mp.exp(v) for v in params)
        # Source derivatives in the rotated basis. Release accidental equal
        # trial masses before differentiating when the fermionic form splits
        # a trial mass block, then evaluate at the restricted PMS point.
        groups = spec.observable_groups or spec.groups
        boundaries = np.cumsum(spec.groups)
        starts = np.cumsum((0,) + groups[:-1])
        selectors = np.searchsorted(boundaries, starts, side="right")
        expanded = tuple(params[i] for i in selectors) + params[nb:]
        ext_x = tuple(mp.exp(v) for v in expanded)
        extents = [ext_x[i] * (order+1) for i in range(len(groups))]
        for p, c in improved_terms(coefficients(spec, True), order, insertion=True):
            term = c.numerator * mp.exp(sum(e*v for e, v in zip(p, expanded))) / c.denominator
            for i, size in enumerate(groups):
                extents[i] -= 2 * term * p[i]*ext_x[i]/size
        small = sum(a*v for a, v in zip(groups[1:], extents[1:])) / (spec.dimension-spec.spatial)
        ratio = mp.sqrt(extents[0] / small) if min(extents) > 0 else None
        max_residual = max(map(abs, gradient(*params)))

        def serial(v):
            return mp.nstr(v, 35) if v is not None else None

        return dict(f=serial(f), R_over_r=serial(ratio), R2=serial(extents[0]), r2=serial(small),
                    group_extents=[serial(v) for v in extents], group_sizes=groups, plateau=potential.plateau(np.array(params, dtype=float)),
                    physical_shape=bool(ratio is not None and extents[0] > max(extents[1:])),
                    strictly_extended=bool(ratio is not None and extents[0]-max(extents[1:]) > mp.mpf("1e-10")),
                    covariances=[serial(v) for v in x],
                    residual=serial(max_residual))

    rng = np.random.default_rng(26203+order)
    seeds = [np.full(nvar, a) for a in np.linspace(-2.5, 0, 11)]
    seeds += [rng.uniform(-2.7, .2, nvar) for _ in range(420)]
    seeds += [np.array([math.log(float(x)) for x in cov]) for cov in inherited]
    solutions = []
    working = []
    for seed in seeds:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*iteration is not making good progress.*")
            est = root(float_gradient, seed, options={"maxfev": 160})
        point = est.x
        if np.max(abs(point)) > 7 or np.linalg.norm(float_gradient(point), ord=np.inf) > 1e-7:
            continue
        if any(np.max(abs(point-other)) < 1e-4 for other in working):
            continue
        with mp.workdps(65):
            try:
                refined = tuple(mp.findroot(gradient, list(map(float, point)),
                                            tol=mp.mpf("1e-57"), maxsteps=50))
            except (ValueError, ZeroDivisionError):
                continue
            row = at_solution(refined)
            if mp.mpf(row["residual"]) > mp.mpf("1e-25"):
                continue
        working.append(point)
        solutions.append(row)
    solutions.sort(key=lambda row: float(row["f"]))
    return dict(label=spec.label, dimension=spec.dimension, spatial=spec.spatial,
                order=order, search_seeds=len(seeds), roots=solutions,
                status="REFINED_ROOTS" if solutions else "NO_ROOT_FOUND")


def exact_polynomials():
    payload = []
    for spec in ANSAETZE:
        for order, (terms, counts) in enumerate(coefficients(spec), start=1):
            payload.append(dict(label=spec.label, order=order, trial_groups=spec.groups,
                                form_bitmasks=spec.form, gaussian_log=spec.fermion_log,
                                fermionic_spin=spec.spin, dimension=spec.dimension,
                                planar_pairings=[[q, f, count] for (q, f), count in sorted(counts.items())],
                                terms=[[powers, str(value)] for powers, value in terms.items()]))
    return payload
