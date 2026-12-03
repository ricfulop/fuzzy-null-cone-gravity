"""Real relative-moduli integration in the normalization of Komatsu et al. v2."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import erfc, exp, factorial, pi, prod, sqrt
from time import process_time

import numpy as np
from scipy.integrate import cubature
from scipy.special import roots_legendre

OMEGAS = (2.0, 4.2, 8.0)
CPU_CAP = 7200


def partitions(total, minimum=1):
    if total == 0:
        yield ()
    for size in range(minimum, total + 1):
        for tail in partitions(total - size, size):
            yield (size, *tail)


def spins(a, b):
    """Twice the spin J in V_a ⊗ V_b."""
    return range(abs(a - b), a + b - 1, 2)


def base(n):
    return (2 * pi) ** (((10 * n + 11) * (n - 1)) / 2) / (
        sqrt(n) * prod(factorial(k) for k in range(1, n))
    )


def u1(omega):
    return 2**14 * pi**5 / (3 * sqrt(3) * omega**2)


def symmetry(sizes):
    return prod(factorial(count) for count in Counter(sizes).values())


def trace_spin_squared(sizes):
    return sum(a**3 - a for a in sizes) / 12


def coefficient(sizes, omega):
    """Partition coefficient in Z/base(N), with x=8(m_i-m_last)."""
    self_factors = prod(
        prod(((3 * j + 2) / (3 * j + 1)) ** 3 for j in range(1, a)) / a
        for a in sizes
    )
    classical = exp(9 * omega**4 * sum(a**3 - a for a in sizes) / 2**15)
    return classical * self_factors / symmetry(sizes) * (4 / (3 * pi)) ** (len(sizes) - 1)


def pair(x2, a, b):
    value = np.ones_like(x2)
    for twice_j in spins(a, b):
        j3 = 1.5 * twice_j
        value *= ((x2 + (j3 + 2)**2) / (x2 + (j3 + 1)**2))**3
        value *= (x2 + j3**2) / (x2 + (j3 + 3)**2)
    return value


class BudgetReached(Exception):
    pass


class OrderedIntegral:
    """Unnormalized [Z, ∫Q] with Q = sum_i w_i (x_i-x_com)^2."""
    def __init__(self, sizes, omega, deadline):
        self.sizes = sizes
        self.omega = omega
        self.dim = len(sizes) - 1
        self.alpha = 3 * omega**4 / 2**13
        self.deadline = deadline
        n = sum(sizes)
        self.pairs = [(i, j, sizes[i], sizes[j], sizes[i]*sizes[j]/n)
                      for i, j in combinations(range(len(sizes)), 2)]
        self.q = np.array([s * (n - s) / n for s in np.cumsum(sizes)[:-1]])

    def __call__(self, points):
        if process_time() >= self.deadline:
            raise BudgetReached
        relative = np.empty((len(points), len(self.sizes)))
        relative[:, 0] = 0
        relative[:, 1:] = np.cumsum(points, axis=1)
        gaussian_q = np.zeros(len(points))
        loop = np.ones(len(points))
        for i, j, a, b, w in self.pairs:
            x2 = (relative[:, j] - relative[:, i])**2
            gaussian_q += w * x2
            loop *= pair(x2, a, b)
        value = loop * np.exp(-self.alpha * gaussian_q)
        return np.column_stack((value, value * gaussian_q))

    def tail_bound(self, radius):
        # Q ≥ ∑q_j g_j² and Q exp(-alpha Q) ≤ 2/(e alpha) exp(-alpha Q/2).
        max_loop = prod(
            prod(((1.5*k + 2)/(1.5*k + 1))**6 for k in spins(a, b))
            for _, _, a, b, _ in self.pairs
        )
        return np.array([
            max_loop * self.dim * erfc(radius * sqrt(fraction))
            * prod(sqrt(pi / (self.alpha * fraction * q))/2 for q in self.q) * prefactor
            for fraction, prefactor in [(1, 1), (0.5, 2 / (exp(1)*self.alpha))]
        ])


@lru_cache
def panels(end, order):
    edges = [0.0] + [2.0**k for k in range(-2, 16) if 2.0**k < end] + [end]
    widths = np.diff(edges) / 2
    centers = (np.array(edges[1:]) + edges[:-1]) / 2
    nodes, weights = roots_legendre(order)
    points = (centers[:, None] + widths[:, None] * nodes).ravel()
    return points, (widths[:, None] * weights).ravel()


def gauss(integrand, order, radius):
    axes = [panels(float(end), order) for end in
            radius / np.sqrt(integrand.alpha * integrand.q)]
    dim = integrand.dim
    # Process slabs to bound memory at N=4.
    points = [axis[0] for axis in axes]
    weights = [axis[1] for axis in axes]
    plane = np.asarray(list(product(*points[1:]))).reshape(-1, dim-1) if dim > 1 else np.empty((1, 0))
    wplane = np.prod(np.asarray(list(product(*weights[1:]))), axis=1) if dim > 1 else np.ones(1)
    total = np.zeros(2)
    for start in range(0, len(points[0]), 8):
        lead = points[0][start:start+8]
        block = np.column_stack((np.repeat(lead, len(plane)), np.tile(plane, (len(lead), 1))))
        w = np.repeat(weights[0][start:start+8], len(plane)) * np.tile(wplane, len(lead))
        total += (integrand(block) * w[:, None]).sum(axis=0)
    return total


def adaptive(integrand, rtol):
    scale = np.minimum(1 / np.sqrt(integrand.alpha * integrand.q), 8)
    def mapped(unit):
        remainder = 1 - unit
        gaps = scale * unit / remainder
        jacobian = np.prod(scale / remainder**2, axis=1)
        return integrand(gaps) * jacobian[:, None]

    dim = integrand.dim
    result = cubature(mapped, np.zeros(dim), np.ones(dim),
                      rule="genz-malik" if dim > 1 else "gk21",
                      rtol=rtol, atol=1e-11, max_subdivisions=24000, workers=1)
    return result.estimate, result.error, result.status, result.subdivisions


def sector(sizes, omega, deadline, orders=(8, 12, 16), rtol=1e-5):
    start = process_time()
    coefficient_with_units = base(sum(sizes)) * coefficient(sizes, omega)
    spin = (3*omega/8)**2 * trace_spin_squared(sizes)
    mod = omega**2 / 64
    same_size_permutations = symmetry(sizes)
    # Orderings come in reflection pairs. Enumerate both, evaluate one.
    orderings = sorted(set(permutations(sizes)))
    accum = {name: np.zeros(2) for name in
             ("gauss", "refinement", "tail", "adaptive", "embedded")}
    diagnostics = []
    if len(sizes) == 1:
        accum["gauss"][0] = accum["adaptive"][0] = 1
    else:
        for ordering in orderings:
            if ordering > ordering[::-1]:
                continue
            ordered = OrderedIntegral(ordering, omega, deadline)
            reflection = 1 if ordering == ordering[::-1] else 2
            multiplicity = same_size_permutations * reflection
            g0, g1, g2 = (gauss(ordered, order, 14) for order in orders)
            estimate, error, status, subdivisions = adaptive(ordered, rtol)
            accum["gauss"] += multiplicity * g2
            accum["refinement"] += multiplicity * np.maximum(abs(g2-g1), abs(g1-g0))
            accum["tail"] += multiplicity * ordered.tail_bound(14)
            accum["adaptive"] += multiplicity * estimate
            accum["embedded"] += multiplicity * error
            diagnostics.append(dict(ordering=ordering, multiplicity=multiplicity, status=status,
                                    subdivisions=subdivisions, gauss_grid_estimates=[g0.tolist(), g1.tolist(), g2.tolist()],
                                    adaptive_estimate=estimate.tolist(), embedded_error=error.tolist()))
    data = {}
    for name, error in (("gauss", accum["refinement"] + accum["tail"]),
                        ("adaptive", accum["embedded"])):
        z, q = accum[name] * coefficient_with_units
        # Give ordered sums and the analytic sectors a binary64 rounding allowance.
        ez, eq = error * coefficient_with_units + 64*np.finfo(float).eps*np.abs([z, q])
        data[name] = dict(Z=z, Q_weighted=q, numerator=spin*z-mod*q,
                          moment=spin-mod*q/z, Z_error=ez, Q_weighted_error=eq,
                          numerator_error=spin*ez+mod*eq)
    return dict(partition=sizes, omega=omega, methods=data, cubature=diagnostics,
                gauss_tail=(coefficient_with_units*accum["tail"]).tolist(),
                cpu_seconds=process_time()-start)
