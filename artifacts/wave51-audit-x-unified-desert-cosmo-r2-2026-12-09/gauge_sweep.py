"""Independent two-loop gauge diagnostic with one-loop third-family running.

The numerical shooting uses the stated input matching and tree-level step
thresholds. This is a gauge-sector cross-check, with only SM Yukawa traces in
the two-loop gauge beta function. No scalar trajectory is inferred from it.
"""
from functools import lru_cache
from itertools import product
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

LOOP = 16 * math.pi**2
CA = np.array([0, 2, 3])
MZ = 91.1876
SM = [
    (3, 2, 3, 1 / 6, False), (3, 1, 3, 2 / 3, False), (3, 1, 3, 1 / 3, False),
    (3, 2, 1, 1 / 2, False), (3, 1, 1, 1, False), (1, 2, 1, 1 / 2, True),
]
# Multiplicity is the number of multiplets. The Dynkin index accounts for
# spectator weak and color states. Vectorlike pairs contribute two Weyl fields.
D = (4, 1, 3, 1 / 3, False)
Q = (4, 2, 3, 1 / 6, False)
PHI = (1, 2, 1, 1 / 2, True)


@lru_cache(maxsize=None)
def coefficients(extra):
    b = -11 / 3 * CA
    matrix = np.diag(-34 / 3 * CA**2)
    for copies, weak, color, hypercharge, scalar in SM + list(extra):
        casimir = np.array([3 / 5 * hypercharge**2, 3 / 4 if weak == 2 else 0,
                            4 / 3 if color == 3 else 0])
        dynkin = copies * weak * color * casimir / [1, 3, 8]
        b += dynkin * (1 / 3 if scalar else 2 / 3)
        matrix += (4 if scalar else 2) * np.outer(dynkin, casimir)
        matrix += np.diag(dynkin * CA * (2 / 3 if scalar else 10 / 3))
    return b, matrix


CHARGES = np.array([[17 / 10, 1 / 2, 3 / 2], [3 / 2, 3 / 2, 1 / 2], [2, 2, 0]])


def integrate(start, end, state, extra):
    b, matrix = coefficients(extra)

    def beta(_, v):
        a = v[:3] ** 2
        u, d, e = v[3:] ** 2
        g1, g2, g3 = a
        gauge = v[:3] ** 3 * (b + (matrix @ a - CHARGES @ [u, d, e]) / LOOP)
        trace = 3 * (u + d) + e
        yukawa = v[3:] * np.array([
            trace + 1.5 * (u - d) - 17 / 20 * g1 - 9 / 4 * g2 - 8 * g3,
            trace + 1.5 * (d - u) - 1 / 4 * g1 - 9 / 4 * g2 - 8 * g3,
            trace + 1.5 * e - 9 / 4 * (g1 + g2),
        ])
        return np.concatenate([gauge, yukawa]) / LOOP

    sol = solve_ivp(beta, (start, end), state, method="DOP853", rtol=4e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def solve_box(job):
    point, ratio = job
    kt, ks, _kh = point
    mt = 172.57 + 0.29 * kt
    das = (0.1180 + 0.0009 * ks - 0.1184) / 0.0007
    gy = math.sqrt(4 * math.pi / (127.95 * (1 - 0.23122)) * 5 / 3)
    gw = math.sqrt(4 * math.pi / (127.95 * 0.23122))
    y0 = [0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das, 0.0156, 0.01]
    strong = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    lower = math.log(mt)

    def match(g):
        return integrate(lower, math.log(MZ), [*g, strong, *y0], ())[:2] - [gy, gw]

    ew = root(match, [gy, gw])
    if not ew.success:
        raise RuntimeError(ew.message)

    def mismatch(scales):
        ld, lu = scales
        thresholds = [(ld, D), (ld + math.log(ratio), Q), (math.log(4e10), PHI),
                      (math.log(1.6e11), PHI)]
        state, start, extra = [*ew.x, strong, *y0], lower, ()
        for stop, field in thresholds:
            if stop < start:
                raise ValueError("threshold outside expected branch")
            if stop > start:
                state = integrate(start, stop, state, extra)
            start, extra = stop, (*extra, field)
        state = integrate(start, lu, state, extra)
        inverse = 4 * math.pi / state[:3] ** 2
        return inverse[:2] - inverse[2], inverse[2]

    result = root(lambda x: mismatch(x)[0], [math.log(6.1e8), math.log(1.8e16)],
                  tol=1e-9)
    spread, inv_alpha = mismatch(result.x)
    if not result.success or max(abs(spread)) > 1e-8:
        raise RuntimeError(result.message)
    md, mu = map(math.exp, result.x)
    alpha = 1 / inv_alpha
    yp = math.sqrt(2) * md / 1.9016e11
    floor = 1e16 * (2.4 * (alpha / 0.04)**2)**0.25
    return {"offsets": point, "M_U": mu, "M_D": md, "M_Q": md * ratio,
            "alpha_U": alpha, "proton_proxy_floor": floor,
            "y_PQ_at_matching": yp, "max_inverse_alpha_difference": float(max(abs(spread)))}


def grid(extent, ratio):
    return [(point, ratio) for point in product(range(-extent, extent + 1), repeat=3)]
