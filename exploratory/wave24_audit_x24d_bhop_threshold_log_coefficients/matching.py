"""Matching system sum_c v_c l_c - sum_s w_s x_s = t: own min-max solver and certificates.

Min-max demand.  With l_c in [0, L] and |x_s| <= W the reachable set is the zonotope
L*Z_v + Z_w, whose support function is h(y) = L sum_c max(0, y.v_c) + W sum_s |y.w_s|.
So L*(t) = max_y (y.t - W sum|y.w|) / sum max(0, y.v).  Numerator and denominator are
piecewise linear and homogeneous, so on each cone between breakpoints the ratio is a
linear-fractional function of one parameter and is monotone: the maximum sits on a
direction orthogonal to some column.  We evaluate exactly those finitely many directions
(no LP solver), and cross-check against scipy's HiGHS on an independently written LP.
"""
from fractions import Fraction as Q
from math import log, pi, sin

import numpy as np
from scipy.optimize import linprog

from common import dot
from equivariant import kernel, split_columns, spin10_data

LN10 = log(10)
Y_SEP = (Q(-1), Q(2, 5))
SPLIT_GUARD = Q(288, 125)          # rational upper bound for ln 10 used by X24C and 24D
ENVELOPE_LOWER = Q(89, 2)          # certified lower bound on y.t (F21; rechecked in envelope_bound)
GRID_BOX = ((Q(-57), Q(-42)), (Q(10), Q(16)))


def columns():
    data = spin10_data()
    cls = {k: tuple(v["v_minus3T"]) for k, v in data["classes"].items()}
    trip = tuple(data["triplet_column"])
    full = dict(cls)
    full["TrHu"] = trip
    full["TrHd"] = trip
    splits, _ = split_columns()
    return cls, full, [tuple(s) for s in splits]


def perp(v):
    return (-v[1], v[0])


def minmax_support(t, vcols, wcols, window=LN10):
    """Exact-direction evaluation of the min-max demand.  Returns (L*, argmax direction)."""
    dirs = []
    for v in list(vcols) + list(wcols):
        p = perp(v)
        if p[0] == 0 and p[1] == 0:
            continue
        dirs += [p, (-p[0], -p[1])]
    best, arg = -np.inf, None
    for y in dirs:
        y = (float(y[0]), float(y[1]))
        den = sum(max(0.0, y[0] * float(v[0]) + y[1] * float(v[1])) for v in vcols)
        num = y[0] * t[0] + y[1] * t[1] - window * sum(abs(y[0] * float(w[0]) + y[1] * float(w[1]))
                                                       for w in wcols)
        if den <= 0:
            if num > 1e-12:
                return np.inf, y
            continue
        if num / den > best:
            best, arg = num / den, y
    return max(best, 0.0), arg


def minmax_highs(t, vcols, wcols, window=LN10):
    """Independent LP: variables (l_1..l_n, x_1..x_m, L); minimize L."""
    n, m = len(vcols), len(wcols)
    c = np.zeros(n + m + 1)
    c[-1] = 1.0
    A_eq = np.zeros((2, n + m + 1))
    for j, v in enumerate(vcols):
        A_eq[:, j] = [float(v[0]), float(v[1])]
    for j, w in enumerate(wcols):
        A_eq[:, n + j] = [-float(w[0]), -float(w[1])]
    A_ub = np.zeros((n, n + m + 1))
    for j in range(n):
        A_ub[j, j] = 1.0
        A_ub[j, -1] = -1.0
    bounds = [(0, None)] * n + [(-window, window)] * m + [(0, None)]
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(n), A_eq=A_eq, b_eq=list(t), bounds=bounds,
                  method="highs")
    if res.status == 2:
        return np.inf, None
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun), [float(x) for x in res.x[:n]]


def pattern_demand(t, col, wcols, triplets=None, window=LN10):
    """Minimal common log l for a single column (pattern) plus optional free triplet logs."""
    vcols = [col] + ([] if triplets is None else list(triplets))
    n, m = len(vcols), len(wcols)
    c = np.zeros(n + m)
    c[0] = 1.0
    A_eq = np.zeros((2, n + m))
    for j, v in enumerate(vcols):
        A_eq[:, j] = [float(v[0]), float(v[1])]
    for j, w in enumerate(wcols):
        A_eq[:, n + j] = [-float(w[0]), -float(w[1])]
    bounds = [(0, None)] * n + [(-window, window)] * m
    res = linprog(c, A_eq=A_eq, b_eq=list(t), bounds=bounds, method="highs")
    if res.status == 2:
        return np.inf
    if not res.success:
        raise RuntimeError(res.message)
    return float(res.fun)


def exact_certificates():
    """Rational projections and bounds with y = (-1, 2/5)."""
    cls, full, splits = columns()
    proj = {k: dot(Y_SEP, v) for k, v in full.items()}
    split_abs = sum(abs(dot(Y_SEP, w)) for w in splits)
    split_support = SPLIT_GUARD * split_abs
    grid_lower = sum(min(a * lo, a * hi) for a, (lo, hi) in zip(Y_SEP, GRID_BOX))
    positive = sum(p for k, p in proj.items() if p > 0)
    uniform_cap = Q(241, 100)
    uniform_upper = split_support + uniform_cap * positive
    common = tuple(sum(cls[k][i] for k in cls) for i in range(2))
    common_proj = dot(Y_SEP, common)
    growth_cap = Q(2, 3)
    growth_upper = split_support + growth_cap * common_proj
    need = ENVELOPE_LOWER - split_support
    single = {k: (need / p if p > 0 else None) for k, p in proj.items() if k in cls}
    single["common"] = need / common_proj
    return {
        "projections": proj,
        "split_abs_sum": split_abs,
        "split_support": split_support,
        "grid_box_lower": grid_lower,
        "positive_projection_sum": positive,
        "uniform_cap": uniform_cap,
        "uniform_upper": uniform_upper,
        "uniform_margin_continuous": ENVELOPE_LOWER - uniform_upper,
        "uniform_margin_grid": grid_lower - uniform_upper,
        "common_column": common,
        "common_projection": common_proj,
        "adjoint_growth_cap": growth_cap,
        "adjoint_growth_upper": growth_upper,
        "adjoint_deficit": ENVELOPE_LOWER - growth_upper,
        "needed_after_splits": need,
        "single_pattern_min_log": single,
    }


def subgroups():
    """The six subgroups of Z3 x Z3 as sorted element tuples."""
    trivial = ((0, 0),)
    full = tuple(sorted((a, b) for a in range(3) for b in range(3)))
    cyclic = []
    for g in ((0, 1), (1, 0), (1, 1), (1, 2)):
        cyclic.append(tuple(sorted({((k * g[0]) % 3, (k * g[1]) % 3) for k in range(3)})))
    return [trivial] + cyclic + [full]


def pattern_lemma():
    """Light set of broken classes for a region whose cross-section holonomy is H:
    class c has an untwisted (light) tower iff H is inside ker(chi_c)."""
    data = spin10_data()
    kernels = {k: set(map(tuple, v["kernel"])) for k, v in data["classes"].items()}
    trip_kernel = set(map(tuple, data["triplet_kernel"]))
    cls, full, _ = columns()
    proj = {k: dot(Y_SEP, v) for k, v in cls.items()}
    rows = []
    for H in subgroups():
        light = sorted(k for k, ker in kernels.items() if set(H) <= ker)
        gapped = sorted(set(kernels) - set(light))
        rows.append({
            "H": [list(h) for h in H],
            "order": len(H),
            "light_classes": light,
            "triplets_light": set(H) <= trip_kernel,
            # Power-law vector towers: relative to the universal Spin(10) tower, gapped
            # classes act as negative logs; projection per unit tower weight:
            "vector_powerlaw_projection_per_unit": -sum(proj[k] for k in gapped),
        })
    sizes = sorted({len(r["light_classes"]) for r in rows})
    return {"rows": rows, "light_set_sizes": sizes,
            "max_vector_powerlaw_projection": max(r["vector_powerlaw_projection_per_unit"] for r in rows)}


def supply(kappa, g4, gs, d, order=3):
    """X24C flat shifted-lattice reference log: ln(kappa pi rho / sin(pi/order)),
    rho = (4 pi gs^2/g4^2)^(1/d)."""
    rho = (4 * pi * gs * gs / (g4 * g4)) ** (1 / d)
    return log(kappa * pi * rho / sin(pi / order))


def multi_arm_supply(kappa, volume, max_arms=60):
    """Best total log from n equal real-1D arms sharing the volume budget (log model)."""
    best = (-np.inf, 0)
    for n in range(1, max_arms + 1):
        val = n * log(kappa * pi * (volume / n) / sin(pi / 3))
        best = max(best, (val, n))
    return {"best_total_log": best[0], "arms": best[1], "arm_length": volume / best[1]}


if __name__ == "__main__":
    from running import target
    cls, full, splits = columns()
    t = target(1e11, 0.5, 0.118, 172.57)
    print(t, minmax_support(t, list(full.values()), splits), minmax_highs(t, list(full.values()), splits))
    print(exact_certificates())
    print(pattern_lemma())
