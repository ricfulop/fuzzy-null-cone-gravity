"""Probe 4: how small can the capped support of a smeared functional be, per unit g0 pairing?

By the symmetry lemma (support_x.py) every summable functional whose transfer weights
vanish near q = 0 has feasible interval [-N, N] with
    N(y) = int dx / (pi lambda x^3) sum_J (2J+1) |R_y(J, x)|.
A Wilson point c can be excluded only if |S_y + C_y . c| > N(y). This script
minimises N(y) over linear combinations of smeared 16C row types (cf3, cf5, f2)
with smooth weights on [a, 1/4], subject to unit bare g0 pairing.

The truncations x <= XMAX and J <= beta sqrt(x) remove nonnegative terms from N;
the x- and q-quadratures are Gauss-Legendre approximations, not bounds. The LP
optimum is therefore a NUMERICAL ESTIMATE (low-biased by the truncations) of the
minimum for this finite basis, checked for stability under refinement. It is not
a certificate; the certified floor is support_x.parseval_floor.
"""
from math import ceil, pi, sqrt

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, identity, vstack

from x21g_common import LAM, QA, QB, write_json


def rows_for_x(x, q, wq_list, jmax, kind):
    """Equal (even J) and opposite (J >= 4) rows for each basis weight at mass x."""
    z = 1 - 2 * q / x
    if kind == "cf3":
        ke, ko = 1 / x**2, 1 / (x * (x - q))
    elif kind == "cf5":
        ke, ko = 1 / x**4, 1 / (x * (x - q) ** 3)
    else:  # f2
        ke, ko = -1 / x, 1 / x + 0 * q
    W = np.array(wq_list)                      # (K, nq)
    We, Wo = W * ke, W * ko
    eq, op = [], []
    p0, p1 = np.ones_like(z), z.copy()
    eq.append(We @ p0)
    for n in range(1, jmax):
        p0, p1 = p1, ((2 * n + 1) * z * p1 - n * p0) / (n + 1)
        if (n + 1) % 2 == 0:
            eq.append(We @ p1)
    a, b = 0.0, 8.0
    j0, j1 = np.ones_like(z), (a - b) / 2 + (a + b + 2) / 2 * z
    op.append(Wo @ j0)
    if jmax >= 5:
        op.append(Wo @ j1)
    for n in range(1, jmax - 4):
        c = 2 * n + a + b
        d = 2 * (n + 1) * (n + a + b + 1) * c
        j2 = ((c + 1) * (a * a - b * b) + c * (c + 1) * (c + 2) * z) * j1 - 2 * (n + a) * (n + b) * (c + 2) * j0
        j0, j1 = j1, j2 / d
        op.append(Wo @ j1)
    je = np.arange(0, jmax + 1, 2)[:len(eq)]
    jo = np.arange(4, 4 + len(op))
    return np.array(eq), je, np.array(op), jo


BARE = {  # bare contact columns (g0, g2, g3, g4) as functions of q; f2 pairs to zero
    "cf3": lambda q: (np.ones_like(q), 2 * q**2, 0 * q, 4 * q**4),
    "cf5": lambda q: (0 * q, 2 + 0 * q, q, 12 * q**2),
    "f2": lambda q: (0 * q, 0 * q, 0 * q, 0 * q),
}


def build(kinds=("cf3",), degree=11, beta=48, xmax=64.0, nx=40, nq=400, target=0,
          a=float(QA), b=float(QB)):
    t, wt = np.polynomial.legendre.leggauss(nq)
    t, wt = (t + 1) / 2, wt / 2
    q = a + (b - a) * t
    bump = t**2 * (1 - t) ** 2
    cheb = [np.polynomial.chebyshev.chebval(2 * t - 1, [0] * i + [1]) for i in range(degree + 1)]
    basis = [bump * c * wt * (b - a) for c in cheb]          # weights incl. dq
    pairing = []
    for kind in kinds:
        col = BARE[kind](q)[target]
        pairing += [float((v * col).sum()) for v in basis]
    # x quadrature on [1, xmax] in log x
    u, wu = np.polynomial.legendre.leggauss(nx)
    lx = (u + 1) / 2 * np.log(xmax)
    xs, wx = np.exp(lx), wu / 2 * np.log(xmax) * np.exp(lx)
    blocks, weights = [], []
    for x, dx in zip(xs, wx):
        jmax = int(ceil(beta * sqrt(x)))
        per_kind_e, per_kind_o = [], []
        for kind in kinds:
            e, je, o, jo = rows_for_x(x, q, basis, jmax, kind)
            per_kind_e.append(e)
            per_kind_o.append(o)
        E = np.hstack(per_kind_e)
        O = np.hstack(per_kind_o)
        blocks.append(np.vstack([E, O]))
        weights.append(np.r_[(2 * je + 1), (2 * jo + 1)] * dx / (pi * float(LAM) * x**3))
    R = np.vstack(blocks)
    Wt = np.concatenate(weights)
    return R, Wt, np.array(pairing), basis


def solve(R, Wt, pairing):
    m, k = R.shape
    # variables: y (k, free), s (m, >= 0). minimise Wt . s ; s >= R y ; s >= -R y ; pairing . y = 1
    Rs = csr_matrix(R)
    I = identity(m, format="csr")
    A_ub = vstack([hstack([Rs, -I]), hstack([-Rs, -I])]).tocsr()
    b_ub = np.zeros(2 * m)
    A_eq = csr_matrix(np.r_[pairing, np.zeros(m)][None, :])
    c = np.r_[np.zeros(k), Wt]
    bounds = [(None, None)] * k + [(0, None)] * m
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0], bounds=bounds, method="highs")
    return res


def s3beta_value(R, Wt, basis_size, pairing):
    """N for the frozen S3-Beta22 weight in the same truncation (basis element 0 is the bump)."""
    y = np.zeros(R.shape[1])
    y[0] = 1.0 / pairing[0]
    return float(Wt @ np.abs(R @ y))


CONFIGS = {
    "base": {"degree": 11, "beta": 48, "xmax": 64.0, "nx": 40, "nq": 400},
    "refined": {"degree": 15, "beta": 64, "xmax": 128.0, "nx": 56, "nq": 500},
}


def one(label, kinds, target, cfg):
    R, Wt, pairing, basis = build(kinds, target=target, **cfg)
    res = solve(R, Wt, pairing)
    row = {"kinds": list(kinds), "pairing_target": ["g0", "g2", "g3", "g4"][target],
           "status": res.message, "N_min_per_unit_pairing": float(res.fun),
           "N_min_per_unit_pairing_times_lambda": float(res.fun) * float(LAM),
           "variables": int(R.shape[1]), "rows": int(R.shape[0])}
    if kinds == ("cf3",) and target == 0:
        row["S3Beta22_same_truncation"] = s3beta_value(R, Wt, len(basis), pairing)
    return row


def run():
    out = {"configs": CONFIGS, "results": {}}
    jobs = (("cf3_only_g0", ("cf3",), 0), ("cf3_cf5_f2_g0", ("cf3", "cf5", "f2"), 0),
            ("cf3_cf5_f2_g2", ("cf3", "cf5", "f2"), 1))
    for cname, cfg in CONFIGS.items():
        for label, kinds, target in jobs:
            out["results"][f"{label}_{cname}"] = one(label, kinds, target, cfg)
            print(label, cname, out["results"][f"{label}_{cname}"], flush=True)
    out["note"] = ("numerical estimate for a finite smooth basis (bump x Chebyshev); x<=xmax and "
                   "J<=beta sqrt(x) truncations are low-biased; quadratures are approximations")
    return out


if __name__ == "__main__":
    write_json("results/joint_lp.json", run())
