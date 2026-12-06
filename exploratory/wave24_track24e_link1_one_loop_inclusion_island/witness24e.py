"""L1-b: exact joint inner set for R1..R4 from capped equal-helicity densities.

Cells: even spins J in SPINS, mass intervals [lo, hi] in MASS_CELLS (x >= 1). On a cell the
density is theta * 2 (2J+1) / (pi_high lambda x^3), 0 <= theta <= 1, which never exceeds
the x^-3 cap 2(2J+1)/(pi lambda x^3) because pi < pi_high. Every other state carries zero
density. The row integral of a cell is an exact rational,
    v_f(J, cell) = (2(2J+1)/pi_high) sum_k (-1)^k C(J,k) C(J+k,k) <q^k>_f int_cell x^-(k+e_f+3) dx,
with e = 2 (cf3) or 4 (cf5), from P_J(1 - 2q/x) = sum_k (-1)^k C(J,k) C(J+k,k) (q/x)^k.
So lambda times the capped image contains the zonotope Z1 = { V theta : theta in [0,1]^K }.

Inner box B1 = prod_f [-r_f, r_f] is certified exactly: each of its 16 vertices p gets a
rational theta in [0,1]^K with V theta = p (HiGHS proposes a basis on [delta, 1-delta];
the basic coordinates are re-solved exactly). Since Z(lambda) = Z1/lambda grows as lambda
decreases, (1/lambda_hi) B1 lies in the capped image for every lambda <= lambda_hi.
"""
from math import comb
import sys
import time

import numpy as np
from scipy.optimize import linprog

import common24e as c

SPINS = tuple(range(0, 21, 2))
MASS_CELLS = tuple((c.Q(32 + i, 32), c.Q(33 + i, 32)) for i in range(32)) + \
    tuple((c.Q(2) + c.Q(i, 4), c.Q(2) + c.Q(i + 1, 4)) for i in range(8))
DELTA = c.Q(1, 10**6)


def row_coefficients(row, j):
    moment, a, b, _ = c.ROWS[row]
    e = 2 if moment == "cf3" else 4
    return [(k + e, (-1) ** k * comb(j, k) * comb(j + k, k) * c.beta_moment(k, a, b))
            for k in range(j + 1)]


def cell_value(row, j, lo, hi):
    total = c.Q(0)
    for power, coef in row_coefficients(row, j):
        n = power + 2  # int x^-(power+3) dx = (lo^-n - hi^-n)/n
        total += coef * (1 / lo**n - 1 / hi**n) / n
    return 2 * (2 * j + 1) * total / c.PI_HIGH


def cells():
    return [(j, lo, hi) for j in SPINS for lo, hi in MASS_CELLS]


def matrix():
    """Exact 4 x K matrix V (rows R1..R4), lambda-free."""
    cl = cells()
    return cl, [[cell_value(row, j, lo, hi) for j, lo, hi in cl] for row in c.ROW_IDS]


def _float(v):
    return np.array([[float(x) for x in row] for row in v])


def exact_theta(V, Vf, p):
    """Rational theta in [0,1]^K with V theta = p exactly, or None."""
    K = len(V[0])
    d = float(DELTA)
    res = linprog(np.zeros(K), A_eq=Vf, b_eq=np.array([float(x) for x in p]),
                  bounds=[(d, 1 - d)] * K, method="highs-ds")
    if res.status != 0:
        return None
    x = res.x
    basic = [i for i in range(K) if d + 1e-9 < x[i] < 1 - d - 1e-9]
    fixed = {i: (DELTA if x[i] <= 0.5 else 1 - DELTA) for i in range(K) if i not in basic}
    # complete to 4 independent columns
    order = sorted(range(K), key=lambda i: -min(x[i] - d, 1 - d - x[i]))
    for i in order:
        if len(basic) >= 4:
            break
        if i not in basic:
            trial = basic + [i]
            if np.linalg.matrix_rank(Vf[:, trial]) == len(trial):
                basic.append(i)
                fixed.pop(i)
    if len(basic) != 4:
        return None
    rhs = [p[f] - sum(V[f][i] * fixed[i] for i in fixed) for f in range(4)]
    sub = [[V[f][i] for i in basic] for f in range(4)]
    inv = c.mat_inv(sub)
    tb = [sum(inv[r][f] * rhs[f] for f in range(4)) for r in range(4)]
    theta = dict(fixed)
    theta.update(dict(zip(basic, tb)))
    if not all(0 <= theta[i] <= 1 for i in range(K)):
        return None
    if any(sum(V[f][i] * theta[i] for i in range(K)) != p[f] for f in range(4)):
        return None
    return theta


def max_scale(Vf, direction):
    """Largest tau with tau * direction in the float zonotope (LP)."""
    K = Vf.shape[1]
    A = np.hstack([Vf, -np.asarray(direction, float)[:, None]])
    obj = np.zeros(K + 1)
    obj[-1] = -1.0
    res = linprog(obj, A_eq=A, b_eq=np.zeros(4), bounds=[(0, 1)] * K + [(0, None)], method="highs")
    return float(res.x[-1]) if res.status == 0 else 0.0


def vertices(r):
    out = []
    for m in range(16):
        out.append(tuple((1 if (m >> f) & 1 else -1) * r[f] for f in range(4)))
    return out


def certify_box(V, Vf, r):
    certs = []
    for p in vertices(r):
        th = exact_theta(V, Vf, p)
        if th is None:
            return None
        certs.append({"vertex": [c.fstr(v) for v in p],
                      "theta_hi_cells": sorted(i for i, v in th.items() if v == 1 - DELTA),
                      "theta_basic": {str(i): c.fstr(v) for i, v in th.items()
                                      if v not in (DELTA, 1 - DELTA)}})
    return certs


def theta_from_cert(cert, K):
    th = {i: DELTA for i in range(K)}
    for i in cert["theta_hi_cells"]:
        th[i] = 1 - DELTA
    for i, v in cert["theta_basic"].items():
        th[int(i)] = c.Q(v)
    return th


def verify_box(V, certs, r):
    """Exact replay: every vertex of B1 equals V theta with theta in [0,1]^K."""
    K = len(V[0])
    want = set(vertices(r))
    got = set()
    for cert in certs:
        p = tuple(c.Q(v) for v in cert["vertex"])
        th = theta_from_cert(cert, K)
        if not all(0 <= th[i] <= 1 for i in range(K)):
            return False
        if any(sum(V[f][i] * th[i] for i in range(K) if V[f][i]) != p[f] for f in range(4)):
            return False
        got.add(p)
    return got == want


def run(log=sys.stderr):
    c.wait_for_load(log=log)
    t0 = time.process_time()
    cl, V = matrix()
    Vf = _float(V)
    axis = []
    for f in range(4):
        e = [0.0] * 4
        e[f] = 1.0
        up = max_scale(Vf, e)
        e[f] = -1.0
        dn = max_scale(Vf, e)
        axis.append(min(up, dn))
    # shape: proportional to the single-axis reach; scale down until all 16 vertices are inside
    taus = [max_scale(Vf, [s * a for s, a in zip(v, axis)]) for v in vertices([1, 1, 1, 1])]
    tau = min(taus)
    r = None
    for frac in (c.Q(9, 10), c.Q(3, 4), c.Q(1, 2), c.Q(1, 4)):
        trial = [c.round_down(c.Q(tau) * frac * c.Q(a), 10**8) for a in axis]
        certs = certify_box(V, Vf, trial)
        if certs is not None:
            r = trial
            break
    if r is None:
        raise RuntimeError("no inner box certified")
    ok = verify_box(V, certs, r)
    out = {"spins": list(SPINS), "mass_cells": [[c.fstr(lo), c.fstr(hi)] for lo, hi in MASS_CELLS],
           "K": len(cl), "delta": c.fstr(DELTA), "pi_high": c.fstr(c.PI_HIGH),
           "axis_reach_float": axis, "tau_float": tau, "fraction_used": float(r[0] / (c.Q(tau) * c.Q(axis[0]))),
           "r": [c.fstr(v) for v in r], "r_float": [float(v) for v in r],
           "vertex_certificates": certs, "exact_replay": ok,
           "units": "lambda times row value; the inner box at lambda is B1/lambda_hi for lambda <= lambda_hi",
           "cpu_s": round(time.process_time() - t0, 1)}
    print("inner box r", [float(v) for v in r], "replay", ok, file=log, flush=True)
    return out


def load():
    data = c.read_json("certificates/inner_box.json")
    return [c.Q(v) for v in data["r"]]


if __name__ == "__main__":
    res = run()
    c.write_json("certificates/inner_box.json", res)
    print(res["r_float"], res["exact_replay"], res["cpu_s"])
