"""Least-action E3 instanton bounds for a required charge (route B1, decisions M003).

For a required charge q (Dynkin a4,a5,a6) and a Kahler point t:
  * UB (conditional): ILP over non-negative integer combinations of the nine toric divisors
    restricted to B with total charge q, minimizing tau = (1/2) J^2 . D . B. The optimum is
    found by scipy/HiGHS and then verified exactly (charge and tau recomputed in Fractions).
    It is an upper bound on the least action only if that divisor carries an E3 with the right
    zero modes (not checked).
  * LB (rigorous for any effective divisor with that charge): exact LP over the outer cone
    {D : D . N_a . N_b . B >= 0 for the nef generators N of X}, by vertex enumeration in
    Fractions (cross-checked with scipy linprog).
Both signs of q are evaluated (the overall sign convention of the instanton charge is not
fixed by the paper's data); the minimum over signs is the conservative value.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

import flux as fx
import geometry as geo
import lattice as lt


def generators(coset_flux):
    return lt.lattice_generators(fx.flux_matrix(**coset_flux))


def charge_of_class(gens, d):
    return tuple(sum(Fr(d[k]) * gens[k][i] for k in range(5)) for i in range(3))


def tau_coeffs(t):
    """tau(D) = sum_k d_k tau_k with tau_k = (1/2) J^2 . e_k . B (exact)."""
    J = geo.kahler_class(t)
    return [Fr(1, 2) * geo.int4(J, J, geo.e(k), geo.B_CLASS) for k in range(5)]


def outer_cone_rows():
    rows = []
    for a, b in itertools.combinations_with_replacement(range(5), 2):
        rows.append([geo.int4(geo.e(k), geo.KAHLER_GENS[a], geo.KAHLER_GENS[b], geo.B_CLASS) for k in range(5)])
    return rows


OUTER = outer_cone_rows()


def solve_exact(A, b):
    """Solve square Fraction system; None if singular."""
    n = len(A)
    M = [list(map(Fr, A[i])) + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def lp_lower_bound(gens, q, t):
    """Exact min tau(D) over the outer cone with charge(D) = q (vertex enumeration)."""
    tc = tau_coeffs(t)
    G = [[gens[k][i] for k in range(5)] for i in range(3)]
    best = None
    best_d = None
    for i, j in itertools.combinations(range(len(OUTER)), 2):
        A = G + [OUTER[i], OUTER[j]]
        d = solve_exact(A, list(q) + [0, 0])
        if d is None:
            continue
        if all(sum(r[k] * d[k] for k in range(5)) >= 0 for r in OUTER):
            v = sum(tc[k] * d[k] for k in range(5))
            if best is None or v < best:
                best, best_d = v, d
    # numeric cross-check (also detects an empty feasible set)
    res = linprog([float(x) for x in tc], A_ub=-np.array([[float(x) for x in r] for r in OUTER]),
                  b_ub=np.zeros(len(OUTER)), A_eq=np.array([[float(x) for x in r] for r in G]),
                  b_eq=np.array([float(x) for x in q]), bounds=[(None, None)] * 5, method="highs")
    if res.status == 2:
        assert best is None
        return None, None, "infeasible"
    assert res.status == 0, res.message
    assert best is not None and abs(float(best) - res.fun) <= 1e-7 * max(1.0, abs(res.fun)), (best, res.fun)
    return best, best_d, "ok"


def ilp_upper_bound(gens, q, t, require_meet_sigma=False):
    """Exact-verified min tau over m in Z>=0^9 with sum m_r charge(D_r) = q."""
    tc = tau_coeffs(t)
    rays = sorted(geo.RAYS)
    ch = [charge_of_class(gens, geo.CLASS[r]) for r in rays]
    tau_r = [sum(tc[k] * geo.CLASS[r][k] for k in range(5)) for r in rays]
    meets = [any(geo.int4(geo.B_CLASS, geo.SIGMA_A, geo.CLASS[r], geo.e(k)) != 0 for k in range(5)) for r in rays]
    A = np.array([[float(ch[j][i]) for j in range(9)] for i in range(3)])
    c = np.array([float(x) for x in tau_r])
    best = None
    forced = [None]
    if require_meet_sigma:
        forced = [j for j in range(9) if meets[j]]
    for fj in forced:
        lb = np.zeros(9)
        if fj is not None:
            lb[fj] = 1
        res = milp(c, constraints=[LinearConstraint(A, [float(x) for x in q], [float(x) for x in q])],
                   integrality=np.ones(9), bounds=Bounds(lb, np.full(9, 200.0)),
                   options={"disp": False, "time_limit": 30})
        if res.status != 0 or res.x is None:
            continue
        m = [int(round(x)) for x in res.x]
        tot_ch = tuple(sum(m[j] * ch[j][i] for j in range(9)) for i in range(3))
        assert tot_ch == tuple(Fr(x) for x in q), (tot_ch, q)
        v = sum(m[j] * tau_r[j] for j in range(9))
        if best is None or v < best[0]:
            best = (v, {rays[j]: m[j] for j in range(9) if m[j]})
    return best


def least_action(gens, q, t):
    """Both signs; returns dict with exact tau values (ILP UB, LP LB) at the given t."""
    out = {}
    for sgn in (1, -1):
        qq = tuple(sgn * x for x in q)
        lb, d, st = lp_lower_bound(gens, qq, t)
        ub = ilp_upper_bound(gens, qq, t)
        out[sgn] = {"lb_tau": lb, "lb_status": st, "ub_tau": ub[0] if ub else None,
                    "ub_divisor": ub[1] if ub else None}
    return out


def neutral_meeting_sigma(gens, t):
    """Least tau of an effective toric combination with zero charge that meets Sigma (UB)."""
    return ilp_upper_bound(gens, (0, 0, 0), t, require_meet_sigma=True)


# dP6 embedding of the restricted classes (basis h, x1..x6; form diag(1,-1,...,-1)):
# F_sigma -> 2h - sum x_i, F_E1 -> x1, F_E2 -> x2, F_F -> h - x1 - x2, sigma_A -> -(4 F_sigma + 3 F_E1).
DP6 = {0: (2, -1, -1, -1, -1, -1, -1), 1: (0, 1, 0, 0, 0, 0, 0), 2: (0, 0, 1, 0, 0, 0, 0),
       3: (1, -1, -1, 0, 0, 0, 0)}
DP6[4] = tuple(-4 * a - 3 * b for a, b in zip(DP6[0], DP6[1]))
K_DP6 = (-3, 1, 1, 1, 1, 1, 1)


def dp6_dot(a, b):
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


def dp6_check():
    """The embedding reproduces the Gram matrix M, the K_Sigma pairings and C_rem = x3 - x4."""
    M = geo.gram_sigma()
    for i in range(4):
        for j in range(4):
            assert dp6_dot(DP6[i], DP6[j]) == M[i][j]
    kp = geo.k_sigma_pairings()[0]
    assert [dp6_dot(DP6[i], K_DP6) for i in range(4)] == [int(x) for x in kp]
    crem = (0, 0, 0, 1, -1, 0, 0)
    assert all(dp6_dot(DP6[i], crem) == 0 for i in range(5)) and dp6_dot(crem, crem) == -2
    assert dp6_dot(crem, K_DP6) == 0
    # sigma_A restriction agrees with the ring: sigma_A.sigma_A.B.D = (N_Sigma . D)
    for i in range(4):
        assert dp6_dot(DP6[4], DP6[i]) == geo.int4(geo.SIGMA_A, geo.SIGMA_A, geo.B_CLASS, geo.e(i))
    return True


def dp6_lines():
    """The 27 lines of dP6: x_i, h - x_i - x_j, 2h - sum_{k != i} x_k."""
    lines = []
    for i in range(6):
        v = [0] * 7
        v[1 + i] = 1
        lines.append(tuple(v))
    for i, j in itertools.combinations(range(6), 2):
        v = [1] + [0] * 6
        v[1 + i] = -1
        v[1 + j] = -1
        lines.append(tuple(v))
    for i in range(6):
        v = [2] + [-1] * 6
        v[1 + i] = 0
        lines.append(tuple(v))
    for l in lines:
        assert dp6_dot(l, l) == -1 and dp6_dot(l, K_DP6) == -1
    assert len(lines) == 27
    return lines


def j_on_sigma(t):
    J = geo.kahler_class(t)
    return tuple(sum(J[k] * DP6[k][c] for k in range(5)) for c in range(7))


def min_line_volume(t):
    j = j_on_sigma(t)
    return min(dp6_dot(j, l) for l in dp6_lines())


def neutral_lower_bound(gens, t):
    """Exact LP: min tau(D) with charge 0, D in the outer cone and D.Sigma.J >= min line volume.

    Valid for an effective divisor that meets Sigma without containing it: D|Sigma is then a
    nonzero effective integral curve, whose J-volume is at least the least line volume of dP6
    (-K_Sigma ample, -K.C >= 1, every Mori generator is a line with -K.l = 1).
    """
    tc = tau_coeffs(t)
    G = [[gens[k][i] for k in range(5)] for i in range(3)]
    lmin = min_line_volume(t)
    J = geo.kahler_class(t)
    srow = [geo.int4(geo.e(k), geo.SIGMA_A, geo.B_CLASS, J) for k in range(5)]
    ineq = [(r, Fr(0)) for r in OUTER] + [(srow, lmin)]
    best = None
    for i, j in itertools.combinations(range(len(ineq)), 2):
        A = G + [ineq[i][0], ineq[j][0]]
        d = solve_exact(A, [0, 0, 0, ineq[i][1], ineq[j][1]])
        if d is None:
            continue
        if all(sum(r[k] * d[k] for k in range(5)) >= c for r, c in ineq):
            v = sum(tc[k] * d[k] for k in range(5))
            if best is None or v < best:
                best = v
    res = linprog([float(x) for x in tc], A_ub=-np.array([[float(x) for x in r] for r, _ in ineq]),
                  b_ub=-np.array([float(c) for _, c in ineq]), A_eq=np.array([[float(x) for x in r] for r in G]),
                  b_eq=np.zeros(3), bounds=[(None, None)] * 5, method="highs")
    if res.status == 2:
        return None
    assert res.status == 0 and best is not None and abs(float(best) - res.fun) <= 1e-7 * max(1, abs(res.fun))
    return best


if __name__ == "__main__":
    import moduli as md
    g = generators(fx.P0)
    t = md.t_point(md.U_HAT["P0"], Fr(1, 2))
    for name, q in (("RPV.S1S2", (-1, 3, 0)), ("mu", (0, 1, 0))):
        r = least_action(g, q, t)
        print(name, {s: (str(v["lb_tau"]), str(v["ub_tau"]), v["ub_divisor"]) for s, v in r.items()})
    print("neutral", neutral_meeting_sigma(g, t))
    print("tau_sigma", geo.volumes(t)[0])
