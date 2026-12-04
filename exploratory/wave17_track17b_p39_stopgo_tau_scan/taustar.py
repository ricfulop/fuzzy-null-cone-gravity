"""tau_*(B) = min { 1/2 Kbar.J^2 : J.C >= 1 for the curve set } on a smooth toric threefold.

Two curve sets are used:
  'mori'  : primitive generators of the extremal rays of the Mori cone (the brief's
            definition; on a smooth projective toric threefold every extremal ray is
            spanned by a wall curve, and wall curves are primitive since C.D_k = 1);
  'walls' : every torus-invariant curve class (the stricter, all-effective-curves
            variant: every effective curve is a non-negative INTEGER combination of
            torus-invariant curves, so J.C >= 1 on walls <=> J.C >= 1 on all curves).

Why the minimum sits at a vertex (proof used throughout).  For a generic K3 S in
|Kbar| (Kbar is nef and big and base-point free), q(J) = Kbar.J^2 = (J|_S)^2 is
the pull-back of the Lorentzian form of H^{1,1}(S).  Every feasible J is ample, so
r(J) = J|_S lies in the closed positive cone, where sqrt(q) is concave and
superadditive (reverse Cauchy-Schwarz).  The feasible set is P = conv(V) + Nef(B);
q(A + N) >= q(A) for A, N nef (all triple products of nef classes are >= 0), and
sqrt(q(sum l_i V_i)) >= sum l_i sqrt(q(V_i)) >= min_i sqrt(q(V_i)).  So
min_P q = min_V q.

Certificates:
  * exact vertex enumeration (double description in Fractions) for small problems;
  * upper bound: an exact rational feasible J (a vertex found by successive
    linearisation of q over P with exact reconstruction of the active set);
  * lower bound: a degree-2 Handelman/copositive certificate
        q(y) - 2 tau_LB = sum_i mu_i L_i(y) + sum_{i<=j} p_ij L_i(y) L_j(y),
    L_i(y) = c_i.y - 1, mu, p >= 0, verified exactly in Fractions.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from itertools import combinations_with_replacement

import numpy as np
from scipy.optimize import linprog

import linalg_q as lq
from toric3d import SmoothFan


# ----------------------------------------------------------------------------
# problem data
# ----------------------------------------------------------------------------
def problem_from_fan(fan: SmoothFan, want_mori=True):
    basis, T = fan.picard_basis()
    Q = fan.quadratic_form(basis)
    walls = fan.walls()
    classes = {}
    for tau, C in walls:
        cb = tuple(C[b] for b in basis)
        classes.setdefault(cb, []).append(tau)
    wall_classes = sorted(classes)
    kvec = fan.to_basis(fan.kbar_vec(), T)
    out = {"basis": basis, "T": T, "Q": Q, "wall_classes": wall_classes,
           "wall_taus": {c: classes[c] for c in wall_classes}, "kbar": kvec,
           "n_walls": len(walls)}
    if want_mori:
        out["mori"] = extreme_generators(wall_classes)
    return out


def _rationalize(v, den=10 ** 6):
    return [Fr(x).limit_denominator(den) for x in v]


def extreme_generators(classes):
    """Extreme rays among the given (distinct, primitive) integer vectors of a
    pointed cone.  Each verdict is certified exactly:
      redundant c: exact lambda >= 0 with sum lambda_j c_j = c (j != c);
      extreme   c: exact y with c_j.y >= 0 for j != c and c.y < 0."""
    cl = [list(c) for c in classes]
    m, n = len(cl), len(cl[0])
    A = np.array(cl, dtype=float)
    ext = []
    for i in range(m):
        others = [j for j in range(m) if j != i]
        if not others:
            ext.append(tuple(cl[i]))
            continue
        Ao = A[others].T  # n x (m-1)
        res = linprog(np.zeros(len(others)), A_eq=Ao, b_eq=A[i], bounds=[(0, None)] * len(others),
                      method="highs")
        if res.status == 0:
            supp = [others[k] for k, x in enumerate(res.x) if x > 1e-9]
            cols = [[cl[j][r] for j in supp] for r in range(n)]
            lam = lq.solve(cols, [Fr(x) for x in cl[i]])
            if lam is not None and all(x >= 0 for x in lam):
                continue  # certified redundant
            raise RuntimeError("could not certify redundancy")
        # separating functional: c_j.y >= 0 (j != i), c_i.y <= -1
        res2 = linprog(np.zeros(n), A_ub=np.vstack([-A[others], A[i:i + 1]]),
                       b_ub=np.concatenate([np.zeros(len(others)), [-1.0]]),
                       bounds=[(None, None)] * n, method="highs")
        assert res2.status == 0
        ok = False
        for den in (10 ** 3, 10 ** 6, 10 ** 9):
            y = _rationalize(res2.x, den)
            if all(sum(Fr(a) * b for a, b in zip(cl[j], y)) >= 0 for j in others) and \
                    sum(Fr(a) * b for a, b in zip(cl[i], y)) < 0:
                ok = True
                break
        if not ok:
            # exact fallback: solve the active system of the LP vertex
            act = [j for j in others if abs(float(np.dot(A[j], res2.x))) < 1e-7]
            rows = [cl[j] for j in act] + [cl[i]]
            rhs = [Fr(0)] * len(act) + [Fr(-1)]
            y = lq.solve(rows, rhs)
            ok = y is not None and all(sum(Fr(a) * b for a, b in zip(cl[j], y)) >= 0 for j in others) \
                and sum(Fr(a) * b for a, b in zip(cl[i], y)) < 0
        if not ok:
            raise RuntimeError("could not certify extremality")
        ext.append(tuple(cl[i]))
    return ext


def qval(Q, y):
    return sum(Fr(Q[a][b]) * y[a] * y[b] for a in range(len(y)) for b in range(len(y)))


# ----------------------------------------------------------------------------
# exact vertex enumeration (small problems)
# ----------------------------------------------------------------------------
def vertices_exact(curves, dim):
    """Vertices of P = {y : c.y >= 1}.  Homogenise: cone {(t, y) : c.y - t >= 0, t >= 0}."""
    ineqs = [[-1] + list(c) for c in curves] + [[1] + [0] * dim]
    rays = lq.double_description(ineqs, dim + 1)
    verts, rec = [], []
    for r in rays:
        if r[0] > 0:
            verts.append(tuple(Fr(x, r[0]) for x in r[1:]))
        else:
            rec.append(r[1:])
    return verts, rec


def tau_by_vertices(Q, curves, dim):
    verts, rec = vertices_exact(curves, dim)
    vals = [(qval(Q, v) / 2, v) for v in verts]
    tmin = min(v for v, _ in vals)
    argmins = [v for t, v in vals if t == tmin]
    return {"tau_star": tmin, "n_vertices": len(verts), "n_recession_rays": len(rec),
            "minimizers": argmins, "vertex_taus": sorted(t for t, _ in vals)}


# ----------------------------------------------------------------------------
# upper bound by successive linearisation, exact vertex reconstruction
# ----------------------------------------------------------------------------
def exact_vertex(curves, yf, tol=1e-7):
    n = len(curves[0])
    act = [i for i, c in enumerate(curves) if abs(float(np.dot(c, yf)) - 1.0) < tol]
    rows = []
    for i in act:
        if lq.rank(rows + [list(curves[i])]) > len(rows):
            rows.append(list(curves[i]))
        if len(rows) == n:
            break
    if len(rows) < n:
        return None
    y = lq.solve(rows, [Fr(1)] * n)
    if y is None or any(sum(Fr(a) * b for a, b in zip(c, y)) < 1 for c in curves):
        return None
    return y


def upper_bound(Q, curves, starts=6, seed=0, maxit=60):
    rng = np.random.default_rng(seed)
    A = np.array(curves, dtype=float)
    n = A.shape[1]
    Qf = np.array(Q, dtype=float)
    best = None
    objs = [A.sum(axis=0)] + [A.T @ rng.random(A.shape[0]) for _ in range(starts - 1)]
    for c0 in objs:
        res = linprog(c0, A_ub=-A, b_ub=-np.ones(len(A)), bounds=[(None, None)] * n, method="highs-ds")
        if res.status != 0:
            continue
        y = exact_vertex(curves, res.x)
        if y is None:
            continue
        val = qval(Q, y)
        for _ in range(maxit):
            g = Qf @ np.array([float(x) for x in y])
            res = linprog(g, A_ub=-A, b_ub=-np.ones(len(A)), bounds=[(None, None)] * n, method="highs-ds")
            if res.status != 0:
                break
            y2 = exact_vertex(curves, res.x)
            if y2 is None:
                break
            v2 = qval(Q, y2)
            if v2 >= val:
                break
            y, val = y2, v2
        if best is None or val < best[0]:
            best = (val, y)
    if best is None:
        return None
    return {"tau_ub": best[0] / 2, "J": best[1]}


# ----------------------------------------------------------------------------
# Handelman lower bound with exact reconstruction
# ----------------------------------------------------------------------------
def handelman(Q, curves, pairs=None, mu_support=None):
    """Maximise 2 tau subject to q - 2 tau = sum mu_i L_i + sum p_ij L_i L_j."""
    m, n = len(curves), len(curves[0])
    if pairs is None:
        pairs = list(combinations_with_replacement(range(m), 2))
    quad_idx = list(combinations_with_replacement(range(n), 2))
    nv = m + len(pairs)
    rows = []
    rhs = []
    # quadratic coefficients: coefficient of y_a y_b (a<=b) in q is Q_aa or 2 Q_ab
    for (a, b) in quad_idx:
        row = [0.0] * nv
        for k, (i, j) in enumerate(pairs):
            ci, cj = curves[i], curves[j]
            coef = ci[a] * cj[a] if a == b else ci[a] * cj[b] + ci[b] * cj[a]
            row[m + k] = coef
        rows.append(row)
        rhs.append(Q[a][a] if a == b else 2 * Q[a][b])
    # linear coefficients: sum mu_i c_i - sum p_ij (c_i + c_j) = 0
    for a in range(n):
        row = [0.0] * nv
        for i in range(m):
            row[i] = curves[i][a]
        for k, (i, j) in enumerate(pairs):
            row[m + k] = -(curves[i][a] + curves[j][a])
        rows.append(row)
        rhs.append(0)
    Aeq = np.array(rows, dtype=float)
    beq = np.array(rhs, dtype=float)
    cobj = np.array([-1.0] * m + [1.0] * len(pairs))  # maximise sum mu - sum p
    bounds = [(0, None) if (mu_support is None or i in mu_support) else (0, 0) for i in range(m)]
    bounds += [(0, None)] * len(pairs)
    res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs-ds")
    if res.status != 0:
        return None
    supp = [k for k, x in enumerate(res.x) if x > 1e-9]
    cols = [[Fr(int(Aeq[r, k])) for k in supp] for r in range(len(rows))]
    z = lq.solve(cols, [Fr(int(x)) for x in rhs])
    if z is None or any(x < 0 for x in z):
        return {"status": "numeric_only", "tau_lb_float": float(-res.fun) / 2}
    mu = [Fr(0)] * m
    p = {}
    for k, val in zip(supp, z):
        if k < m:
            mu[k] = val
        elif val != 0:
            p[pairs[k - m]] = val
    two_tau = sum(mu) - sum(p.values())
    ok = verify_handelman(Q, curves, mu, p, two_tau)
    return {"status": "exact" if ok else "failed", "tau_lb": two_tau / 2, "mu": mu, "p": p,
            "tau_lb_float": float(-res.fun) / 2}


def verify_handelman(Q, curves, mu, p, two_tau):
    """Exact coefficient-wise check of q - 2 tau = sum mu L + sum p L L."""
    n = len(curves[0])
    if any(x < 0 for x in mu) or any(x < 0 for x in p.values()):
        return False
    quad = [[Fr(0)] * n for _ in range(n)]
    lin = [Fr(0)] * n
    const = Fr(0)
    for i, mi in enumerate(mu):
        if mi:
            for a in range(n):
                lin[a] += mi * curves[i][a]
            const -= mi
    for (i, j), pij in p.items():
        ci, cj = curves[i], curves[j]
        for a in range(n):
            for b in range(n):
                quad[a][b] += pij * Fr(ci[a] * cj[b] + ci[b] * cj[a], 2)
            lin[a] -= pij * (ci[a] + cj[a])
        const += pij
    if any(quad[a][b] != Q[a][b] for a in range(n) for b in range(n)):
        return False
    if any(x != 0 for x in lin):
        return False
    return const == -two_tau


def solve_tau(Q, curves, exact_vertices=False, starts=6, seed=0, lower=True):
    """Return a dict with tau_ub (exact feasible J), tau_lb (exact certificate if found).

    The lower-bound LP is first restricted by complementary slackness at the
    upper-bound vertex J (a tight certificate can only use mu_i, p_ij with L_i(J) = 0
    for i, or for i or j); if that does not close the gap the full LP is solved."""
    n = len(curves[0])
    out = {}
    if exact_vertices:
        tv = tau_by_vertices(Q, curves, n)
        out.update({"tau_vertex_min": tv["tau_star"], "n_vertices": tv["n_vertices"],
                    "minimizers": tv["minimizers"]})
    ub = upper_bound(Q, curves, starts=starts, seed=seed)
    out["tau_ub"] = ub["tau_ub"] if ub else None
    out["J_ub"] = ub["J"] if ub else None
    if not lower:
        out["lb_status"] = "not_run"
        out["tau_lb"] = None
        out["certified_exact"] = False
        if out["J_ub"] is not None:
            out["binding"] = [i for i, c in enumerate(curves)
                              if sum(Fr(a) * b for a, b in zip(c, out["J_ub"])) == 1]
        return out
    hb = None
    if ub:
        bd = [i for i, c in enumerate(curves) if sum(Fr(a) * b for a, b in zip(c, ub["J"])) == 1]
        bset = set(bd)
        m = len(curves)
        pairs = [(i, j) for i, j in combinations_with_replacement(range(m), 2) if i in bset or j in bset]
        hb = handelman(Q, curves, pairs=pairs, mu_support=bset)
        if hb is not None and hb.get("status") == "exact" and hb["tau_lb"] == ub["tau_ub"]:
            hb["restricted"] = True
        else:
            hb = None
    if hb is None:
        hb = handelman(Q, curves)
    if hb is None:
        out["lb_status"] = "lp_failed"
        out["tau_lb"] = None
    else:
        out["lb_status"] = hb["status"]
        out["tau_lb"] = hb.get("tau_lb")
        out["tau_lb_float"] = hb.get("tau_lb_float")
        out["certificate"] = hb if hb["status"] == "exact" else None
    out["certified_exact"] = (out.get("tau_lb") is not None and out["tau_ub"] is not None
                              and out["tau_lb"] == out["tau_ub"])
    if out["J_ub"] is not None:
        out["binding"] = [i for i, c in enumerate(curves)
                          if sum(Fr(a) * b for a, b in zip(c, out["J_ub"])) == 1]
    return out


# ----------------------------------------------------------------------------
# projectivity (regularity of the star triangulation), exact both ways
# ----------------------------------------------------------------------------
def projectivity(curves):
    """Return ('projective', y) with exact y, c.y >= 1 for all curves, or
    ('not_projective', lam) with exact lam >= 0, sum lam = 1, sum lam c = 0."""
    A = np.array(curves, dtype=float)
    n = A.shape[1]
    res = linprog(A.sum(axis=0), A_ub=-A, b_ub=-np.ones(len(A)), bounds=[(None, None)] * n,
                  method="highs-ds")
    if res.status == 0:
        y = exact_vertex(curves, res.x)
        if y is not None:
            return "projective", y
        raise RuntimeError("feasible LP but no exact vertex")
    m = len(curves)
    Aeq = np.vstack([A.T, np.ones((1, m))])
    beq = np.concatenate([np.zeros(n), [1.0]])
    res2 = linprog(np.zeros(m), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * m, method="highs-ds")
    assert res2.status == 0
    supp = [k for k, x in enumerate(res2.x) if x > 1e-10]
    cols = [[Fr(curves[k][r]) for k in supp] for r in range(n)] + [[Fr(1)] * len(supp)]
    z = lq.solve(cols, [Fr(0)] * n + [Fr(1)])
    assert z is not None and all(x >= 0 for x in z)
    lam = [Fr(0)] * m
    for k, v in zip(supp, z):
        lam[k] = v
    assert all(sum(lam[k] * curves[k][r] for k in range(m)) == 0 for r in range(n))
    return "not_projective", lam
