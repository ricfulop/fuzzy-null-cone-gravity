"""Independent settlement of the FI sign and normalisation (Audit X24B probe 1).

Three checks, all in this audit's engine convention (weights p, trace vector T = sum of all
178 massless left-chiral weights):
  (a) T is root-orthogonal and proportional to the printed q_anom generator; Tr q_anom > 0 in
      the printed normalisation (q_anom(phi1) = 4).
  (b) Literature convention (hep-th/0606187 Eq. 6.1; 0708.2691 Eq. B.5 with xi > 0):
      D_anom = sum q|phi|^2 + (g M_P^2 / 192 pi^2) Tr q, so a D-flat point needs
      sum p |v|^2 = -kappa T with kappa > 0 (the form used by Track 24B).
  (c) The published support of Kappl et al. (Eq. 3.2, D.3, D.8), which the source states is
      D-flat, admits the Cartan moment equation with -T (exact rational witness with every
      component strictly positive) and violates it with +T (exact Farkas certificate).
"""
from fractions import Fraction as F

import numpy as np
from scipy.optimize import linprog

import audit_core as A
import spec_engine as E

# Published support (Kappl et al. Eq. 3.2 with components of D.3 and D.8); 1-based axes as
# printed.  Feasibility of the Cartan equation is invariant under the hidden Weyl groups, so
# the printed axis labels are mapped to this audit's sorted axes by the identity.
PUBLISHED = {**{"phi%d" % i: None for i in range(1, 15)},
             "x1": [3], "x2": [2], "x3": [1], "x4": [2], "x5": [2],
             "xb1": [3], "xb3": [2], "xb4": [2], "xb5": [2],
             "y3": [2], "y4": [1], "y5": [1, 2], "y6": [1, 2]}


def components(support):
    comps = []
    for n, ax in support.items():
        f = A.fields()[n]
        if ax is None:
            comps.append((n, 0, f["weights"][0]))
        else:
            ws = A.axes(n)
            for a in ax:
                comps.append((n, a, ws[a - 1]))
    return comps


def trace_facts():
    m = A.model()
    T = m["T"]
    g = m["gens"]["q_anom"]
    ratio = None
    for a, b in zip(T, g):
        if b != 0:
            ratio = a / b
            break
    prop = all(a == ratio * b for a, b in zip(T, g))
    root_orth = all(E.dot(T, r) == 0 for r in m["roots"])
    # printed q_anom = sign * pab . g ; its trace over all 178 weights
    tr_printed = sum(m["sign"] * E.dot(s["w"], g) for s in m["states"])
    tr_trace_dir = sum(E.dot(s["w"], T) for s in m["states"])
    return {"T": [str(x) for x in T], "T_over_printed_generator": str(ratio), "proportional": prop,
            "root_orthogonal": root_orth, "Tr_q_anom_printed": str(tr_printed),
            "Tr_along_T_engine": str(tr_trace_dir), "T_dot_T": str(E.dot(T, T))}


def exact_positive_solution(W, target):
    """Find c > 0 with sum c_i W_i = target exactly (LP proposal, exact rational repair)."""
    M = np.array([[float(x) for x in w] for w in W]).T
    b = np.array([float(x) for x in target])
    n = len(W)
    # maximise s subject to M c = b, c_i - s >= 0
    cobj = np.zeros(n + 1)
    cobj[-1] = -1.0
    Aeq = np.hstack([M, np.zeros((M.shape[0], 1))])
    Aub = np.hstack([-np.eye(n), np.ones((n, 1))])
    res = linprog(cobj, A_ub=Aub, b_ub=np.zeros(n), A_eq=Aeq, b_eq=b,
                  bounds=[(0, None)] * n + [(None, 10.0)], method="highs")
    if res.status != 0 or res.x[-1] <= 1e-9:
        return None, (res.x[-1] if res.status == 0 else None)
    c0 = [F(x).limit_denominator(10 ** 6) for x in res.x[:n]]
    # exact repair: c = c0 + M^T y with (M M^T) y = target - M c0, restricted to independent rows
    rows = [[F(w[k]) for w in W] for k in range(len(target))]
    basis, idx = [], []
    for k, r in enumerate(rows):
        test = basis + [r]
        if _rank(test) > len(basis):
            basis.append(r)
            idx.append(k)
    resid = [F(target[k]) - sum(a * c for a, c in zip(rows[k], c0)) for k in idx]
    G = [[sum(a * b for a, b in zip(ri, rj)) for rj in basis] for ri in basis]
    y = _solve(G, resid)
    c = [c0[i] + sum(y[k] * basis[k][i] for k in range(len(basis))) for i in range(n)]
    ok = all(sum(F(w[k]) * ci for w, ci in zip(W, c)) == F(target[k]) for k in range(len(target)))
    return (c if ok and all(ci > 0 for ci in c) else None), res.x[-1]


def _rank(rows):
    M = [list(r) for r in rows]
    rank = 0
    ncol = len(M[0])
    for c in range(ncol):
        p = next((i for i in range(rank, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rank], M[p] = M[p], M[rank]
        for i in range(len(M)):
            if i != rank and M[i][c] != 0:
                f = M[i][c] / M[rank][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[rank])]
        rank += 1
    return rank


def _solve(G, b):
    n = len(G)
    M = [list(G[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * bb for a, bb in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]


def farkas(W, target):
    """Exact certificate y with y.W_i <= 0 for all i and y.target > 0 (no c >= 0 solves it)."""
    M = np.array([[float(x) for x in w] for w in W])
    b = np.array([float(x) for x in target])
    res = linprog(-b, A_ub=M, b_ub=np.zeros(len(W)), bounds=[(-1, 1)] * len(b), method="highs")
    if res.status != 0 or -res.fun <= 1e-9:
        return None
    for den in (1, 2, 3, 4, 6, 12, 24, 60, 120, 840, 2520):
        y = [F(round(v * den), den) for v in res.x]
        if all(sum(a * F(c) for a, c in zip(y, w)) <= 0 for w in W) and \
                sum(a * F(c) for a, c in zip(y, target)) > 0:
            return y
    y = [F(v).limit_denominator(10 ** 6) for v in res.x]
    if all(sum(a * F(c) for a, c in zip(y, w)) <= 0 for w in W) and \
            sum(a * F(c) for a, c in zip(y, target)) > 0:
        return y
    return None


def published_support_test():
    comps = components(PUBLISHED)
    W = [w for _, _, w in comps]
    T = A.model()["T"]
    out = {"n_components": len(comps)}
    for label, sgn in (("minus_T", -1), ("plus_T", +1)):
        target = [sgn * t for t in T]
        c, smax = exact_positive_solution(W, target)
        rec = {"lp_max_min_component": float(smax) if smax is not None else None,
               "exact_positive_solution": c is not None}
        if c is not None:
            rec["solution"] = {"%s[%d]" % (n, a): str(ci) for (n, a, _), ci in zip(comps, c)}
        else:
            y = farkas(W, target)
            rec["farkas_certificate"] = [str(v) for v in y] if y is not None else None
        out[label] = rec
    return out


def witness_sign_test():
    _, pts = A.load_witness()
    return {"minus_T_residual_zero": not any(A.dflat_check(pts, +1)["cartan_residual"]),
            "plus_T_residual_zero": not any(A.dflat_check(pts, -1)["cartan_residual"])}


def run():
    return {"trace": trace_facts(), "published_support": published_support_test(),
            "witness": witness_sign_test(),
            "convention": "D = sum_i p_i |v_i|^2 + kappa T, kappa = g M_P^2/(192 pi^2) > 0 "
                          "(hep-th/0606187 Eq. 6.1; 0708.2691 Eq. B.5)"}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1)[:3000])
