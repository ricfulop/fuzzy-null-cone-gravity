"""Exact rational tools for Audit X15B (own implementation, no Track 15B imports).

All binary64 inputs are read as the exact dyadic rationals they denote. Dot products
are accumulated as Python integers on a common power-of-two grid.
"""

from __future__ import annotations

from fractions import Fraction as F
from math import frexp, gcd

import numpy as np


def dyadic(x):
    """Return (m, e) with float x == m * 2**e exactly (m an int)."""
    x = float(x)
    if x == 0.0:
        return 0, 0
    mant, ex = frexp(x)
    m = int(mant * (1 << 53))
    return m, ex - 53


def to_frac(x):
    m, e = dyadic(x)
    return F(m * (1 << e)) if e >= 0 else F(m, 1 << -e)


def dyadic_vector(v):
    return [dyadic(x) for x in np.asarray(v, dtype=float).ravel()]


def exact_dot(row, weights):
    """Exact sum_i row_i * w_i with row floats and w a list of (m, e) dyadics or Fractions."""
    terms = []
    fr = []
    for a, w in zip(np.asarray(row, dtype=float).ravel(), weights):
        if a == 0.0:
            continue
        ma, ea = dyadic(a)
        if isinstance(w, tuple):
            mw, ew = w
            if mw:
                terms.append((ma * mw, ea + ew))
        else:
            if w:
                fr.append(F(ma) * (2 ** ea if ea >= 0 else F(1, 2 ** -ea)) * w)
    total = F(0)
    if terms:
        low = min(e for _, e in terms)
        num = sum(m << (e - low) for m, e in terms)
        total = F(num * (1 << low)) if low >= 0 else F(num, 1 << -low)
    return total + sum(fr, F(0))


def solve_exact(a, b):
    """Solve square system a x = b over the rationals by fraction-free Gaussian elimination."""
    n = len(a)
    m = [list(map(F, row)) + [F(v)] for row, v in zip(a, b)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(m[r][col]))
        if m[piv][col] == 0:
            raise ZeroDivisionError("singular pivot block")
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        for r in range(n):
            if r != col and m[r][col] != 0:
                f = m[r][col] / p
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[i][n] / m[i][i] for i in range(n)]


# ----------------------------------------------------------------------------
# primal witnesses
# ----------------------------------------------------------------------------

def physical_matrix(nn, psd, contacts):
    """Columns: scalar rays, block equal diag, block opposite diag, block off-diag, -contacts.
    A block [[a,w],[w,b]] contributes a*eq + b*opp + w*off."""
    return np.column_stack([nn.T, psd[:, 0, :].T, psd[:, 1, :].T, psd[:, 2, :].T, -contacts])


def check_witness(nn, psd, cn, cp, source, contacts, weights, wave=None, wave_limit=None):
    """Exact check of a rational weight vector (list of Fractions) against the assembled data.
    Returns a dict of exact margins (as floats for reporting, signs exact)."""
    ns, nb, nw = len(nn), len(psd), contacts.shape[1]
    mat = physical_matrix(nn, psd, contacts)
    assert len(weights) == ns + 3 * nb + nw
    resid = []
    for k in range(mat.shape[0]):
        lhs = exact_dot(mat[k], weights)
        resid.append(lhs - to_frac(source[k]))
    eq_ok = all(r == 0 for r in resid)
    x = weights[:ns]
    caps = [to_frac(c) for c in cn]
    smin = min(min(xi, ci - xi) for xi, ci in zip(x, caps))
    a, b, w = weights[ns:ns + nb], weights[ns + nb:ns + 2 * nb], weights[ns + 2 * nb:ns + 3 * nb]
    psd_min, cap_min = None, None
    n_capped = 0
    for i in range(nb):
        v = min(a[i], b[i], a[i] * b[i] - w[i] * w[i])
        psd_min = v if psd_min is None else min(psd_min, v)
        if np.isfinite(cp[i]):
            n_capped += 1
            c = to_frac(cp[i])
            v = min(c - a[i], c - b[i], (c - a[i]) * (c - b[i]) - w[i] * w[i])
            cap_min = v if cap_min is None else min(cap_min, v)
    g = weights[ns + 3 * nb:]
    out = dict(equalities=len(resid), equalities_exact=eq_ok,
               max_abs_residual=float(max(abs(r) for r in resid)),
               scalar_min_slack=float(smin), scalar_ok=smin >= 0,
               psd_min_minor=float(psd_min), psd_ok=psd_min >= 0,
               cap_min_minor=float(cap_min) if cap_min is not None else None,
               cap_ok=(cap_min is None) or cap_min >= 0, capped_blocks=n_capped,
               blocks=nb, scalars=ns, wilson=[float(v) for v in g])
    if wave is not None:
        amps = [sum((to_frac(r) * gi for r, gi in zip(row, g)), F(0)) for row in wave]
        norm_sq = sum(v * v for v in amps)
        out.update(wave_norm=float(norm_sq) ** 0.5,
                   wave_ok=(wave_limit is None) or norm_sq <= F(wave_limit) ** 2)
    out["all_exact"] = bool(eq_ok and out["scalar_ok"] and out["psd_ok"] and out["cap_ok"]
                            and out.get("wave_ok", True))
    return out


def repair(nn, psd, cn, cp, source, contacts, x_float):
    """Exact active-set repair of a near-feasible float solution.
    x_float layout: [scalars, a, b, w, g]. Returns list of Fractions and pivot info."""
    from scipy.linalg import qr
    ns, nb, nw = len(nn), len(psd), contacts.shape[1]
    mat = physical_matrix(nn, psd, contacts)
    a, b, w = x_float[ns:ns + nb], x_float[ns + nb:ns + 2 * nb], x_float[ns + 2 * nb:ns + 3 * nb]
    t = a + b
    rad = np.hypot(a - b, 2 * w)
    lo = (t - rad) / 2
    cpf = np.where(np.isfinite(cp), cp, np.inf)
    hi = cpf - (t + rad) / 2
    room_blocks = np.minimum(lo, hi)
    room = np.r_[np.minimum(x_float[:ns], cn - x_float[:ns]), room_blocks, room_blocks, room_blocks / 2,
                 np.full(nw, np.max(np.abs(x_float)) + 1.0)]
    norm = np.linalg.norm(mat, axis=1)
    scaled = (mat / norm[:, None]) * np.maximum(room, 0)[None, :]
    piv = qr(scaled, pivoting=True, mode="r")[1][: mat.shape[0]]
    weights = [dyadic(v) for v in x_float]
    resid = [to_frac(source[k]) - exact_dot(mat[k], weights) for k in range(mat.shape[0])]
    sub = [[to_frac(mat[k, j]) for j in piv] for k in range(mat.shape[0])]
    delta = solve_exact(sub, resid)
    exact_w = [to_frac(v) for v in x_float]
    for j, d in zip(piv, delta):
        exact_w[j] += d
    return exact_w, dict(pivots=[int(j) for j in piv], max_correction=float(max(abs(d) for d in delta)),
                         max_initial_residual=float(max(abs(r) for r in resid)))


# ----------------------------------------------------------------------------
# Farkas certificates on the capped B3 + reference subsystem
# ----------------------------------------------------------------------------

def restricted_rows(r):
    w = r + 1
    return np.r_[np.arange(2 * w, 3 * w), 4 * w, 4 * w + 1]


def exact_separator(y_float, contacts_rows):
    """Round y to rationals and project exactly onto the contact annihilator."""
    from scipy.linalg import qr
    m, k = contacts_rows.shape
    S = 10 ** 15
    y = [F(round(float(v) * S), S) for v in y_float]
    piv = qr(contacts_rows.T, pivoting=True)[2][:k]
    for i in piv:
        y[i] = F(0)
    ccols = [[to_frac(contacts_rows[i, j]) for i in range(m)] for j in range(k)]
    rhs = [-sum((c[i] * y[i] for i in range(m)), F(0)) for c in ccols]
    a = [[ccols[j][i] for i in piv] for j in range(k)]
    vals = solve_exact(a, rhs)
    for i, v in zip(piv, vals):
        y[i] = v
    for c in ccols:
        assert sum((c[i] * y[i] for i in range(m)), F(0)) == 0
    l1 = sum(abs(v) for v in y)
    return [v / l1 for v in y]


def exact_deficit(ray_rows, caps, source_rows, y, ball=F(0), impacts=None, cut=None):
    """Exact deficit -(b.y + ball_b + sum_i c_i max(0, ball - a_i.y)) with ||y||_1 = 1.
    ray_rows: (n, m) floats; caps (n,) floats; y Fractions with unit l1 norm.
    ball: absolute perturbation allowed in every retained ray and RHS entry (times ||y||_1=1)."""
    den = 1
    for v in y:
        den = den * v.denominator // gcd(den, v.denominator)
    Y = [int(v * den) for v in y]
    bdot = exact_dot(source_rows, [F(v) for v in Y]) / den
    total_budget = F(0)
    worst = (F(0), None)
    adverse = 0
    for i in range(ray_rows.shape[0]):
        ai = exact_dot(ray_rows[i], [(v, 0) for v in Y]) / den
        cost = max(F(0), ball - ai) * to_frac(caps[i])
        if cost > 0:
            adverse += 1
            if impacts is not None and cut is not None and impacts[i] > cut:
                continue
            total_budget += cost
            if cost > worst[0]:
                worst = (cost, i)
    deficit = -(bdot + ball + total_budget)
    return dict(deficit=deficit, rhs_pairing=bdot, budget=total_budget, adverse=adverse,
                worst_cost=worst[0], worst_index=worst[1])
