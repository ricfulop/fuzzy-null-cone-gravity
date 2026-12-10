"""High-precision (mpmath) evaluation of the KLT five-point amplitude.

Same amplitude and kinematics as regge5_exact, but every disk integral is a
directly summed 3F2(1) series at working precision `dps`, so the internal
cancellation of the second KLT pair (about exp(Re s1) at large s) is resolved
exactly.  `gauge` selects the cyclic gauge of each open ordering: "central"
(fifth invariant s_{c,a} or s_{c,b}) or "beam" (fifth invariant the large
negative channel joining an incoming to a forward leg), giving two independent
3F2 representations of the same open amplitudes.
"""
from mpmath import mp

from klt_five import components
from klt5_disk import PAIRS, rule
from regge5_exact import A, B, C, P1, P2, STATES

CTX = mp.clone()
LIMIT = 60_000_000


def invariants(ctx, s, s1, s2, t1, t2):
    v = {(A, P1): t1, (B, P2): t2, (A, B): s, (P1, P2): s - s1 - s2, (P1, C): s1,
         (P2, C): s2, (A, C): t2 - t1 - s1, (B, C): t1 - s2 - t2, (A, P2): s1 - t2 - s,
         (P1, B): s2 - s - t1}
    out = [[ctx.mpc(0)] * 5 for _ in range(5)]
    for (i, j), x in v.items():
        out[i][j] = out[j][i] = ctx.mpc(x)
    return out


def spinors(ctx, s, s1, s2, t1, t2):
    r = ctx.sqrt(s)
    p1p, p1m = (s - s2 + t1) / r, -t1 / r
    p2p, p2m = -t2 / r, (s - s1 + t2) / r
    cp, cm = (s2 - t1 + t2) / r, (s1 - t2 + t1) / r
    q1sq, q2sq = p1p * p1m, p2p * p2m
    dot = (cp * cm - q1sq - q2sq) / 2
    q1 = ctx.sqrt(q1sq)
    q2x = dot / q1
    q2y = ctx.sqrt(q2sq - q2x * q2x)
    zero = ctx.mpc(0)
    legs = {A: (r, zero, zero, zero, -1), B: (zero, r, zero, zero, -1),
            P1: (p1p, p1m, q1, zero, 1), P2: (p2p, p2m, q2x, q2y, 1),
            C: (cp, cm, -q1 - q2x, -q2y, 1)}
    lam, til = [None] * 5, [None] * 5
    for leg, (pp, pm, px, py, sign) in legs.items():
        perp, bar = px + 1j * py, px - 1j * py
        if abs(pp) > abs(pm):
            root = ctx.sqrt(pp)
            lam[leg], til[leg] = (root, bar / root), (sign * root, sign * perp / root)
        else:
            root = ctx.sqrt(pm)
            lam[leg], til[leg] = (perp / root, root), (sign * bar / root, sign * root)
    return lam, til


TOL = 1e-22  # remainder relative to the summed value


def hyp3f2(ctx, a, b, c, d, e):
    sigma = d + e - a - b - c
    floor = 4 * max(abs(a), abs(b), abs(c), abs(d), abs(e), 1)
    eps = max(ctx.mpf(TOL), ctx.mpf(10) ** (-ctx.dps + 4))
    term, total, n = ctx.mpc(1), ctx.mpc(0), 0
    while True:
        total += term
        ratio = (a + n) * (b + n) * (c + n) / ((n + 1) * (d + n) * (e + n))
        term *= ratio
        n += 1
        if n > floor and abs(ratio) < 1 and abs(term) * (n / abs(sigma) + 1) < eps * abs(total):
            return total + term * (n / sigma + ctx.mpf(1) / 2), n
        if n > LIMIT:
            raise ArithmeticError("3F2 series did not converge")


def disk(ctx, v, tension):
    a, b, c, d, e = (x / tension for x in v)
    i, j = d - a - b, e - b - c
    out, count = [], 0
    for coef, (pa, pb, pc, pd, pe) in ((a * c, (j, -a, 1 - d, 1 - a - b, 1 - c - d)),
                                       (i * j, (j + 1, 1 - a, 1 - d, 2 - a - b, 2 - c - d))):
        pref = ctx.exp(ctx.loggamma(pb) + ctx.loggamma(pd - pb) + ctx.loggamma(pc)
                       + ctx.loggamma(pe - pc) - ctx.loggamma(pd) - ctx.loggamma(pe))
        value, n = hyp3f2(ctx, pa, pb, pc, pd, pe)
        out.append(coef * pref * value)
        count += n
    return out, count


def gauge(order, kind):
    rotations = [order[k:] + order[:k] for k in range(5)]
    if kind == "central":
        want = lambda x, y: C in (x, y) and ({x, y} - {C}) <= {A, B}
    else:
        want = lambda x, y: {x, y} in ({A, P2}, {B, P1})
    for rot in rotations:
        if want(rot[4], rot[0]):
            return rot
    raise ValueError("no rotation of the requested gauge")


def open_amp(ctx, order, inv, ym, tension, kind):
    rot = gauge(order, kind)
    v = [inv[x][y] for x, y in zip(rot, rot[1:] + rot[:1])]
    (f1, f2), count = disk(ctx, v, tension)
    return f1 * ym(rot) + f2 * ym((rot[0], rot[2], rot[1], rot[3], rot[4])), count


def form_factor_rows(ctx, s, s1, s2, t1, t2, tension, kind="central"):
    """Per KLT pair: (weight, left ordering, right ordering) at one tension."""
    inv = invariants(ctx, s, s1, s2, t1, t2)
    return inv, [(lo, ro, (tension / ctx.pi) ** 2 * ctx.sinpi(inv[lo[0]][lo[1]] / tension)
                  * ctx.sinpi(inv[lo[2]][lo[3]] / tension)) for lo, ro in PAIRS]


def amplitudes(sectors, s, s1, s2, t1, t2, *, dps=50, tensions=((1, 1),), kind="central"):
    """Exact sum_k w_k M_{T_k} for each sector, at working precision dps."""
    ctx = CTX
    ctx.dps = dps
    s, s1, s2, t1, t2 = (ctx.mpmathify(x) for x in (s, s1, s2, t1, t2))
    lam, til = spinors(ctx, s, s1, s2, t1, t2)
    builders = {sector: components(lam, til, STATES[sector]) for sector in sectors}
    totals = {sector: ctx.mpc(0) for sector in sectors}
    count = 0
    for tension, weight in tensions:
        tension, weight = ctx.mpmathify(tension), ctx.mpmathify(weight)
        inv, rows = form_factor_rows(ctx, s, s1, s2, t1, t2, tension, kind)
        cache = {}
        for lo, ro, sine in rows:
            for order, side in ((lo, 0), (ro, 1)):
                for sector in sectors:
                    key = (order, sector, side)
                    rot = gauge(order, kind)
                    v = [inv[x][y] for x, y in zip(rot, rot[1:] + rot[:1])]
                    fk = (order, "F")
                    if fk not in cache:
                        cache[fk], n = disk(ctx, v, tension)
                        count += n
                    f1, f2 = cache[fk]
                    ym = builders[sector][side]
                    cache[key] = f1 * ym(rot) + f2 * ym((rot[0], rot[2], rot[1], rot[3], rot[4]))
            for sector in sectors:
                totals[sector] += weight * sine * cache[(lo, sector, 0)] * cache[(ro, sector, 1)]
    return totals, count


def smear_nodes(size):
    return tuple((x.real, w.real) for x, w in rule(size))
