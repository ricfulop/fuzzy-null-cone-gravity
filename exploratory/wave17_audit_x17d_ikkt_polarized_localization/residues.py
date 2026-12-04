"""X17D Probe 4: exact iterated upper-half-plane residues (Omega -> 0 prescription of
arXiv:2411.18678 Sec. 4.4), written independently of Track 17D.

Representation.  After removing the centre of mass, a sector integrand is a product over
unordered pairs of univariate even rational functions F_ab evaluated on linear forms of
the k-1 relative coordinates (y = 8 m units).  A term is
        coeff * prod_j F_{t_j}^{(n_j)}( lin_j . x + s_j ),
coeff and s_j Gaussian rationals, lin_j rational vectors.  Integrating x_v by closing
the contour in the upper half plane (other variables real) picks every location
x_v = (p - s_j - lin_j' . x')/a_j with Im((p - s_j)/a_j) > 0, p a pole of F_{t_j}.
All factors singular at the SAME location are expanded together (a common enclosing
contour); factors whose argument becomes constant are expanded numerically (exact
Laurent series), the others symbolically (Taylor series -> higher derivatives).
Locations with Im = 0 (spurious, they cancel in the sum) are excluded consistently
(contour R + i0).  Every type is stored as a product of linear factors (y - r)^e, so all
Laurent/Taylor coefficients are exact Gaussian rationals.

Deformation mode: every pole of every pair factor is split into distinct simple poles
c -> c (1 + eps * rho), rho a fixed per-pair, per-copy integer; then eps -> 0.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as Fr

from ikkt_core import partitions, spins, prefactor_exact, divisor_target, label


class GQ:
    """Exact Gaussian rational."""
    __slots__ = ("re", "im")

    def __init__(self, re=Fr(0), im=Fr(0)):
        self.re = re if isinstance(re, Fr) else Fr(re)
        self.im = im if isinstance(im, Fr) else Fr(im)

    def __add__(self, o):
        return GQ(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return GQ(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return GQ(-self.re, -self.im)

    def __mul__(self, o):
        if isinstance(o, GQ):
            return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return GQ(self.re * o, self.im * o)

    def inv(self):
        d = self.re * self.re + self.im * self.im
        return GQ(self.re / d, -self.im / d)

    def __truediv__(self, o):
        if isinstance(o, GQ):
            return self * o.inv()
        return GQ(self.re / o, self.im / o)

    def iszero(self):
        return self.re == 0 and self.im == 0

    def key(self):
        return (self.re, self.im)

    def __eq__(self, o):
        return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def __repr__(self):
        return f"({self.re}+{self.im}i)"


ZERO = GQ()
ONE = GQ(Fr(1))
I = GQ(Fr(0), Fr(1))


def gq_pow(z: GQ, n: int) -> GQ:
    out = ONE
    if n < 0:
        z = z.inv()
        n = -n
    for _ in range(n):
        out = out * z
    return out


# ----------------------------------------------------------------------------
# Univariate types
# ----------------------------------------------------------------------------

class UType:
    """F(y) = prod_r (y - r)^{e_r}; even in y, F(inf) = 1."""

    def __init__(self, roots: dict):
        self.roots = {r: e for r, e in roots.items() if e != 0}
        self.poles = [r for r, e in self.roots.items() if e < 0]
        self.zeros = [r for r, e in self.roots.items() if e > 0]
        self._cache = {}

    def series(self, c: GQ, nderiv: int, upto: int):
        """Laurent coefficients of F^{(nderiv)}(c + tau): returns (start, [coeffs]) with
        coefficients of tau^start ... tau^upto (exact)."""
        key = (c, nderiv, upto)
        if key in self._cache:
            return self._cache[key]
        ordF = self.roots.get(c, 0)
        need = upto + nderiv           # need F coefficients up to tau^need
        nterms = need - ordF + 1
        if nterms <= 0:
            res = (upto + 1, [])
            self._cache[key] = res
            return res
        coeffs = [ONE] + [ZERO] * (nterms - 1)   # power series part (times tau^ordF)
        lead = ONE
        for r, e in self.roots.items():
            if r == c:
                continue
            d = c - r
            lead = lead * gq_pow(d, e)
            # (1 + tau/d)^e  = sum_j binom(e, j) (tau/d)^j
            dinv = d.inv()
            ser = [ONE]
            b = Fr(1)
            pw = ONE
            for j in range(1, nterms):
                b = b * Fr(e - j + 1, j)
                pw = pw * dinv
                ser.append(pw * b)
            new = [ZERO] * nterms
            for i1, a1 in enumerate(coeffs):
                if a1.iszero():
                    continue
                for i2 in range(nterms - i1):
                    a2 = ser[i2]
                    if a2.iszero():
                        continue
                    new[i1 + i2] = new[i1 + i2] + a1 * a2
            coeffs = new
        coeffs = [x * lead for x in coeffs]
        # F(c+tau) = sum_j coeffs[j] tau^(ordF + j); differentiate nderiv times
        start = ordF - nderiv
        out = []
        for j, cf in enumerate(coeffs):
            p = ordF + j
            ff = 1
            for q in range(nderiv):
                ff *= (p - q)
            out.append(cf * Fr(ff))
        # drop entries below 'start' that vanish identically is unnecessary; keep exact
        res = (start, out[: upto - start + 1])
        self._cache[key] = res
        return res

    def value(self, c: GQ, nderiv: int) -> GQ:
        start, co = self.series(c, nderiv, 0)
        if start > 0:
            return ZERO
        if start < 0:
            # singular: must not happen for a value request
            for j in range(-start):
                if not co[j].iszero():
                    raise ZeroDivisionError("value requested at a pole")
        return co[-start] if -start < len(co) else ZERO


def pair_roots(a: int, b: int, eps: Fr | None = None, rho=None):
    """Linear-factor exponents of f_ab; optional splitting deformation of the poles."""
    sq = {}  # c -> exponent of (c^2 + y^2)
    for J in spins(a, b):
        for c, e in ((2 + 3 * J, 3), (3 * J, 1), (1 + 3 * J, -3), (3 + 3 * J, -1)):
            c = Fr(c)
            sq[c] = sq.get(c, 0) + e
    roots = {}
    k = 0
    for c, e in sorted(sq.items()):
        if e == 0:
            continue
        if c == 0:
            roots[GQ(Fr(0))] = roots.get(GQ(Fr(0)), 0) + 2 * e
            continue
        if e < 0 and eps is not None:
            for _ in range(-e):
                cc = c * (1 + eps * rho[k % len(rho)])
                k += 1
                for sgn in (1, -1):
                    r = GQ(Fr(0), sgn * cc)
                    roots[r] = roots.get(r, 0) - 1
        else:
            for sgn in (1, -1):
                r = GQ(Fr(0), sgn * c)
                roots[r] = roots.get(r, 0) + e
    return roots


# ----------------------------------------------------------------------------
# Iterated residues
# ----------------------------------------------------------------------------

class Engine:
    def __init__(self, types):
        self.types = types
        self.stats = {"real_locations_skipped": 0, "collisions": 0, "terms": []}

    def normalize(self, tid, n, lin, s):
        """Return (sign_or_value, factor_or_None)."""
        nz = [x for x in lin if x != 0]
        if not nz:
            return self.types[tid].value(s, n), None
        if nz[0] < 0:
            lin = tuple(-x for x in lin)
            s = -s
            sign = ONE if n % 2 == 0 else -ONE
        else:
            sign = ONE
        return sign, (tid, n, lin, s.re, s.im)

    def residue_step(self, terms, v):
        new = {}
        for factors, coeff in terms.items():
            inv = [f for f in factors if f[2][v] != 0]
            rest = [f for f in factors if f[2][v] == 0]
            if not inv:
                # constant in x_v: no poles, the closed contour contributes nothing
                self.stats["constant_terms_dropped"] = self.stats.get("constant_terms_dropped", 0) + 1
                continue
            locs = {}
            for f in inv:
                tid, n, lin, sre, sim = f
                a = lin[v]
                s = GQ(sre, sim)
                linloc = tuple((-lin[w] / a) if w != v else Fr(0) for w in range(len(lin)))
                for p in self.types[tid].poles:
                    const = (p - s) / a
                    if const.im > 0:
                        locs[(linloc, const.re, const.im)] = True
                    elif const.im == 0:
                        self.stats["real_locations_skipped"] += 1
            for (linloc, cre, cim) in locs:
                const = GQ(cre, cim)
                numeric = []   # (tid, n, point, a)
                symbolic = []  # (tid, n, Mlin, Mconst, a)
                for f in inv:
                    tid, n, lin, sre, sim = f
                    a = lin[v]
                    Mlin = tuple((lin[w] + a * linloc[w]) if w != v else Fr(0) for w in range(len(lin)))
                    Mc = GQ(sre, sim) + const * a
                    if all(x == 0 for x in Mlin):
                        numeric.append((tid, n, Mc, a))
                    else:
                        symbolic.append((tid, n, Mlin, Mc, a))
                # numeric Laurent product in t
                orders = []
                for (tid, n, c, a) in numeric:
                    st = self.types[tid].roots.get(c, 0) - n
                    orders.append(st)
                E = -sum(orders)
                if E <= 0:
                    continue
                nsing = sum(1 for o in orders if o < 0)
                if nsing > 1:
                    self.stats["collisions"] += 1
                # product series from t^{-E} to t^{-1}
                prod = {0: ONE}
                remaining = sum(orders)
                for (tid, n, c, a), st in zip(numeric, orders):
                    upto = -1 - (sum(orders) - st)
                    remaining -= st
                    # keep partial-product orders that can still reach t^{-1}
                    cap = -1 - remaining
                    s0, co = self.types[tid].series(c, n, upto)
                    newp = {}
                    for pj, pv in prod.items():
                        for j, cv in enumerate(co):
                            if cv.iszero():
                                continue
                            q = s0 + j
                            tot = pj + q
                            if tot > cap:
                                continue
                            val = pv * cv * gq_pow(GQ(a), q)
                            newp[tot] = newp.get(tot, ZERO) + val
                    prod = newp
                for M in range(E):
                    cnum = prod.get(-1 - M)
                    if cnum is None or cnum.iszero():
                        continue
                    q = len(symbolic)
                    if q == 0:
                        if M != 0:
                            continue
                        comps = [()]
                    else:
                        comps = compositions(M, q)
                    for comp in comps:
                        cf = coeff * cnum
                        facs = list(rest)
                        ok = True
                        for (tid, n, Mlin, Mc, a), m in zip(symbolic, comp):
                            if m:
                                cf = cf * (Fr(a) ** m / math.factorial(m))
                            sign, fac = self.normalize(tid, n + m, Mlin, Mc)
                            cf = cf * sign
                            facs.append(fac)
                        if cf.iszero():
                            continue
                        key = tuple(sorted(facs))
                        new[key] = new.get(key, ZERO) + cf
        new = {k: c for k, c in new.items() if not c.iszero()}
        self.stats["terms"].append(len(new))
        return new


def compositions(M, q):
    if q == 1:
        yield (M,)
        return
    for i in range(M + 1):
        for rest in compositions(M - i, q - 1):
            yield (i,) + rest


def spanning_trees(k):
    """All spanning trees of K_k as edge lists (Pruefer sequences)."""
    if k == 1:
        return [[]]
    if k == 2:
        return [[(0, 1)]]
    trees = []
    for seq in itertools.product(range(k), repeat=k - 2):
        degree = [1] * k
        for x in seq:
            degree[x] += 1
        edges = []
        seq = list(seq)
        for x in seq:
            for leaf in range(k):
                if degree[leaf] == 1:
                    edges.append((min(leaf, x), max(leaf, x)))
                    degree[leaf] -= 1
                    degree[x] -= 1
                    break
        u, w = [i for i in range(k) if degree[i] == 1]
        edges.append((min(u, w), max(u, w)))
        trees.append(sorted(edges))
    return trees


def pair_linear_forms(k, edges, orient):
    """Express y_a - y_b (a<b) in the edge variables d_e = y_u - y_w (oriented)."""
    # coefficient vector of y_a in terms of d_e with y_0 = 0
    adj = {i: [] for i in range(k)}
    for e, (u, w) in enumerate(edges):
        if orient[e] < 0:
            u, w = w, u
        adj[u].append((w, e, +1))   # y_u = y_w + d_e
        adj[w].append((u, e, -1))   # y_w = y_u - d_e
    coef = {0: [Fr(0)] * len(edges)}
    stack = [0]
    while stack:
        x = stack.pop()
        for (yv, e, sgn) in adj[x]:
            if yv in coef:
                continue
            # if sgn=+1 (x is u, yv is w): y_w = y_u - d_e ; else y_u = y_w + d_e
            vec = list(coef[x])
            vec[e] += Fr(-1) if sgn == +1 else Fr(1)
            coef[yv] = vec
            stack.append(yv)
    forms = {}
    for a in range(k):
        for b in range(a + 1, k):
            forms[(a, b)] = tuple(coef[a][e] - coef[b][e] for e in range(len(edges)))
    return forms


def sector_residue(part, edges=None, order=None, orient=None, eps=None, seed=0, return_stats=False):
    """Exact z_R^IKKT (in units of the Eq. (2.4) prefactor) for one coordinate choice."""
    part = tuple(part)
    k = len(part)
    r, _ = prefactor_exact(part)
    if k == 1:
        val = r
        return (val, {}) if return_stats else val
    if edges is None:
        edges = [(a, k - 1) for a in range(k - 1)]
    if order is None:
        order = list(range(k - 1))
    if orient is None:
        orient = [1] * (k - 1)
    forms = pair_linear_forms(k, edges, orient)
    types = []
    factors = []
    import random
    rng = random.Random(seed)
    for (a, b), lin in forms.items():
        if eps is None:
            roots = pair_roots(part[a], part[b])
        else:
            rho = [rng.randint(1, 97) for _ in range(64)]
            roots = pair_roots(part[a], part[b], eps=eps, rho=rho)
        types.append(UType(roots))
        tid = len(types) - 1
        factors.append((tid, 0, lin, GQ()))
    eng = Engine(types)
    cf = ONE
    facs = []
    for (tid, n, lin, s) in factors:
        sign, fac = eng.normalize(tid, n, lin, s)
        cf = cf * sign
        facs.append(fac)
    terms = {tuple(sorted(facs)): cf}
    for v in order:
        terms = eng.residue_step(terms, v)
    total = ZERO
    for key, c in terms.items():
        assert key == (), key
        total = total + c
    # z = r * (4/(3 pi))^{k-1} * (2 pi i)^{k-1} * total = r * (8 i / 3)^{k-1} * total
    z = GQ(r) * gq_pow(GQ(Fr(0), Fr(8, 3)), k - 1) * total
    if return_stats:
        return z, eng.stats
    return z


def all_sectors(N, **kw):
    out = {}
    for part in partitions(N):
        z = sector_residue(part, **kw)
        z = z if isinstance(z, GQ) else GQ(z)
        out[label(part)] = z
    return out
