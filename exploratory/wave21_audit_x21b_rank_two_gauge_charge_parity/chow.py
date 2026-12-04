"""Auditor's intersection theory for the resolved I x A fourfold (independent implementation).

Ambient: the dP2 (F5) fibre bundle X0 over a smooth projective threefold B, with fibre divisors
[u] = U, [v] = U + S1 + beta, [w] = U + S0 + alpha, [s0] = S0, [s1] = S1 and Stanley-Reisner
ideal (uv, uw, w s0, v s1, s0 s1).  CH(X0) is a free CH(B)-module with basis {1, U, S0, S1, P},
P = U S0 (a section); the multiplication table MULT follows from the SR ideal:
  U^2 = -P - a U,  U S1 = P + (a-b) U,  S0^2 = -P - a S0,  S1^2 = -P - (a-b) U - b S1,
  S0 S1 = 0,  U P = -b P,  S0 P = (b-a) P,  S1 P = 0      (a = alpha, b = beta),
and pi_* reads off the coefficient of P.

Resolution of I x A (Lin-Weigand 1406.6071, Table 5.2 chamber): three codimension-two blowups
  F1 along W3 . S1,  F2 along (W3 - F1) . W,  E1 along W2 . (W - F2),
pushed forward with f_*(E^k) = -A B sum_{i=0}^{k-2} A^i B^{k-2-i} (k >= 2), f_*(E) = 0.
Chern classes: c(X0) = c(B) prod_rho (1 + D_rho); each blowup multiplies by
(1+E)(1+A-E)(1+B-E)/((1+A)(1+B)).  [Y] = Kbar + 3U + 2S0 + 2S1 + alpha + beta - F1 - F2 - E1.

Polynomials are dicts {exponent tuple: Fraction} over (base gens..., U, S0, S1, F1, F2, E1),
truncated at total degree 5 and by the base nilpotency, so everything is exact and fast.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement

FIB = ("U", "S0", "S1", "F1", "F2", "E1")


class Base:
    """A smooth projective threefold base: generators of CH^1, a truncation rule for monomials,
    Chern roots (linear forms) and either a single top monomial (degree 1) or a full table
    kappa of degree-3 monomials (exponent tuples) -> intersection numbers."""

    def __init__(self, name, gens, caps, top, chern_factors, kbar, kappa=None):
        self.name, self.gens, self.caps, self.top = name, gens, caps, top
        self.chern_factors, self.kbar = chern_factors, kbar   # linear forms as dicts
        self.kappa = kappa if kappa is not None else {tuple(top): Fr(1)}


def P3():
    return Base("P3", ("H",), lambda m: m[0] <= 3, (3,), [{"H": 1}] * 4, {"H": 4})


def P1cubed():
    return Base("P1^3", ("a", "b", "c"), lambda m: max(m) <= 1, (1, 1, 1),
                [{"a": 2}, {"b": 2}, {"c": 2}], {"a": 2, "b": 2, "c": 2})


def P2xP1():
    return Base("P2xP1", ("a", "b"), lambda m: m[0] <= 2 and m[1] <= 1, (2, 1),
                [{"a": 1}] * 3 + [{"b": 2}], {"a": 3, "b": 2})


class Ring:
    def __init__(self, base, maxdeg=5):
        self.base, self.gens = base, base.gens + FIB
        self.n, self.nb, self.maxdeg = len(self.gens), len(base.gens), maxdeg
        self.idx = {g: i for i, g in enumerate(self.gens)}

    def ok(self, m):
        return sum(m) <= self.maxdeg and self.base.caps(m[:self.nb])

    def lin(self, d):
        out = {}
        for g, c in d.items():
            e = [0] * self.n
            e[self.idx[g]] = 1
            out[tuple(e)] = out.get(tuple(e), 0) + Fr(c)
        return {k: v for k, v in out.items() if v}

    def const(self, c):
        return {(0,) * self.n: Fr(c)} if c else {}

    @staticmethod
    def add(*ps):
        out = {}
        for p in ps:
            for k, v in p.items():
                out[k] = out.get(k, 0) + v
        return {k: v for k, v in out.items() if v}

    @staticmethod
    def scale(c, p):
        return {k: Fr(c) * v for k, v in p.items()} if c else {}

    def mul(self, a, b):
        out = {}
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                m = tuple(x + y for x, y in zip(k1, k2))
                if self.ok(m):
                    out[m] = out.get(m, 0) + v1 * v2
        return {k: v for k, v in out.items() if v}

    def prod(self, *ps):
        out = self.const(1)
        for p in ps:
            out = self.mul(out, p)
        return out

    def power(self, p, k):
        return self.prod(*([p] * k))

    def degree_part(self, p, d):
        return {k: v for k, v in p.items() if sum(k) == d}


class IxA:
    def __init__(self, base, W2, W3, alpha, beta):
        R = self.R = Ring(base)
        self.base = base
        L = R.lin
        self.W2, self.W3, self.alpha, self.beta = L(W2), L(W3), L(alpha), L(beta)
        self.Kbar = L(base.kbar)
        self.U, self.S0, self.S1, self.F1, self.F2, self.E1 = (L({g: 1}) for g in FIB)
        self.W = R.add(self.U, self.S0, self.alpha)
        self.V = R.add(self.U, self.S1, self.beta)
        m = R.scale
        self.tower = (("E1", self.W2, R.add(self.W, m(-1, self.F2))),
                      ("F2", R.add(self.W3, m(-1, self.F1)), self.W),
                      ("F1", self.W3, self.S1))
        self.Y = R.add(self.Kbar, m(3, self.U), m(2, self.S0), m(2, self.S1), self.alpha, self.beta,
                       m(-1, self.F1), m(-1, self.F2), m(-1, self.E1))

    # ---------------------------------------------------------------- fibre module pushforward
    def _mult(self, vec, g):
        R, a, b = self.R, self.alpha, self.beta
        amb = R.add(a, R.scale(-1, b))
        one = R.const(1)
        neg = lambda p: R.scale(-1, p)
        rules = {
            ("1", "U"): {"U": one}, ("1", "S0"): {"S0": one}, ("1", "S1"): {"S1": one},
            ("U", "U"): {"P": neg(one), "U": neg(a)}, ("U", "S0"): {"P": one},
            ("U", "S1"): {"P": one, "U": amb},
            ("S0", "U"): {"P": one}, ("S0", "S0"): {"P": neg(one), "S0": neg(a)}, ("S0", "S1"): {},
            ("S1", "U"): {"P": one, "U": amb}, ("S1", "S0"): {},
            ("S1", "S1"): {"P": neg(one), "U": neg(amb), "S1": neg(b)},
            ("P", "U"): {"P": neg(b)}, ("P", "S0"): {"P": R.add(b, neg(a))}, ("P", "S1"): {},
        }
        out = {}
        for k, c in vec.items():
            for k2, c2 in rules[(k, g)].items():
                out[k2] = R.add(out.get(k2, {}), R.mul(c, c2))
        return {k: v for k, v in out.items() if v}

    @lru_cache(None)
    def fibre_push(self, u, s0, s1):
        vec = {"1": self.R.const(1)}
        for g, n in (("U", u), ("S0", s0), ("S1", s1)):
            for _ in range(n):
                vec = self._mult(vec, g)
        return vec.get("P", {})

    # ---------------------------------------------------------------- integration over X5
    def push_E(self, k, A, B):
        R = self.R
        if k == 0:
            return R.const(1)
        if k == 1:
            return {}
        s = R.add(*[R.mul(R.power(A, i), R.power(B, k - 2 - i)) for i in range(k - 1)])
        return R.scale(-1, R.prod(A, B, s))

    @lru_cache(None)
    def integrate_monomial(self, m):
        R = self.R
        nb = R.nb
        for E, A, B in self.tower:
            i = R.idx[E]
            if m[i]:
                rest = list(m)
                rest[i] = 0
                return self.integrate(R.mul({tuple(rest): Fr(1)}, self.push_E(m[i], A, B)))
        base_e = m[:nb]
        u, s0, s1 = m[nb], m[nb + 1], m[nb + 2]
        cls = R.mul(self.fibre_push(u, s0, s1), {tuple(base_e) + (0,) * 6: Fr(1)})
        kap = self.base.kappa
        return sum((v * kap.get(k[:nb], 0) for k, v in cls.items() if not any(k[nb:])), Fr(0))

    def integrate(self, p):
        return sum((v * self.integrate_monomial(k) for k, v in p.items() if sum(k) == 5), Fr(0))

    def on_Y(self, p):
        return self.integrate(self.R.mul(p, self.Y))

    # ---------------------------------------------------------------- Chern classes
    def series_inv(self, D, deg=5):
        R = self.R
        return R.add(*[R.scale((-1) ** i, R.power(D, i)) for i in range(deg + 1)])

    def chern_X5(self):
        R = self.R
        c = R.prod(*[R.add(R.const(1), R.lin(f)) for f in self.base.chern_factors])
        for D in (self.U, self.V, self.W, self.S0, self.S1):
            c = R.mul(c, R.add(R.const(1), D))
        for E, A, B in reversed(self.tower):
            e = R.lin({E: 1})
            num = R.prod(R.add(R.const(1), e), R.add(R.const(1), A, R.scale(-1, e)),
                         R.add(R.const(1), B, R.scale(-1, e)))
            c = R.prod(c, num, self.series_inv(A), self.series_inv(B))
        return c

    def chern_Y(self):
        R = self.R
        c = R.mul(self.chern_X5(), self.series_inv(self.Y))
        return {d: R.degree_part(c, d) for d in range(5)}

    # ---------------------------------------------------------------- named classes
    def divisors(self):
        R = self.R
        out = {g: R.lin({g: 1}) for g in self.base.gens}
        out.update({"U": self.U, "S0": self.S0, "S1": self.S1, "F1": self.F1, "F2": self.F2,
                    "E1": self.E1})
        return out

    def products(self):
        D = self.divisors()
        names = list(D)
        return {f"{x}*{y}": self.R.mul(D[x], D[y]) for x, y in combinations_with_replacement(names, 2)}
