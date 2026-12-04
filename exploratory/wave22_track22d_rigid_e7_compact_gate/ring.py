"""Exact intersection theory on the smooth toric 6-fold V and on Y4 = B~ . W^ (route E1).

All classes are written in the Z-basis of Pic(V) given by the rays outside a fixed maximal
cone (each basis element is a toric divisor). Top intersections on V come from the
Stanley-Reisner/linear-equivalence recursion (distinct rays of a smooth cone give 1). For
Y4 = B~ . W^ (complete intersection), int_Y a = int_V a . [B~] . [W^] and
    c(T Y4) = prod_rho (1 + D_rho) / ((1 + [B~]) (1 + [W^])).
Polynomials in divisor classes are dicts {sorted tuple of basis ray indices: integer}.
"""
from __future__ import annotations

import itertools
from functools import lru_cache

import vfan


def pmul(p, q, maxdeg):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            if len(a) + len(b) > maxdeg:
                continue
            k = tuple(sorted(a + b))
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def padd(p, q, s=1):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}


def pdeg(p, d):
    return {k: v for k, v in p.items() if len(k) == d}


def linear(cls):
    return {(i,): c for i, c in cls.items() if c}


class YRing:
    def __init__(self, lift="L1+", seed=22041):
        d = vfan.y4_equations(lift, seed)
        self.lift = lift
        self.data = d
        v = self.v = d["V"]
        self.names = v.names
        self.basis = v.pic_basis()
        self.dim = v.dim
        fc = {}
        for c in v.cones:
            for k in range(len(c) + 1):
                for s in itertools.combinations(sorted(c), k):
                    fc.setdefault(frozenset(s), c)
        self._face_cone = fc
        self.B = self.cls_of_monomial(d["B"][0][1])
        self.W = self.cls_of_monomial(d["W"][0][1])
        assert all(self.cls_of_monomial(e) == self.B for _, e in d["B"])
        assert all(self.cls_of_monomial(e) == self.W for _, e in d["W"])
        self._int_cached = lru_cache(maxsize=None)(self._integral)
        self._quartic = {}

    # ------------------------------------------------------------------ classes
    def D(self, name):
        """Toric divisor D_name in the basis: dict basis ray index -> coefficient."""
        return self.v.to_basis({self.v.index(name): 1})

    def cls(self, combo):
        """{name: coeff} -> basis dict."""
        out = {}
        for n, a in combo.items():
            for k, c in self.D(n).items():
                out[k] = out.get(k, 0) + a * c
        return {k: c for k, c in out.items() if c}

    def cls_of_monomial(self, exps):
        return self.cls({n: e for n, e in zip(self.names, exps) if e})

    # ------------------------------------------------------------------ integration
    def _int(self, mono):
        """Top intersection of a sorted tuple of ray indices (zero supports are not cached)."""
        if frozenset(mono) not in self._face_cone:
            return 0
        return self._int_cached(mono)

    def _integral(self, mono):
        c = self._face_cone.get(frozenset(mono))
        if c is None:
            return 0
        if len(set(mono)) == self.dim:
            return 1
        counts = {}
        for r in mono:
            counts[r] = counts.get(r, 0) + 1
        rho = max(counts, key=lambda r: (counts[r], -r))
        m = self.v.dual_vector(c, rho)
        rest = list(mono)
        rest.remove(rho)
        total = 0
        for t in range(len(self.v.rays)):
            if t in c:
                continue
            coef = self.v.pairing(m, t)
            if coef:
                total -= coef * self._int(tuple(sorted(rest + [t])))
        return total

    def int_v(self, poly):
        """int_V of a polynomial (only degree-6 terms contribute)."""
        return sum(c * self._int(k) for k, c in poly.items() if len(k) == self.dim)

    def int_y(self, poly):
        """int_Y of a polynomial of degree 4 (other degrees dropped)."""
        bw = pmul(linear(self.B), linear(self.W), 2)
        return self.int_v(pmul(pdeg(poly, 4), bw, 6))

    def quartic(self, mono):
        """int_Y of one degree-4 monomial (sorted tuple of basis ray indices), cached."""
        if mono not in self._quartic:
            self._quartic[mono] = self.int_y({mono: 1})
        return self._quartic[mono]

    # ------------------------------------------------------------------ Chern classes
    def chern_y(self, maxdeg=4):
        one = {(): 1}
        tot = dict(one)
        for i in range(len(self.v.rays)):
            tot = pmul(tot, padd(one, linear(self.D(self.names[i]))), maxdeg)
        for cl in (self.B, self.W):
            inv = dict(one)
            pw = dict(one)
            for k in range(1, maxdeg + 1):
                pw = pmul(pw, linear(cl), maxdeg)
                inv = padd(inv, pw, (-1) ** k)
            tot = pmul(tot, inv, maxdeg)
        return tot

    def c1_zero_in_pic(self):
        """c1(V) - [B~] - [W^] = 0 in Pic(V) (Calabi-Yau condition, exact)."""
        tot = {}
        for n in self.names:
            for k, c in self.D(n).items():
                tot[k] = tot.get(k, 0) + c
        for cl in (self.B, self.W):
            for k, c in cl.items():
                tot[k] = tot.get(k, 0) - c
        return all(c == 0 for c in tot.values())

    def euler(self):
        c = self.chern_y(4)
        return self.int_y(pdeg(c, 4)), c


if __name__ == "__main__":
    import sys
    import time
    for L in sys.argv[1:] or ["L1+"]:
        t0 = time.process_time()
        R = YRing(L)
        chi, c = R.euler()
        print(L, "c1=0:", R.c1_zero_in_pic(), "chi =", chi, "cpu", round(time.process_time() - t0, 1), flush=True)
