"""Task P3: SU(2) loop-equation + positivity bootstrap with the fermion-insertion hierarchy.

Variables (all SO(3)_gauge x SO(4) invariant, written in colour-Gram eigenvalues g = (g1, g2, g3)):
  m_a = < g^a >                 bosonic moments of the positive measure  Pf e^{-S_b} dX
  n_a = < g^a / Pf >            fermion-insertion moments.  For SU(2) every invariant contraction of
                                the fermion propagator K = (H^dag H + 4 Omega^2)^{-1} (the Pfaffian
                                cofactor / Pf) is of this form, e.g. tr K = 2 (3c + 2 e1)(c + 2 e1)/Pf
                                with c = 4 Omega^2, and d log Pf / dg_i = (d Pf / dg_i) / Pf.
Symmetric under permutations of g (m_a = m_{sort(a)}).

Constraints
  * loop (Schwinger-Dyson) equations from the multi-trace vector fields
        delta X_I = (G^k)_{IJ} X_J * b(invariants),  i.e.  v_i = g_i^{k+1} b(g) in reduced form,
    <div v> + <v . grad log|Delta|> - <v . grad W> + <v . grad Pf / Pf> = 0, with the last term
    the Pfaffian-cofactor (fermion two-point) insertion;
  * the cofactor hierarchy  < g^a Pf * (1/Pf) > = < g^a >;
  * positivity: moment and localizing matrices of the positive measures rho and rho/Pf on g_i >= 0,
    and 1/Pf <= 1/(64 Omega^6) (since Pf >= (2 Omega)^6 pointwise).
Level conventions (decisions.tsv D09, D10): bosonic moments m_a have x-degree <= L (g-degree <= L/2);
insertion moments n_a = <g^a / Pf> have numerator g-degree <= L/2 + n_extra.  n_extra = 0 is the strict
reading (every moment of either functional has x-degree <= L); n_extra = 1 is the declared headline
convention (numerator x-degree <= L + 2, net scaling dimension <= L - 4 since Pf has x-degree 6).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction

import numpy as np

from sdp_tools import LinearProgramBuilder


def monomials(nvar, maxdeg):
    out = []
    for d in range(maxdeg + 1):
        for a in itertools.product(range(d + 1), repeat=nvar):
            if sum(a) == d:
                out.append(a)
    return out


def padd(p, q, s=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0:
            del r[k]
    return r


def pmul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def pdiff(p, i):
    r = {}
    for k, v in p.items():
        if k[i] > 0:
            kk = list(k)
            kk[i] -= 1
            r[tuple(kk)] = r.get(tuple(kk), 0) + v * k[i]
    return r


def deg(p):
    return max((sum(k) for k in p), default=0)


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def gvar(i):
    return {E[i]: Fraction(1)}


ONE = {(0, 0, 0): Fraction(1)}


def e1poly():
    return {E[0]: Fraction(1), E[1]: Fraction(1), E[2]: Fraction(1)}


def e3poly():
    return {(1, 1, 1): Fraction(1)}


def pf_poly(om2: Fraction):
    """Pf = 16 Omega^2 (e1 + 2 Omega^2)^2 + 32 e3."""
    s = padd(e1poly(), {(0, 0, 0): 2 * om2})
    return padd({k: 16 * om2 * v for k, v in pmul(s, s).items()}, {k: 32 * v for k, v in e3poly().items()})


def msym(lam):
    """Monomial symmetric polynomial m_lambda(g1, g2, g3)."""
    lam = tuple(lam) + (0,) * (3 - len(lam))
    return {p: Fraction(1) for p in set(itertools.permutations(lam))}


def key(a):
    return tuple(sorted(a, reverse=True))


class SU2Bootstrap:
    def __init__(self, omega2=Fraction(1), L=8, n_extra=1, use_fermion=True, loc_products=True,
                 insertion_sd=True, e3_fields=True):
        self.om2 = Fraction(omega2)
        self.L = L
        self.Dm = L // 2                      # g-degree of bosonic moments (x-degree <= L)
        # numerator g-degree of insertion moments <g^a/Pf>: L//2 + n_extra (see LEVEL_CONVENTIONS)
        self.Dn = L // 2 + n_extra
        self.n_extra = n_extra
        self.use_fermion = use_fermion
        self.loc_products = loc_products
        self.insertion_sd = insertion_sd
        self.e3_fields = e3_fields
        self.P = pf_poly(self.om2)
        self.dP = [pdiff(self.P, i) for i in range(3)]
        self.lp = LinearProgramBuilder()
        self.counts = {}
        self._build()

    # expectation maps
    def Em(self, p):
        out = {}
        for k, v in p.items():
            if sum(k) > self.Dm:
                return None
            j = self.lp.var(("m", key(k)))
            out[j] = out.get(j, 0) + v
        return out

    def En(self, p):
        out = {}
        for k, v in p.items():
            if sum(k) > self.Dn:
                return None
            j = self.lp.var(("n", key(k)))
            out[j] = out.get(j, 0) + v
        return out

    def _build(self):
        lp = self.lp
        om2 = self.om2
        # normalisation m_0 = 1
        j0 = lp.var(("m", (0, 0, 0)))
        lp.add_eq({j0: 1}, Fraction(-1))
        for a in monomials(3, self.Dm):
            self.Em({a: 1})
        if self.use_fermion:
            for a in monomials(3, self.Dn):
                self.En({a: 1})
        n_sd = 0
        n_cof = 0
        # ---------------- Schwinger-Dyson equations
        e1 = e1poly()
        for (v, T) in self.fields():
            mpart = self.Em(T)
            if mpart is None:
                continue
            if self.use_fermion:
                U = {}
                for i in range(3):
                    U = padd(U, pmul(v[i], self.dP[i]))
                npart = self.En(U)
                if npart is None:
                    continue
                for jj, cc in npart.items():
                    mpart[jj] = mpart.get(jj, 0) + cc
            else:
                # without insertion variables the fermion term cannot be written: skip
                continue
            lp.add_eq(mpart)
            n_sd += 1
        # ---------------- loop equations of the fermion-insertion functional n (rho/Pf = |Delta| e^{-W})
        n_sdn = 0
        if self.use_fermion and self.insertion_sd:
            for (v, T) in self.fields():
                npart = self.En(T)
                if npart is None:
                    continue
                lp.add_eq(npart)
                n_sdn += 1
        # ---------------- cofactor hierarchy  <g^a P / P> = <g^a>
        if self.use_fermion:
            for a in monomials(3, self.Dm):
                if a != key(a):
                    continue
                npart = self.En(pmul({a: Fraction(1)}, self.P))
                if npart is None:
                    continue
                mpart = self.Em({a: Fraction(1)})
                row = dict(npart)
                for jj, cc in mpart.items():
                    row[jj] = row.get(jj, 0) - cc
                lp.add_eq(row)
                n_cof += 1
        # ---------------- positivity
        n_psd = 0

        def add_block(name, basis, weight, E):
            nonlocal n_psd

            def entry(r, c):
                p = pmul(pmul({basis[r]: Fraction(1)}, {basis[c]: Fraction(1)}), weight)
                ex = E(p)
                return ex, Fraction(0)
            lp.add_psd(name, len(basis), entry)
            n_psd += 1

        def basis_for(maxdeg):
            return monomials(3, maxdeg)

        dm = self.Dm // 2
        add_block("m_moment", basis_for(dm), ONE, self.Em)
        dl = (self.Dm - 1) // 2
        add_block("m_loc_g1", basis_for(dl), gvar(0), self.Em)
        if self.loc_products and self.Dm >= 2:
            dl2 = (self.Dm - 2) // 2
            add_block("m_loc_g1g2", basis_for(dl2), {(1, 1, 0): Fraction(1)}, self.Em)
            if self.Dm >= 3:
                dl3 = (self.Dm - 3) // 2
                add_block("m_loc_g1g2g3", basis_for(dl3), {(1, 1, 1): Fraction(1)}, self.Em)
        if self.use_fermion:
            dn = self.Dn // 2
            add_block("n_moment", basis_for(dn), ONE, self.En)
            add_block("n_loc_g1", basis_for((self.Dn - 1) // 2), gvar(0), self.En)
            if self.loc_products and self.Dn >= 2:
                add_block("n_loc_g1g2", basis_for((self.Dn - 2) // 2), {(1, 1, 0): Fraction(1)}, self.En)
                if self.Dn >= 3:
                    add_block("n_loc_g1g2g3", basis_for((self.Dn - 3) // 2), {(1, 1, 1): Fraction(1)}, self.En)
            # 1/Pf <= 1/(64 Omega^6):  (1/(64 Omega^6)) m - n  PSD
            cap = Fraction(1) / (64 * om2 ** 3)
            basis = basis_for(min(self.Dm, self.Dn) // 2)

            def entry_cap(r, c):
                a = tuple(x + y for x, y in zip(basis[r], basis[c]))
                ex_m = self.Em({a: cap})
                ex_n = self.En({a: Fraction(1)})
                row = dict(ex_m)
                for jj, cc in ex_n.items():
                    row[jj] = row.get(jj, 0) - cc
                return row, Fraction(0)
            lp.add_psd("cap_1_over_Pf", len(basis), entry_cap)
            n_psd += 1
        self.counts = {"n_vars": len(lp.var_names), "n_sd_equations": n_sd, "n_insertion_sd_equations": n_sdn,
                       "n_cofactor_equations": n_cof,
                       "n_psd_blocks": n_psd, "psd_sizes": [b[1] for b in lp.psd], "Dm": self.Dm, "Dn": self.Dn}

    def fields(self):
        """Equivariant polynomial fields vanishing on the faces g_i = 0, with the bosonic part of the
        loop equation T = div v + v.grad log|Delta| - v.grad W (W = e2 + Omega^2 e1).
        Families: v_i = g_i^{k+1} b(g) and v_i = e3 g_i^k b(g), b monomial-symmetric."""
        om2 = self.om2
        e1 = e1poly()
        maxd = max(self.Dm, self.Dn)
        out = []
        fams = [("gk", k) for k in range(0, maxd + 1)]
        if self.e3_fields:
            fams += [("e3gk", k) for k in range(0, maxd + 1)]
        for fam, k in fams:
            for bd in range(0, maxd + 1):
                for lam in partitions_upto3(bd):
                    b = msym(lam)
                    if fam == "gk":
                        base = [{tuple((k + 1) * (i == t) for t in range(3)): Fraction(1)} for i in range(3)]
                        kk = k + 1          # v_i = g_i^{kk} b
                        pre = b
                    else:
                        base = [{tuple(1 + k * (i == t) for t in range(3)): Fraction(1)} for i in range(3)]
                        kk = k              # v_i = e3 g_i^{k} b
                        pre = pmul(b, e3poly())
                    v = [pmul(base[i], b) for i in range(3)]
                    if deg(v[0]) + 1 > maxd:
                        continue
                    T = {}
                    for i in range(3):
                        T = padd(T, pdiff(v[i], i))
                    # v . grad log|Delta| = pre * sum_{i<j} (g_i^kk - g_j^kk)/(g_i - g_j)
                    hk = {}
                    if kk >= 1:
                        for (i, j) in ((0, 1), (0, 2), (1, 2)):
                            for r in range(kk):
                                mon = [0, 0, 0]
                                mon[i] += r
                                mon[j] += kk - 1 - r
                                hk = padd(hk, {tuple(mon): Fraction(1)})
                    T = padd(T, pmul(pre, hk))
                    for i in range(3):
                        gradW = padd(padd(e1, gvar(i), -1), {(0, 0, 0): om2})
                        T = padd(T, pmul(v[i], gradW), -1)
                    out.append((v, T))
        return out

    def target(self):
        """<Tr X_1^2 / N> = <e1>/8 = 3 <g1>/8."""
        j = self.lp.var_index[("m", (1, 0, 0))]
        return {j: Fraction(3, 8)}

    def bracket(self):
        t0 = time.process_time()
        lo = self.lp.solve(self.target(), "min")
        hi = self.lp.solve(self.target(), "max")
        return {"lower": lo["value"], "upper": hi["value"], "status_lower": lo["status"],
                "status_upper": hi["status"], "cpu_seconds": time.process_time() - t0,
                "raw_lower": lo, "raw_upper": hi}


def partitions_upto3(d):
    out = []
    for a in range(d, -1, -1):
        for b in range(min(a, d - a), -1, -1):
            c = d - a - b
            if 0 <= c <= b:
                out.append((a, b, c))
    return out


if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    nx = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    bs = SU2Bootstrap(Fraction(1), L=L, n_extra=nx)
    print(json.dumps(bs.counts))
    r = bs.bracket()
    print(r["lower"], r["upper"], r["status_lower"], r["status_upper"], r["cpu_seconds"])
    exact = 0.43699099497108457
    print("width rel", (r["upper"] - r["lower"]) / exact, "contains", r["lower"] <= exact <= r["upper"])
    _ = np
