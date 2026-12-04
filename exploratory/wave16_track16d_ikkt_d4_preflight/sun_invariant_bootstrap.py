"""Task P4 bracket attempt: a general-N invariant loop-equation bootstrap with fermion insertions.

Invariants (any SU(N), F = N^2 - 1, n_b = 4F real coordinates, c = 4 Omega^2):
  r = sum_I Tr X_I^2 (x-degree 2),  s = S4 = -1/4 sum Tr[X_I,X_J]^2 (degree 4),  u = |grad S4|^2 (degree 6),
  tau = tr K,  K = (H^dag H + c)^{-1}       (two-fermion insertion: Omega d/dOmega log Pf = c tau),
  sig = grad S4 . grad log Pf               (two-fermion insertion along the gradient flow of S4).
Exact identities used (checked numerically in the tests): tr H^dag H = 4 N r,  Lap S4 = 6 N r,
x.grad S4 = 4 s,  x.grad log Pf = 2F - c tau.
Loop equations
  radial   V = q x:        < q (n_b + deg q + 2F - 4 s - 2 Omega^2 r) - c q tau > = 0
  gradient V = q grad S4:  < 6N q r + grad q.grad S4 - q u - 8 Omega^2 q s + q sig > = 0   (q in R[r, s])
Provable pointwise bounds (localising matrices)
  r >= 0, s >= 0, u >= 0;  s <= 3 r^2 / 8 (refined Boettcher-Wenzel);  u r >= 16 s^2 (Cauchy-Schwarz);
  Kramers pairs (antiunitary Theta = i s2 K with Theta H Theta^-1 = -H, Theta^2 = -1) give
  lambda_max(H^dag H) <= tr/2 = 2 N r, hence by Jensen and the convex chord
      4F^2 / (4 N r + 2 F c) <= tau <= 2F/c - 4 N r / (c (2 N r + c));
  |sig| <= sqrt(2F - c tau) sqrt(4 N u / c)  ->  [[2F - c tau, sig], [sig, 4N u / c]] PSD pointwise.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction

from sdp_tools import LinearProgramBuilder

DEG = (2, 4, 6)     # x-degrees of r, s, u


def xdeg(mono):
    return sum(d * e for d, e in zip(DEG, mono))


def monos(maxdeg, use_u=True):
    out = []
    for a in range(maxdeg // 2 + 1):
        for b in range(maxdeg // 4 + 1):
            for c in range((maxdeg // 6 + 1) if use_u else 1):
                m = (a, b, c)
                if xdeg(m) <= maxdeg:
                    out.append(m)
    out.sort(key=lambda m: (xdeg(m), m))
    return out


def madd(*ms):
    return tuple(sum(t) for t in zip(*ms))


class InvariantBootstrap:
    def __init__(self, N, omega2=Fraction(1), D=12, use_gradient=True, use_u=True, scales=(1, 1, 1)):
        # scales (sr, ss, su): exact rational rescaling r = sr * rhat etc.  Variables are moments of the
        # rescaled invariants; this only improves conditioning (all coefficients stay exact).
        self.sc = tuple(Fraction(v) for v in scales)
        self.N = N
        self.F = N * N - 1
        self.om2 = Fraction(omega2)
        self.c = 4 * self.om2
        self.D = D
        self.use_gradient = use_gradient
        self.use_u = use_u
        self.lp = LinearProgramBuilder()
        self.counts = {}
        self._build()

    # variables: ("m", mono) polynomial moments, ("t", mono) <mono tau>, ("g", mono) <mono sig>
    def v(self, kind, mono):
        lim = self.D if kind in ("m", "t") else self.D - 2
        if xdeg(mono) > lim or (not self.use_u and mono[2] > 0):
            return None
        return self.lp.var((kind, mono))

    def scale(self, mono):
        return self.sc[0] ** mono[0] * self.sc[1] ** mono[1] * self.sc[2] ** mono[2]

    def expr(self, terms):
        """terms: list of (kind, mono, coef) -> dict var->coef or None if out of range.
        The variable for (kind, mono) is the moment of the rescaled monomial, so the original moment is
        scale(mono) * variable."""
        out = {}
        for kind, mono, coef in terms:
            j = self.v(kind, mono)
            if j is None:
                return None
            out[j] = out.get(j, 0) + Fraction(coef) * self.scale(mono)
        return out

    def _build(self):
        lp = self.lp
        N, F, om2, c = self.N, self.F, self.om2, self.c
        nb = 4 * F
        j0 = self.v("m", (0, 0, 0))
        lp.add_eq({j0: 1}, Fraction(-1))
        n_rad = n_grad = 0
        R, S, U = (1, 0, 0), (0, 1, 0), (0, 0, 1)
        for q in monos(self.D, self.use_u):
            dq = xdeg(q)
            terms = [("m", q, nb + dq + 2 * F), ("m", madd(q, S), -4), ("m", madd(q, R), -2 * om2),
                     ("t", q, -c)]
            e = self.expr(terms)
            if e is not None:
                lp.add_eq(e)
                n_rad += 1
            if self.use_gradient and q[2] == 0 and self.use_u:
                a, b, _ = q
                terms = [("m", madd(q, R), 6 * N), ("m", madd(q, U), -1), ("m", madd(q, S), -8 * om2),
                         ("g", q, 1)]
                if a > 0:
                    terms.append(("m", (a - 1, b + 1, 0), 8 * a))
                if b > 0:
                    terms.append(("m", (a, b - 1, 1), b))
                e = self.expr(terms)
                if e is not None:
                    lp.add_eq(e)
                    n_grad += 1
        # ---------------- positivity
        half = self.D // 2

        def loc_block(name, weight_terms, basis):
            # weight_terms: list of (kind, mono_offset, coef)
            ok = True
            entries = {}
            n = len(basis)
            for cc in range(n):
                for rr in range(cc + 1):
                    base = madd(basis[rr], basis[cc])
                    e = self.expr([(k, madd(base, mo), co) for (k, mo, co) in weight_terms])
                    if e is None:
                        ok = False
                        break
                    entries[(rr, cc)] = (e, Fraction(0))
                if not ok:
                    break
            if ok and n > 0:
                lp.psd.append((name, n, entries))

        def basis_deg(maxd):
            return monos(maxd, self.use_u)

        Z = (0, 0, 0)
        loc_block("moment", [("m", Z, 1)], basis_deg(half))
        loc_block("loc_r", [("m", R, 1)], basis_deg((self.D - 2) // 2))
        loc_block("loc_s", [("m", S, 1)], basis_deg((self.D - 4) // 2))
        loc_block("loc_bw", [("m", (2, 0, 0), Fraction(3, 8)), ("m", S, -1)], basis_deg((self.D - 4) // 2))
        if self.use_u:
            loc_block("loc_u", [("m", U, 1)], basis_deg((self.D - 6) // 2))
            loc_block("loc_cs", [("m", (1, 0, 1), 1), ("m", (0, 2, 0), -16)], basis_deg((self.D - 8) // 2))
        # tau bounds
        loc_block("tau_pos", [("t", Z, 1)], basis_deg(half))
        loc_block("tau_jensen", [("t", R, 4 * N), ("t", Z, 2 * F * c), ("m", Z, -4 * F * F)],
                  basis_deg((self.D - 2) // 2))
        loc_block("tau_chord", [("m", R, 2 * N * 2 * F - 4 * N), ("m", Z, 2 * F * c),
                                ("t", R, -c * 2 * N), ("t", Z, -c * c)], basis_deg((self.D - 2) // 2))
        # sigma 2x2 block localiser, assembled as a 2n x 2n PSD matrix
        if self.use_gradient and self.use_u:
            basis = basis_deg((self.D - 6) // 2)
            n = len(basis)
            entries = {}
            ok = True
            for cc in range(2 * n):
                for rr in range(cc + 1):
                    i, bi = divmod(rr, n)
                    jj, bj = divmod(cc, n)
                    base = madd(basis[bi], basis[bj])
                    if i == 0 and jj == 0:
                        terms = [("m", base, 2 * F), ("t", base, -c)]
                    elif i == 1 and jj == 1:
                        terms = [("m", madd(base, U), Fraction(4 * N) / c)]
                    else:
                        terms = [("g", base, 1)]
                    e = self.expr(terms)
                    if e is None:
                        ok = False
                        break
                    entries[(rr, cc)] = (e, Fraction(0))
                if not ok:
                    break
            if ok and n > 0:
                lp.psd.append(("sigma_cs", 2 * n, entries))
        self.counts = {"n_vars": len(lp.var_names), "n_radial": n_rad, "n_gradient": n_grad,
                       "psd": [(p[0], p[1]) for p in lp.psd]}

    def target(self):
        """<Tr X_1^2 / N> = <r> / (4N) by SO(4) symmetry."""
        j = self.lp.var_index[("m", (1, 0, 0))]
        return {j: Fraction(1, 4 * self.N) * self.sc[0]}

    def bracket(self):
        t0 = time.process_time()
        lo = self.lp.solve(self.target(), "min")
        hi = self.lp.solve(self.target(), "max")
        self._last = (lo, hi)
        return {"lower": lo["value"], "upper": hi["value"], "status": [lo["status"], hi["status"]],
                "cpu_seconds": time.process_time() - t0}

    def moment_estimates(self):
        """Midpoint estimates of <r>, <s>, <u> (original units) from the last solve, for rescaling."""
        lo, hi = self._last
        out = []
        for mono in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            j = self.lp.var_index.get(("m", mono))
            if j is None:
                out.append(None)
                continue
            out.append(0.5 * float(self.scale(mono)) * (lo["x"][j] + hi["x"][j]))
        return out


def dyadic(v):
    import math
    return Fraction(2) ** int(round(math.log2(max(v, 1e-12))))


def scan(N, Ds=(8, 12, 16, 20, 24), omega2=Fraction(1)):
    out = []
    scales = (1, 1, 1)
    for D in Ds:
        bs = InvariantBootstrap(N, omega2, D=D, scales=scales)
        r = bs.bracket()
        est = bs.moment_estimates()
        row = {"N": N, "D": D, "scales": [str(s) for s in scales], **bs.counts,
               **{k: r[k] for k in ("lower", "upper", "status", "cpu_seconds")}}
        out.append(row)
        if all(e is not None and e > 0 for e in est):
            scales = tuple(dyadic(e) for e in est)
        elif est[0] and est[1]:
            scales = (dyadic(est[0]), dyadic(est[1]), scales[2])
    return out


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for row in scan(N):
        print(json.dumps(row))
    _ = itertools
