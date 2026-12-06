"""Rigorous certification that C_inf(b) = int_0^1 phi(p) J0(b p) dp > 0 for all b >= 0
(the l -> infinity, fixed-impact-parameter limit of m^4 Lambda1[Ig1] and m^4 Lambda1[Ig2]).

Exact decomposition (v = 1/b):
  I_n = int_0^1 p^n J0(bp) dp,  I_1 = J1 v,  I_n = J1 v + (n-1) J0 v^2 - (n-1)^2 v^2 I_{n-2},
  I_0 = J0 + v + (pi/2)(J1 K0 - J0 K1),   K_nu = H_nu - Y_nu (Struve minus Neumann; Wronskian gives v).
  K0 = (2/pi) int_0^inf e^{-bt} (1+t^2)^(-1/2) dt,  K1 = (2b/pi) int_0^inf e^{-bt} (1+t^2)^(1/2) dt  (DLMF 11.5.2)
Taylor partial sums of (1+s)^(-1/2) and (1+s)^(1/2) (s = t^2) have remainders bounded by the first omitted
term (completely monotone derivatives), so
  K0 = (2/pi) [sum_{k<N} c_k (2k)! v^(2k+1) + r0],  |r0| <= |c_N| (2N)! v^(2N+1)
  K1 = (2/pi) [sum_{k<N} d_k (2k)! v^(2k)   + r1],  |r1| <= |d_N| (2N)! v^(2N)
Then C_inf = G v + P J0 + Q J1 with exact polynomials in v plus enclosed remainders:
  P = A - G (sum d_k (2k)! v^(2k) + r1),  Q = B + G (sum c_k (2k)! v^(2k+1) + r0).
Regions:  [0, B_low]: direct arb 1F2 enclosure on ball intervals;  [B_low, B_hi]: arb J0/J1 at ball b with the
exact P, Q (adaptive bisection);  [B_hi, inf): monotone amplitude bound with |J0| <= sqrt(2/(pi x)) and
x (J1^2+Y1^2) decreasing (DLMF 10.18.iii) so |J1(x)| <= sqrt(B_hi M1(B_hi)^2 / x).
"""
from fractions import Fraction as Fr
import json
import sys
import time

import sympy as sp
from flint import arb, ctx

V = sp.symbols("v", positive=True)
NSER = 14


def phi_coeffs(c1):
    inner = [0, c1, (sp.Integer(2100) - 51 * c1) / 8, sp.Integer(63) * (c1 - 60) / 8]
    cube = [1, -3, 3, -1]
    out = [sp.Integer(0)] * 7
    for i, a in enumerate(cube):
        for j, b in enumerate(inner):
            out[i + j] += a * b
    return [sp.Rational(c) for c in out]


def decomposition(c1, weights=None):
    """Return exact polynomials (in v) G, P_trunc, Q_trunc and remainder multipliers for sum_n w_n I_n."""
    # represent I_n = (aJ0, aJ1, aI0) coefficient triple, polynomials in v
    I = {0: (sp.Integer(0), sp.Integer(0), sp.Integer(1)), 1: (sp.Integer(0), V, sp.Integer(0))}
    for n in range(2, 7):
        a0, a1, a2 = I[n - 2]
        f = (n - 1) ** 2 * V**2
        I[n] = (sp.expand((n - 1) * V**2 - f * a0), sp.expand(V - f * a1), sp.expand(-f * a2))
    ph = phi_coeffs(c1) if weights is None else weights
    A = sp.expand(sum(ph[n] * I[n][0] for n in range(7)))
    B = sp.expand(sum(ph[n] * I[n][1] for n in range(7)))
    Gc = sp.expand(sum(ph[n] * I[n][2] for n in range(7)))  # coefficient of I_0
    # I_0 = J0 + v + (pi/2)(J1 K0 - J0 K1)
    ck = [sp.binomial(sp.Rational(-1, 2), k) * sp.factorial(2 * k) for k in range(NSER + 1)]
    dk = [sp.binomial(sp.Rational(1, 2), k) * sp.factorial(2 * k) for k in range(NSER + 1)]
    S0 = sum(ck[k] * V ** (2 * k + 1) for k in range(NSER))
    S1 = sum(dk[k] * V ** (2 * k) for k in range(NSER))
    P = sp.expand(A + Gc - Gc * S1)
    Q = sp.expand(B + Gc * S0)
    Rat = sp.expand(Gc * V)
    rem0 = abs(ck[NSER])  # |r0| <= rem0 v^(2N+1)
    rem1 = abs(dk[NSER])  # |r1| <= rem1 v^(2N)
    return Rat, P, Q, Gc, rem0, rem1


def poly_coeffs(expr):
    p = sp.Poly(expr, V)
    return {m[0]: Fr(int(sp.numer(c)), int(sp.denom(c))) for m, c in zip(p.monoms(), p.coeffs())}


def arb_poly(coeffs, v):
    tot = arb(0)
    for k, c in coeffs.items():
        tot += arb(c.numerator) / arb(c.denominator) * v**k
    return tot


class Cert:
    def __init__(self, c1s):
        c1 = sp.Rational(c1s)
        self.c1s = c1s
        cf = Fr(c1s)
        self.inner = [Fr(0), cf, (Fr(2100) - 51 * cf) / 8, Fr(63) * (cf - 60) / 8]
        Rat, P, Q, Gc, rem0, rem1 = decomposition(c1)
        self.rat = poly_coeffs(Rat)
        self.P = poly_coeffs(P)
        self.Q = poly_coeffs(Q)
        self.G = poly_coeffs(Gc)
        self.rem0 = Fr(int(sp.numer(rem0)), int(sp.denom(rem0)))
        self.rem1 = Fr(int(sp.numer(rem1)), int(sp.denom(rem1)))
        self.ph = [Fr(int(sp.numer(c)), int(sp.denom(c))) for c in phi_coeffs(c1)]
        # derivative: C'(b) = v [J0 sum_n a_n - sum_n (n+1) a_n I_n]
        wd = [(n + 1) * c for n, c in enumerate(phi_coeffs(c1))]
        Rd, Pd, Qd, Gd, _, _ = decomposition(c1, wd)
        self.d_rat, self.d_P, self.d_Q, self.d_G = poly_coeffs(Rd), poly_coeffs(Pd), poly_coeffs(Qd), poly_coeffs(Gd)
        self.sum_a = sum(self.ph)
        # crude global bound |C'(b)| <= max|J1| int_0^1 |phi| p dp <= 0.582 int psi p dp  (|J1| < 0.5819 on R)
        self.dlow = Fr(582, 1000) * self.psi_moment(1)

    def psi_moment(self, n):
        a1 = abs(self.ph[1]) if False else None
        c = [abs(x) for x in self.inner]
        cube = [1, -3, 3, -1]
        return sum(Fr(cube[i]) * c[j] / (i + j + n + 1) for i in range(4) for j in range(4))

    def _enc(self, rat, P, Q, G, b):
        v = 1 / b
        g = arb_poly(G, v)
        r0 = arb(0, 1) * (arb(self.rem0.numerator) / self.rem0.denominator) * v ** (2 * NSER + 1)
        r1 = arb(0, 1) * (arb(self.rem1.numerator) / self.rem1.denominator) * v ** (2 * NSER)
        return arb_poly(rat, v) + (arb_poly(P, v) - g * r1) * b.bessel_j(0) + (arb_poly(Q, v) + g * r0) * b.bessel_j(1)

    def deriv(self, b):
        v = 1 / b
        return v * (b.bessel_j(0) * (arb(self.sum_a.numerator) / self.sum_a.denominator)
                    - self._enc(self.d_rat, self.d_P, self.d_Q, self.d_G, b))

    def certify_mv(self, lo, hi, fpoint, dsup, chunk=Fr(1, 2), max_boxes=5_000_000):
        """Mean-value certificate on [lo,hi]: C(b) >= C(mid) - r sup|C'| on each box."""
        lo, hi = Fr(lo), Fr(hi)
        n = int((hi - lo) / chunk) + 1
        edges = [min(lo + i * chunk, hi) for i in range(n + 1)]
        stack = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1) if edges[i] < edges[i + 1]][::-1]
        boxes, minlow, minw = 0, None, None
        while stack:
            a, b = stack.pop()
            boxes += 1
            if boxes > max_boxes:
                return {"status": "UNDECIDED", "boxes": boxes, "at": float(a)}
            mid, r = (a + b) / 2, (b - a) / 2
            ar = arb(r.numerator) / r.denominator
            pm = fpoint(arb(mid.numerator) / mid.denominator)
            if pm < 0:
                return {"status": "NEGATIVE", "at": float(mid), "value": float(pm.mid())}
            ball = arb(mid.numerator) / mid.denominator + arb(0, 1) * ar
            low = pm - ar * dsup(ball)
            if low > 0:
                lv = float(low.lower())
                minlow = lv if minlow is None else min(minlow, lv)
                minw = float(b - a) if minw is None else min(minw, float(b - a))
                continue
            if b - a < Fr(1, 10**12):
                return {"status": "UNDECIDED", "boxes": boxes, "at": float(a)}
            stack.append((mid, b))
            stack.append((a, mid))
        return {"status": "POSITIVE", "boxes": boxes, "min_lower": minlow, "min_box_width": minw}

    def enclose_mid(self, b):
        """Enclosure of C_inf on the ball b (b an arb ball), via the J/K decomposition."""
        v = 1 / b
        g = arb_poly(self.G, v)
        r0 = arb(0, 1) * (arb(self.rem0.numerator) / self.rem0.denominator) * v ** (2 * NSER + 1)
        r1 = arb(0, 1) * (arb(self.rem1.numerator) / self.rem1.denominator) * v ** (2 * NSER)
        P = arb_poly(self.P, v) - g * r1
        Q = arb_poly(self.Q, v) + g * r0
        return arb_poly(self.rat, v) + P * b.bessel_j(0) + Q * b.bessel_j(1)

    def enclose_low(self, b):
        """Enclosure via 1F2: I_n = 1F2((n+1)/2; (n+3)/2, 1; -b^2/4)/(n+1)."""
        z = -(b * b) / 4
        tot = arb(0)
        for n, a in enumerate(self.ph):
            if a == 0:
                continue
            h = z.hypgeom([arb(n + 1) / 2], [arb(n + 3) / 2, arb(1)]) if False else arb.hypgeom(
                z, [arb(n + 1) / 2], [arb(n + 3) / 2, arb(1)])
            tot += arb(a.numerator) / a.denominator * h / (n + 1)
        return tot

    def certify_interval(self, lo, hi, fn, max_boxes=2_000_000, chunk=Fr(1, 2)):
        lo, hi = Fr(lo), Fr(hi)
        n = int((hi - lo) / chunk) + 1
        edges = [min(lo + i * chunk, hi) for i in range(n + 1)]
        stack = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1) if edges[i] < edges[i + 1]][::-1]
        boxes, minlow = 0, None
        while stack:
            a, b = stack.pop()
            boxes += 1
            if boxes > max_boxes:
                return {"status": "UNDECIDED", "boxes": boxes, "at": float(a)}
            mid = (a + b) / 2
            rad = (b - a) / 2
            ball = arb(mid.numerator) / mid.denominator + arb(0, 1) * (arb(rad.numerator) / rad.denominator)
            enc = fn(ball)
            if enc > 0:
                low = enc.lower()
                if minlow is None or low < minlow:
                    minlow = low
                continue
            # check midpoint for a certified negative value
            pm = fn(arb(mid.numerator) / mid.denominator)
            if pm < 0:
                return {"status": "NEGATIVE", "at": float(mid), "value": float(pm.mid())}
            if b - a < Fr(1, 10**9):
                return {"status": "UNDECIDED", "boxes": boxes, "at": float(a)}
            stack.append((mid, b))
            stack.append((a, mid))
        return {"status": "POSITIVE", "boxes": boxes, "min_lower": float(minlow) if minlow is not None else None}

    def tail(self, bhi):
        """Rigorous b >= bhi: f(v) = Rat/v^3 - (|P|+|g r1|) |J0| / v^3 - (|Q|+|g r0|) |J1| / v^3 >= 0."""
        vmax = arb(1) / bhi
        absP = sum(abs(c) for k, c in self.P.items()) if False else None
        # check that every subtracted term carries v^k with k >= 3 (so monotone after dividing by v^3)
        lead = min(self.rat)
        assert lead == 3, f"rational part starts at v^{lead}"
        rat_low = arb(self.rat[3].numerator) / self.rat[3].denominator
        for k, c in self.rat.items():
            if k > 3 and c < 0:
                rat_low += arb(c.numerator) / c.denominator * vmax ** (k - 3)
        def abs_bound(coeffs, extra):
            tot = arb(0)
            for k, c in coeffs.items():
                assert k >= 3, f"oscillatory coefficient at v^{k} < v^3"
                tot += abs(arb(c.numerator) / c.denominator) * vmax ** (k - 3)
            return tot + extra
        gabs = sum(abs(arb(c.numerator) / c.denominator) * vmax**k for k, c in self.G.items())
        r1 = gabs * (arb(self.rem1.numerator) / self.rem1.denominator) * vmax ** (2 * NSER - 3)
        r0 = gabs * (arb(self.rem0.numerator) / self.rem0.denominator) * vmax ** (2 * NSER + 1 - 3)
        Pb = abs_bound(self.P, r1)
        Qb = abs_bound(self.Q, r0)
        x0 = arb(bhi)
        m1sq = x0 * (x0.bessel_j(1) ** 2 + x0.bessel_y(1) ** 2)
        j0b = (2 / arb.pi()) ** 0.5 * vmax ** 0.5
        j1b = m1sq.sqrt() * vmax ** 0.5
        f = rat_low - Pb * j0b - Qb * j1b
        return {"bhi": bhi, "rat_lead": float(rat_low.mid()), "P_bound": float(Pb.upper()),
                "Q_bound": float(Qb.upper()), "f_lower": float(f.lower()), "certified": bool(f > 0)}


def run(c1s, blow=20, bhi=1000):
    ctx.prec = 256
    t0 = time.time()
    C = Cert(c1s)
    res = {"c1": c1s, "NSER": NSER, "P_min_power": min(C.P), "Q_min_power": min(C.Q)}
    ctx.prec = 512
    dl = arb(C.dlow.numerator) / C.dlow.denominator
    res["low"] = C.certify_mv(0, blow, C.enclose_low, lambda ball: dl, chunk=Fr(1, 64))
    ctx.prec = 256
    res["mid"] = C.certify_mv(blow, bhi, C.enclose_mid, lambda ball: abs(C.deriv(ball)).upper())
    res["tail"] = C.tail(bhi)
    res["certified"] = (res["low"]["status"] == "POSITIVE" and res["mid"]["status"] == "POSITIVE"
                        and res["tail"]["certified"])
    res["seconds"] = round(time.time() - t0, 1)
    return res


if __name__ == "__main__":
    ladder = sys.argv[1:] or ["30", "29", "28.1", "28.01", "28.0033"]
    out = {"method": __doc__.strip().splitlines()[0], "results": []}
    for s in ladder:
        r = run(s)
        print(json.dumps(r), flush=True)
        out["results"].append(r)
    with open("cinf_cert_results.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
