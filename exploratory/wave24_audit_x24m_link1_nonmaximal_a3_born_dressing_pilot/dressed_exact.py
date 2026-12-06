"""Probe 2 (exact part): ell-coefficient of the universal one-loop IR dressing on C1.

For a Born or contact polynomial P(s, t, u) the 24E-scheme universal dressing is
    D[P] = -(lambda/pi) (P/2) sum_x x (log(-x) - ell)^2
         = lambda [A_soft + ell B_soft],
    B_soft = (1/pi) P sum_x x log(-x),     A_soft = -(1/(2 pi)) P sum_x x log(-x)^2,
(the ell^2 term carries s + t + u = 0).  This script evaluates the C1 column of B_soft
in closed form.  On |z| = R > c (principal logs, sigma = sign Im z, w = c/z):
    log(-u) = Log z + log(1 - w),  log(-s) = Log z - i pi sigma + log(1 + w),  log(-t) = log q,
    sum_x x log(-x) = 2c Log z - i pi sigma (c + z) + 2c - 2c log(2c)
                      - 2 sum_{n odd >= 3} c^n z^(1-n) / (n (n-1)).
With oint z^m Log z dz/(2 pi i) = (-R)^(m+1)/(m+1) (m != -1), log R (m = -1), and the
sigma term giving (R^(m+1) - (-R)^(m+1))/(m+1), the moment I_mu = oint z^mu S1 dz/(2 pi i)
for odd mu is
    mu = -1 : q log R + 2R + q - q log q
    mu <= -3: q R^(mu+1)/(mu+1) + 2 R^(mu+2)/(mu+2)
    mu >= 1 : same - 2 c^(mu+2)/((mu+2)(mu+1)).
The signed smearing is then integrated exactly in Q[log 2, log 5, log 7, log 4999].

Remainder independence: the only other ell dependence in the 24E scheme is ell * sum_x x H_x[P],
a local polynomial of invariant degree d+1 (the UV/cut log referred to mu = E).  Its z^6
coefficient is a monomial q^(d-5), killed by the smearing for d <= 7.  So B is certified
remainder-independent for d <= 7; for d = 8 an unknown multiple of Phi[q^3] remains.
"""
from fractions import Fraction as Q
from math import comb
import argparse

import mpmath as mp

import common as c

mp.mp.dps = 50

# Homogeneous polynomials in (z, q): (degree, {power of z: coefficient}), term coef q^(d-m) z^m.
X = (2, {0: Q(3, 2), 2: Q(2)})       # s^2 + t^2 + u^2
Y = (3, {0: Q(-1, 4), 2: Q(1)})      # s t u


def pmul(a, b):
    out = {}
    for m1, c1 in a[1].items():
        for m2, c2 in b[1].items():
            out[m1 + m2] = out.get(m1 + m2, Q(0)) + c1 * c2
    return (a[0] + b[0], {m: v for m, v in sorted(out.items()) if v})


def pscale(a, k):
    return (a[0], {m: k * v for m, v in a[1].items()})


X2 = pmul(X, X)
CONTACTS = {  # 24M design_gate.json counting: 7 all-plus (h) and 2 single-minus (2 (stu)^2 g) entries
    "h_x2": X2, "h_xy": pmul(X, Y), "h_x3": pmul(X2, X), "h_y2": pmul(Y, Y),
    "h_x2y": pmul(X2, Y), "h_x4": pmul(X2, X2), "h_xy2": pmul(X, pmul(Y, Y)),
    "g_nm_0": pscale(pmul(Y, Y), 2), "g_nm_x": pscale(pmul(X, pmul(Y, Y)), 2),
}
BORN = {"a3_allplus_10stu": pscale(Y, 10), "a3_singleminus_2stu": pscale(Y, 2),
        "a3_C1_12stu": pscale(Y, 12)}
DEGREE9 = {"x3y": pmul(X2, pmul(X, Y)), "y3": pmul(Y, pmul(Y, Y))}

BASIS = ("1", "ln2", "ln5", "ln7", "ln4999")
LOG = {  # exact logs of the endpoints in the basis
    "Ra": {"ln4999": Q(1), "ln2": Q(-3), "ln5": Q(-4)},   # R(a) = 4999/5000
    "Rb": {"ln7": Q(1), "ln2": Q(-3)},                    # R(b) = 7/8
    "a": {"ln2": Q(-2), "ln5": Q(-4)},                    # a = 1/2500
    "b": {"ln2": Q(-2)},                                  # b = 1/4
}


class LogVal:
    def __init__(self, d=None):
        self.d = {k: Q(0) for k in BASIS}
        for k, v in (d or {}).items():
            self.d[k] += Q(v)

    def __add__(self, o):
        return LogVal({k: self.d[k] + o.d[k] for k in BASIS})

    def __sub__(self, o):
        return LogVal({k: self.d[k] - o.d[k] for k in BASIS})

    def scale(self, k):
        return LogVal({b: k * v for b, v in self.d.items()})

    def is_zero(self):
        return all(v == 0 for v in self.d.values())

    def value(self):
        lg = {"1": mp.mpf(1), "ln2": mp.log(2), "ln5": mp.log(5), "ln7": mp.log(7), "ln4999": mp.log(4999)}
        return sum(mp.mpf(v.numerator) / v.denominator * lg[k] for k, v in self.d.items())

    def strings(self):
        return {k: c.fstr(v) for k, v in self.d.items() if v}


def rat(x):
    return LogVal({"1": x})


def logv(key, k=Q(1)):
    return LogVal(LOG[key]).scale(k)


def i_terms(mu):
    """Terms (coef, q power, R power, log kind) of I_mu(q); mu odd."""
    if mu == -1:
        return [(Q(1), 1, 0, "R"), (Q(2), 0, 1, None), (Q(1), 1, 0, None), (Q(-1), 1, 0, "q")]
    out = [(Q(1, mu + 1), 1, mu + 1, None), (Q(2, mu + 2), 0, mu + 2, None)]
    if mu >= 1:
        out.append((-2 * Q(1, 2) ** (mu + 2) / ((mu + 2) * (mu + 1)), mu + 2, 0, None))
    return out


def b_terms(poly):
    """pi * B_soft(q) of the C1 moment as a list of terms."""
    d, coeffs = poly
    out = []
    for m, cm in coeffs.items():
        for k, qp, rp, lg in i_terms(m - 7):
            out.append((cm * k, qp + d - m, rp, lg))
    return out


def prim_R(gamma, log_r):
    """Exact int_{Ra}^{Rb} R^gamma (log R)^log_r dR as a LogVal (log_r in {0, 1})."""
    ra, rb = 1 - c.A_MIN / 2, 1 - c.B_C1 / 2
    if not log_r:
        if gamma == -1:
            return logv("Rb") - logv("Ra")
        return rat((rb ** (gamma + 1) - ra ** (gamma + 1)) / (gamma + 1))
    assert gamma >= 0
    g1 = gamma + 1
    return (logv("Rb", rb ** g1 / g1) - logv("Ra", ra ** g1 / g1)
            - rat((rb ** g1 - ra ** g1) / g1 ** 2))


def integral(n, beta, lg):
    """Exact int_a^b q^n R^beta L(q) dq, R = 1 - q/2, L in {1, log R, log q}."""
    a, b = c.A_MIN, c.B_C1
    if lg == "q":
        assert beta == 0
        n1 = n + 1
        return logv("b", b ** n1 / n1) - logv("a", a ** n1 / n1) - rat((b ** n1 - a ** n1) / n1 ** 2)
    # q = 2(1 - R), dq = -2 dR
    total = LogVal()
    for j in range(n + 1):
        k = -(2 ** (n + 1)) * comb(n, j) * (-1) ** j
        if lg == "R":
            assert beta == 0
            total = total + prim_R(j, 1).scale(Q(k))
        else:
            total = total + prim_R(j + beta, 0).scale(Q(k))
    return total


def smear_terms(terms):
    """Exact Phi[sum of terms] = int_a^b W(q) f(q) dq."""
    w = c.weight_poly_q()
    total = LogVal()
    for coef, qp, rp, lg in terms:
        for n, wn in enumerate(w):
            if wn:
                total = total + integral(n + qp, rp, lg).scale(coef * wn)
    return total


def bare_column(poly):
    """Exact tree (bare) C1 column: Phi[[z^6] P]."""
    d, coeffs = poly
    c6 = coeffs.get(6, Q(0))
    return c6 * c.smear_monomial(d - 6) if c6 and d >= 6 else Q(0)


def i_numeric(mu, q):
    """Independent mpmath contour quadrature of I_mu at real q (cross-check of the closed form)."""
    q = mp.mpf(q)
    cc, r = q / 2, 1 - q / 2

    def f(th):
        z = r * mp.expj(th)
        s, u = cc + z, cc - z
        s1 = s * mp.log(-s) + (-q) * mp.log(q) + u * mp.log(-u)
        return z ** (mu + 1) * s1
    return mp.re(mp.quad(f, [0, mp.pi / 2, mp.pi])) / mp.pi


def i_closed(mu, q):
    q = mp.mpf(q)
    r = 1 - q / 2
    tot = mp.mpf(0)
    for k, qp, rp, lg in i_terms(mu):
        val = mp.mpf(k.numerator) / k.denominator * q ** qp * r ** rp
        if lg == "R":
            val *= mp.log(r)
        elif lg == "q":
            val *= mp.log(q)
        tot += val
    return tot


def main():
    names = dict(CONTACTS, **BORN)
    out = {"convention": "C1 = oint z^-7 F dz/(2 pi i) on |z| = 1 - q/2, Phi = int_0^1 P'''(v) dv, P = v^5(1-v)^5",
           "smearing_moments": {f"q^{n}": c.fstr(c.smear_monomial(n)) for n in range(5)},
           "closed_form_crosscheck": {}, "columns": {}, "degree9_bare": {}}
    worst = mp.mpf(0)
    for mu in (-7, -5, -3, -1, 1):
        for q in ("0.0004", "0.1", "0.25"):
            diff = abs(i_numeric(mu, q) - i_closed(mu, q))
            worst = max(worst, diff)
            out["closed_form_crosscheck"][f"mu{mu}_q{q}"] = mp.nstr(diff, 3)
    out["closed_form_crosscheck_max_abs_diff"] = mp.nstr(worst, 3)
    for name, poly in names.items():
        pib = smear_terms(b_terms(poly))
        bval = pib.value() / mp.pi
        out["columns"][name] = {
            "degree": poly[0],
            "z_powers": sorted(poly[1]),
            "bare_C1_exact": c.fstr(bare_column(poly)),
            "pi_times_B_exact": pib.strings(),
            "B_soft_per_lambda_ell": mp.nstr(bval, 30),
            "B_nonzero": not pib.is_zero(),
            "B_sign": int(mp.sign(bval)),
            "remainder_independent": poly[0] <= 7,
        }
    ba = mp.mpf(out["columns"]["a3_C1_12stu"]["B_soft_per_lambda_ell"])
    for name in CONTACTS:
        col = out["columns"][name]
        col["B_over_B_a3_C1"] = mp.nstr(mp.mpf(col["B_soft_per_lambda_ell"]) / ba, 15)
    phi3 = c.smear_monomial(3)
    for name, poly in DEGREE9.items():
        bare = bare_column(poly)
        out["degree9_bare"][name] = {"bare_C1_exact": c.fstr(bare), "bare_C1": mp.nstr(mp.mpf(bare.numerator) / bare.denominator, 20)}
    lo, hi = c.LAMBDA_PIECES["P1"][0], c.LAMBDA_PIECES["P4"][1]
    ell_lo, ell_hi = c.ELL_WINDOW
    a3max = abs(ba) * mp.mpf(hi.numerator) / hi.denominator * abs(mp.mpf(ell_lo.numerator) / ell_lo.denominator)
    a3min = abs(ba) * mp.mpf(lo.numerator) / lo.denominator * abs(mp.mpf(ell_hi.numerator) / ell_hi.denominator)
    out["a3_ell_response_range_abs"] = [mp.nstr(a3min, 12), mp.nstr(a3max, 12)]
    y3 = abs(mp.mpf(phi3.numerator) / phi3.denominator)
    out["truncation_ratio_bare_y3_over_a3_response"] = [mp.nstr(y3 / a3max, 8), mp.nstr(y3 / a3min, 8)]
    out["phi_q3_exact"] = c.fstr(phi3)
    out["d8_unknown_ell_shift"] = ("For d = 8 the ell coefficient is B_soft + kappa * Phi[q^3] / pi with kappa the "
                                   "unknown z^6 coefficient of sum_x x H_x[P] (degree 9); not certified.")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    c.wait_load()
    res = main()
    if args.write:
        c.write_json("results/dressed_exact.json", res)
    else:
        print(c.dumps(res), end="")
