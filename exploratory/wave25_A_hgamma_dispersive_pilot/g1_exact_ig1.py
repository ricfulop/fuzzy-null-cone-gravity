"""G1 region R_low, Ig1 part: exact certification for even spins.

With M = 1, x = 1/m^2 in (0, 1] (m >= M), y = p^2 x:
  m^4 Ig1 = (P_l(1 - 2y) - y) / (1 - y)  =: G_l(y)
For even l, P_l(-1) = 1, so the numerator vanishes at y = 1 and G_l is a
polynomial in y of degree l - 1 (l >= 2; G_0 = 1).  Hence
  m^4 Lambda1[Ig1](l, x) = sum_k g_k mu_k x^k,   mu_k = int_0^1 phi(p) p^(2k) dp,
an exact rational polynomial in x.  Positivity on [0, 1] is certified exactly
by Descartes' rule of signs with interval bisection (Vincent-Collins-Akritas),
all in Python integers / Fractions.  No floating point enters a verdict.
"""
from fractions import Fraction as Fr
from math import comb
import json
import sys


def phi_coeffs(c1):
    """phi(p) = (1-p)^3 (c1 p + (2100-51 c1)/8 p^2 + 63 (c1-60)/8 p^3) as list of Fractions."""
    inner = [Fr(0), c1, (Fr(2100) - 51 * c1) / 8, Fr(63) * (c1 - 60) / 8]
    cube = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    out = [Fr(0)] * 7
    for i, a in enumerate(cube):
        for j, b in enumerate(inner):
            out[i + j] += a * b
    return out


def moments(c1, kmax):
    ph = phi_coeffs(c1)
    return [sum(a / (n + 2 * k + 1) for n, a in enumerate(ph)) for k in range(kmax + 1)]


def legendre_shifted(l):
    """Coefficients of P_l(1 - 2y) in y (exact ints)."""
    return [(-1) ** k * comb(l, k) * comb(l + k, k) for k in range(l + 1)]


def g_poly(l):
    """G_l(y) = (P_l(1-2y) - y)/(1-y), exact polynomial division (even l)."""
    num = [Fr(c) for c in legendre_shifted(l)]
    if l >= 1:
        num[1] -= 1
    else:
        num.append(Fr(-1))
    # divide by (1 - y): synthetic division by root y = 1 of -(y - 1)
    n = len(num) - 1
    q = [Fr(0)] * n
    rem = Fr(0)
    for i in range(n, 0, -1):
        rem = num[i] + rem
        q[i - 1] = rem
    rem = num[0] + rem
    if rem != 0:
        raise ValueError(f"nonzero remainder for l={l}")
    # num = (y - 1) * q  ->  G = num/(1-y) = -q
    return [-c for c in q]


def lambda_poly(l, mu):
    g = g_poly(l) if l > 0 else [Fr(1)]
    return [gk * mu[k] for k, gk in enumerate(g)]


def to_int_poly(coeffs):
    from math import lcm
    den = 1
    for c in coeffs:
        den = lcm(den, c.denominator)
    return [int(c * den) for c in coeffs]


def sign_var(a):
    s = [c for c in a if c != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))


def taylor_shift(a):
    """coefficients of f(t + 1)."""
    a = list(a)
    n = len(a)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            a[j] += a[j + 1]
    return a


def descartes_01(a):
    """Upper bound on number of roots of f in (0,1): sign variations of (1+t)^n f(1/(1+t))."""
    return sign_var(taylor_shift(list(reversed(a))))


def eval_int(a, x):
    return sum(c * x**k for k, c in enumerate(a))


def certify_positive_01(a, max_depth=60):
    """Exact: return ('POS', n_boxes) if f > 0 on [0,1], ('NEG', x) if a rational x with f(x) <= 0 found,
    or ('UNDECIDED', depth)."""
    if eval_int(a, Fr(0)) <= 0:
        return ("NEG", "0")
    stack = [(a, Fr(0), Fr(1), 0)]
    boxes = 0
    while stack:
        f, lo, hi, d = stack.pop()
        boxes += 1
        if eval_int(f, Fr(1)) <= 0:
            return ("NEG", str(hi))
        v = descartes_01(f)
        if v == 0:
            continue
        if v == 1:
            # exactly one simple root in (lo,hi) with sign change -> negativity certified
            return ("NEG_ROOT", f"({lo},{hi})")
        if d >= max_depth:
            return ("UNDECIDED", d)
        n = len(f) - 1
        # left half: g(x) = 2^n f(x/2); right half: h(x) = 2^n f((x+1)/2)
        left = [c * 2 ** (n - k) for k, c in enumerate(f)]
        right = taylor_shift(left)
        mid = (lo + hi) / 2
        if eval_int(left, Fr(1)) <= 0:
            return ("NEG", str(mid))
        stack.append((left, lo, mid, d + 1))
        stack.append((right, mid, hi, d + 1))
    return ("POS", boxes)


def run(c1, L):
    mu = moments(c1, L + 1)
    rows = []
    worst = None
    for l in range(0, L + 1, 2):
        a = to_int_poly(lambda_poly(l, mu))
        verdict, info = certify_positive_01(a)
        rows.append({"l": l, "verdict": verdict, "info": str(info)})
        if verdict != "POS" and worst is None:
            worst = l
    return rows, worst


if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    ladder = ["28.0033", "28.01", "28.1", "29", "30"]
    out = {"L": L, "method": "exact Descartes/VCA bisection on exact rational polynomial in x=M^2/m^2", "ladder": {}}
    for s in ladder:
        c1 = Fr(s)
        rows, worst = run(c1, L)
        npos = sum(r["verdict"] == "POS" for r in rows)
        out["ladder"][s] = {"n_spins": len(rows), "n_certified_positive": npos,
                            "first_failure_l": worst,
                            "failures": [r for r in rows if r["verdict"] != "POS"][:10]}
        print(s, npos, "/", len(rows), "first failure", worst, flush=True)
    with open(f"g1_ig1_results_L{L}.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
