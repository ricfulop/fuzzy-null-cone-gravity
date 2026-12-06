"""Core of P4: independent exact replication of the G1 R_low finite window (HMRV Example 1, M = 1).

Pre-registered in design_gate.json (commit df515d6). Every verdict uses exact arithmetic only:
Python int and fractions.Fraction. Floats appear only in test diagnostics, never in a verdict.

Functional (M = 1, x = 1/m^2 in (0, 1]):
  phi(p) = (1-p)^3 p (c1 + p A + p^2 B),  A = (2100 - 51 c1)/8,  B = 63 (c1 - 60)/8
  mu_k = int_0^1 phi p^k dp
  Lambda1[Ig1] = x^2 Q1_l(x),  Q1_l(x) = sum_k pi_{l,k} mu_{2k} x^k  (l even, degree l-1)
  Lambda1[Ig2] = x^2 Q2_l(x),  Q2_l(x) = int phi [F_l(s) + s/(1+s)] dp,  s = p^2 x, l >= 2
  Q2 lower bound: Q2cert = sum_{k<=D} q_k x^k - Psi  with K = 200 (alternating-series remainder)
  Q2 upper bound: U = sum_{k<=D} q_k x^k + Psi x^{K+1}   (rigorous: Q2cert <= Q2 <= U on [0,1])
"""
import math
from fractions import Fraction as F

K_REMAINDER = 200
MAX_DEPTH = 14
WITNESS_DENOM = 1024
LADDER = (F(280033, 10000), F(2801, 100), F(281, 10), F(29), F(30))

_BINOM_N = 260
_BINOM = [[0] * (_BINOM_N + 1) for _ in range(_BINOM_N + 1)]
for _n in range(_BINOM_N + 1):
    _BINOM[_n][0] = 1
    for _k in range(1, _n + 1):
        _BINOM[_n][_k] = _BINOM[_n - 1][_k - 1] + _BINOM[_n - 1][_k]


def AB(c1):
    """A = (2100 - 51 c1)/8 and B = 63 (c1 - 60)/8, exact."""
    return (F(2100) - 51 * c1) / 8, 63 * (c1 - 60) / 8


def phi_coeffs(c1):
    """Monomial coefficients phi_0..phi_6 of phi(p) = (1-p)^3 p (c1 + p A + p^2 B), exact."""
    A, B = AB(c1)
    inner = [F(0), c1, A, B]          # p (c1 + p A + p^2 B)
    cube = [F(1), F(-3), F(3), F(-1)]  # (1-p)^3
    out = [F(0)] * (len(inner) + len(cube) - 1)
    for i, a in enumerate(inner):
        for j, b in enumerate(cube):
            out[i + j] += a * b
    return out


def moment(phi, k2):
    """int_0^1 phi(p) p^{k2} dp, exact."""
    return sum((phi[n] / (n + k2 + 1) for n in range(len(phi))), F(0))


def pochhammer(a, k):
    out = 1
    for i in range(k):
        out *= a + i
    return out


def pi_coeffs(l):
    """pi_{l,k}, k = 0..max(l,1)-1, with Pi_l(s) = (2F1(-l,l+1;1;s) - s)/(1-s) for even l. Exact integers."""
    if l % 2:
        raise ValueError("the Ig1 kernel is defined for even l")
    c = []
    for k in range(l + 1):
        num = pochhammer(-l, k) * pochhammer(l + 1, k)
        den = math.factorial(k) ** 2
        assert num % den == 0
        c.append(num // den)
    N = c + [0, 0]          # numerator coefficients P_l(1-2s) - s, padded
    N[1] -= 1
    acc = 0
    partial = []
    for k in range(l + 2):
        acc += N[k]
        partial.append(acc)
    deg = max(l, 1)
    assert acc == 0 and all(p == 0 for p in partial[deg:]), "division by (1-s) is not exact"
    return partial[:deg]


def f_coeffs(l):
    """Coefficients f_{l,k}, k = 0..l-2, of F_l(s) = 2F1(2-l, l+3; 1; s). Exact integers."""
    a, b = 2 - l, l + 3
    out = []
    for k in range(max(l - 2, 0) + 1):
        num = pochhammer(a, k) * pochhammer(b, k)
        den = math.factorial(k) ** 2
        assert num % den == 0
        out.append(num // den)
    return out


def Q1_coeffs(l, c1):
    """Monomial coefficients of Q1_l(x), exact Fractions."""
    phi = phi_coeffs(c1)
    pi = pi_coeffs(l)
    return [F(pi[k]) * moment(phi, 2 * k) for k in range(len(pi))]


def Q2_bounds(l, c1, K=K_REMAINDER):
    """(lower, upper, psi) for Q2_l: lower = Q2cert (degree D), upper = U (degree K+1). Exact Fractions."""
    if l < 2:
        raise ValueError("the Ig2 kernel is defined for l >= 2")
    phi = phi_coeffs(c1)
    A, B = AB(c1)
    M_q = abs(c1) + abs(A) + abs(B)
    psi = M_q * F(6, (2 * K + 4) * (2 * K + 5) * (2 * K + 6) * (2 * K + 7))
    f = f_coeffs(l)
    D = max(l - 2, K)
    q = []
    for k in range(D + 1):
        fk = f[k] if k < len(f) else 0
        alt = (-1) ** (k + 1) if 1 <= k <= K else 0
        q.append(moment(phi, 2 * k) * (fk + alt))
    lower = list(q)
    lower[0] -= psi
    upper = list(q) + [psi]          # degree K+1 term psi x^{K+1}
    return lower, upper, psi


def integerize(coeffs):
    """Scale rational coefficients by their common denominator. Returns (integer list, scale)."""
    L = 1
    fr = [F(a) for a in coeffs]
    for a in fr:
        L = L * a.denominator // math.gcd(L, a.denominator)
    return [int(a * L) for a in fr], L


def _piece_all_positive(Ai, D, u, d):
    """True if the exact Bernstein coefficients of A on [u/2^d, (u+1)/2^d] are all positive.

    With R(t) = 2^{dD} A((u+t)/2^d) = sum_i r_i t^i, the Bernstein coefficients satisfy
    C(D,j) B_j = sum_{i<=j} C(D-i, j-i) r_i, which is an integer, so only signs are needed."""
    r = [0] * (D + 1)
    upow = [1] * (D + 1)
    for m in range(1, D + 1):
        upow[m] = upow[m - 1] * u
    for k in range(D + 1):
        ak = Ai[k]
        if ak == 0:
            continue
        base = ak << (d * (D - k))
        row = _BINOM[k]
        for i in range(k + 1):
            r[i] += base * row[i] * upow[k - i]
    for j in range(D + 1):
        s = 0
        for i in range(j + 1):
            s += _BINOM[D - i][j - i] * r[i]
        if s <= 0:
            return False
    return True


def certify_positive(coeffs, max_depth=MAX_DEPTH):
    """Certify P > 0 on [0,1] by exact Bernstein subdivision. Returns a dict with verdict CERTIFIED or UNDECIDED."""
    Ai, _ = integerize(coeffs)
    D = len(Ai) - 1
    stack = [(0, 0)]
    pieces = 0
    deepest = 0
    while stack:
        u, d = stack.pop()
        pieces += 1
        deepest = max(deepest, d)
        if _piece_all_positive(Ai, D, u, d):
            continue
        if d >= max_depth:
            return {"verdict": "UNDECIDED", "depth": deepest, "pieces": pieces}
        stack.append((2 * u, d + 1))
        stack.append((2 * u + 1, d + 1))
    return {"verdict": "CERTIFIED", "depth": deepest, "pieces": pieces}


def negative_witness(coeffs, denom=WITNESS_DENOM):
    """First dyadic x = j/denom in [0,1] with exact P(x) < 0, scanning j upward. None if there is none."""
    Ai, _ = integerize(coeffs)
    D = len(Ai) - 1
    for j in range(denom + 1):
        val = 0
        for k in range(D + 1):
            if Ai[k]:
                val += Ai[k] * (j ** k) * (denom ** (D - k))
        if val < 0:
            return F(j, denom)
    return None


def exact_value(coeffs, x):
    """Exact P(x) for a rational x."""
    x = F(x)
    total = F(0)
    for a in reversed([F(c) for c in coeffs]):
        total = total * x + a
    return total


def verdict_for(functional, l, c1):
    """One P4 record. functional is 'Q1' or 'Q2'. Verdicts: CERTIFIED, FAIL (exact negative witness), OPEN."""
    if functional == "Q1":
        coeffs = Q1_coeffs(l, c1)
        cert = certify_positive(coeffs)
        if cert["verdict"] == "CERTIFIED":
            return {"functional": "Q1", "l": l, "c1": str(c1), "verdict": "CERTIFIED",
                    "depth": cert["depth"], "pieces": cert["pieces"], "witness": None}
        w = negative_witness(coeffs)
        if w is None:
            return {"functional": "Q1", "l": l, "c1": str(c1), "verdict": "OPEN",
                    "depth": cert["depth"], "pieces": cert["pieces"], "witness": None}
        return {"functional": "Q1", "l": l, "c1": str(c1), "verdict": "FAIL",
                "depth": cert["depth"], "pieces": cert["pieces"], "witness": str(w),
                "value_at_witness": str(exact_value(coeffs, w))}
    lower, upper, _ = Q2_bounds(l, c1)
    cert = certify_positive(lower)
    if cert["verdict"] == "CERTIFIED":
        return {"functional": "Q2", "l": l, "c1": str(c1), "verdict": "CERTIFIED",
                "depth": cert["depth"], "pieces": cert["pieces"], "witness": None}
    # A FAIL for Q2 needs a rigorous negative UPPER bound at the witness; Q2cert < 0 alone is not enough.
    w = negative_witness(upper)
    if w is None:
        return {"functional": "Q2", "l": l, "c1": str(c1), "verdict": "OPEN",
                "depth": cert["depth"], "pieces": cert["pieces"], "witness": None}
    return {"functional": "Q2", "l": l, "c1": str(c1), "verdict": "FAIL",
            "depth": cert["depth"], "pieces": cert["pieces"], "witness": str(w),
            "value_at_witness_upper_bound": str(exact_value(upper, w))}
