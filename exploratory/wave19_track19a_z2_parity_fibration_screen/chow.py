"""Wave 19 Track 19A: symbolic intersection engine for toric resolutions of the
F2 (P1 x P1) fibration over an arbitrary base (own code, sympy).

Ambient X0 = P(O + L1) x_B P(O + L2) with L1 = Kbar - S9, L2 = Kbar - S7:
  [x] = X, [t] = X + L1, [y] = Yv, [s] = Yv + L2,  X (X + L1) = 0, Yv (Yv + L2) = 0,
  pi_*(X^a Yv^b) = (-L1)^(a-1) (-L2)^(b-1) for a, b >= 1, else 0.
Each blow-up along the transverse complete intersection Z_1 ... Z_d of current
divisors adds E, subtracts E from every centre divisor and (d-1) E from c1.
Push-forward (Esole-Jefferson-Kang, Thm 1.8; Aluffi): f_* E^0 = 1,
f_* E^k = 0 for 1 <= k < d and f_* E^k = (-1)^(d-1) prod(Z) h_{k-d}(Z) for k >= d,
h the complete homogeneous symmetric polynomial.
The Calabi-Yau hypersurface is anticanonical, [Y] = c1 of the final ambient;
crepancy (multiplicity d - 1 along every centre) is asserted by tops.py exponents.
"""
from itertools import combinations_with_replacement
import sympy as sp

Kb, S7, S9, W2, W3 = sp.symbols("Kbar S7 S9 W2 W3")
X, Yv = sp.symbols("X Yv")
BASE = (Kb, S7, S9, W2, W3)
L1 = Kb - S9
L2 = Kb - S7


def h_complete(j, Z):
    if j < 0:
        return sp.Integer(0)
    return sp.Add(*[sp.Mul(*c) for c in combinations_with_replacement(Z, j)]) if j else sp.Integer(1)


def push_power(k, Z):
    d = len(Z)
    if k == 0:
        return sp.Integer(1)
    if k < d:
        return sp.Integer(0)
    return (-1) ** (d - 1) * sp.Mul(*Z) * h_complete(k - d, Z)


class Ambient:
    def __init__(self, L1=L1, L2=L2, base_c1=Kb):
        self.L1, self.L2 = L1, L2
        self.cls = {"x": X, "t": X + L1, "y": Yv, "s": Yv + L2}
        self.c1 = base_c1 + 2 * X + 2 * Yv + L1 + L2
        self.blowups = []

    def add_divisor(self, name, cls):
        self.cls[name] = cls

    def blowup(self, names, new):
        E = sp.Symbol("E_" + new)
        Z = [self.cls[n] for n in names]
        for n in names:
            self.cls[n] = self.cls[n] - E
        self.cls[new] = E
        self.c1 = self.c1 - (len(names) - 1) * E
        self.blowups.append((E, Z))
        return E

    def push(self, expr):
        """Push a polynomial in the ambient classes down to the base."""
        expr = sp.expand(expr)
        for E, Z in reversed(self.blowups):
            if not expr.has(E):
                continue
            poly = sp.Poly(expr, E)
            out = sp.Integer(0)
            for (k,), coeff in poly.terms():
                out += coeff * push_power(k, Z)
            expr = sp.expand(out)
        poly = sp.Poly(expr, X, Yv)
        out = sp.Integer(0)
        for (a, b), coeff in poly.terms():
            if a >= 1 and b >= 1:
                out += coeff * (-self.L1) ** (a - 1) * (-self.L2) ** (b - 1)
        return sp.expand(out)

    @property
    def Y(self):
        return self.c1


def coeffs(expr, syms=BASE):
    """Coefficient vector of a degree-one base class."""
    expr = sp.expand(expr)
    poly = sp.Poly(expr, *syms) if expr != 0 else None
    out = []
    for s in syms:
        out.append(sp.Rational(poly.coeff_monomial(s)) if poly is not None else sp.Rational(0))
    if poly is not None:
        assert poly.total_degree() <= 1 and poly.coeff_monomial(1) == 0, expr
    return tuple(out)


# ---------------------------------------------------------------- self-tests
def selftest_blowups():
    """Classical checks of the push-forward rule on projective space, with H the
    hyperplane class and the 'base' a point (degrees read off H^n)."""
    H = sp.Symbol("H")
    res = {}
    # blow-up of P^3 along a line: E^3 = -deg N = -2, E^2 H = -1, E H^2 = 0
    Z = [H, H]
    res["P3_line_E3"] = sp.expand(push_power(3, Z)).coeff(H, 3)
    res["P3_line_E2H"] = sp.expand(push_power(2, Z) * H).coeff(H, 3)
    res["P3_line_EH2"] = sp.expand(push_power(1, Z) * H ** 2)
    # blow-up of P^n at a point: E^n = (-1)^(n-1)
    for n in (2, 3, 4):
        res[f"P{n}_point_En"] = sp.expand(push_power(n, [H] * n)).coeff(H, n)
    # blow-up of P^4 along a plane (d = 2): E^4 = -(c1(N)^2 - c2(N)) on the plane = -(4 - 1) = -3
    res["P4_plane_E4"] = sp.expand(push_power(4, [H, H])).coeff(H, 4)
    # blow-up of P^3 along a conic = complete intersection (H, 2H): E^3 = -deg N = -(2 + 4) = -6
    res["P3_conic_E3"] = sp.expand(push_power(3, [H, 2 * H])).coeff(H, 3)
    expected = {"P3_line_E3": -2, "P3_line_E2H": -1, "P3_line_EH2": 0, "P2_point_En": -1,
                "P3_point_En": 1, "P4_point_En": -1, "P4_plane_E4": -3, "P3_conic_E3": -6}
    return {k: (int(v), expected[k]) for k, v in res.items()}


if __name__ == "__main__":
    for k, (got, exp) in selftest_blowups().items():
        print(k, got, exp, "OK" if got == exp else "FAIL")
    A = Ambient()
    sig = A.cls["y"] - A.cls["x"]
    print("plain F2: b =", -A.push(sig ** 2 * A.Y))
