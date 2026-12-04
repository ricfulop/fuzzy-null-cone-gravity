"""Exact pushforward intersection theory for blow-up resolutions of Tate models.

Classes are truncated polynomials with Fraction coefficients.  The ambient
X_0 = P(O + L^2 + L^3) over a base B carries the hyperplane class H with
H (H + 2L)(H + 3L) = 0, and pi_*(H^2) = 1, pi_*(H) = pi_*(1) = 0.  A blow-up
along a complete intersection of divisors Z_1..Z_d pushes forward E^j to
(-1)^(d-1) h_(j-d)(Z) Z_1...Z_d for j >= d and to 0 for 1 <= j < d
(Esole-Jefferson-Kang, arXiv:1703.00905, Thm 1.8; Aluffi's Chern class formula).
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations_with_replacement


class Ring:
    """Graded polynomial ring with named generators of given degrees, truncated at max_deg."""

    def __init__(self, gens: dict[str, int], max_deg: int):
        self.names = list(gens)
        self.deg = [gens[n] for n in self.names]
        self.idx = {n: i for i, n in enumerate(self.names)}
        self.max_deg = max_deg

    def mono_deg(self, m):
        return sum(e * d for e, d in zip(m, self.deg))

    def gen(self, name, coeff=1):
        m = [0] * len(self.names)
        m[self.idx[name]] = 1
        return Poly(self, {tuple(m): Fraction(coeff)})

    def const(self, c):
        return Poly(self, {tuple([0] * len(self.names)): Fraction(c)} if c else {})


class Poly:
    __slots__ = ("R", "t")

    def __init__(self, R: Ring, terms: dict):
        self.R = R
        self.t = {m: c for m, c in terms.items() if c != 0 and R.mono_deg(m) <= R.max_deg}

    def __add__(self, o):
        o = o if isinstance(o, Poly) else self.R.const(o)
        t = dict(self.t)
        for m, c in o.t.items():
            t[m] = t.get(m, 0) + c
        return Poly(self.R, t)

    __radd__ = __add__

    def __neg__(self):
        return Poly(self.R, {m: -c for m, c in self.t.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, Poly) else self.R.const(o)))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Poly):
            return Poly(self.R, {m: c * Fraction(o) for m, c in self.t.items()})
        R, t = self.R, {}
        for m1, c1 in self.t.items():
            d1 = R.mono_deg(m1)
            for m2, c2 in o.t.items():
                if d1 + R.mono_deg(m2) > R.max_deg:
                    continue
                m = tuple(a + b for a, b in zip(m1, m2))
                t[m] = t.get(m, 0) + c1 * c2
        return Poly(R, t)

    __rmul__ = __mul__

    def __pow__(self, k):
        out = self.R.const(1)
        for _ in range(k):
            out = out * self
        return out

    def part(self, d):
        return Poly(self.R, {m: c for m, c in self.t.items() if self.R.mono_deg(m) == d})

    def inv_one_plus(self):
        """(1 + self)^(-1) for a class without constant term."""
        out, term = self.R.const(1), self.R.const(1)
        for _ in range(self.R.max_deg):
            term = term * (-self)
            out = out + term
        return out

    def coeff_in(self, name):
        """Split self = sum_j E^j * Q_j with Q_j free of generator `name`."""
        i = self.R.idx[name]
        out = {}
        for m, c in self.t.items():
            j = m[i]
            mm = list(m)
            mm[i] = 0
            out.setdefault(j, {})[tuple(mm)] = c
        return {j: Poly(self.R, t) for j, t in out.items()}

    def is_zero(self):
        return not self.t


def complete_h(zs, k, R):
    """Complete homogeneous symmetric polynomial h_k(z_1..z_d)."""
    if k < 0:
        return R.const(0)
    out = R.const(0)
    for combo in combinations_with_replacement(range(len(zs)), k):
        term = R.const(1)
        for i in combo:
            term = term * zs[i]
        out = out + term
    return out


class TateResolution:
    """Track coordinate classes, Y class and c(TX) through a blow-up sequence."""

    def __init__(self, base_gens: dict[str, int], base_dim: int, n_blowups: int, tate_classes: dict):
        gens = dict(base_gens)
        gens["H"] = 1
        self.E = [f"E{k}" for k in range(1, n_blowups + 1)]
        for e in self.E:
            gens[e] = 1
        self.R = R = Ring(gens, base_dim + 2)
        self.base_dim = base_dim
        L, S = R.gen("L"), R.gen("S")
        H = R.gen("H")
        self.cls = {"z": H, "x": H + 2 * L, "y": H + 3 * L, "e0": S}
        cB = R.const(1)
        for k, name in ((1, "L"), (2, "c2"), (3, "c3")):
            if name in R.idx and k <= base_dim:
                cB = cB + R.gen(name)
        self.cTX = cB * (1 + H) * (1 + H + 2 * L) * (1 + H + 3 * L)
        self.Y = 3 * H + 6 * L        # [y^2 z] in X_0
        self.history = []             # (E name, center classes)
        self.tate = tate_classes

    def blowup(self, center: list[str], new: str, mult: int):
        E = self.R.gen(self.E[len(self.history)])
        Zs = [self.cls[g] for g in center]
        factor = 1 + E
        for Z in Zs:
            factor = factor * (1 + Z - E) * Z.inv_one_plus()
        self.cTX = self.cTX * factor
        for g in center:
            self.cls[g] = self.cls[g] - E
        self.cls[new] = E
        self.Y = self.Y - mult * E
        self.history.append((self.E[len(self.history)], Zs))

    def push_to_X0(self, P: Poly) -> Poly:
        for name, Zs in reversed(self.history):
            parts = P.coeff_in(name)
            out = self.R.const(0)
            d = len(Zs)
            prod = self.R.const(1)
            for Z in Zs:
                prod = prod * Z
            for j, Q in parts.items():
                if j == 0:
                    out = out + Q
                elif j >= d:
                    out = out + Q * ((-1) ** (d - 1)) * complete_h(Zs, j - d, self.R) * prod
            P = out
        return P

    def push_to_B(self, P: Poly) -> Poly:
        """pi_* from X_0: reduce H^3 = -5 L H^2 - 6 L^2 H and keep the H^2 coefficient."""
        R = self.R
        L = R.gen("L")
        P = self.push_to_X0(P)
        parts = P.coeff_in("H")
        # Express H^j = a_j H^2 + b_j H + c_j with base coefficients.
        red = {0: (R.const(0), R.const(0), R.const(1)), 1: (R.const(0), R.const(1), R.const(0)),
               2: (R.const(1), R.const(0), R.const(0))}
        maxj = max(parts) if parts else 0
        for j in range(3, maxj + 1):
            a, b, c = red[j - 1]
            # H^j = H * (a H^2 + b H + c) = a H^3 + b H^2 + c H
            red[j] = (-5 * L * a + b, -6 * L * L * a + c, R.const(0))
        out = R.const(0)
        for j, Q in parts.items():
            out = out + Q * red[j][0]
        return out

    def integrate(self, P: Poly, base_numbers) -> Fraction:
        """Integrate a top-degree class on the ambient X_n against base intersection numbers."""
        b = self.push_to_B(P).part(self.base_dim)
        return sum((c * base_numbers(m) for m, c in b.t.items()), Fraction(0))

    def on_Y(self, P: Poly) -> Poly:
        return P * self.Y

    def chern_Y(self) -> Poly:
        return self.cTX * self.Y.inv_one_plus()
