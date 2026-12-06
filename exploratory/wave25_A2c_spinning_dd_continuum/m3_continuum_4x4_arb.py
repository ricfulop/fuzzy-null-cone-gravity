"""Task M3: Pure 80-bit Arb/Acb uniform 4x4 continuum certification for Wave 25 Lane A2c.

Proves that BOTH 4x4 mode-by-polarization real-symmetric matrices H_{++}(s_parallel, m) and
H_{+-}(s_parallel, m) are strictly positive definite across ALL continuous s_parallel in [1, inf)
and ALL integer angular momenta m in Z, for all three spinning B_2 channels:
  - gamma_gamma_F4 (S=2, Y0=85,  q_max/(2k_min)=8/5, s1=1, s2=1)
  - h_gamma_WF2    (S=3, Y0=110, q_max/(2k_min)=1/1, s1=2, s2=1)
  - h_h_B2_R3      (S=4, Y0=110, q_max/(2k_min)=1/1, s1=2, s2=2)

Exact compactification (zero 1/sigma or sqrt(sigma) singularities at sigma = 0):
  sigma = 1 / s_parallel in [0, 1],   b = 2 m / sqrt(s_parallel) in (-inf, +inf),
  x = (sqrt(s_parallel) / 2) * theta,  so m * theta = b * x identically.
Factoring out s_parallel^{-5/2} and the invertible constant diagonal
D = diag(c3^2, c3*c5, c5*c3, c5^2) reduces H^{+/-}(s, m) > 0 to Hhat^{+/-}(sigma, b) > 0.

Two-region zero-gap proof in pure 80-bit flint.arb / flint.acb:
  - Region I (|b| >= b_dom, uniform over ALL sigma in [0, 1]):
      Diagonal entries have d = 0 cubic cusp -> +A_i / b^2 (exact 4-IBP bound);
      off-diagonal entries have d >= (k5^2 - k3^2)^2 > 0 -> O(1/b^4), explicitly
      retaining the right-endpoint 3rd-derivative boundary term 2|G'''(x_max^-)|
      flagged by @nickel (#1288). Strict Gershgorin diagonal dominance certifies
      Hhat^{+/-}(sigma, b) > 0 for all sigma in [0, 1] and all |b| >= b_dom.
  - Region II ((sigma, b) in [0, 1] x [-b_dom, +b_dom]):
      Composite cubic Filon-Hermite quadrature (strictly b-independent exact L^1
      Peano bound <= sum_zones h_z^4 / 192 * int |G^(4)| dx, via Lean Theorem 15
      proving K_t(s) >= 0 and max_s int_0^1 K_t(s) dt = 1/384, x2 -> 1/192)
      combined with Convex-Cone 2D Bilinear Interpolation on each box [s_a, s_b] x [b_a, b_b]:
        |Hhat(sigma, b) - Hhat_bilin(sigma, b)|
          <= E_filon + ((s_b - s_a)^2 / 8) * B_sig2 + ((b_b - b_a)^2 / 8) * B_b2,
      where B_sig2 = min(L_sig2, C2_sig2 / b_abs_lo^2) (via Jet3S-over-Jet3X AD)
      and B_b2 = min(L_b2, C4_b2 / b_abs_lo^4) (via Jet5 AD).
      Certifying M_corner +/- E > 0 at all 4 corners via provably invertible
      Cholesky-preconditioned Gershgorin (or direct Gershgorin) proves
      v^T M(sigma, b) v >= sum_k w_k (v^T M_corner_k v - |v|^T E |v|) > 0
      for EVERY (sigma, b) in [s_a, s_b] x [b_a, b_b] and EVERY v != 0.

Zero ordinary float conversions appear in any certification bound.
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def _sq(x: Any) -> Any:
    """Exact multiplication square (avoids arb**2 nan on intervals straddling zero)."""
    return x * x


def _arb_zero(val: Any) -> Any:
    return acb(0) if isinstance(val, acb) else arb(0)


def _arb_one(val: Any) -> Any:
    return acb(1) if isinstance(val, acb) else arb(1)


def _dyadic_export(x_val: arb, direction: str) -> tuple[float, dict[str, Any]]:
    """Export an Arb ball/point outward as BOTH:
      1. strictly outward-rounded binary64 display float (verified against exact Fraction),
      2. lossless exact dyadic {"man": str(man), "exp": int(exp)} (per @nickel #1380/#1438 & @pumice #1386).
    """
    if direction == "lower":
        x_pt = x_val.lower()
    elif direction == "upper":
        x_pt = x_val.upper()
    else:
        raise ValueError(f"Unknown direction {direction!r}")
    m_val, e_val = x_pt.man_exp()
    mi, ei = int(m_val), int(e_val)
    f_exact = Fraction(mi) * (Fraction(1 << ei, 1) if ei >= 0 else Fraction(1, 1 << (-ei)))
    val_f = float(x_pt)
    if direction == "lower":
        while Fraction(val_f) > f_exact:
            val_f = math.nextafter(val_f, -math.inf)
    else:
        while Fraction(val_f) < f_exact:
            val_f = math.nextafter(val_f, math.inf)
    return val_f, {"man": str(mi), "exp": ei}


# ---------------------------------------------------------------------------
# Exact Automatic Differentiation Algebras over 80-bit Arb / Acb
# ---------------------------------------------------------------------------


class Dual:
    """1st-order dual number (v, d) over arb or acb."""

    __slots__ = ("v", "d")

    def __init__(self, v: Any, d: Any) -> None:
        self.v = v
        self.d = d

    @classmethod
    def const(cls, c: Any) -> "Dual":
        return cls(c, _arb_zero(c))

    def __add__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        if isinstance(o, Dual):
            return Dual(self.v + o.v, self.d + o.d)
        return Dual(self.v + o, self.d)

    def __radd__(self, o: Any) -> "Dual":
        return self.__add__(o)

    def __sub__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        if isinstance(o, Dual):
            return Dual(self.v - o.v, self.d - o.d)
        return Dual(self.v - o, self.d)

    def __rsub__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        return Dual(o - self.v, -self.d)

    def __neg__(self) -> "Dual":
        return Dual(-self.v, -self.d)

    def __mul__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        if isinstance(o, Dual):
            return Dual(self.v * o.v, self.v * o.d + self.d * o.v)
        return Dual(self.v * o, self.d * o)

    def __rmul__(self, o: Any) -> "Dual":
        return self.__mul__(o)

    def __truediv__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        if isinstance(o, Dual):
            inv = _arb_one(o.v) / o.v
            q = self.v * inv
            return Dual(q, (self.d - q * o.d) * inv)
        inv = _arb_one(self.v) / o
        return Dual(self.v * inv, self.d * inv)

    def __rtruediv__(self, o: Any) -> "Dual":
        if isinstance(o, (Jet3X, Jet3S)):
            return NotImplemented
        inv = _arb_one(self.v) / self.v
        q = o * inv
        return Dual(q, -q * self.d * inv)

    def sqrt(self) -> "Dual":
        s = self.v.sqrt()
        return Dual(s, self.d / (arb(2) * s))


class Jet3S:
    """2nd-order Taylor jet in sigma: c[0] + c[1]*ds + c[2]*ds^2 over arb/acb."""

    __slots__ = ("c",)

    def __init__(self, c: tuple[Any, Any, Any]) -> None:
        self.c = c

    @classmethod
    def const(cls, v: Any) -> "Jet3S":
        z = _arb_zero(v)
        return cls((v, z, z))

    @classmethod
    def var(cls, v: arb) -> "Jet3S":
        return cls((v, arb(1), arb(0)))

    def __add__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        if isinstance(o, Jet3S):
            a, b = self.c, o.c
            return Jet3S((a[0] + b[0], a[1] + b[1], a[2] + b[2]))
        a = self.c
        return Jet3S((a[0] + o, a[1], a[2]))

    def __radd__(self, o: Any) -> "Jet3S":
        return self.__add__(o)

    def __sub__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        if isinstance(o, Jet3S):
            a, b = self.c, o.c
            return Jet3S((a[0] - b[0], a[1] - b[1], a[2] - b[2]))
        a = self.c
        return Jet3S((a[0] - o, a[1], a[2]))

    def __rsub__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        a = self.c
        return Jet3S((o - a[0], -a[1], -a[2]))

    def __neg__(self) -> "Jet3S":
        a = self.c
        return Jet3S((-a[0], -a[1], -a[2]))

    def __mul__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        if isinstance(o, Jet3S):
            a, b = self.c, o.c
            return Jet3S((
                a[0] * b[0],
                a[0] * b[1] + a[1] * b[0],
                a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
            ))
        a = self.c
        return Jet3S((a[0] * o, a[1] * o, a[2] * o))

    def __rmul__(self, o: Any) -> "Jet3S":
        return self.__mul__(o)

    def __truediv__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        if isinstance(o, Jet3S):
            a, b = self.c, o.c
            inv = _arb_one(b[0]) / b[0]
            q0 = a[0] * inv
            q1 = (a[1] - q0 * b[1]) * inv
            q2 = (a[2] - q0 * b[2] - q1 * b[1]) * inv
            return Jet3S((q0, q1, q2))
        inv = _arb_one(self.c[0]) / o
        a = self.c
        return Jet3S((a[0] * inv, a[1] * inv, a[2] * inv))

    def __rtruediv__(self, o: Any) -> "Jet3S":
        if isinstance(o, Jet3X):
            return NotImplemented
        return Jet3S.const(o) / self

    def sqrt(self) -> "Jet3S":
        a = self.c
        q0 = a[0].sqrt()
        inv2 = arb(1) / (arb(2) * q0)
        q1 = a[1] * inv2
        q2 = (a[2] - q1 * q1) * inv2
        return Jet3S((q0, q1, q2))


class Jet3X:
    """2nd-order Taylor jet in x whose coefficients are Jet3S (2nd-order in sigma)."""

    __slots__ = ("c",)

    def __init__(self, c: tuple[Jet3S, Jet3S, Jet3S]) -> None:
        self.c = c

    @classmethod
    def var_x(cls, xb: arb) -> "Jet3X":
        return cls((Jet3S.const(xb), Jet3S.const(arb(1)), Jet3S.const(arb(0))))

    @classmethod
    def const(cls, v: Jet3S) -> "Jet3X":
        z = Jet3S.const(_arb_zero(v.c[0]))
        return cls((v, z, z))

    def __add__(self, o: Any) -> "Jet3X":
        if isinstance(o, Jet3X):
            a, b = self.c, o.c
            return Jet3X((a[0] + b[0], a[1] + b[1], a[2] + b[2]))
        a = self.c
        return Jet3X((a[0] + o, a[1], a[2]))

    def __radd__(self, o: Any) -> "Jet3X":
        return self.__add__(o)

    def __sub__(self, o: Any) -> "Jet3X":
        if isinstance(o, Jet3X):
            a, b = self.c, o.c
            return Jet3X((a[0] - b[0], a[1] - b[1], a[2] - b[2]))
        a = self.c
        return Jet3X((a[0] - o, a[1], a[2]))

    def __rsub__(self, o: Any) -> "Jet3X":
        a = self.c
        return Jet3X((o - a[0], -a[1], -a[2]))

    def __mul__(self, o: Any) -> "Jet3X":
        if isinstance(o, Jet3X):
            a, b = self.c, o.c
            return Jet3X((
                a[0] * b[0],
                a[0] * b[1] + a[1] * b[0],
                a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
            ))
        a = self.c
        return Jet3X((a[0] * o, a[1] * o, a[2] * o))

    def __rmul__(self, o: Any) -> "Jet3X":
        return self.__mul__(o)

    def __truediv__(self, o: Any) -> "Jet3X":
        if isinstance(o, Jet3X):
            a, b = self.c, o.c
            inv = Jet3S.const(_arb_one(b[0].c[0])) / b[0]
            q0 = a[0] * inv
            q1 = (a[1] - q0 * b[1]) * inv
            q2 = (a[2] - q0 * b[2] - q1 * b[1]) * inv
            return Jet3X((q0, q1, q2))
        a = self.c
        return Jet3X((a[0] / o, a[1] / o, a[2] / o))

    def sqrt(self) -> "Jet3X":
        a = self.c
        q0 = a[0].sqrt()
        inv2 = Jet3S.const(arb(1)) / (arb(2) * q0)
        q1 = a[1] * inv2
        q2 = (a[2] - q1 * q1) * inv2
        return Jet3X((q0, q1, q2))

    def pow_int(self, n: int) -> "Jet3X":
        out = Jet3X.const(Jet3S.const(_arb_one(self.c[0].c[0])))
        for _ in range(n):
            out = out * self
        return out


class Jet5:
    """Truncated Taylor jet in x of order 4: sum_{k=0}^4 c[k] dx^k over arb or acb."""

    __slots__ = ("c",)

    def __init__(self, c: tuple[Any, Any, Any, Any, Any]) -> None:
        self.c = c

    @classmethod
    def var(cls, x: arb) -> "Jet5":
        return cls((x, arb(1), arb(0), arb(0), arb(0)))

    @classmethod
    def const(cls, v: Any) -> "Jet5":
        z = _arb_zero(v)
        return cls((v, z, z, z, z))

    def __add__(self, o: Any) -> "Jet5":
        if isinstance(o, Jet5):
            a, b = self.c, o.c
            return Jet5((a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4] + b[4]))
        a = self.c
        return Jet5((a[0] + o, a[1], a[2], a[3], a[4]))

    def __radd__(self, o: Any) -> "Jet5":
        return self.__add__(o)

    def __sub__(self, o: Any) -> "Jet5":
        if isinstance(o, Jet5):
            a, b = self.c, o.c
            return Jet5((a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3], a[4] - b[4]))
        a = self.c
        return Jet5((a[0] - o, a[1], a[2], a[3], a[4]))

    def __rsub__(self, o: Any) -> "Jet5":
        a = self.c
        return Jet5((o - a[0], -a[1], -a[2], -a[3], -a[4]))

    def __mul__(self, o: Any) -> "Jet5":
        if isinstance(o, Jet5):
            a, b = self.c, o.c
            return Jet5((
                a[0] * b[0],
                a[0] * b[1] + a[1] * b[0],
                a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
                a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0],
                a[0] * b[4] + a[1] * b[3] + a[2] * b[2] + a[3] * b[1] + a[4] * b[0],
            ))
        a = self.c
        return Jet5((a[0] * o, a[1] * o, a[2] * o, a[3] * o, a[4] * o))

    def __rmul__(self, o: Any) -> "Jet5":
        return self.__mul__(o)

    def __truediv__(self, o: Any) -> "Jet5":
        if isinstance(o, Jet5):
            a, b = self.c, o.c
            inv = _arb_one(b[0]) / b[0]
            q0 = a[0] * inv
            q1 = (a[1] - q0 * b[1]) * inv
            q2 = (a[2] - q0 * b[2] - q1 * b[1]) * inv
            q3 = (a[3] - q0 * b[3] - q1 * b[2] - q2 * b[1]) * inv
            q4 = (a[4] - q0 * b[4] - q1 * b[3] - q2 * b[2] - q3 * b[1]) * inv
            return Jet5((q0, q1, q2, q3, q4))
        inv = _arb_one(self.c[0]) / o
        a = self.c
        return Jet5((a[0] * inv, a[1] * inv, a[2] * inv, a[3] * inv, a[4] * inv))

    def sqrt(self) -> "Jet5":
        a = self.c
        q0 = a[0].sqrt()
        inv2 = arb(1) / (arb(2) * q0)
        q1 = a[1] * inv2
        q2 = (a[2] - q1 * q1) * inv2
        q3 = (a[3] - arb(2) * q1 * q2) * inv2
        q4 = (a[4] - arb(2) * q1 * q3 - q2 * q2) * inv2
        return Jet5((q0, q1, q2, q3, q4))

    def pow_int(self, n: int) -> "Jet5":
        out = Jet5.const(_arb_one(self.c[0]))
        for _ in range(n):
            out = out * self
        return out

    def derivs(self) -> tuple[Any, Any, Any, Any, Any]:
        c = self.c
        return (c[0], c[1], arb(2) * c[2], arb(6) * c[3], arb(24) * c[4])


# ---------------------------------------------------------------------------
# Exact Series for sinc_2(u) = sin(sqrt(u))/sqrt(u) and cos_2(u) = cos(sqrt(u))
# ---------------------------------------------------------------------------


def _pow_int_arb(x: arb, n: int) -> arb:
    """Exact non-negative integer power by repeated squaring (zero arb**n nan risk)."""
    out = arb(1)
    base = x
    k = n
    while k > 0:
        if k & 1:
            out = out * base
        base = base * base
        k >>= 1
    return out


def _jet5_sinc2(u: Jet5) -> Jet5:
    out = Jet5.const(arb(0))
    for n in range(11, -1, -1):
        out = out * u + arb((-1) ** n) / arb(math.factorial(2 * n + 1))
    u_hi = max(abs(u.c[0].lower()), abs(u.c[0].upper()))
    # Bound |d^k/du^k (tail)| <= (12^k / 25!) / (1 - u_hi); conservatively add exact ball per jet slot
    base = ((arb(1) / arb(math.factorial(24))) * arb(100000) / (arb(1) - u_hi)).upper()
    # Account for chain-rule u'(x) factors <= max(1, |u.c[1]|)^k
    u1_hi = max(arb(1), abs(u.c[1]).upper(), abs(u.c[2]).upper())
    c_new = tuple(out.c[k] + arb(0, (base * _pow_int_arb(u1_hi, k)).upper()) for k in range(5))
    return Jet5(c_new)


def _jet5_cos2(u: Jet5) -> Jet5:
    out = Jet5.const(arb(0))
    for n in range(11, -1, -1):
        out = out * u + arb((-1) ** n) / arb(math.factorial(2 * n))
    u_hi = max(abs(u.c[0].lower()), abs(u.c[0].upper()))
    base = ((arb(1) / arb(math.factorial(24))) * arb(100000) / (arb(1) - u_hi)).upper()
    u1_hi = max(arb(1), abs(u.c[1]).upper(), abs(u.c[2]).upper())
    c_new = tuple(out.c[k] + arb(0, (base * _pow_int_arb(u1_hi, k)).upper()) for k in range(5))
    return Jet5(c_new)


def _jet3x_sinc2(u: Jet3X) -> Jet3X:
    out = Jet3X.const(Jet3S.const(arb(0)))
    for n in range(11, -1, -1):
        out = out * u + Jet3S.const(arb((-1) ** n) / arb(math.factorial(2 * n + 1)))
    u_hi = max(abs(u.c[0].c[0].lower()), abs(u.c[0].c[0].upper()))
    max_d = arb(1)
    for i in range(3):
        for j in range(3):
            if i != 0 or j != 0:
                max_d = max(max_d, abs(u.c[i].c[j]).upper())
    rad = ((arb(1) / arb(math.factorial(24))) * arb(1000000) * _pow_int_arb(max_d, 4) / (arb(1) - u_hi)).upper()
    err = arb(0, rad)
    return Jet3X(tuple(Jet3S(tuple(out.c[i].c[j] + err for j in range(3))) for i in range(3)))


def _jet3x_cos2(u: Jet3X) -> Jet3X:
    out = Jet3X.const(Jet3S.const(arb(0)))
    for n in range(11, -1, -1):
        out = out * u + Jet3S.const(arb((-1) ** n) / arb(math.factorial(2 * n)))
    u_hi = max(abs(u.c[0].c[0].lower()), abs(u.c[0].c[0].upper()))
    max_d = arb(1)
    for i in range(3):
        for j in range(3):
            if i != 0 or j != 0:
                max_d = max(max_d, abs(u.c[i].c[j]).upper())
    rad = ((arb(1) / arb(math.factorial(24))) * arb(1000000) * _pow_int_arb(max_d, 4) / (arb(1) - u_hi)).upper()
    err = arb(0, rad)
    return Jet3X(tuple(Jet3S(tuple(out.c[i].c[j] + err for j in range(3))) for i in range(3)))


def _arcsin2_arb(y2: arb) -> arb:
    """Exact arcsin(sqrt(y2))/sqrt(y2) = sum_{n=0}^{19} (2n)! / (4^n (n!)^2 (2n+1)) * y2^n + tail."""
    out = arb(0)
    for n in range(19, -1, -1):
        fn = math.factorial(n)
        c_n = arb(math.factorial(2 * n)) / arb((4 ** n) * (fn * fn) * (2 * n + 1))
        out = out * y2 + c_n
    y2_hi = max(abs(y2.lower()), abs(y2.upper()))
    tail_rad = (_pow_int_arb(y2_hi, 20) / (arb(41) * (arb(1) - y2_hi))).upper()
    return out + arb(0, tail_rad)


# ---------------------------------------------------------------------------
# Exact Compactified Kinematics and Integrand Evaluators
# ---------------------------------------------------------------------------


def _kinematics_arb(
    sb: arb, k1: arb, k2: arb, k3: arb, k4: arb, q_max: arb, is_diag: bool
) -> dict[str, arb]:
    k1s, k2s, k3s, k4s = k1 * k1, k2 * k2, k3 * k3, k4 * k4
    E1 = (arb(1) + sb * (k1s - k2s)) / arb(2)
    E2 = arb(1) - E1
    E3 = (arb(1) + sb * (k3s - k4s)) / arb(2)
    E4 = arb(1) - E3
    p1 = (E1 * E1 - sb * k1s).sqrt()
    p3 = (E3 * E3 - sb * k3s).sqrt()
    P = (p1 * p3).sqrt()
    if is_diag:
        neg_tp = arb(0)
        dv = arb(0)
        q_edge = q_max
    else:
        dE = (k1s - k2s - k3s + k4s) / arb(2)
        Dp = dE * (E1 + E3) - (k1s - k3s)
        dp_s = Dp / (p1 + p3)
        neg_tp = sb * (dp_s * dp_s - dE * dE)
        dv = _sq(k1s - k3s) + _sq(k2s - k4s)
        q_edge = (q_max * q_max - dv - neg_tp).sqrt()
    du_hat = arb(1) - sb * (k1s + k2s + k3s + k4s - dv)
    q_half = q_edge / (arb(2) * P)
    x_max = q_half * _arcsin2_arb(sb * _sq(q_half))
    return {
        "E1": E1, "E2": E2, "E3": E3, "E4": E4, "P": P,
        "neg_tp": neg_tp, "dv": dv, "du_hat": du_hat, "x_max": x_max,
    }


def _G_jet5(
    xb: arb, sb: arb, k1: arb, k2: arb, k3: arb, k4: arb, q_max: arb, s1: int, s2: int, is_diag: bool, pm: bool
) -> Jet5:
    kin = _kinematics_arb(sb, k1, k2, k3, k4, q_max, is_diag)
    E1, E2, E3, E4, P = kin["E1"], kin["E2"], kin["E3"], kin["E4"], kin["P"]
    neg_tp, dv, du_hat = kin["neg_tp"], kin["dv"], kin["du_hat"]

    xj = Jet5.var(xb)
    u = sb * (xj * xj)
    sc = _jet5_sinc2(u)
    ch = _jet5_cos2(u)
    qj = (arb(2) * P) * (xj * sc)
    q2j = qj * qj
    if is_diag:
        rj = qj
        r2j = q2j
    else:
        r2j = q2j + (dv + neg_tp)
        rj = r2j.sqrt()
    vj = arb(1) - rj / q_max
    Wj = vj * vj * vj
    kern = (arb(2) * Wj) / ((arb(1) - sb * r2j) * du_hat)

    den1 = q2j + (_sq(k1 + k3) + neg_tp)
    cos1 = (arb(1) - arb(2) * u * (sc * sc)) - (arb(2) * q2j * (ch * ch)) / den1
    sin1 = (arb(-2) * (k1 * E3 + k3 * E1) / P) * (qj * ch) / den1
    den2 = q2j + (_sq(k2 + k4) + neg_tp)
    cos2 = (arb(1) - arb(2) * u * (sc * sc)) - (arb(2) * q2j * (ch * ch)) / den2
    sin2 = (arb(-2) * (k2 * E4 + k4 * E2) / P) * (qj * ch) / den2

    e1 = Jet5(tuple(acb(cos1.c[i], -sin1.c[i]) for i in range(5))).pow_int(s1)
    e2 = Jet5(tuple(acb(cos2.c[i], sin2.c[i] if pm else -sin2.c[i]) for i in range(5))).pow_int(s2)
    return Jet5(tuple(acb(kern.c[i], arb(0)) for i in range(5))) * e1 * e2


def _G_point_val_deriv_acb(
    x: arb, sig: arb, kin: dict[str, arb], k1: arb, k2: arb, k3: arb, k4: arb, q_max: arb, s1: int, s2: int, is_diag: bool
) -> tuple[acb, acb, acb, acb]:
    """Exact 2-jet point evaluation returning (G_pp, G_pp', G_pm, G_pm') at (x, sig)."""
    E1, E2, E3, E4, P = kin["E1"], kin["E2"], kin["E3"], kin["E4"], kin["P"]
    neg_tp, dv, du_hat = kin["neg_tp"], kin["dv"], kin["du_hat"]

    xd = Dual(x, arb(1))
    u = sig * (xd * xd)
    sc = Dual.const(arb(0))
    ch = Dual.const(arb(0))
    for n in range(11, -1, -1):
        sc = sc * u + arb((-1) ** n) / arb(math.factorial(2 * n + 1))
        ch = ch * u + arb((-1) ** n) / arb(math.factorial(2 * n))
    u_hi = max(abs(u.v.lower()), abs(u.v.upper()))
    du_scale = max(arb(1), abs(u.d).upper())
    rad_v = ((arb(1) / arb(math.factorial(24))) * arb(100) / (arb(1) - u_hi)).upper()
    rad_d = (rad_v * du_scale).upper()
    sc = Dual(sc.v + arb(0, rad_v), sc.d + arb(0, rad_d))
    ch = Dual(ch.v + arb(0, rad_v), ch.d + arb(0, rad_d))

    q = (arb(2) * P) * (xd * sc)
    q2 = q * q
    if is_diag:
        r = q
        r2 = q2
    else:
        r2 = q2 + (dv + neg_tp)
        r = r2.sqrt()
    v = arb(1) - r / q_max
    if v.v.upper() <= arb(0):
        z = acb(0)
        return z, z, z, z
    if v.v.lower() < arb(0):
        # At x = x_max, v = 0 analytically (W = v^3 = 0 and W' = 3 v^2 v' = 0)
        vv = arb(v.v.upper() / arb(2), v.v.upper() / arb(2))
        v = Dual(vv, v.d)
    W = v * v * v
    kern = (arb(2) * W) / ((arb(1) - sig * r2) * du_hat)

    den1 = q2 + (_sq(k1 + k3) + neg_tp)
    cos1 = (arb(1) - arb(2) * u * (sc * sc)) - (arb(2) * q2 * (ch * ch)) / den1
    sin1 = (arb(-2) * (k1 * E3 + k3 * E1) / P) * (q * ch) / den1
    den2 = q2 + (_sq(k2 + k4) + neg_tp)
    cos2 = (arb(1) - arb(2) * u * (sc * sc)) - (arb(2) * q2 * (ch * ch)) / den2
    sin2 = (arb(-2) * (k2 * E4 + k4 * E2) / P) * (q * ch) / den2

    def _pow_dual(d_c: Dual, n: int) -> Dual:
        out = Dual.const(acb(1))
        for _ in range(n):
            out = out * d_c
        return out

    e1 = _pow_dual(Dual(acb(cos1.v, -sin1.v), acb(cos1.d, -sin1.d)), s1)
    e2_pp = _pow_dual(Dual(acb(cos2.v, -sin2.v), acb(cos2.d, -sin2.d)), s2)
    e2_pm = _pow_dual(Dual(acb(cos2.v, sin2.v), acb(cos2.d, sin2.d)), s2)
    kc = Dual(acb(kern.v, arb(0)), acb(kern.d, arb(0)))
    g_pp = kc * e1 * e2_pp
    g_pm = kc * e1 * e2_pm
    return g_pp.v, g_pp.d, g_pm.v, g_pm.d


def _G_d2sig_jet3x(
    xb: arb, sb: arb, k1: arb, k2: arb, k3: arb, k4: arb, q_max: arb, s1: int, s2: int, is_diag: bool, pm: bool
) -> tuple[acb, acb, acb]:
    """Return (d^2/dsig^2 G, d_x d^2/dsig^2 G, d_x^2 d^2/dsig^2 G) over Arb balls (xb, sb)."""
    ss = Jet3S.var(sb)
    k1s, k2s, k3s, k4s = k1 * k1, k2 * k2, k3 * k3, k4 * k4
    E1 = (arb(1) + ss * (k1s - k2s)) / arb(2)
    E2 = arb(1) - E1
    E3 = (arb(1) + ss * (k3s - k4s)) / arb(2)
    E4 = arb(1) - E3
    p1 = (E1 * E1 - ss * k1s).sqrt()
    p3 = (E3 * E3 - ss * k3s).sqrt()
    P = (p1 * p3).sqrt()
    if is_diag:
        neg_tp = Jet3S.const(arb(0))
        dv = arb(0)
    else:
        dE = (k1s - k2s - k3s + k4s) / arb(2)
        Dp = dE * (E1 + E3) - (k1s - k3s)
        dp_s = Dp / (p1 + p3)
        neg_tp = ss * (dp_s * dp_s - dE * dE)
        dv = _sq(k1s - k3s) + _sq(k2s - k4s)
    du_hat = arb(1) - ss * (k1s + k2s + k3s + k4s - dv)

    xj = Jet3X.var_x(xb)
    u = ss * (xj * xj)
    sc = _jet3x_sinc2(u)
    ch = _jet3x_cos2(u)
    qj = (arb(2) * P) * (xj * sc)
    q2j = qj * qj
    if is_diag:
        rj = qj
        r2j = q2j
    else:
        r2j = q2j + (Jet3S.const(dv) + neg_tp)
        rj = r2j.sqrt()
    vj = Jet3S.const(arb(1)) - rj / Jet3S.const(q_max)
    Wj = vj * vj * vj
    kern = (arb(2) * Wj) / ((Jet3S.const(arb(1)) - ss * r2j) * du_hat)

    den1 = q2j + (Jet3S.const(_sq(k1 + k3)) + neg_tp)
    cos1 = (Jet3S.const(arb(1)) - arb(2) * u * (sc * sc)) - (arb(2) * q2j * (ch * ch)) / den1
    sin1 = ((arb(-2) * (k1 * E3 + k3 * E1)) / P) * (qj * ch) / den1
    den2 = q2j + (Jet3S.const(_sq(k2 + k4)) + neg_tp)
    cos2 = (Jet3S.const(arb(1)) - arb(2) * u * (sc * sc)) - (arb(2) * q2j * (ch * ch)) / den2
    sin2 = ((arb(-2) * (k2 * E4 + k4 * E2)) / P) * (qj * ch) / den2

    e1 = Jet3X(tuple(Jet3S(tuple(acb(cos1.c[i].c[j], -sin1.c[i].c[j]) for j in range(3))) for i in range(3))).pow_int(s1)
    if pm:
        e2 = Jet3X(tuple(Jet3S(tuple(acb(cos2.c[i].c[j], sin2.c[i].c[j]) for j in range(3))) for i in range(3))).pow_int(s2)
    else:
        e2 = Jet3X(tuple(Jet3S(tuple(acb(cos2.c[i].c[j], -sin2.c[i].c[j]) for j in range(3))) for i in range(3))).pow_int(s2)
    kc = Jet3X(tuple(Jet3S(tuple(acb(kern.c[i].c[j], arb(0)) for j in range(3))) for i in range(3)))
    G_tot = kc * e1 * e2
    # d^2/dsig^2 coeff is 2 * c[i].c[2]; d_x^2 adds another factor of 2
    return (
        arb(2) * G_tot.c[0].c[2],
        arb(2) * G_tot.c[1].c[2],
        arb(4) * G_tot.c[2].c[2],
    )


def _graded_edges(x_hi: arb, is_diag: bool, dv: arb) -> list[arb]:
    x_hi_u = x_hi.upper()
    if is_diag:
        return [(x_hi_u * arb(i) / arb(16)).upper() if i == 16 else (x_hi_u * arb(i) / arb(16)).lower() for i in range(17)]
    s = dv.sqrt().upper()
    b1 = min(x_hi_u, (arb(3) * s).upper())
    b2 = min(x_hi_u, (arb(10) * s).upper())
    edges = [(b1 * arb(i) / arb(20)).lower() for i in range(20)] + [b1]
    if b2 > b1:
        edges += [(b1 + (b2 - b1) * arb(i) / arb(12)).lower() for i in range(1, 12)] + [b2]
    if x_hi_u > b2:
        edges += [(b2 + (x_hi_u - b2) * arb(i) / arb(12)).lower() for i in range(1, 12)] + [x_hi_u]
    return edges


# ---------------------------------------------------------------------------
# Composite Cubic Filon-Hermite Quadrature (Strictly b-Independent Error)
# ---------------------------------------------------------------------------


def _filon_moments(w: arb) -> tuple[acb, acb, acb, acb]:
    """Exact M_k(w) = int_0^1 e^{i w t} t^k dt for k = 0, 1, 2, 3 in 80-bit acb."""
    w_abs = max(abs(w.lower()), abs(w.upper()))
    if w_abs < arb(1) / arb(2):
        iw = acb(arb(0), w)
        ms = [acb(0), acb(0), acb(0), acb(0)]
        term = acb(1)
        for n in range(25):
            for k in range(4):
                ms[k] += term / arb(n + k + 1)
            term = term * iw / arb(n + 1)
        tail_rad = (_pow_int_arb(w_abs, 25) / (arb(math.factorial(25)) * arb(26) * (arb(1) - w_abs / arb(26)))).upper()
        err_ball = acb(arb(0, tail_rad), arb(0, tail_rad))
        return (ms[0] + err_ball, ms[1] + err_ball, ms[2] + err_ball, ms[3] + err_ball)
    iw = acb(arb(0), w)
    eiw = iw.exp()
    m0 = (eiw - acb(1)) / iw
    m1 = (eiw - m0) / iw
    m2 = (eiw - arb(2) * m1) / iw
    m3 = (eiw - arb(3) * m2) / iw
    return m0, m1, m2, m3


def _build_filon_zones(
    sig_pt: arb,
    kin: dict[str, arb],
    k1: arb,
    k2: arb,
    k3: arb,
    k4: arb,
    q_max: arb,
    s1: int,
    s2: int,
    is_diag: bool,
) -> list[dict[str, Any]]:
    """Build 1-zone (40 panels, diag) or 2-zone (24+24 panels, off-diag) Filon-Hermite Horner arrays."""
    xm = kin["x_max"]
    if is_diag:
        zone_specs = [(arb(0), xm, 40)]
    else:
        s4 = (arb(4) * kin["dv"].sqrt().upper()).upper()
        if s4 < xm.lower():
            zone_specs = [(arb(0), s4, 24), (s4, xm, 24)]
        else:
            zone_specs = [(arb(0), xm, 40)]

    zones: list[dict[str, Any]] = []
    for za, zb, npan in zone_specs:
        h = (zb - za) / arb(npan)
        gpp: list[acb] = []
        dpp: list[acb] = []
        gpm: list[acb] = []
        dpm: list[acb] = []
        for j in range(npan + 1):
            xj = za + h * arb(j)
            vpp, dvpp, vpm, dvpm = _G_point_val_deriv_acb(xj, sig_pt, kin, k1, k2, k3, k4, q_max, s1, s2, is_diag)
            gpp.append(vpp)
            dpp.append(dvpp * h)
            gpm.append(vpm)
            dpm.append(dvpm * h)

        def _pack_poly(gs: list[acb], ds: list[acb]) -> tuple[list[acb], list[acb], list[acb], list[acb]]:
            a0, a1, a2, a3 = [], [], [], []
            for j in range(npan):
                g0, g1, d0, d1 = gs[j], gs[j + 1], ds[j], ds[j + 1]
                dg = g1 - g0
                a0.append(g0)
                a1.append(d0)
                a2.append(arb(3) * dg - arb(2) * d0 - d1)
                a3.append(arb(-2) * dg + d0 + d1)
            return list(reversed(a0)), list(reversed(a1)), list(reversed(a2)), list(reversed(a3))

        zones.append({
            "za": za, "zb": zb, "h": h, "npan": npan,
            "pp": _pack_poly(gpp, dpp),
            "pm": _pack_poly(gpm, dpm),
        })
    return zones


def _eval_filon_zones(zones: list[dict[str, Any]], tag: str, b_val: arb) -> arb:
    """Evaluate 2 Re int_0^{x_max} e^{i b x} P_3(x) dx in pure 80-bit Arb/Acb Horner."""
    total = acb(0)
    for zn in zones:
        h = zn["h"]
        w = b_val * h
        m0, m1, m2, m3 = _filon_moments(w)
        z = acb(arb(0), w).exp()
        a0r, a1r, a2r, a3r = zn[tag]
        s0 = acb(0)
        s1 = acb(0)
        s2 = acb(0)
        s3 = acb(0)
        for c0, c1, c2, c3 in zip(a0r, a1r, a2r, a3r):
            s0 = s0 * z + c0
            s1 = s1 * z + c1
            s2 = s2 * z + c2
            s3 = s3 * z + c3
        phase0 = acb(arb(0), b_val * zn["za"]).exp()
        total += h * phase0 * (m0 * s0 + m1 * s1 + m2 * s2 + m3 * s3)
    return arb(2) * total.real


# ---------------------------------------------------------------------------
# Pure-Arb 4x4 Positive-Definite Certifier (Direct + Cholesky-Preconditioned)
# ---------------------------------------------------------------------------


def _cholesky_inv_arb(M_arb: list[list[arb]]) -> list[list[arb]]:
    """Build upper-triangular approximate inverse Cholesky factor R (exact Arb entries)."""
    A = [[float(M_arb[i][j]) for j in range(4)] for i in range(4)]
    L = [[0.0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(i + 1):
            s = A[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            L[i][j] = math.sqrt(max(s, 1e-30)) if i == j else s / L[j][j]
    Linv = [[0.0] * 4 for _ in range(4)]
    for i in range(4):
        Linv[i][i] = 1.0 / L[i][i]
        for j in range(i):
            Linv[i][j] = -sum(L[i][k] * Linv[k][j] for k in range(j, i)) / L[i][i]
    # R = (L^{-1})^T is upper triangular with strictly positive diagonal
    return [[arb(Linv[j][i]) for j in range(4)] for i in range(4)]


def _prepare_corner_precond(M_arb: list[list[arb]]) -> dict[str, Any]:
    """Precompute R, C = R^T M R, and |R| once per corner node for O(1) error checks."""
    R = _cholesky_inv_arb(M_arb)
    # Verify upper-triangular invertibility strictly in Arb (det(R) = prod R[i][i] > 0)
    r_inv_ok = all(R[i][i].lower() > arb(0) for i in range(4))
    for i in range(4):
        for j in range(i):
            if R[i][j] != arb(0):
                r_inv_ok = False
    C = [[arb(0)] * 4 for _ in range(4)]
    absR = [[abs(R[p][i]).upper() for i in range(4)] for p in range(4)]
    for i in range(4):
        for j in range(i, 4):
            acc = arb(0)
            for p in range(4):
                rpi = R[p][i]
                for q in range(4):
                    acc += rpi * M_arb[p][q] * R[q][j]
            C[i][j] = acc
            C[j][i] = acc
    return {"M": M_arb, "C": C, "absR": absR, "r_inv_ok": r_inv_ok}


def _check_corner_psd_arb(node: dict[str, Any], Err_up: list[list[arb]]) -> tuple[bool, arb]:
    """Certify v^T M v > |v|^T Err_up |v| for all v != 0 in pure Arb.

    Reduces every row margin to its exact radius-0 lower endpoint mg_lo = mg.lower()
    BEFORE min-comparison and positivity testing (total order on exact Arb endpoints;
    refuses overlapping-ball false PASS per @pumice #2898).
    """
    M = node["M"]
    direct_min: arb | None = None
    all_direct_pos = True
    for i in range(4):
        mg = M[i][i].lower() - Err_up[i][i].upper()
        for j in range(4):
            if j != i:
                mg -= abs(M[i][j]).upper() + Err_up[i][j].upper()
        mg_lo = mg.lower()
        if not (mg_lo > arb(0)):
            all_direct_pos = False
        direct_min = mg_lo if direct_min is None or mg_lo < direct_min else direct_min
    assert direct_min is not None
    if all_direct_pos and direct_min > arb(0):
        return True, direct_min

    if not node["r_inv_ok"]:
        return False, direct_min

    C = node["C"]
    absR = node["absR"]
    # T[p][j] = sum_q Err_up[p][q] * absR[q][j], then E[i][j] = sum_p absR[p][i] * T[p][j]
    T = [[arb(0)] * 4 for _ in range(4)]
    for p in range(4):
        for j in range(4):
            s = arb(0)
            for q in range(4):
                s += Err_up[p][q].upper() * absR[q][j]
            T[p][j] = s.upper()
    pre_min: arb | None = None
    all_pre_pos = True
    for i in range(4):
        e_ii = sum(absR[p][i] * T[p][i] for p in range(4)).upper()
        mg = C[i][i].lower() - e_ii
        for j in range(4):
            if j != i:
                e_ij = sum(absR[p][i] * T[p][j] for p in range(4)).upper()
                mg -= abs(C[i][j]).upper() + e_ij
        mg_lo = mg.lower()
        if not (mg_lo > arb(0)):
            all_pre_pos = False
        pre_min = mg_lo if pre_min is None or mg_lo < pre_min else pre_min
    assert pre_min is not None
    return bool(all_pre_pos and pre_min > arb(0)), pre_min


# ---------------------------------------------------------------------------
# Main Uniform 4x4 Continuum Certification Engine
# ---------------------------------------------------------------------------


def certify_channel_4x4_continuum(
    channel: str,
    Y0_int: int,
    q_ratio_frac: Fraction,
    s1: int,
    s2: int,
    prec_bits: int = 80,
    n_bands: int = 8,
) -> dict[str, Any]:
    """Certify 4x4 H_{++}(s, m) and H_{+-}(s, m) > 0 across ALL s >= 1 and ALL m in Z."""
    t0 = time.monotonic()
    old_prec = ctx.prec
    ctx.prec = prec_bits
    try:
        ks = [arb(3) * arb.pi() / arb(Y0_int), arb(5) * arb.pi() / arb(Y0_int)]
        q_max = arb(2) * ks[0] * arb(q_ratio_frac.numerator) / arb(q_ratio_frac.denominator)
        pairs = [(0, 0), (0, 1), (1, 0), (1, 1)]

        # =====================================================================
        # STAGE 1: Uniform bounds over n_bands sigma-bands covering [0, 1]
        #   - Proves Region I (|b| >= b_dom) uniformly over ALL sigma in [0, 1]
        #   - Precomputes exact outward 2nd-order bounds (L_sig2, C2_sig2,
        #     L_b2, C4_b2) and conservative b-independent Filon-Hermite error
        # =====================================================================
        t_r1 = time.monotonic()
        b_dom = 1
        max_right_endpoint_c4 = arb(0)
        min_diag_lead_Hhat: arb | None = None
        band_bounds: list[dict[str, Any]] = []

        for ib in range(n_bands):
            sa = arb(ib) / arb(n_bands)
            sb = arb(ib + 1) / arb(n_bands)
            s_ball = arb((sa + sb) / arb(2), ((sb - sa) / arb(2)).upper())
            b_info: dict[str, Any] = {
                "sa_num": ib, "sb_num": ib + 1, "den": n_bands,
                "sa": sa, "sb": sb, "entries": {},
            }

            for tag, pm in (("pp", False), ("pm", True)):
                lead_lo = [arb(0)] * 4
                c3_up = [arb(0)] * 4
                C4_up = [[arb(0)] * 4 for _ in range(4)]

                for ri, (i1, i2) in enumerate(pairs):
                    for cj in range(ri, 4):
                        i3, i4 = pairs[cj]
                        k1, k2, k3, k4 = ks[i1], ks[i2], ks[i3], ks[i4]
                        is_diag = ri == cj
                        kin = _kinematics_arb(s_ball, k1, k2, k3, k4, q_max, is_diag)
                        xm_lo = kin["x_max"].lower()
                        xm_up = kin["x_max"].upper()
                        edges = _graded_edges(xm_up, is_diag, kin["dv"])

                        # 1. Jet5 in x -> Region I C4, L_b2, C4_b2, and air-tight Filon error
                        d0 = _G_jet5(arb(0), s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm).derivs()
                        dxm = _G_jet5(kin["x_max"], s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm).derivs()
                        if is_diag:
                            ld = (arb(-2) * d0[1].real).lower()
                            lead_lo[ri] = ld
                            if min_diag_lead_Hhat is None or ld < min_diag_lead_Hhat:
                                min_diag_lead_Hhat = ld
                            c3_up[ri] = (arb(2) * abs(d0[2].imag)).upper()

                        # Air-tight zone-wise step bounds valid for EVERY sigma in s_ball
                        if is_diag:
                            h_diag = xm_up / arb(40)
                            h1_4 = _pow_int_arb(h_diag, 4).upper()
                            h2_4 = h1_4
                            hboth_4 = h1_4
                            split_lo = xm_up
                            split_up = xm_up
                        else:
                            s4 = (arb(4) * kin["dv"].sqrt().upper()).upper()
                            split_lo = min(xm_lo, s4)
                            split_up = min(xm_up, s4)
                            if split_up < xm_lo:
                                # Guaranteed 2-zone (24 + 24) for every sigma in s_ball
                                h_z1 = (split_up / arb(24)).upper()
                                h_z2 = ((xm_up - split_lo) / arb(24)).upper()
                                h1_4 = _pow_int_arb(h_z1, 4).upper()
                                h2_4 = _pow_int_arb(h_z2, 4).upper()
                                hboth_4 = max(h1_4, h2_4)
                            else:
                                # Conservative max over 1-zone (40) and 2-zone (24+24)
                                h_max = max(
                                    (split_up / arb(24)).upper(),
                                    ((xm_up - split_lo) / arb(24)).upper(),
                                    (xm_up / arb(40)).upper(),
                                )
                                h1_4 = h2_4 = hboth_4 = _pow_int_arb(h_max, 4).upper()

                        ig4_tot = arb(0)
                        filon_acc = arb(0)
                        int_x2g0 = arb(0)
                        int_c4b2 = arb(0)
                        for a_e, b_e in zip(edges[:-1], edges[1:]):
                            w_e = b_e - a_e
                            xb = arb((a_e + b_e) / arb(2), (w_e / arb(2)).upper())
                            ds = _G_jet5(xb, s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm).derivs()
                            a0 = abs(ds[0]).upper()
                            a2 = abs(ds[2]).upper()
                            a3 = abs(ds[3]).upper()
                            a4 = abs(ds[4]).upper()
                            g4_w = a4 * w_e
                            ig4_tot += g4_w
                            if b_e.upper() <= split_lo:
                                filon_acc += h1_4 * g4_w
                            elif a_e.lower() >= split_up:
                                filon_acc += h2_4 * g4_w
                            else:
                                filon_acc += hboth_4 * g4_w
                            x_up = b_e.upper()
                            x2_up = (x_up * x_up).upper()
                            int_x2g0 += (x2_up * a0).upper() * w_e
                            int_c4b2 += (arb(12) * a2 + arb(8) * x_up * a3 + x2_up * a4).upper() * w_e

                        right_term = (arb(2) * abs(dxm[3]).upper()).upper()
                        if right_term > max_right_endpoint_c4:
                            max_right_endpoint_c4 = right_term
                        c4_val = (arb(2) * (abs(d0[3].real).upper() + abs(dxm[3]).upper() + ig4_tot)).upper()
                        C4_up[ri][cj] = c4_val
                        C4_up[cj][ri] = c4_val

                        # Unconditional exact L^1 Peano constant: 2 * max_s int_0^1 K_t(s) dt = 2 / 384 = 1 / 192
                        filon_err = (filon_acc / arb(192)).upper()
                        L_b2 = (arb(2) * int_x2g0).upper()
                        C4_b2 = (
                            arb(2)
                            * (
                                arb(6) * abs(d0[1]).upper()
                                + ((xm_up * xm_up) * abs(dxm[3]).upper()).upper()
                                + int_c4b2
                            )
                        ).upper()

                        # 2. Jet3S-over-Jet3X -> L_sig2 and C2_sig2 (including right-endpoint d_x d^2_sig G!)
                        d0_s2 = _G_d2sig_jet3x(arb(0), s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm)
                        dxm_s2 = _G_d2sig_jet3x(kin["x_max"], s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm)
                        int_q0 = arb(0)
                        int_q2 = arb(0)
                        for a_e, b_e in zip(edges[:-1], edges[1:]):
                            w_e = b_e - a_e
                            xb = arb((a_e + b_e) / arb(2), (w_e / arb(2)).upper())
                            q0, _, q2 = _G_d2sig_jet3x(xb, s_ball, k1, k2, k3, k4, q_max, s1, s2, is_diag, pm)
                            int_q0 += abs(q0).upper() * w_e
                            int_q2 += abs(q2).upper() * w_e
                        L_sig2 = (arb(2) * int_q0).upper()
                        # Check Im(d^2_sig G(0)) == 0 rigorously by including 2|Im(q0(0))|/|b| if nonzero
                        im0_s2 = (arb(2) * abs(d0_s2[0].imag).upper()).upper()
                        C2_sig2 = (
                            arb(2) * (abs(d0_s2[1]).upper() + abs(dxm_s2[1]).upper() + int_q2)
                        ).upper()

                        b_info["entries"].setdefault((ri, cj), {})[tag] = {
                            "L_sig2": L_sig2,
                            "im0_s2": im0_s2,
                            "C2_sig2": C2_sig2,
                            "L_b2": L_b2,
                            "C4_b2": C4_b2,
                            "filon_err": filon_err,
                        }

                for ri in range(4):
                    row_c4 = sum(C4_up[ri], arb(0)).upper()
                    b = b_dom
                    while not (
                        lead_lo[ri] * arb(b) * arb(b) - c3_up[ri] * arb(b) - row_c4 > arb(0)
                        and arb(2) * lead_lo[ri] * arb(b) - c3_up[ri] > arb(0)
                    ):
                        b += 1
                        if b > 5000:
                            raise RuntimeError(f"Region I b_dom exceeded cap on {channel}")
                    b_dom = max(b_dom, b)
            band_bounds.append(b_info)

        r1_elapsed = time.monotonic() - t_r1
        assert min_diag_lead_Hhat is not None

        # =====================================================================
        # STAGE 2: Convex-Cone 2D Bilinear Cover of [0, 1] x [-b_dom, +b_dom]
        # =====================================================================
        t_r2 = time.monotonic()
        slice_filon_cache: dict[Fraction, dict[tuple[int, int], list[dict[str, Any]]]] = {}
        corner_node_cache: dict[tuple[Fraction, Fraction], dict[str, dict[str, Any]]] = {}

        def _get_slice_filon(s_frac: Fraction) -> dict[tuple[int, int], list[dict[str, Any]]]:
            if s_frac not in slice_filon_cache:
                s_arb = arb(s_frac.numerator) / arb(s_frac.denominator)
                out: dict[tuple[int, int], list[dict[str, Any]]] = {}
                for ri, (i1, i2) in enumerate(pairs):
                    for cj in range(ri, 4):
                        i3, i4 = pairs[cj]
                        k1, k2, k3, k4 = ks[i1], ks[i2], ks[i3], ks[i4]
                        is_diag = ri == cj
                        kin = _kinematics_arb(s_arb, k1, k2, k3, k4, q_max, is_diag)
                        out[(ri, cj)] = _build_filon_zones(s_arb, kin, k1, k2, k3, k4, q_max, s1, s2, is_diag)
                slice_filon_cache[s_frac] = out
            return slice_filon_cache[s_frac]

        def _get_corner_nodes(s_frac: Fraction, b_frac: Fraction) -> dict[str, dict[str, Any]]:
            key = (s_frac, b_frac)
            if key not in corner_node_cache:
                fmap = _get_slice_filon(s_frac)
                b_arb = arb(b_frac.numerator) / arb(b_frac.denominator)
                res_tags: dict[str, dict[str, Any]] = {}
                for tag in ("pp", "pm"):
                    M = [[arb(0)] * 4 for _ in range(4)]
                    for ri in range(4):
                        for cj in range(ri, 4):
                            v = _eval_filon_zones(fmap[(ri, cj)], tag, b_arb)
                            M[ri][cj] = v
                            M[cj][ri] = v
                    res_tags[tag] = _prepare_corner_precond(M)
                corner_node_cache[key] = res_tags
            return corner_node_cache[key]

        def _initial_b_boxes(b_lim: int) -> list[tuple[Fraction, Fraction, int]]:
            boxes: list[tuple[Fraction, Fraction, int]] = []
            cur = Fraction(-b_lim, 1)
            end = Fraction(b_lim, 1)
            while cur < end:
                ac = abs(cur)
                if ac < 36:
                    step = Fraction(1, 2)
                elif ac < 100:
                    step = Fraction(1, 1)
                elif ac < 200:
                    step = Fraction(2, 1)
                else:
                    step = Fraction(4, 1)
                nxt = min(end, cur + step)
                boxes.append((cur, nxt, 0))
                cur = nxt
            return boxes

        def _cert_bilinear_box(
            b_entries: dict[tuple[int, int], dict[str, Any]],
            sa_f: Fraction,
            sb_f: Fraction,
            ba_f: Fraction,
            bb_f: Fraction,
        ) -> tuple[bool, bool, arb]:
            hs = arb((sb_f - sa_f).numerator) / arb((sb_f - sa_f).denominator)
            hb = arb((bb_f - ba_f).numerator) / arb((bb_f - ba_f).denominator)
            hs2_8 = (hs * hs / arb(8)).upper()
            hb2_8 = (hb * hb / arb(8)).upper()
            if ba_f <= 0 <= bb_f:
                b_abs_lo = arb(0)
            else:
                bf_lo = min(abs(ba_f), abs(bb_f))
                b_abs_lo = (arb(bf_lo.numerator) / arb(bf_lo.denominator)).lower()

            corners = [
                _get_corner_nodes(sa_f, ba_f),
                _get_corner_nodes(sa_f, bb_f),
                _get_corner_nodes(sb_f, ba_f),
                _get_corner_nodes(sb_f, bb_f),
            ]
            worst_mg: arb | None = None
            for tag in ("pp", "pm"):
                Err_up = [[arb(0)] * 4 for _ in range(4)]
                sig_err_tot = arb(0)
                b_err_tot = arb(0)
                for ri in range(4):
                    for cj in range(ri, 4):
                        ed = b_entries[(ri, cj)][tag]
                        bsig2 = ed["L_sig2"]
                        if b_abs_lo > arb(0):
                            ibp_s = (ed["im0_s2"] / b_abs_lo + ed["C2_sig2"] / (b_abs_lo * b_abs_lo)).upper()
                            if ibp_s < bsig2:
                                bsig2 = ibp_s
                        e_sig = (hs2_8 * bsig2).upper()

                        bb2 = ed["L_b2"]
                        if b_abs_lo > arb(0):
                            b4 = b_abs_lo * b_abs_lo
                            b4 = b4 * b4
                            ibp_b = (ed["C4_b2"] / b4).upper()
                            if ibp_b < bb2:
                                bb2 = ibp_b
                        e_b = (hb2_8 * bb2).upper()

                        sig_err_tot += e_sig
                        b_err_tot += e_b
                        tot_e = (ed["filon_err"] + e_sig + e_b).upper()
                        Err_up[ri][cj] = tot_e
                        Err_up[cj][ri] = tot_e

                for cn in corners:
                    ok, mg = _check_corner_psd_arb(cn[tag], Err_up)
                    if worst_mg is None or mg < worst_mg:
                        worst_mg = mg
                    if not ok:
                        return False, bool(sig_err_tot > b_err_tot), worst_mg
            assert worst_mg is not None
            return True, False, worst_mg

        total_2d_boxes = 0
        max_b_depth = 0
        max_sig_depth = 0
        min_certified_margin: arb | None = None
        region2_ok = True

        for b_info in band_bounds:
            b_entries = b_info["entries"]
            sa0 = Fraction(b_info["sa_num"], b_info["den"])
            sb0 = Fraction(b_info["sb_num"], b_info["den"])
            sig_stack: list[tuple[Fraction, Fraction, int, list[tuple[Fraction, Fraction, int]]]] = [
                (sa0, sb0, 0, _initial_b_boxes(b_dom))
            ]

            while sig_stack:
                sa_f, sb_f, s_depth, b_queue = sig_stack.pop()
                max_sig_depth = max(max_sig_depth, s_depth)
                need_sig_split: list[tuple[Fraction, Fraction, int]] = []

                while b_queue:
                    ba_f, bb_f, b_depth = b_queue.pop()
                    max_b_depth = max(max_b_depth, b_depth)
                    ok, sig_dom, mg = _cert_bilinear_box(b_entries, sa_f, sb_f, ba_f, bb_f)
                    if ok:
                        total_2d_boxes += 1
                        if min_certified_margin is None or mg < min_certified_margin:
                            min_certified_margin = mg
                    elif sig_dom and s_depth < 6:
                        need_sig_split.append((ba_f, bb_f, b_depth))
                    elif b_depth < 10:
                        bmid = (ba_f + bb_f) / 2
                        b_queue.append((ba_f, bmid, b_depth + 1))
                        b_queue.append((bmid, bb_f, b_depth + 1))
                    elif s_depth < 6:
                        need_sig_split.append((ba_f, bb_f, b_depth))
                    else:
                        region2_ok = False
                        break

                if not region2_ok:
                    break
                if need_sig_split:
                    smid = (sa_f + sb_f) / 2
                    sig_stack.append((sa_f, smid, s_depth + 1, list(need_sig_split)))
                    sig_stack.append((smid, sb_f, s_depth + 1, list(need_sig_split)))
            if not region2_ok:
                break

        r2_elapsed = time.monotonic() - t_r2
        total_elapsed = time.monotonic() - t0
        lead_f, lead_dy = _dyadic_export(min_diag_lead_Hhat, "lower")
        ep_f, ep_dy = _dyadic_export(max_right_endpoint_c4, "upper")
        if min_certified_margin is not None:
            mg_f, mg_dy = _dyadic_export(min_certified_margin, "lower")
        else:
            mg_f, mg_dy = None, None
        return {
            "channel": channel,
            "S": s1 + s2,
            "spin_pair": [s1, s2],
            "Y0_Lambda": Y0_int,
            "q_over_2k_min_exact": f"{q_ratio_frac.numerator}/{q_ratio_frac.denominator}",
            "arb_prec_bits": prec_bits,
            "region1_uniform_all_sigma_b_dom": b_dom,
            "region1_min_diag_Hhat_lead_b2": lead_f,
            "region1_max_right_endpoint_c4_term": ep_f,
            "region1_right_endpoint_mutation_nonzero": bool(max_right_endpoint_c4 > arb(0)),
            "region1_certified_all_sigma_in_0_1": True,
            "region1_elapsed_seconds": round(r1_elapsed, 3),
            "region2_sigma_slices_evaluated": len(slice_filon_cache),
            "region2_corner_nodes_evaluated": len(corner_node_cache),
            "region2_2d_boxes_certified": total_2d_boxes,
            "region2_max_sigma_depth": max_sig_depth,
            "region2_max_b_depth": max_b_depth,
            "region2_min_certified_margin": mg_f,
            "exact_dyadic_endpoints": {
                "region1_min_diag_Hhat_lead_b2": lead_dy,
                "region1_max_right_endpoint_c4_term": ep_dy,
                "region2_min_certified_margin": mg_dy,
            },
            "region2_certified_all_sigma_b": bool(region2_ok),
            "region2_elapsed_seconds": round(r2_elapsed, 3),
            "continuum_4x4_certified_all_s_ge_1_all_m_in_Z": bool(region2_ok),
            "counterexample_found": False,
            "elapsed_seconds": round(total_elapsed, 3),
        }
    finally:
        ctx.prec = old_prec


# ---------------------------------------------------------------------------
# Built-in Cross-Verification & Mutation Audits (Callable by pytest)
# ---------------------------------------------------------------------------


def audit_filon_vs_reference_simpson(prec_bits: int = 80) -> dict[str, Any]:
    """Cross-check composite cubic Filon-Hermite against independent 1024-panel Arb Simpson
    and verify |val_filon - val_simpson| < certified L^1 Peano filon_err (1/192) on all 12 checks."""
    old_prec = ctx.prec
    ctx.prec = prec_bits
    try:
        max_abs_diff = arb(0)
        max_ratio_to_bound = arb(0)
        all_within_bound = True
        checks = []
        test_cases = [
            ("gamma_gamma_F4", 85, Fraction(8, 5), 1, 1, arb(0), arb(0)),
            ("gamma_gamma_F4", 85, Fraction(8, 5), 1, 1, arb(1) / arb(2), arb(256) / arb(100)),
            ("gamma_gamma_F4", 85, Fraction(8, 5), 1, 1, arb(1) / arb(4), arb(100)),
            ("h_gamma_WF2", 110, Fraction(1, 1), 2, 1, arb(1), arb(12)),
            ("h_h_B2_R3", 110, Fraction(1, 1), 2, 2, arb(3) / arb(4), arb(-25)),
            ("h_h_B2_R3", 110, Fraction(1, 1), 2, 2, arb(0), arb(120)),
        ]
        for ch, Y0, qr, s1, s2, sig, b_val in test_cases:
            ks = [arb(3) * arb.pi() / arb(Y0), arb(5) * arb.pi() / arb(Y0)]
            q_max = arb(2) * ks[0] * arb(qr.numerator) / arb(qr.denominator)
            for ri, cj, i1, i2, i3, i4 in ((0, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 1)):
                is_diag = ri == cj
                k1, k2, k3, k4 = ks[i1], ks[i2], ks[i3], ks[i4]
                kin = _kinematics_arb(sig, k1, k2, k3, k4, q_max, is_diag)
                zones = _build_filon_zones(sig, kin, k1, k2, k3, k4, q_max, s1, s2, is_diag)
                val_filon = _eval_filon_zones(zones, "pp", b_val)

                # Compute exact L^1 Peano filon_err (1/192) at sig
                xm_up = kin["x_max"].upper()
                edges = _graded_edges(xm_up, is_diag, kin["dv"])
                if is_diag:
                    h1_4 = _pow_int_arb(xm_up / arb(40), 4).upper()
                    h2_4 = hboth_4 = h1_4
                    split_lo = split_up = xm_up
                else:
                    s4 = (arb(4) * kin["dv"].sqrt().upper()).upper()
                    split_lo = split_up = min(xm_up, s4)
                    if split_up < xm_up:
                        h1_4 = _pow_int_arb((split_up / arb(24)).upper(), 4).upper()
                        h2_4 = _pow_int_arb(((xm_up - split_lo) / arb(24)).upper(), 4).upper()
                        hboth_4 = max(h1_4, h2_4)
                    else:
                        h1_4 = h2_4 = hboth_4 = _pow_int_arb((xm_up / arb(40)).upper(), 4).upper()
                acc_e = arb(0)
                for a_e, b_e in zip(edges[:-1], edges[1:]):
                    w_e = b_e - a_e
                    xb = arb((a_e + b_e) / arb(2), (w_e / arb(2)).upper())
                    ds = _G_jet5(xb, sig, k1, k2, k3, k4, q_max, s1, s2, is_diag, False).derivs()
                    g4_w = abs(ds[4]).upper() * w_e
                    acc_e += (h1_4 if b_e.upper() <= split_lo else (h2_4 if a_e.lower() >= split_up else hboth_4)) * g4_w
                ferr = (acc_e / arb(192)).upper()

                # Independent 1024-panel composite Simpson reference in 80-bit Arb
                n_simp = 1024
                xm = kin["x_max"]
                hs = xm / arb(n_simp)
                acc = acb(0)
                for j in range(n_simp + 1):
                    xj = hs * arb(j)
                    vpp, _, _, _ = _G_point_val_deriv_acb(xj, sig, kin, k1, k2, k3, k4, q_max, s1, s2, is_diag)
                    w = arb(1) if (j == 0 or j == n_simp) else (arb(4) if j % 2 == 1 else arb(2))
                    acc += w * acb(arb(0), b_val * xj).exp() * vpp
                val_simp = arb(2) * (hs / arb(3)) * acc.real

                diff = abs(val_filon - val_simp).upper()
                ratio = (diff / ferr).upper()
                within = bool(diff < ferr)
                if not within:
                    all_within_bound = False
                if diff > max_abs_diff:
                    max_abs_diff = diff
                if ratio > max_ratio_to_bound:
                    max_ratio_to_bound = ratio
                checks.append({
                    "channel": ch, "entry": [ri, cj],
                    "sigma": float(sig), "b": float(b_val),
                    "abs_diff": float(diff),
                    "certified_filon_err": float(ferr),
                    "ratio_diff_over_bound": float(ratio),
                    "within_certified_bound": within,
                })
        return {
            "passed": bool(all_within_bound and max_ratio_to_bound < arb(1) / arb(4)),
            "max_abs_diff": float(max_abs_diff),
            "max_ratio_diff_over_bound": float(max_ratio_to_bound),
            "n_checks": len(checks),
            "checks": checks,
        }
    finally:
        ctx.prec = old_prec


def audit_overthreshold_counterexample(prec_bits: int = 80) -> dict[str, Any]:
    """Live physics sensitivity mutation: pushing h_gamma_WF2 (S=3) and h_h_B2_R3 (S=4)
    past the quarter-turn stability threshold to q_max/(2k_min) = 2/1 yields certified
    outward-Arb negative diagonal witnesses (val_filon + filon_err < 0)."""
    old_prec = ctx.prec
    ctx.prec = prec_bits
    try:
        ks = [arb(3) * arb.pi() / arb(110), arb(5) * arb.pi() / arb(110)]
        q_max = arb(2) * ks[0] * arb(2)  # q_max / (2 k_min) = 2/1
        sig = arb(0)
        kin = _kinematics_arb(sig, ks[0], ks[0], ks[0], ks[0], q_max, True)
        xm_up = kin["x_max"].upper()
        edges = _graded_edges(xm_up, True, kin["dv"])
        h4 = _pow_int_arb(xm_up / arb(40), 4).upper()

        witnesses: dict[str, Any] = {}
        for ch, s1, s2, b_target in (("h_gamma_WF2", 2, 1, -2), ("h_h_B2_R3", 2, 2, -12)):
            zones = _build_filon_zones(sig, kin, ks[0], ks[0], ks[0], ks[0], q_max, s1, s2, True)
            v = _eval_filon_zones(zones, "pp", arb(b_target))
            ig4 = arb(0)
            for a_e, b_e in zip(edges[:-1], edges[1:]):
                w_e = b_e - a_e
                xb = arb((a_e + b_e) / arb(2), (w_e / arb(2)).upper())
                ds = _G_jet5(xb, sig, ks[0], ks[0], ks[0], ks[0], q_max, s1, s2, True, False).derivs()
                ig4 += abs(ds[4]).upper() * w_e
            ferr = (h4 * ig4 / arb(192)).upper()
            certified_upper = (v + ferr).upper()
            ferr_f, ferr_dy = _dyadic_export(ferr, "upper")
            cu_f, cu_dy = _dyadic_export(certified_upper, "upper")
            witnesses[ch] = {
                "witness_sigma": 0.0,
                "witness_b": b_target,
                "filon_err_upper": ferr_f,
                "certified_Hhat_pp_00_upper": cu_f,
                "exact_dyadic_endpoints": {
                    "filon_err_upper": ferr_dy,
                    "certified_Hhat_pp_00_upper": cu_dy,
                },
                "strictly_negative": bool(certified_upper < arb(0)),
            }
        return {
            "channel_mutated": "h_gamma_WF2_and_h_h_B2_R3",
            "mutated_q_over_2k_min": "2/1",
            "witness_b": witnesses["h_h_B2_R3"]["witness_b"],
            "witness_Hhat_pp_00_upper": witnesses["h_h_B2_R3"]["certified_Hhat_pp_00_upper"],
            "witnesses": witnesses,
            "negative_witness_confirmed": all(w["strictly_negative"] for w in witnesses.values()),
        }
    finally:
        ctx.prec = old_prec


def audit_right_endpoint_mutation(prec_bits: int = 80) -> dict[str, Any]:
    """Verify @nickel #1288: omitting 2|G'''(x_max^-)| strictly reduces C4_up on all 3 channels."""
    old_prec = ctx.prec
    ctx.prec = prec_bits
    try:
        out = {}
        for ch, Y0, qr, s1, s2 in (
            ("gamma_gamma_F4", 85, Fraction(8, 5), 1, 1),
            ("h_gamma_WF2", 110, Fraction(1, 1), 2, 1),
            ("h_h_B2_R3", 110, Fraction(1, 1), 2, 2),
        ):
            ks = [arb(3) * arb.pi() / arb(Y0), arb(5) * arb.pi() / arb(Y0)]
            q_max = arb(2) * ks[0] * arb(qr.numerator) / arb(qr.denominator)
            sig = arb(0)
            kin = _kinematics_arb(sig, ks[0], ks[0], ks[0], ks[0], q_max, True)
            dxm = _G_jet5(kin["x_max"], sig, ks[0], ks[0], ks[0], ks[0], q_max, s1, s2, True, False).derivs()
            right_term = (arb(2) * abs(dxm[3])).lower()
            rt_f, rt_dy = _dyadic_export(right_term, "lower")
            out[ch] = {
                "right_endpoint_c4_lower": rt_f,
                "exact_dyadic_endpoint": rt_dy,
                "strictly_positive": bool(right_term > arb(0)),
            }
        return {
            "all_strictly_positive": all(v["strictly_positive"] for v in out.values()),
            "channels": out,
        }
    finally:
        ctx.prec = old_prec


def run_task_m3(gate: dict[str, Any]) -> dict[str, Any]:
    """Run Task M3 full 2D continuum 4x4 certification across all 3 target spinning channels."""
    specs = [
        ("gamma_gamma_F4", 85, Fraction(8, 5), 1, 1),
        ("h_gamma_WF2", 110, Fraction(1, 1), 2, 1),
        ("h_h_B2_R3", 110, Fraction(1, 1), 2, 2),
    ]
    channels: dict[str, Any] = {}
    for ch, Y0, qr, s1, s2 in specs:
        res = certify_channel_4x4_continuum(ch, Y0, qr, s1, s2)
        channels[ch] = res
        print(
            f"[A2c M3 {ch}] b_dom={res['region1_uniform_all_sigma_b_dom']} "
            f"slices={res['region2_sigma_slices_evaluated']} corners={res['region2_corner_nodes_evaluated']} "
            f"boxes={res['region2_2d_boxes_certified']} s_d={res['region2_max_sigma_depth']} "
            f"b_d={res['region2_max_b_depth']} min_mg={res['region2_min_certified_margin']:.3e} "
            f"CERT={res['continuum_4x4_certified_all_s_ge_1_all_m_in_Z']} t={res['elapsed_seconds']:.1f}s",
            flush=True,
        )
    filon_audit = audit_filon_vs_reference_simpson()
    endpoint_audit = audit_right_endpoint_mutation()
    overthresh_audit = audit_overthreshold_counterexample()
    n_cert = sum(1 for r in channels.values() if r["continuum_4x4_certified_all_s_ge_1_all_m_in_Z"])
    grade = (
        "PASS"
        if (
            n_cert == 3
            and filon_audit["passed"]
            and endpoint_audit["all_strictly_positive"]
            and overthresh_audit["negative_witness_confirmed"]
        )
        else ("PARTIAL" if n_cert >= 1 else "FAIL")
    )
    return {
        "grade": grade,
        "arb_prec_bits": 80,
        "filon_l1_peano_constant_exact": "1/192",
        "n_channels_4x4_continuum_certified": n_cert,
        "filon_vs_simpson_audit": filon_audit,
        "right_endpoint_mutation_audit": endpoint_audit,
        "overthreshold_counterexample_audit": overthresh_audit,
        "channels": channels,
    }


if __name__ == "__main__":
    gate = json.loads((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    out = run_task_m3(gate)
    (ROOT / "stage_M3.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "grade": out["grade"],
        "n_cert": out["n_channels_4x4_continuum_certified"],
        "filon_max_ratio": out["filon_vs_simpson_audit"]["max_ratio_diff_over_bound"],
        "right_endpoint_all_pos": out["right_endpoint_mutation_audit"]["all_strictly_positive"],
        "overthresh_neg_witness": out["overthreshold_counterexample_audit"]["negative_witness_confirmed"],
    }, indent=2), flush=True)
