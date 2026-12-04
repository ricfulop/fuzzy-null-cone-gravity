"""Probe 1: interference cut, finite Born eigenvalues and the IR scheme.

(a) Exact finite Born eigenvalues by polynomial division (rationals), J <= 40.
(b) Disc of the reconstructed F_cut on the physical s- and u-rims vs the unitarity cut
    lam x [ln(x/E^2) P + H_x[P]], at random kinematics.
(c) The induced running directions sum_x x H_x[P] exactly; H_7 s for g0.
(d) Scheme consistency: partial-wave projections of the s- and u-channel discontinuities
    of the BKZ (F35) one-loop GR amplitude (1/eps dropped at mu=E) against the endpoint-
    scheme optical prediction (lam x)^2 (L + h_J)^2 / {2, 4}, with the forward cut -t >= E^2.
(e) Span test: are the induced directions inside the crossing-symmetric 4-contact basis?
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

import ircore as ic

HERE = Path(__file__).resolve().parent


def poly_div_one_minus_y(num):
    """Divide polynomial num(y) (coeff list, low->high) by (1-y); require zero remainder."""
    # num(y) = (1-y) q(y). Write q via synthetic division by (y-1) then negate.
    n = len(num) - 1
    if n <= 0:
        assert num[0] == 0 if num else True
        return [F(0)]
    hi = list(reversed(num))  # high->low
    out = [hi[0]]
    for c in hi[1:]:
        out.append(c + out[-1])
    rem = out.pop()
    assert rem == 0, "numerator does not vanish at y=1"
    q = list(reversed(out))
    return [-c for c in q]


def integrate01(p):
    return sum((c / (i + 1) for i, c in enumerate(p)), F(0))


def born_checks(jmax=40):
    eq_ok, op_ok = True, True
    for j in range(jmax + 1):
        P = ic.legendre_shifted(j)
        num = list(P)
        num[0] -= 1
        val = integrate01(poly_div_one_minus_y(num))
        eq_ok &= val == ic.born_equal(j)
    for n in range(jmax + 1):
        P = ic.jacobi08_shifted(n)
        num = [F(0)] * 7 + list(P)  # y^7 P
        num[0] -= 1
        val = integrate01(poly_div_one_minus_y(num))
        op_ok &= val == ic.born_opposite(n)
    # spot values
    spots = {f"h0_J{j}": str(ic.born_equal(j)) for j in (0, 2, 4)}
    spots.update({f"h4_J{n + 4}": str(ic.born_opposite(n)) for n in (0, 1, 2)})
    # jacobi normalisation: int_0^1 y^8 P_n^2 = 1/(2n+9)
    norm_ok = all(integrate01([F(0)] * 8 + _sq(ic.jacobi08_shifted(n))) == F(1, 2 * n + 9) for n in range(12))
    leg_ok = all(integrate01(_sq(ic.legendre_shifted(n))) == F(1, 2 * n + 1) for n in range(12))
    return dict(equal_exact_J_le_40=eq_ok, opposite_exact_n_le_40=op_ok,
                jacobi08_normalisation=norm_ok, legendre_normalisation=leg_ok, spot_values=spots)


def _sq(p):
    return ic._poly_mul(p, p)


def disc_checks(seed=7, n=25, E=0.01):
    rng = np.random.default_rng(seed)
    worst = {"s": 0.0, "u": 0.0}
    for _ in range(n):
        s = float(rng.uniform(0.05, 1.5))
        t = -float(rng.uniform(0.01, 0.9)) * s
        for name in ic.NAMES:
            # s-channel upper rim: s + i0 -> L_s = ln(s/E^2) - i pi
            val = ic.cut_matched(name, np.array(s + 1e-14j), np.array(t + 0j), E)
            pred = s * (np.log(s / E ** 2) * ic.contact_value(name, s, t) + ic.H_channel(name, s, t, True))
            worst["s"] = max(worst["s"], abs(np.imag(val) - pred) / max(1.0, abs(pred)))
        # u-channel: u = -s' - t' > 0 with s' < 0; approach u + i0 -> s' - i0 at fixed t'
        u = s
        tt = t
        ss = -u - tt
        for name in ic.NAMES:
            val = ic.cut_matched(name, np.array(ss - 1e-14j), np.array(tt + 0j), E)
            pred = u * (np.log(u / E ** 2) * ic.contact_value(name, ss, tt) + ic.H_channel(name, u, ss, False))
            worst["u"] = max(worst["u"], abs(np.imag(val) - pred) / max(1.0, abs(pred)))
    return dict(max_rel_err_s_rim=worst["s"], max_rel_err_u_rim=worst["u"], samples=n)


def running_directions():
    s, t = sp.symbols("s t")
    u = -s - t
    out = {}
    basis = [sp.Integer(1), s ** 2 + t ** 2 + u ** 2, s * t * u, (s ** 2 + t ** 2 + u ** 2) ** 2]
    for name in ic.NAMES:
        deg = ic.DEGREE[name]

        def H(x, other, equal):
            z = 1 + 2 * other / x
            tot = 0
            for k, c in enumerate(ic.wave_coefficients(name, equal)):
                if c == 0:
                    continue
                h = ic.born_equal(k) if equal else ic.born_opposite(k)
                poly = sp.legendre(k, z) if equal else sp.jacobi(k, 0, 8, z)
                tot += sp.Rational(c.numerator, c.denominator) * sp.Rational(h.numerator, h.denominator) * poly
            return x ** deg * tot

        expr = sp.expand(sp.simplify(s * H(s, t, True) + t * H(t, s, False) + u * H(u, s, False)))
        # test membership in the crossing-symmetric span up to its degree
        coeffs = sp.symbols("c0:4")
        diff = sp.expand(expr - sum(c * b for c, b in zip(coeffs, basis)))
        sol = sp.solve(sp.Poly(diff, s, t).coeffs(), coeffs, dict=True)
        out[name] = dict(direction=str(sp.factor(expr)), inside_symmetric_basis=bool(sol))
    out["g0_equals_H7_s"] = sp.simplify(sp.sympify(out["g0"]["direction"]) - sp.Rational(363, 140) * s) == 0
    return out


def scheme_consistency(E=mp.mpf("1e-3"), js=(0, 2, 4, 6, 8, 10)):
    """Endpoint-scheme check of the F35 GR amplitude's s- and u-discontinuities."""
    mp.mp.dps = 30
    lam = mp.mpf(1)  # scale out
    L = mp.log(1 / E ** 2)
    res = {"equal": {}, "opposite": {}}

    def im_s(y):
        # s=1, t=-(1-y), u=-y ; Im f_GR on the s-rim (only the double-log soft part has an s-disc)
        t, u = -(1 - y), -y
        lt, lu = mp.log(-t / E ** 2), mp.log(-u / E ** 2)
        return -lam * (t * lu + u * lt) / (1 * t * u)

    for j in js:
        def integrand(y):
            return mp.legendre(j, 2 * y - 1) * im_s(y)
        # a_J = (lam s^4/4) int dz P_J f ; z=2y-1 -> dz = 2 dy ; cut both forward (t->0) and u->0 ends at E^2
        val = (lam / 4) * 2 * mp.quad(integrand, [E ** 2, mp.mpf("0.5"), 1 - E ** 2])
        h = ic.born_equal(j)
        pred = lam ** 2 * (L + mp.mpf(h.numerator) / h.denominator) ** 2 / 2
        res["equal"][str(j)] = dict(projected=float(val), predicted=float(pred), rel=float(abs(val / pred - 1)))

    def im_u(y):
        # u=1, s=-y, t=-(1-y); u-rim: ln(-u) -> -i pi. Full F35 (soft + hard) with mu=E.
        s, t, u = -y, -(1 - y), mp.mpf(1)
        ls, lt = mp.log(-s / E ** 2), mp.log(-t / E ** 2)
        lu = mp.log(u / E ** 2) - 1j * mp.pi
        soft = 2 * (s * lt * lu + t * ls * lu + u * ls * lt) / (s * t * u)
        sB, tB, uB = t, s, u
        lsu = mp.log(-sB) - (mp.log(uB) - 1j * mp.pi)
        p8 = 4 * sB ** 6 + 14 * sB ** 5 * uB + 28 * sB ** 4 * uB ** 2 + 35 * sB ** 3 * uB ** 3 \
            + 28 * sB ** 2 * uB ** 4 + 14 * sB * uB ** 5 + 4 * uB ** 6
        p7 = (sB - uB) * (261 * sB ** 4 + 809 * sB ** 3 * uB + 1126 * sB ** 2 * uB ** 2 + 809 * sB * uB ** 3
                          + 261 * uB ** 4)
        hard = p8 / tB ** 8 * (lsu ** 2 + mp.pi ** 2) + p7 / (30 * tB ** 7) * lsu
        return mp.im(lam * (soft + hard) / (2 * mp.pi))

    for n in range(0, 7):
        def integrand(y):
            return y ** 8 * mp.jacobi(n, 0, 8, 2 * y - 1) * im_u(y)
        val = (lam / 4) * 2 * mp.quad(integrand, [E ** 2, mp.mpf("0.5"), 1 - E ** 2])
        h = ic.born_opposite(n)
        pred = lam ** 2 * (L + mp.mpf(h.numerator) / h.denominator) ** 2 / 4
        # sign convention: the u-rim of f reached at fixed t with s - i0 carries Im with the
        # opposite orientation; compare magnitudes and record the sign separately
        res["opposite"][str(n + 4)] = dict(projected=float(val), predicted=float(pred),
                                           rel_abs=float(abs(abs(val) / pred - 1)), sign=int(mp.sign(val)))
    res["E"] = float(E)
    return res


def main():
    out = dict(born=born_checks(), disc=disc_checks(), running=running_directions(),
               scheme=scheme_consistency())
    path = HERE / "results" / "probe1.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=1, allow_nan=False, default=str) + "\n")
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
