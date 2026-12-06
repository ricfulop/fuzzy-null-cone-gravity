"""Unit A1b-1: SM positive control for the gamma-gamma (+graviton) box in HMRV normalisation.

(1) Exact weak-field Euler-Heisenberg coefficients from the proper-time integrands
    spinor QED: L1 = -(1/8 pi^2) Int ds/s^3 e^{-m^2 s} [ (es)^2 ab coth(eas) cot(ebs) - 1 - (es)^2 (a^2-b^2)/3 ]
    scalar QED: L1 = +(1/16 pi^2) Int ds/s^3 e^{-m^2 s} [ (es)^2 ab /(sinh(eas) sin(ebs)) - 1 + (es)^2 (a^2-b^2)/6 ]
    with a^2 - b^2 = B^2 - E^2 = F.F/2 and ab = E.B = -(F.Ftilde)/4, e^2 = 4 pi alpha.
    Result written as L = alpha1 (F.F)^2 + alpha2 (F.Ftilde)^2 (HMRV eq. 1.1).
(2) Feynman-rule forward amplitudes of the two contact operators (mostly-minus metric, plane-wave
    photons, S = 1 + iT), which fix the HMRV map g2 = 8(alpha1 + alpha2), f2 = 8(alpha1 - alpha2).
(3) The factor-16 between HMRV (3.60)/(3.61) and their Table 3 is the unit choice M = 2m
    (two-particle threshold) versus m: g2 = ghat2 alpha^2 / M^4 = ghat2 alpha^2 / (16 m^4).
"""
from __future__ import annotations

import itertools
from fractions import Fraction

import mpmath as mp
import sympy as sp


def eh_alpha12():
    """Exact (alpha1, alpha2) in units alpha^2/m^4 for spinor and scalar QED."""
    x, y, s, m, e, A, B = sp.symbols("x y s m e A B", positive=True)
    out = {}
    specs = {
        "spinor": (-1 / (8 * sp.pi ** 2), x * sp.coth(x) * y * sp.cot(y)),
        "scalar": (1 / (16 * sp.pi ** 2), x / sp.sinh(x) * y / sp.sin(y)),
    }
    for name, (pref, kern) in specs.items():
        ser = sp.series(sp.series(kern, x, 0, 6).removeO(), y, 0, 6).removeO()
        quart = sp.Poly(sp.expand(ser), x, y)
        c40 = quart.coeff_monomial(x ** 4)
        c04 = quart.coeff_monomial(y ** 4)
        c22 = quart.coeff_monomial(x ** 2 * y ** 2)
        assert c40 == c04
        # x = e a s, y = e b s ; quartic = (es)^4 [c40 (a^4 + b^4) + c22 a^2 b^2]
        #   = (es)^4 [c40 (a^2-b^2)^2 + (2 c40 + c22) (ab)^2]
        k_ab2 = c40  # coefficient of (a^2-b^2)^2
        k_ab = 2 * c40 + c22  # coefficient of (ab)^2
        sint = sp.integrate(s ** 4 / s ** 3 * sp.exp(-m ** 2 * s), (s, 0, sp.oo))  # = 1/m^4
        common = sp.simplify(pref * e ** 4 * sint)
        # (a^2-b^2)^2 = (F.F)^2/4 ; (ab)^2 = (F.Ftilde)^2/16
        a1 = sp.nsimplify(sp.simplify(common * k_ab2 / 4 * m ** 4 / (e ** 4 / (16 * sp.pi ** 2))))
        a2 = sp.nsimplify(sp.simplify(common * k_ab / 16 * m ** 4 / (e ** 4 / (16 * sp.pi ** 2))))
        out[name] = (Fraction(str(a1)), Fraction(str(a2)))
    return out


# ------------------------------------------------------------------ Feynman-rule map
ETA = [1, -1, -1, -1]


def _levi():
    eps = {}
    for p in itertools.permutations(range(4)):
        sign = 1
        q = list(p)
        for i in range(4):
            for j in range(i + 1, 4):
                if q[i] > q[j]:
                    sign = -sign
        eps[p] = sign
    return eps


EPS = _levi()


def _fieldstrength(p, e, incoming):
    """F^{mu nu} of a plane-wave photon (upper indices). incoming: -i(p e - e p); outgoing: +i(p e* - e* p)."""
    ph = mp.mpc(0, -1) if incoming else mp.mpc(0, 1)
    ee = e if incoming else [mp.conj(c) for c in e]
    return [[ph * (p[a] * ee[b] - p[b] * ee[a]) for b in range(4)] for a in range(4)]


def _lower(F):
    return [[ETA[a] * ETA[b] * F[a][b] for b in range(4)] for a in range(4)]


def _dual(F):
    """Ftilde^{mu nu} = 1/2 eps^{mu nu rho sigma} F_{rho sigma} (eps^{0123} = +1)."""
    Fl = _lower(F)
    D = [[mp.mpc(0) for _ in range(4)] for _ in range(4)]
    for (a, b, c, d), sgn in EPS.items():
        D[a][b] += mp.mpf(0.5) * sgn * Fl[c][d]
    return D


def _dot(F, G):
    Gl = _lower(G)
    return sum(F[a][b] * Gl[a][b] for a in range(4) for b in range(4))


def contact_amp(Fs, alpha1, alpha2):
    """M for L = alpha1 (F.F)^2 + alpha2 (F.Ftilde)^2 with four distinct external photons."""
    tot = mp.mpc(0)
    for (i, j), (k, l) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        tot += 8 * alpha1 * _dot(Fs[i], Fs[j]) * _dot(Fs[k], Fs[l])
        tot += 8 * alpha2 * _dot(Fs[i], _dual(Fs[j])) * _dot(Fs[k], _dual(Fs[l]))
    return tot


def _pol(direction_z, h):
    r = 1 / mp.sqrt(2)
    if direction_z > 0:
        return [mp.mpc(0), r, mp.mpc(0, h) * r, mp.mpc(0)]
    return [mp.mpc(0), r, mp.mpc(0, -h) * r, mp.mpc(0)]


def forward_coefficients(alpha1, alpha2, E=mp.mpf(1)):
    """Exactly forward (t = 0) amplitudes / s^2: elastic ++, elastic +-, and flip ++ -> --."""
    mp.mp.dps = 40
    p1, p2 = [E, 0, 0, E], [E, 0, 0, -E]
    s = 4 * E ** 2
    out = {}
    for name, (h1, h2, h3, h4) in {"elastic_pp": (1, 1, 1, 1), "elastic_pm": (1, -1, 1, -1),
                                   "flip_pp_mm": (1, 1, -1, -1)}.items():
        Fs = [_fieldstrength(p1, _pol(1, h1), True), _fieldstrength(p2, _pol(-1, h2), True),
              _fieldstrength(p1, _pol(1, h3), False), _fieldstrength(p2, _pol(-1, h4), False)]
        out[name] = contact_amp(Fs, alpha1, alpha2) / s ** 2
    return out


def hmrv_map(alpha1, alpha2):
    """(g2, f2) read off the forward amplitudes: elastic -> g2 s^2, flip -> f2 (s^2 + t^2 + u^2) = 2 f2 s^2."""
    fc = forward_coefficients(alpha1, alpha2)
    return fc["elastic_pp"], fc["elastic_pm"], fc["flip_pp_mm"] / 2


def build():
    eh = eh_alpha12()
    res = {"graviton_pole_ratio_kit_over_hmrv": graviton_pole_crosscheck()}
    for name, (a1, a2) in eh.items():
        g2_pp, g2_pm, f2 = hmrv_map(mp.mpf(a1.numerator) / a1.denominator, mp.mpf(a2.numerator) / a2.denominator)
        g2 = 8 * (a1 + a2)
        f2x = 8 * (a1 - a2)
        res[name] = {
            "alpha1_over_alpha2_m4": str(a1),
            "alpha2_over_alpha2_m4": str(a2),
            "g2_units_alpha2_over_m4": str(g2),
            "f2_units_alpha2_over_m4": str(f2x),
            "ghat2_units_alpha2_over_M4_M_eq_2m": str(16 * g2),
            "fhat2_units_alpha2_over_M4_M_eq_2m": str(16 * f2x),
            "feynman_forward_g2_elastic_pp": [float(mp.re(g2_pp)), float(mp.im(g2_pp))],
            "feynman_forward_g2_elastic_pm": [float(mp.re(g2_pm)), float(mp.im(g2_pm))],
            "feynman_forward_f2_flip": [float(mp.re(f2)), float(mp.im(f2))],
        }
    return res


def graviton_pole_crosscheck(theta="0.7"):
    """|M_kit(g-g-g+g+)| (kappa/2 = 1/M_P = 1) equals |HMRV graviton term s^3/(t u)| at generic angle."""
    import treekit as T
    mp.mp.dps = 40
    l, lt = T.physical_kinematics(mp.mpf(1), mp.mpf(theta))
    s, t, u = T.mand(l, lt, 0, 1), T.mand(l, lt, 0, 2), T.mand(l, lt, 0, 3)
    kit = T.amp4(list("gggg"), [-1, -1, 1, 1], l, lt)
    return float(abs(kit) / abs(s ** 3 / (t * u)))
