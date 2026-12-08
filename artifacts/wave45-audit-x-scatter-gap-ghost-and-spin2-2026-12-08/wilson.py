"""Taylor matching with explicit pole and box subtraction and a named gate proxy."""

import mpmath as mp
import sympy as sp

from algebra import gate_score
from scattering import bounds, density, gamma_ratio


def coefficients(kind):
    with mp.workdps(65):
        lo, hi = bounds(kind, mp.mpf)
        # Along t=-s/3, u=-2s/3, subtract V(0)=1 before dividing
        # by stu. The resulting s^4 hh coefficient follows from V'''(0).
        ray = (mp.mpf(1), -mp.mpf(1)/3, -mp.mpf(2)/3)
        cubic = mp.diff(lambda x: gamma_ratio([x*q for q in ray]), 0, 3)/6
        inv_third_moment = mp.quad(lambda v: density(v,kind)/v**3,[lo, hi])
        hh_contact = cubic*inv_third_moment/mp.fprod(ray)

        # Taylor coefficients of the unevaluated Stieltjes integral via y=1/x.
        y, s = sp.symbols("y s")
        uv0 = sp.integrate(y*sp.sqrt(1-y), (y,0,1))
        uv1 = sp.integrate(y*y*sp.sqrt(1-y), (y,0,1))
        t, u = -s/3, -2*s/3
        sv,tv,uv = [uv0+uv1*w for w in (s,t,u)]
        matter = sp.Rational(75,8)*(sv*tv+tv*uv+uv*sv)
        gg = sp.Poly(s*s*matter,s)
        flip = sp.Poly((s*s+t*t+u*u)*matter/10,s) if kind=="c" else sp.Poly(0,s)
        beta = sp.Poly(4*s*s*(-u)*sv*tv/uv0**2,s) if kind=="c" else sp.Poly(0,s)
        # Divide the nonforward flip by (s²+t²+u²)/(2s²).
        f2 = flip.nth(2)*sp.Rational(9,7)
        # The source sets Vbar := f_uv * D, so f_uv - Vbar/D is zero.
        f_uv, denominator = sp.symbols("f_uv denominator", nonzero=True)
        offdiag = sp.cancel(f_uv-f_uv*denominator/denominator)
        coeff = {"g_2": gg.nth(2), "c_hh": hh_contact, "f_2": f2, "g_3": gg.nth(3),
                 "beta": sp.sqrt(beta.nth(3)*sp.Rational(3,8)), "c_R2": 0, "c_R2F2": offdiag}
        return {key: mp.nstr(mp.mpf(str(value)), 16) for key,value in coeff.items()}


def run_wilson():
    rows = {}
    for kind in ("b", "c"):
        coeff = coefficients(kind)
        rows[kind] = {"projected": coeff, "gate_proxy": gate_score(coeff),
                      "gate_proxy_at_1e16_GeV": gate_score(coeff, 10**16)}
    return rows
