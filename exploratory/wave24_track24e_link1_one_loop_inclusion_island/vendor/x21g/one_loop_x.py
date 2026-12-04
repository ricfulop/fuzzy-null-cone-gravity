"""Probe 2 (one loop): the N=8 light-cut source in the S3-Beta22 cf3/cf5 moments.

Independent of 21G code. The N=8 one-loop MHV amplitude is the box sum
(Green-Schwarz-Brink; finite part as in arXiv:2103.12728 eq. F35 with mu -> E):

  f1/lambda = (1/pi) [u Ls Lt + s Lt Lu + t Lu Ls] / (s t u),  Lx = log(-x) - 2 log E.

Writing Lx = lx - c with lx = log(-x), c = 2 log E gives exactly

  f1/lambda = fA + c fB,   fA = (1/pi) sum_cyc u ls lt / (stu),
                           fB = (1/pi) (s ls + t lt + u lu) / (stu),

so every moment is S(E) = S_A + 2 log(E) S_B: the IR-pole coefficient fB is
what a change of the IR scale E moves. The contour is the 16C circle
|s - q/2| = 1 - q/2, evaluated as (1/pi) Re int_0^pi F(s) r e^{i th} dth.
"""
from fractions import Fraction as Q
import math

import numpy as np

from x21g_common import LAM, QA, QB, write_json

H8 = sum(Q(1, k) for k in range(1, 9))
BORN_OPP0 = -H8 + Q(1, 8)          # 16C/X16C opposite-helicity Born eigenvalue, n = 0
assert H8 == Q(761, 280) and BORN_OPP0 == Q(-363, 140)


def gl_panels(edges, order):
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = np.asarray(edges[:-1], float), np.asarray(edges[1:], float)
    mid, half = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def theta_rule(panels=48, order=16):
    return gl_panels(np.linspace(0.0, math.pi, panels + 1), order)


def t_rule(order=16, refine=1):
    edges = [0.0, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.06, 0.1]
    edges += list(np.linspace(0.1, 1.0, 10 * refine + 1)[1:])
    if refine > 1:
        edges = sorted(set(np.r_[edges, np.geomspace(1e-6, 0.1, 12 * refine)]))
    return gl_panels(edges, order)


def logs(s, q):
    t = -q
    u = q - s
    ls = np.log(-s)
    lt = np.log(q) + 0j
    lu = np.log(-u)
    return t, u, ls, lt, lu


def f_A(s, q):
    t, u, ls, lt, lu = logs(s, q)
    return (u * ls * lt + s * lt * lu + t * lu * ls) / (math.pi * s * t * u)


def f_B(s, q):
    t, u, ls, lt, lu = logs(s, q)
    return (s * ls + t * lt + u * lu) / (math.pi * s * t * u)


def f_dress_g0(s, q, c):
    """16C cut-matched dressing of the unit contact (P = 1), per lambda, IR scale c = 2 log E."""
    t, u, ls, lt, lu = logs(s, q)
    Ls, Lt, Lu = ls - c, lt - c, lu - c
    h = float(BORN_OPP0)
    return -((s * Ls**2 + t * Lt**2 + u * Lu**2) / 2 + h * (t * Lt + u * Lu)) / math.pi


def moment(func, kernel_power, a=float(QA), b=float(QB), panels=48, order=16, refine=1, **kw):
    th, wth = theta_rule(panels, order)
    tt, wt = t_rule(order, refine)
    q = a + (b - a) * tt
    weight = 30 * tt**2 * (1 - tt)**2 * wt          # normalized: int w dq = 1
    r = 1 - q / 2
    s = q[:, None] / 2 + r[:, None] * np.exp(1j * th)[None, :]
    jac = r[:, None] * np.exp(1j * th)[None, :] * wth[None, :]
    vals = func(s, q[:, None], **kw) / s**kernel_power
    arc = np.real((vals * jac).sum(axis=1)) / math.pi
    return float(np.dot(arc, weight))


def unitarity_sign_samples():
    """Im f1 on the s-channel cut (s + i0) at q >> E^2: the box sum must give a positive cut."""
    out = []
    for qv, sv in ((0.1, 0.5), (0.05, 0.8), (0.2, 0.9)):
        s = sv + 1e-12j
        val = f_A(np.array([s]), qv)[0] + 2 * math.log(0.01) * f_B(np.array([s]), qv)[0]
        out.append({"q": qv, "s": sv, "Im_f1_per_lambda": float(val.imag)})
    return out


def run():
    c_nom = 2 * math.log(0.01)
    res = {}
    for name, power in (("cf3", 1), ("cf5", 3)):
        SA = moment(f_A, power)
        SB = moment(f_B, power)
        SA2 = moment(f_A, power, panels=96, order=20, refine=2)
        SB2 = moment(f_B, power, panels=96, order=20, refine=2)
        res[name] = {"S_A_per_lambda": SA2, "S_B_per_lambda": SB2,
                     "quadrature_change": max(abs(SA - SA2), abs(SB - SB2)),
                     "S_nominal_per_lambda": SA2 + c_nom * SB2,
                     "S_nominal": float(LAM) * (SA2 + c_nom * SB2),
                     "dS_dlogE_per_lambda": 2 * SB2}
    # Scan of the IR scale E with the frozen tie a = 4 E^2, and at fixed a = 4e-4.
    scan = []
    for Ev in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 1e-4):
        cE = 2 * math.log(Ev)
        tied = moment(f_A, 1, a=4 * Ev * Ev) + cE * moment(f_B, 1, a=4 * Ev * Ev)
        fixed = res["cf3"]["S_A_per_lambda"] + cE * res["cf3"]["S_B_per_lambda"]
        scan.append({"E": Ev, "cf3_per_lambda_a_tied_4E2": tied, "cf3_per_lambda_a_fixed": fixed,
                     "cf3_at_lambda_1_800_tied": tied / 800})
    res["E_scan"] = scan
    d0 = moment(f_dress_g0, 1, c=c_nom)
    d0b = moment(f_dress_g0, 1, c=c_nom, panels=96, order=20, refine=2)
    res["g0_dressing_per_lambda"] = d0b
    res["g0_column"] = 1 + float(LAM) * d0b
    res["g0_dressing_quadrature_change"] = abs(d0 - d0b)
    res["g0_dressing_E_slope_per_lambda"] = (moment(f_dress_g0, 1, c=2 * math.log(0.011))
                                             - moment(f_dress_g0, 1, c=2 * math.log(0.009))) / (
        math.log(0.011) - math.log(0.009))
    res["unitarity_sign_samples"] = unitarity_sign_samples()
    res["born_opposite_n0"] = f"{BORN_OPP0.numerator}/{BORN_OPP0.denominator}"
    return res


def mp_spot_check():
    """mpmath tanh-sinh nested check of the nominal cf3 source per lambda (slow, optional)."""
    import mpmath as mp
    mp.mp.dps = 20
    a, b = mp.mpf(QA.numerator) / QA.denominator, mp.mpf(1) / 4
    c = 2 * mp.log(mp.mpf(1) / 100)

    def inner(q):
        r = 1 - q / 2

        def g(th):
            s = q / 2 + r * mp.expj(th)
            t, u = -q, q - s
            Ls, Lt, Lu = mp.log(-s) - c, mp.log(q) - c, mp.log(-u) - c
            f = (u * Ls * Lt + s * Lt * Lu + t * Lu * Ls) / (mp.pi * s * t * u)
            return f / s * r * mp.expj(th)
        return mp.re(mp.quad(g, [0, mp.pi / 2, mp.pi])) / mp.pi

    def outer(tt):
        q = a + (b - a) * tt
        return 30 * tt**2 * (1 - tt)**2 * inner(q)
    return float(mp.quad(outer, [0, mp.mpf("0.001"), mp.mpf("0.01"), mp.mpf("0.1"), 1]))


if __name__ == "__main__":
    import sys
    out = run()
    if "--mp" in sys.argv:
        out["mpmath_cf3_nominal_per_lambda"] = mp_spot_check()
    write_json("results/one_loop.json", out)
    for k, v in out.items():
        print(k, v)
