"""Gauge diagnostics from Buttazzo et al., App. B, and MSSM RGEs."""
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp

LOOP = 1 / (16*pi*pi)
SM = (
    np.array([41/10, -19/6, -7]),
    np.array([[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]]),
    np.array([17/10, 3/2, 2]),
)
MSSM = (
    np.array([33/5, 1, -3]),
    np.array([[199/25, 27/5, 88/5], [9/5, 25, 24], [11/5, 9, 14]]),
    np.array([26/5, 6, 4]),
)


def beta(_, values, theory):
    g = values[:3]
    a, b, c = g*g
    yt = values[3]
    y = yt*yt
    base, gauge, yuk = theory
    dg = LOOP * g**3 * (base + LOOP*(gauge @ (g*g) - yuk*y))
    if theory is MSSM:
        return [*dg, LOOP*yt*(6*y - 13*a/15 - 3*b - 16*c/3)]
    lam = values[4]
    # Top and quartic running as needed for the two-loop gauge evolution.
    top1 = 9*y/2 - 17*a/20 - 9*b/4 - 8*c
    top2 = (y*(-12*y - 12*lam + 393*a/80 + 225*b/16 + 36*c)
            + 6*lam**2 + 1187*a*a/600 - 23*b*b/4 - 108*c*c
            - 9*a*b/20 + 19*a*c/15 + 9*b*c)
    beta_lam = 24*lam**2 + lam*(12*y - 9*b - 9*a/5) - 6*y*y
    beta_lam += 9*b*b/8 + 27*a*a/200 + 9*a*b/20
    return [*dg, LOOP*yt*(top1 + LOOP*top2), LOOP*beta_lam]


def integrate(fun, start, stop, initial, *args):
    result = solve_ivp(fun, (log(start), log(stop)), initial, args=args,
                       method="DOP853", rtol=1e-11, atol=1e-13)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y[:, -1]


def gauge_evolution(ms, g_str, alpha_s, mt, gate, tan_beta=1, top_boundary=False):
    dm = mt - 173.34
    ds = (alpha_s - 0.1184) / 0.0007
    dw = (gate["MW_GeV"] - 80.384) / 0.014
    yt = 0.93690 + 0.00556*dm - 0.00042*ds
    lam = 0.12604 + 0.00206*(gate["mh_GeV"] - 125.15) - 0.00004*dm
    if top_boundary:
        top = [sqrt(5/3)*(0.35830 + 0.00011*dm - 0.00020*dw),
               0.64779 + 0.00004*dm + 0.00011*dw, 1.1666 + 0.00314*ds - 0.00046*dm]
    else:
        mz = gate["MZ_GeV"]
        ew = 1/127.93
        sw = 0.23122
        low = np.sqrt(4*pi*np.array([5*ew/(3*(1-sw)), ew/sw, alpha_s]))
        top = integrate(beta, mz, mt, [*low, yt, lam], SM)[:3]
        top[2] = integrate(lambda _, g: -LOOP*g**3*(23/3 + LOOP*(116/3)*g*g),
                           mz, mt, [low[2]])[0]
    match = integrate(beta, mt, ms, [*top, yt, lam], SM)
    alpha_dr = 4*pi/match[:3]**2 - np.array([0, 2, 3])/(12*pi)
    a, b, c = match[:3]**2
    yt_mssm = match[3] * sqrt(1 + 1/tan_beta**2) * (1 + LOOP*(a/120 + 3*b/8 - 4*c/3))
    mstr = gate["string_prefactor"] * g_str
    gauge = integrate(beta, ms, mstr, [*np.sqrt(4*pi/alpha_dr), yt_mssm], MSSM)[:3]
    return 4*pi/match[:3]**2, alpha_dr, 4*pi/gauge**2


def offsets(*args,**kwargs):
    _, _, inverse = gauge_evolution(*args,**kwargs)
    return (inverse[[0, 2]] - inverse[1]).tolist()
