"""Axion action calculation and a singlet-valley inflation consistency check."""
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipe, ellipk
from numpy.polynomial.legendre import leggauss


def inflation(evidence):
    par = evidence["parameters"]
    xi = par["xi_S"]
    lam = par["lambda_S"]

    def epsilon(s):
        return 8/(s*s*(1+xi*(1+6*xi)*s*s))

    end = brentq(lambda s: epsilon(s)-1, 0.01, 1)
    def efolds(s):
        integrand = lambda q: q*(1+xi*(1+6*xi)*q*q)/(4*(1+xi*q*q))
        return quad(integrand, end, s, epsabs=1e-12)[0]
    pivot = brentq(lambda s: efolds(s)-55, end, 3)
    r = 16*epsilon(pivot)
    # n_s - 1 = -2 epsilon - d ln epsilon/dN in forward time.
    e_diff = -2/pivot-2*xi*(1+6*xi)*pivot/(1+xi*(1+6*xi)*pivot*pivot)
    s_diff = 4*(1+xi*pivot*pivot)/(pivot*(1+xi*(1+6*xi)*pivot*pivot))
    potential = lam*pivot**4/(4*(1+xi*pivot*pivot)**2)
    return {"s_star_over_MP": pivot, "r": r, "ns": 1-2*epsilon(pivot)+e_diff*s_diff,
            "A_s": potential/(24*pi*pi*epsilon(pivot)),
            "scope": "tree-level adiabatic singlet valley at 55 e-folds"}


def axion(evidence):
    fa = evidence["parameters"]["f_a"]
    mzero = 0.0756**2/fa
    # The benchmark uses these radiation/entropy table points around onset.
    knots = np.array([[-0.82, 30.5, 29], [-0.70, 48, 46.5], [-0.50, 61.5, 60.5],
                      [-0.20, 71, 70.5], [0.0, 75.75, 75.5], [0.5, 83.5, 83.5],
                      [1, 86.25, 86.25], [1.5, 92.5, 92.5]])
    log_temp = knots[:, 0]*log(10)

    def radiation(t):
        j = int(np.clip(np.searchsorted(log_temp, np.log(t))-1, 0, len(log_temp)-2))
        slope = (knots[j+1, 1:]-knots[j, 1:])/(log_temp[j+1]-log_temp[j])
        gr, gs = knots[j, 1:] + slope*(np.log(t)-log_temp[j])
        return gr, gs, slope[0]/gr, slope[1]/gs

    def values(x):
        t = np.exp(-x)
        gr, gs, dr, ds = radiation(t)
        mass = mzero/sqrt(1+(t/0.150)**8.16)
        hubble = sqrt(pi*pi*gr/90)*t*t/2.43536e18
        return mass, hubble, 1+ds/3, dr, 2*pi*pi/45*gs*t**3

    today = 2*pi*pi/45*3.9091*(2.7255*8.617333262e-14)**3
    xstart = -log(12)
    angles, weight = leggauss(110)
    # Change coordinates to resolve the logarithmic hilltop tail.
    upper = 24.0
    u = 0.5*upper*(angles+1)
    theta = pi*(-np.expm1(-u))

    def at_ratio(ratio):
        end = brentq(lambda x: values(x)[0]/values(x)[1]-ratio, -log(10), -log(0.25))

        def rhs(x, y):
            ma, hh, jac, dr, _ = values(x)
            th, v = np.split(y, 2)
            return np.r_[jac*v, -(3*jac-2-dr/2)*v-jac*(ma/hh)**2*np.sin(th)]

        sol = solve_ivp(rhs, (xstart, end), np.r_[theta, np.zeros_like(theta)],
                        method="DOP853", rtol=2e-9, atol=3e-11, max_step=0.015)
        if not sol.success:
            raise RuntimeError(sol.message)
        ma, hh, jac, _, entropy = values(end)
        th, v = np.split(sol.y[:, -1], 2)
        energy = 0.5*(hh*v)**2 + 2*ma*ma*np.sin(th/2)**2
        k = energy/(2*ma*ma)
        if max(k) >= 1:
            raise RuntimeError("Action evaluated before the onset of a bounded orbit")
        action = (8*ma/pi)*(ellipe(k)-(1-k)*ellipk(k))
        temp = np.exp(-end)
        susceptibility_ratio = (temp/0.150)**8.16
        mu = 4.08/jac*susceptibility_ratio/(1+susceptibility_ratio)
        rate_corrected = action + hh*hh*(3+mu)*th*v/(2*ma)
        density = mzero*fa*fa*rate_corrected*today/(entropy*8.09589e-47)
        return float(upper/2*(weight @ (np.exp(-u)*density)))

    return {"Omega_h2_at_mH_400": at_ratio(400), "Omega_h2_at_mH_800": at_ratio(800),
            "m_a_microeV": mzero*1e15, "theta_quadrature_nodes": len(angles),
            "scope": "misalignment with smooth susceptibility and benchmark radiation interpolation"}
