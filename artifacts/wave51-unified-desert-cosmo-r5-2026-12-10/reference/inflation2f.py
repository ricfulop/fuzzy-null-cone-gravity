"""Independent two-field (h, s) non-minimally coupled inflation engine (W49-XCOSMO, delegate D4).

Einstein-frame model (reduced Planck units M_P = 1 inside the solver; GeV only at the interface):
    Jordan potential  V = lH h^4/4 + lHS h^2 s^2/4 + lS s^4/4
    Omega             = 1 + xi_H h^2 + xi_S s^2
    field metric      G_IJ = delta_IJ / Omega + 6 xi_I xi_J phi_I phi_J / Omega^2
    potential         U = V / Omega^2
Quartics run with t = ln(mu / GeV), mu = M_P r / sqrt(Omega) ("einstein") or mu = M_P r ("jordan"),
r = sqrt(h^2 + s^2).  Built from scratch for the audit; it imports nothing from other lanes.

Conventions (see notes/d4_notes.md):
  * time variable N = e-folds; end of inflation at epsilon_H = (1/2) G_IJ phi'^I phi'^J = 1;
    N_* counts e-folds of the exact background before that point; pivot k_* = a(N_*) H(N_*).
  * slow-roll (potential) observables at phi_*: A_sr = U/(24 pi^2 eps_V), n_sr = 1 - 6 eps_V + 2 eta_V,
    r_sr = 16 eps_V; Hubble-flow companion A_hf = H^2/(8 pi^2 eps_H).
  * Mukhanov-Sasaki: single field uses the comoving curvature equation
    R'' + (3 - eps + eps_2) R' + (k/aH)^2 R = 0; two field uses the covariant flat-gauge system for
    Q^I with D_N Q and the mass matrix M^I_J (Sasaki-Stewart / Gong-Tanaka / Kaiser-Sfakianakis form).
    Initial state: zeroth+first order adiabatic (WKB) vacuum at k/(aH) = X_START (Bunch-Davies for light
    modes, adiabatic vacuum along each mass eigen-direction for heavy ones).
  * n_s and alpha_s from central differences in ln k with step DLNK around k_*.
"""
from __future__ import annotations

import bisect
import json
import math
import os
import sys

import numpy as np
from scipy.integrate import odeint, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

MP = 2.43536e18
LN_MP = math.log(MP)
PI2 = math.pi * math.pi

# numerical controls (module level so tests can tighten them)
BG_RTOL = 1e-10
BG_ATOL = 1e-13
MODE_RTOL = 1e-8
MODE_ATOL = 1e-11
X_START = 200.0          # k/(aH) at which modes are initialised
DLNK = 0.4               # ln k step for n_s, alpha_s finite differences
EXTRA_EFOLDS = 12.0      # target e-folds beyond max(N_list) for the starting point
MIN_EXTRA = 10.0         # required e-folds beyond max(N_list)
EULER_GAMMA = 0.5772156649015329
C_SL = EULER_GAMMA + math.log(2.0) - 2.0


# ----------------------------------------------------------------------------------------------
# couplings
# ----------------------------------------------------------------------------------------------
class Couplings:
    """Quartic couplings (lH, lHS, lS) as functions of t = ln(mu/GeV).

    Cubic (not-a-knot) interpolation of a monotone table; outside the table the end values are used
    and all t-derivatives vanish (clamped).
    """

    def __init__(self, t, lH, lHS, lS):
        t = np.asarray(t, dtype=float)
        Y = np.column_stack([np.asarray(lH, float), np.asarray(lHS, float), np.asarray(lS, float)])
        if t.ndim != 1 or t.size < 4 or Y.shape[0] != t.size:
            raise ValueError("Couplings needs 1-d t with >= 4 points and matching coupling arrays")
        order = np.argsort(t)
        t = t[order]
        Y = Y[order]
        if np.any(np.diff(t) <= 0.0):
            raise ValueError("t grid must be strictly monotone")
        self.const = False
        self._cs = CubicSpline(t, Y)
        self._x = t.tolist()
        c = self._cs.c  # shape (4, n-1, 3), highest power first
        self._coef = [tuple(float(c[p, i, j]) for j in range(3) for p in range(4)) for i in range(t.size - 1)]
        self.t_min = float(t[0])
        self.t_max = float(t[-1])
        self._lo = tuple(float(v) for v in Y[0])
        self._hi = tuple(float(v) for v in Y[-1])

    @classmethod
    def constant(cls, lH, lHS, lS):
        obj = cls.__new__(cls)
        obj.const = True
        obj._val = (float(lH), float(lHS), float(lS))
        obj.t_min = -math.inf
        obj.t_max = math.inf
        return obj

    def __call__(self, t):
        v, _, _ = self.eval_d(float(t))
        return v

    def eval_d(self, t):
        """Return ((lH, lHS, lS), first t-derivatives, second t-derivatives) as float tuples."""
        if self.const:
            return self._val, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        if t <= self.t_min:
            return self._lo, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        if t >= self.t_max:
            return self._hi, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        x = self._x
        i = bisect.bisect_right(x, t) - 1
        if i > len(x) - 2:
            i = len(x) - 2
        dx = t - x[i]
        c = self._coef[i]
        out_v = []
        out_1 = []
        out_2 = []
        for j in range(3):
            a3, a2, a1, a0 = c[4 * j], c[4 * j + 1], c[4 * j + 2], c[4 * j + 3]
            out_v.append(((a3 * dx + a2) * dx + a1) * dx + a0)
            out_1.append((3.0 * a3 * dx + 2.0 * a2) * dx + a1)
            out_2.append(6.0 * a3 * dx + 2.0 * a2)
        return tuple(out_v), tuple(out_1), tuple(out_2)

    def swapped(self):
        """Couplings with lH and lS exchanged (maps a Higgs-direction run onto the s-valley code)."""
        if self.const:
            return Couplings.constant(self._val[2], self._val[1], self._val[0])
        t = np.asarray(self._x)
        Y = self._cs(t)
        return Couplings(t, Y[:, 2], Y[:, 1], Y[:, 0])


def mu_of(r, Omega, prescription="einstein"):
    """RG scale in GeV for radius r (M_P units)."""
    if prescription == "einstein":
        return MP * r / math.sqrt(Omega)
    if prescription == "jordan":
        return MP * r
    raise ValueError("prescription must be 'einstein' or 'jordan'")


def _check_prescription(prescription):
    if prescription not in ("einstein", "jordan"):
        raise ValueError("prescription must be 'einstein' or 'jordan'")
    return prescription == "einstein"


# ----------------------------------------------------------------------------------------------
# single-field valley (h = 0) model
# ----------------------------------------------------------------------------------------------
class _Valley:
    def __init__(self, coup, xi, prescription):
        self.coup = coup
        self.xi = float(xi)
        self.einstein = _check_prescription(prescription)

    def t_of(self, s):
        Om = 1.0 + self.xi * s * s
        return LN_MP + math.log(s) - (0.5 * math.log(Om) if self.einstein else 0.0)

    def pot(self, s):
        """U, U_s, U_ss (Einstein frame, M_P = 1) with running lS(t(s))."""
        xi = self.xi
        s2 = s * s
        Om = 1.0 + xi * s2
        if self.einstein:
            t = LN_MP + math.log(s) - 0.5 * math.log(Om)
            ts = 1.0 / s - xi * s / Om
            tss = -1.0 / s2 - xi / Om + 2.0 * xi * xi * s2 / (Om * Om)
        else:
            t = LN_MP + math.log(s)
            ts = 1.0 / s
            tss = -1.0 / s2
        v, d1, d2 = self.coup.eval_d(t)
        lam, l1, l2 = v[2], d1[2], d2[2]
        m = 0.25 * s2 * s2
        ms = s2 * s
        mss = 3.0 * s2
        V = lam * m
        Vs = lam * ms + l1 * m * ts
        Vss = lam * mss + 2.0 * l1 * ms * ts + l1 * m * tss + l2 * m * ts * ts
        Oms = 2.0 * xi * s
        Omss = 2.0 * xi
        iO = 1.0 / Om
        iO2 = iO * iO
        U = V * iO2
        Us = Vs * iO2 - 2.0 * V * Oms * iO2 * iO
        Uss = Vss * iO2 - 4.0 * Vs * Oms * iO2 * iO - 2.0 * V * Omss * iO2 * iO + 6.0 * V * Oms * Oms * iO2 * iO2
        return U, Us, Uss

    def metric(self, s):
        xi = self.xi
        s2 = s * s
        Om = 1.0 + xi * s2
        G = 1.0 / Om + 6.0 * xi * xi * s2 / (Om * Om)
        Gs = -2.0 * xi * s / (Om * Om) + 12.0 * xi * xi * s / (Om * Om) - 24.0 * xi ** 3 * s2 * s / Om ** 3
        return G, Gs

    def rhs(self, N, y):
        s, ds = y[0], y[1]
        G, Gs = self.metric(s)
        U, Us, _ = self.pot(s)
        eps = 0.5 * G * ds * ds
        dds = -0.5 * Gs / G * ds * ds - (3.0 - eps) * (ds + Us / (G * U))
        return [ds, dds]

    def sr(self, s):
        G, Gs = self.metric(s)
        U, Us, Uss = self.pot(s)
        epsV = 0.5 * Us * Us / (G * U * U)
        etaV = (Uss - 0.5 * Gs / G * Us) / (G * U)
        return U, epsV, etaV

    def hubble(self, s, ds):
        """H^2, eps_H, eps_2 = d ln eps_H / dN on the exact background."""
        G, Gs = self.metric(s)
        U, Us, _ = self.pot(s)
        eps = 0.5 * G * ds * ds
        dds = -0.5 * Gs / G * ds * ds - (3.0 - eps) * (ds + Us / (G * U))
        eps2 = Gs / G * ds + 2.0 * dds / ds
        return U / (3.0 - eps), eps, eps2


# ----------------------------------------------------------------------------------------------
# two-field model
# ----------------------------------------------------------------------------------------------
class _TwoField:
    def __init__(self, coup, xi_H, xi_S, prescription):
        self.coup = coup
        self.xh = float(xi_H)
        self.xs = float(xi_S)
        self.einstein = _check_prescription(prescription)

    def omega(self, h, s):
        return 1.0 + self.xh * h * h + self.xs * s * s

    def t_of(self, h, s):
        r2 = h * h + s * s
        Om = self.omega(h, s)
        return LN_MP + 0.5 * math.log(r2) - (0.5 * math.log(Om) if self.einstein else 0.0)

    def lambdas(self, h, s):
        return self.coup(self.t_of(h, s))

    def pot(self, h, s, second=True):
        """U and its coordinate derivatives (U, Uh, Us[, Uhh, Uhs, Uss])."""
        xh, xs = self.xh, self.xs
        h2, s2 = h * h, s * s
        r2 = h2 + s2
        Om = 1.0 + xh * h2 + xs * s2
        iO = 1.0 / Om
        if self.einstein:
            t = LN_MP + 0.5 * math.log(r2) - 0.5 * math.log(Om)
            th = h / r2 - xh * h * iO
            ts = s / r2 - xs * s * iO
        else:
            t = LN_MP + 0.5 * math.log(r2)
            th = h / r2
            ts = s / r2
        v, d1, d2 = self.coup.eval_d(t)
        lH, lHS, lS = v
        mH, mHS, mS = 0.25 * h2 * h2, 0.25 * h2 * s2, 0.25 * s2 * s2
        V = lH * mH + lHS * mHS + lS * mS
        L1 = d1[0] * mH + d1[1] * mHS + d1[2] * mS
        # first derivatives of the monomials
        mH_h, mHS_h = h2 * h, 0.5 * h * s2
        mHS_s, mS_s = 0.5 * h2 * s, s2 * s
        Vh = lH * mH_h + lHS * mHS_h + L1 * th
        Vs = lHS * mHS_s + lS * mS_s + L1 * ts
        Omh = 2.0 * xh * h
        Oms = 2.0 * xs * s
        iO2 = iO * iO
        iO3 = iO2 * iO
        U = V * iO2
        Uh = Vh * iO2 - 2.0 * V * Omh * iO3
        Us = Vs * iO2 - 2.0 * V * Oms * iO3
        if not second:
            return U, Uh, Us
        if self.einstein:
            thh = 1.0 / r2 - 2.0 * h2 / (r2 * r2) - xh * iO + 2.0 * xh * xh * h2 * iO2
            tss = 1.0 / r2 - 2.0 * s2 / (r2 * r2) - xs * iO + 2.0 * xs * xs * s2 * iO2
            ths = -2.0 * h * s / (r2 * r2) + 2.0 * xh * xs * h * s * iO2
        else:
            thh = 1.0 / r2 - 2.0 * h2 / (r2 * r2)
            tss = 1.0 / r2 - 2.0 * s2 / (r2 * r2)
            ths = -2.0 * h * s / (r2 * r2)
        L2 = d2[0] * mH + d2[1] * mHS + d2[2] * mS
        L1h = d1[0] * mH_h + d1[1] * mHS_h
        L1s = d1[1] * mHS_s + d1[2] * mS_s
        Vhh = lH * 3.0 * h2 + lHS * 0.5 * s2 + 2.0 * L1h * th + L1 * thh + L2 * th * th
        Vss = lHS * 0.5 * h2 + lS * 3.0 * s2 + 2.0 * L1s * ts + L1 * tss + L2 * ts * ts
        Vhs = lHS * h * s + L1h * ts + L1s * th + L1 * ths + L2 * th * ts
        Omhh = 2.0 * xh
        Omss = 2.0 * xs
        iO4 = iO2 * iO2
        Uhh = Vhh * iO2 - 4.0 * Vh * Omh * iO3 - 2.0 * V * Omhh * iO3 + 6.0 * V * Omh * Omh * iO4
        Uss = Vss * iO2 - 4.0 * Vs * Oms * iO3 - 2.0 * V * Omss * iO3 + 6.0 * V * Oms * Oms * iO4
        Uhs = Vhs * iO2 - 2.0 * (Vh * Oms + Vs * Omh) * iO3 + 6.0 * V * Omh * Oms * iO4
        return U, Uh, Us, Uhh, Uhs, Uss

    def geom(self, h, s, curvature=True):
        """Metric, inverse, Christoffel symbols Gamma^I_JK and Ricci scalar of the field space."""
        xh, xs = self.xh, self.xs
        h2, s2 = h * h, s * s
        Om = 1.0 + xh * h2 + xs * s2
        iO = 1.0 / Om
        iO2 = iO * iO
        iO3 = iO2 * iO
        chh = 6.0 * xh * xh * h2
        css = 6.0 * xs * xs * s2
        chs = 6.0 * xh * xs * h * s
        Ghh = iO + chh * iO2
        Gss = iO + css * iO2
        Ghs = chs * iO2
        det = Ghh * Gss - Ghs * Ghs
        idet = 1.0 / det
        Ihh = Gss * idet
        Iss = Ghh * idet
        Ihs = -Ghs * idet
        Omh = 2.0 * xh * h
        Oms = 2.0 * xs * s
        # partial derivatives d_K G_IJ
        hGhh = -Omh * iO2 + 12.0 * xh * xh * h * iO2 - 2.0 * chh * Omh * iO3
        sGhh = -Oms * iO2 - 2.0 * chh * Oms * iO3
        hGss = -Omh * iO2 - 2.0 * css * Omh * iO3
        sGss = -Oms * iO2 + 12.0 * xs * xs * s * iO2 - 2.0 * css * Oms * iO3
        hGhs = 6.0 * xh * xs * s * iO2 - 2.0 * chs * Omh * iO3
        sGhs = 6.0 * xh * xs * h * iO2 - 2.0 * chs * Oms * iO3
        # first kind Gamma_{L,JK}
        h_hh = 0.5 * hGhh
        h_hs = 0.5 * sGhh
        h_ss = sGhs - 0.5 * hGss
        s_hh = hGhs - 0.5 * sGhh
        s_hs = 0.5 * hGss
        s_ss = 0.5 * sGss
        Gh_hh = Ihh * h_hh + Ihs * s_hh
        Gh_hs = Ihh * h_hs + Ihs * s_hs
        Gh_ss = Ihh * h_ss + Ihs * s_ss
        Gs_hh = Ihs * h_hh + Iss * s_hh
        Gs_hs = Ihs * h_hs + Iss * s_hs
        Gs_ss = Ihs * h_ss + Iss * s_ss
        R = 0.0
        if curvature:
            num = (xh + xs + 6.0 * xh * xs
                   + 2.0 * xh * xs * (1.0 + 6.0 * xh) * h2
                   + 2.0 * xh * xs * (1.0 + 6.0 * xs) * s2
                   + xh * xh * (xs - xh) * (1.0 + 6.0 * xh) * h2 * h2
                   + xs * xs * (xh - xs) * (1.0 + 6.0 * xs) * s2 * s2)
            den = 1.0 + xh * (1.0 + 6.0 * xh) * h2 + xs * (1.0 + 6.0 * xs) * s2
            R = 2.0 * num / (den * den)
        return (Ghh, Ghs, Gss, Ihh, Ihs, Iss, det,
                Gh_hh, Gh_hs, Gh_ss, Gs_hh, Gs_hs, Gs_ss, R)

    def bg_rhs(self, N, y):
        h, s, dh, ds = y[0], y[1], y[2], y[3]
        g = self.geom(h, s, curvature=False)
        Ghh, Ghs, Gss, Ihh, Ihs, Iss = g[0], g[1], g[2], g[3], g[4], g[5]
        Gh_hh, Gh_hs, Gh_ss, Gs_hh, Gs_hs, Gs_ss = g[7], g[8], g[9], g[10], g[11], g[12]
        U, Uh, Us = self.pot(h, s, second=False)
        eps = 0.5 * (Ghh * dh * dh + 2.0 * Ghs * dh * ds + Gss * ds * ds)
        uh = (Ihh * Uh + Ihs * Us) / U
        us = (Ihs * Uh + Iss * Us) / U
        ddh = -(Gh_hh * dh * dh + 2.0 * Gh_hs * dh * ds + Gh_ss * ds * ds) - (3.0 - eps) * (dh + uh)
        dds = -(Gs_hh * dh * dh + 2.0 * Gs_hs * dh * ds + Gs_ss * ds * ds) - (3.0 - eps) * (ds + us)
        return [dh, ds, ddh, dds]

    def mode_coeffs(self, h, s, dh, ds):
        """Background-derived coefficients of the perturbation system.

        Returns eps, H^2, A (= Gamma^I_JK phi'^J as 2x2 [[Ahh, Ahs], [Ash, Ass]]), Mh (= M^I_J / H^2),
        lowered velocity d_J, metric pieces and det.
        """
        g = self.geom(h, s, curvature=True)
        Ghh, Ghs, Gss, Ihh, Ihs, Iss, det = g[0], g[1], g[2], g[3], g[4], g[5], g[6]
        Gh_hh, Gh_hs, Gh_ss, Gs_hh, Gs_hs, Gs_ss, R = g[7], g[8], g[9], g[10], g[11], g[12], g[13]
        U, Uh, Us, Uhh, Uhs, Uss = self.pot(h, s, second=True)
        dlh = Ghh * dh + Ghs * ds
        dls = Ghs * dh + Gss * ds
        eps2x = dh * dlh + ds * dls  # = 2 eps
        eps = 0.5 * eps2x
        H2 = U / (3.0 - eps)
        iH2 = 1.0 / H2
        # A^I_K = Gamma^I_JK phi'^J
        Ahh = Gh_hh * dh + Gh_hs * ds
        Ahs = Gh_hs * dh + Gh_ss * ds
        Ash = Gs_hh * dh + Gs_hs * ds
        Ass = Gs_hs * dh + Gs_ss * ds
        # covariant Hessian
        Chh = Uhh - Gh_hh * Uh - Gs_hh * Us
        Chs = Uhs - Gh_hs * Uh - Gs_hs * Us
        Css = Uss - Gh_ss * Uh - Gs_ss * Us
        # raised gradient
        uh = Ihh * Uh + Ihs * Us
        us = Ihs * Uh + Iss * Us
        f3 = 3.0 - eps
        hR = 0.5 * R
        # Mh^I_J
        Mhh = (Ihh * Chh + Ihs * Chs) * iH2 + hR * (eps2x - dh * dlh) + f3 * dh * dlh + (uh * dlh + dh * Uh) * iH2
        Mhs = (Ihh * Chs + Ihs * Css) * iH2 + hR * (-dh * dls) + f3 * dh * dls + (uh * dls + dh * Us) * iH2
        Msh = (Ihs * Chh + Iss * Chs) * iH2 + hR * (-ds * dlh) + f3 * ds * dlh + (us * dlh + ds * Uh) * iH2
        Mss = (Ihs * Chs + Iss * Css) * iH2 + hR * (eps2x - ds * dls) + f3 * ds * dls + (us * dls + ds * Us) * iH2
        ddh = -(Ahh * dh + Ahs * ds) - f3 * (dh + uh / U)
        dds = -(Ash * dh + Ass * ds) - f3 * (ds + us / U)
        return (eps, H2, Ahh, Ahs, Ash, Ass, Mhh, Mhs, Msh, Mss, dlh, dls, Ghh, Ghs, Gss, det, ddh, dds)

    def sr(self, h, s):
        """Potential slow-roll eps_V, eta along the gradient direction, U."""
        g = self.geom(h, s, curvature=False)
        Ihh, Ihs, Iss = g[3], g[4], g[5]
        Gh_hh, Gh_hs, Gh_ss, Gs_hh, Gs_hs, Gs_ss = g[7], g[8], g[9], g[10], g[11], g[12]
        U, Uh, Us, Uhh, Uhs, Uss = self.pot(h, s, second=True)
        uh = Ihh * Uh + Ihs * Us
        us = Ihs * Uh + Iss * Us
        grad2 = Uh * uh + Us * us
        epsV = 0.5 * grad2 / (U * U)
        Chh = Uhh - Gh_hh * Uh - Gs_hh * Us
        Chs = Uhs - Gh_hs * Uh - Gs_hs * Us
        Css = Uss - Gh_ss * Uh - Gs_ss * Us
        eta = (uh * uh * Chh + 2.0 * uh * us * Chs + us * us * Css) / (grad2 * U)
        return U, epsV, eta


# ----------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------
def _nkey(n):
    return str(int(n)) if float(n).is_integer() else repr(float(n))


def _odeint(fun, y0, N0, N1, rtol, atol):
    out, info = odeint(fun, y0, [N0, N1], tfirst=True, rtol=rtol, atol=atol, mxstep=5000000,
                       full_output=True)
    ok = info.get("message", "") == "Integration successful."
    return out[-1], ok, int(info["nfe"][-1])


def _solve_x_start(lnx_fun, N_lo, N_hi, target):
    f_lo = lnx_fun(N_lo) - target
    f_hi = lnx_fun(N_hi) - target
    if f_lo < 0.0:
        return None
    if f_hi > 0.0:
        return None
    return brentq(lambda n: lnx_fun(n) - target, N_lo, N_hi, xtol=1e-12, rtol=1e-14)


# ----------------------------------------------------------------------------------------------
# single-field valley
# ----------------------------------------------------------------------------------------------
class _EndEvent:
    """Gated end-of-inflation event.

    The end of inflation is the first upward crossing of epsilon_H = 1 that follows at least GATE e-folds
    of epsilon_H < 1 (so a non-inflating transient at the start, e.g. a released heavy-direction offset,
    is not mistaken for the end).  ``N_begin`` records the last time epsilon_H >= 1 was seen before the
    gate opened (the start of the inflationary stretch; the initial time if never).
    """
    GATE = 1.0

    def __init__(self, eps_fun, N0):
        self.eps_fun = eps_fun
        self.N_begin = float(N0)
        self.terminal = True
        self.direction = 1.0

    def __call__(self, N, y):
        e = self.eps_fun(y)
        if N - self.N_begin < self.GATE:
            if e >= 1.0 and N > self.N_begin:
                self.N_begin = float(N)
            return -1.0
        return e - 1.0


def _secant_start(run, xi_eff, N_req):
    """Find a starting radius so that the inflationary e-folds N_total lie in [N_req, N_req + 6]."""
    target = N_req + (EXTRA_EFOLDS - MIN_EXTRA)
    r = math.sqrt(8.0 * (target + 1.0) / (1.0 + 6.0 * max(xi_eff, 0.0)))
    hist = []
    best = None
    for _ in range(14):
        res = run(r)
        if res is None:
            r *= 1.5
            continue
        Ntot = res[1] - res[2]
        hist.append((r, Ntot))
        if Ntot >= N_req:
            if best is None or Ntot < best[1] - best[2]:
                best = (res[0], res[1], res[2], r)
            if Ntot <= N_req + 6.0:
                break
        if len(hist) >= 2 and abs(hist[-1][1] - hist[-2][1]) > 1e-6:
            (a1, n1), (a2, n2) = hist[-2], hist[-1]
            q1, q2 = a1 * a1, a2 * a2
            q = q2 + (target - n2) * (q2 - q1) / (n2 - n1)
            r = math.sqrt(q) if q > 0.0 else r * 0.7
        else:
            r = r * math.sqrt(max(target, 1.0) / max(Ntot, 0.5)) if Ntot > 0.0 else r * 1.5
    return best


def _valley_background(model, N_req, s0=None):
    """Integrate the exact valley background; choose s0 so that N_total >= N_req.

    Returns (sol, N_end, N_begin, s0) or None.
    """
    def run(s0):
        U, Us, _ = model.pot(s0)
        if not (U > 0.0 and math.isfinite(U)):
            return None
        G, _ = model.metric(s0)
        v0 = -Us / (G * U)
        if 0.5 * G * v0 * v0 > 0.1:
            v0 = 0.0

        def eps_fun(y):
            G_, _ = model.metric(y[0])
            return 0.5 * G_ * y[1] * y[1]
        ev = _EndEvent(eps_fun, 0.0)
        try:
            sol = solve_ivp(model.rhs, (0.0, 3000.0), [s0, v0], method="DOP853", rtol=BG_RTOL, atol=BG_ATOL,
                            dense_output=True, events=[ev])
        except (ValueError, ZeroDivisionError, OverflowError):
            return None
        if sol.status != 1 or len(sol.t_events[0]) == 0:
            return None
        return sol, float(sol.t_events[0][0]), ev.N_begin

    if s0 is not None:
        res = run(float(s0))
        return None if res is None else (res[0], res[1], res[2], float(s0))
    return _secant_start(run, model.xi, N_req)


def _valley_mode(model, sol, N_ref, N_end, Hstar, k_rel, N_lo):
    """Solve R_k and the tensor mode from the adiabatic vacuum to the end of inflation.

    Returns (P_R, P_t) in absolute units (M_P = 1).
    """
    def lnx(N):
        s, ds = sol.sol(N)
        H2, eps, _ = model.hubble(s, ds)
        return math.log(k_rel) + math.log(Hstar) - (N - N_ref) - 0.5 * math.log(H2)

    Ns = _solve_x_start(lnx, N_lo, min(N_end, N_ref + math.log(k_rel) + 3.0), math.log(X_START))
    if Ns is None:
        raise RuntimeError("not enough e-folds before the mode start (k/aH = X_START)")

    def lnz_g(N):
        s, ds = sol.sol(N)
        H2, eps, eps2 = model.hubble(s, ds)
        return H2, eps, eps2

    def wR(N):
        H2, eps, eps2 = lnz_g(N)
        x = math.exp(lnx(N))
        g = 1.0 + 0.5 * eps2
        return math.sqrt(x * x - g * (1.0 - eps + g)), math.sqrt(x * x - (2.0 - eps))

    d = 1e-4
    wRp, wTp = wR(Ns + d)
    wRm, wTm = wR(Ns - d)
    wR0, wT0 = wR(Ns)
    # include g' = d(eps2/2)/dN in z''/z
    H2a, epsa, eps2a = lnz_g(Ns + d)
    H2b, epsb, eps2b = lnz_g(Ns - d)
    gp = 0.25 * (eps2a - eps2b) / d
    H2, eps, eps2 = lnz_g(Ns)
    x = math.exp(lnx(Ns))
    g = 1.0 + 0.5 * eps2
    wR0 = math.sqrt(x * x - g * (1.0 - eps + g) - gp)
    dwR = (wRp - wRm) / (2.0 * d)
    dwT = (wTp - wTm) / (2.0 * d)
    Hr = math.sqrt(H2) / Hstar
    ampR = x * Hr * math.sqrt(x / wR0) / math.sqrt(2.0 * eps)
    ampT = x * Hr * math.sqrt(x / wT0)
    cR = complex(-(3.0 - eps + eps2) / 2.0 - dwR / (2.0 * wR0), -wR0)
    cT = complex(-(3.0 - eps) / 2.0 - dwT / (2.0 * wT0), -wT0)
    R0 = complex(ampR, 0.0)
    T0 = complex(ampT, 0.0)
    dR0 = R0 * cR
    dT0 = T0 * cT
    s0, ds0 = sol.sol(Ns)
    y0 = np.array([s0, ds0, R0.real, R0.imag, dR0.real, dR0.imag, T0.real, T0.imag, dT0.real, dT0.imag])
    lnk = math.log(k_rel) + math.log(Hstar)

    def rhs(N, y):
        yl = y.tolist()
        s, ds = yl[0], yl[1]
        G, Gs = model.metric(s)
        U, Us, _ = model.pot(s)
        eps = 0.5 * G * ds * ds
        dds = -0.5 * Gs / G * ds * ds - (3.0 - eps) * (ds + Us / (G * U))
        eps2 = Gs / G * ds + 2.0 * dds / ds
        H2 = U / (3.0 - eps)
        x2 = math.exp(2.0 * (lnk - (N - N_ref))) / H2
        fR = 3.0 - eps + eps2
        fT = 3.0 - eps
        return [ds, dds,
                yl[4], yl[5], -fR * yl[4] - x2 * yl[2], -fR * yl[5] - x2 * yl[3],
                yl[8], yl[9], -fT * yl[8] - x2 * yl[6], -fT * yl[9] - x2 * yl[7]]

    atol = np.full(10, MODE_ATOL)
    atol[0] = atol[1] = 1e-14
    yend, ok, nfe = _odeint(rhs, y0, Ns, N_end, MODE_RTOL, atol)
    if not ok:
        raise RuntimeError("mode integration failed")
    R2 = yend[2] ** 2 + yend[3] ** 2
    T2 = yend[6] ** 2 + yend[7] ** 2
    PR = Hstar * Hstar * R2 / (4.0 * PI2)
    PT = 2.0 * Hstar * Hstar * T2 / PI2
    return float(PR), float(PT), nfe


def single_field_valley(coup, xi_S, N_list=(50, 55, 60), prescription="einstein", ms=True, _as_only=None):
    """Inflation along h = 0 driven by s with running lS(mu).  See module docstring."""
    model = _Valley(coup, xi_S, prescription)
    N_list = tuple(float(n) for n in N_list)
    N_req = max(N_list) + MIN_EXTRA
    out = {"N": {}, "N_total": None, "ok": False, "reason": None,
           "Lambda_uni_GeV": MP / max(float(xi_S), 1.0), "prescription": prescription,
           "xi_S": float(xi_S)}
    try:
        bg = _valley_background(model, N_req)
    except Exception as exc:  # pragma: no cover - defensive
        out["reason"] = "background failed: %r" % (exc,)
        return out
    if bg is None:
        out["reason"] = "background: could not reach epsilon_H = 1 with enough e-folds"
        return out
    sol, N_end, N_begin, s0 = bg
    N_lo = N_begin + 0.5
    out["N_total"] = N_end - N_begin
    out["N_begin"] = N_begin
    out["s_start"] = s0
    try:
        _valley_fill(out, model, coup, sol, N_end, N_lo, N_list, ms, _as_only)
    except Exception as exc:  # keep sweeps alive: report the failure instead of raising
        out["reason"] = "valley observables failed: %r" % (exc,)
        return out
    out["ok"] = True
    return out


def _valley_fill(out, model, coup, sol, N_end, N_lo, N_list, ms, _as_only):
    for Nst in N_list:
        N_ref = N_end - Nst
        s, ds = (float(v) for v in sol.sol(N_ref))
        H2, epsH, eps2 = model.hubble(s, ds)
        Hstar = math.sqrt(H2)
        U, epsV, etaV = model.sr(s)
        Om = 1.0 + model.xi * s * s
        t = model.t_of(s)
        lam = coup(t)
        blk = {
            "s_star": s, "Omega_star": Om, "mu_star_GeV": math.exp(t), "lambda_S_star": lam[2],
            "H_star_GeV": Hstar * MP, "eps_star": epsV, "eta_star": etaV,
            "eps_H_star": epsH, "eps2_star": eps2,
            "A_s_sr": U / (24.0 * PI2 * epsV), "n_s_sr": 1.0 - 6.0 * epsV + 2.0 * etaV, "r_sr": 16.0 * epsV,
            "A_s_hf": H2 / (8.0 * PI2 * epsH),
            "A_s_sl1": H2 / (8.0 * PI2 * epsH) * (1.0 - 2.0 * (C_SL + 1.0) * epsH - C_SL * eps2),
            "n_s_hf1": 1.0 - 2.0 * epsH - eps2, "r_hf1": 16.0 * epsH,
        }
        # alpha_s (slow roll): d n_sr / d ln k along the exact trajectory, d ln k = (1 - eps_H) dN
        dN = 0.05
        ns_pm = []
        for sgn in (1.0, -1.0):
            sp_, dsp = (float(v) for v in sol.sol(N_ref + sgn * dN))
            _, e1, e2 = model.sr(sp_)
            ns_pm.append(1.0 - 6.0 * e1 + 2.0 * e2)
        blk["alpha_s_sr"] = (ns_pm[0] - ns_pm[1]) / (2.0 * dN) / (1.0 - epsH)
        if ms:
            if _as_only:
                PR, PT, _ = _valley_mode(model, sol, N_ref, N_end, Hstar, 1.0, N_lo)
                blk["A_s_ms"] = PR
            else:
                P = {}
                for j, kr in ((-1, math.exp(-DLNK)), (0, 1.0), (1, math.exp(DLNK))):
                    P[j] = _valley_mode(model, sol, N_ref, N_end, Hstar, kr, N_lo)
                lp = {j: math.log(P[j][0]) for j in P}
                lt = {j: math.log(P[j][1]) for j in P}
                blk["A_s_ms"] = P[0][0]
                blk["n_s_ms"] = 1.0 + (lp[1] - lp[-1]) / (2.0 * DLNK)
                blk["alpha_s_ms"] = (lp[1] - 2.0 * lp[0] + lp[-1]) / (DLNK * DLNK)
                blk["r_ms"] = P[0][1] / P[0][0]
                blk["A_t_ms"] = P[0][1]
                blk["n_t_ms"] = (lt[1] - lt[-1]) / (2.0 * DLNK)
        out["N"][_nkey(Nst)] = blk


def tune_xi_single(coup, target_As=2.10e-9, N_star=55, convention="sr", prescription="einstein",
                   xi_lo=0.5, xi_hi=1e6):
    """Root-find ln xi_S (brentq) so that A_s(N_star) = target under the chosen convention.

    convention: "sr" (potential slow roll), "ms" (Mukhanov-Sasaki) or "hf" (H^2/(8 pi^2 eps_H)).
    """
    key = {"sr": "A_s_sr", "ms": "A_s_ms", "hf": "A_s_hf"}[convention]
    cache = {}
    count = [0]

    def lnA(lnxi):
        if lnxi in cache:
            return cache[lnxi]
        count[0] += 1
        res = single_field_valley(coup, math.exp(lnxi), N_list=(N_star,), prescription=prescription,
                                  ms=(convention == "ms"), _as_only=True)
        if not res["ok"]:
            val = math.nan
        else:
            val = math.log(res["N"][_nkey(N_star)][key])
        cache[lnxi] = val
        return val

    f = lambda z: lnA(z) - math.log(target_As)
    # analytic large-xi estimate as the starting point: A ~ lambda N^2 / (72 pi^2 xi^2)
    lam = coup(LN_MP - 0.5 * math.log(1e3))[2]
    xi0 = math.sqrt(max(lam, 1e-300) * N_star ** 2 / (72.0 * PI2 * target_As))
    xi0 = min(max(xi0, xi_lo), xi_hi)
    a = b = math.log(xi0)
    fa = fb = f(a)
    if not math.isfinite(fa):
        a, b = math.log(xi_lo), math.log(xi_hi)
        fa, fb = f(a), f(b)
    else:
        step = 0.4
        for _ in range(60):
            if fa > 0.0:  # A too large -> increase xi
                b = min(a + step, math.log(xi_hi))
                fb = f(b)
                if fb <= 0.0 or b >= math.log(xi_hi):
                    break
                a, fa = b, fb
            else:
                b, fb = a, fa
                a = max(b - step, math.log(xi_lo))
                fa = f(a)
                if fa >= 0.0 or a <= math.log(xi_lo):
                    break
            step *= 1.6
    if not (math.isfinite(fa) and math.isfinite(fb)) or fa * fb > 0.0:
        return {"xi_S": math.nan, "A_s": math.nan, "converged": False, "iterations": count[0]}
    if a > b:
        a, b, fa, fb = b, a, fb, fa
    z = brentq(f, a, b, xtol=1e-12, rtol=1e-13, maxiter=200)
    return {"xi_S": math.exp(z), "A_s": math.exp(lnA(z)), "converged": True, "iterations": count[0]}


# ----------------------------------------------------------------------------------------------
# two-field
# ----------------------------------------------------------------------------------------------
def _tf_background(model, alpha0, N_req, r0=None):
    """Two-field background from angle alpha0; returns (sol, N_end, N_begin, r0) or None."""
    ca, sa = math.cos(alpha0), math.sin(alpha0)

    def run(r):
        h0, s0 = r * ca, r * sa
        if abs(h0) < 1e-14 * r:
            h0 = 0.0
        if abs(s0) < 1e-14 * r:
            s0 = 0.0
        U, Uh, Us = model.pot(h0, s0, second=False)
        if not (U > 0.0 and math.isfinite(U)):
            return None
        g = model.geom(h0, s0, curvature=False)
        Ghh, Ghs, Gss, Ihh, Ihs, Iss = g[:6]
        vh = -(Ihh * Uh + Ihs * Us) / U
        vs = -(Ihs * Uh + Iss * Us) / U
        if 0.5 * (Ghh * vh * vh + 2.0 * Ghs * vh * vs + Gss * vs * vs) > 0.1:
            vh = vs = 0.0  # heavy-direction offset: release from rest

        def eps_fun(y):
            g_ = model.geom(y[0], y[1], curvature=False)
            return 0.5 * (g_[0] * y[2] ** 2 + 2.0 * g_[1] * y[2] * y[3] + g_[2] * y[3] ** 2)
        ev = _EndEvent(eps_fun, 0.0)
        try:
            sol = solve_ivp(model.bg_rhs, (0.0, 3000.0), [h0, s0, vh, vs], method="DOP853", rtol=BG_RTOL,
                            atol=BG_ATOL, dense_output=True, events=[ev])
        except (ValueError, ZeroDivisionError, OverflowError):
            return None
        if sol.status != 1 or len(sol.t_events[0]) == 0:
            return None
        return sol, float(sol.t_events[0][0]), ev.N_begin

    if r0 is not None:
        res = run(float(r0))
        return None if res is None else (res[0], res[1], res[2], float(r0))
    xi_eff = model.xh * ca * ca + model.xs * sa * sa
    return _secant_start(run, xi_eff, N_req)


def _frame(model, h, s, dh, ds):
    """Orthonormal kinematic frame (e_sigma, e_s) and the frame mass matrix eigen-system."""
    c = model.mode_coeffs(h, s, dh, ds)
    eps, H2, Mhh, Mhs, Msh, Mss = c[0], c[1], c[6], c[7], c[8], c[9]
    dlh, dls, Ghh, Ghs, Gss, det = c[10], c[11], c[12], c[13], c[14], c[15]
    nrm = math.sqrt(2.0 * eps)
    es = (dh / nrm, ds / nrm)
    esl = (dlh / nrm, dls / nrm)
    sq = math.sqrt(det)
    en = (esl[1] / sq, -esl[0] / sq)  # Levi-Civita rotation: e_n^I = eps^IJ e_sigma_J / sqrt(det)
    enl = (Ghh * en[0] + Ghs * en[1], Ghs * en[0] + Gss * en[1])
    E = [es, en]
    EL = [esl, enl]
    Mm = ((Mhh, Mhs), (Msh, Mss))
    Mab = np.zeros((2, 2))
    for a in range(2):
        for b in range(2):
            v = 0.0
            for I in range(2):
                for J in range(2):
                    v += EL[a][I] * Mm[I][J] * E[b][J]
            Mab[a, b] = v
    Mab = 0.5 * (Mab + Mab.T)
    w, O = np.linalg.eigh(Mab)
    return eps, H2, E, EL, Mab, w, O


def _tf_eps2(model, sol, N, d=1e-3):
    """eps_2 = d ln eps_H / dN by a central difference on the dense background."""
    def le(n):
        h, s, dh, ds = (float(v) for v in sol.sol(n))
        g = model.geom(h, s, curvature=False)
        return math.log(0.5 * (g[0] * dh * dh + 2.0 * g[1] * dh * ds + g[2] * ds * ds))
    return (le(N + d) - le(N - d)) / (2.0 * d)


def _tf_mode(model, sol, N_ref, N_end, Hstar, k_rel, N_lo):
    """Covariant two-field MS system (two realizations) plus tensor, adiabatic vacuum start."""
    lnk = math.log(k_rel) + math.log(Hstar)

    def bgH2(N):
        h, s, dh, ds = (float(v) for v in sol.sol(N))
        c = model.mode_coeffs(h, s, dh, ds)
        return c[1]

    def lnx(N):
        return lnk - (N - N_ref) - 0.5 * math.log(bgH2(N))

    Ns = _solve_x_start(lnx, N_lo, min(N_end, N_ref + math.log(k_rel) + 3.0), math.log(X_START))
    if Ns is None:
        raise RuntimeError("not enough e-folds before the mode start (k/aH = X_START)")

    def freqs(N):
        h, s, dh, ds = (float(v) for v in sol.sol(N))
        eps, H2, E, EL, Mab, w, O = _frame(model, h, s, dh, ds)
        x = math.exp(lnx(N))
        base = x * x - (2.0 - eps)
        return [math.sqrt(base + w[0]), math.sqrt(base + w[1]), math.sqrt(base)], (h, s, dh, ds, eps, H2, E, O, x)

    d = 1e-4
    fp, _ = freqs(Ns + d)
    fm, _ = freqs(Ns - d)
    f0, info = freqs(Ns)
    h, s, dh, ds, eps, H2, E, O, x = info
    Hr = math.sqrt(H2) / Hstar
    y0 = [h, s, dh, ds]
    for alpha in range(2):
        w = f0[alpha]
        dw = (fp[alpha] - fm[alpha]) / (2.0 * d)
        amp = x * Hr * math.sqrt(x / w)
        cc = complex(-(3.0 - eps) / 2.0 - dw / (2.0 * w), -w)
        fvec = (E[0][0] * O[0, alpha] + E[1][0] * O[1, alpha], E[0][1] * O[0, alpha] + E[1][1] * O[1, alpha])
        q = complex(amp, 0.0)
        p = q * cc
        # real part block then imaginary part block: (Qh, Qs, Ph, Ps)
        y0 += [fvec[0] * q.real, fvec[1] * q.real, fvec[0] * p.real, fvec[1] * p.real]
        y0 += [fvec[0] * q.imag, fvec[1] * q.imag, fvec[0] * p.imag, fvec[1] * p.imag]
    wt = f0[2]
    dwt = (fp[2] - fm[2]) / (2.0 * d)
    at = x * Hr * math.sqrt(x / wt)
    ct = complex(-(3.0 - eps) / 2.0 - dwt / (2.0 * wt), -wt)
    T0 = complex(at, 0.0)
    dT0 = T0 * ct
    y0 += [T0.real, T0.imag, dT0.real, dT0.imag]
    y0 = np.array(y0)

    def rhs(N, y):
        yl = y.tolist()
        h, s, dh, ds = yl[0], yl[1], yl[2], yl[3]
        (eps, H2, Ahh, Ahs, Ash, Ass, Mhh, Mhs, Msh, Mss, dlh, dls, Ghh, Ghs, Gss, det, ddh,
         dds) = model.mode_coeffs(h, s, dh, ds)
        x2 = math.exp(2.0 * (lnk - (N - N_ref))) / H2
        f3 = 3.0 - eps
        out = [dh, ds, ddh, dds]
        for b in range(4):
            o = 4 + 4 * b
            Qh, Qs, Ph, Ps = yl[o], yl[o + 1], yl[o + 2], yl[o + 3]
            out.append(Ph - Ahh * Qh - Ahs * Qs)
            out.append(Ps - Ash * Qh - Ass * Qs)
            out.append(-Ahh * Ph - Ahs * Ps - f3 * Ph - x2 * Qh - Mhh * Qh - Mhs * Qs)
            out.append(-Ash * Ph - Ass * Ps - f3 * Ps - x2 * Qs - Msh * Qh - Mss * Qs)
        out += [yl[22], yl[23], -f3 * yl[22] - x2 * yl[20], -f3 * yl[23] - x2 * yl[21]]
        return out

    atol = np.full(24, MODE_ATOL)
    atol[:4] = 1e-14
    yend, ok, nfe = _odeint(rhs, y0, Ns, N_end, MODE_RTOL, atol)
    if not ok:
        raise RuntimeError("two-field mode integration failed")
    h, s, dh, ds = yend[:4]
    c = model.mode_coeffs(h, s, dh, ds)
    eps, dlh, dls, Ghh, Ghs, Gss, det = c[0], c[10], c[11], c[12], c[13], c[14], c[15]
    nrm = math.sqrt(2.0 * eps)
    sq = math.sqrt(det)
    en = (dls / nrm / sq, -dlh / nrm / sq)
    enl = (Ghh * en[0] + Ghs * en[1], Ghs * en[0] + Gss * en[1])
    PR = 0.0
    PS = 0.0
    PRS = complex(0.0, 0.0)
    for alpha in range(2):
        o = 4 + 8 * alpha
        Q = (complex(yend[o], yend[o + 4]), complex(yend[o + 1], yend[o + 5]))
        R = (dlh * Q[0] + dls * Q[1]) / (2.0 * eps)
        S = (enl[0] * Q[0] + enl[1] * Q[1]) / nrm
        PR += abs(R) ** 2
        PS += abs(S) ** 2
        PRS += R * S.conjugate()
    T2 = yend[20] ** 2 + yend[21] ** 2
    fac = Hstar * Hstar / (4.0 * PI2)
    return float(fac * PR), float(fac * PS), float(2.0 * Hstar * Hstar * T2 / PI2), float(fac * PRS.real), nfe


def two_field(coup, xi_H, xi_S, alpha0=math.pi / 2, N_list=(50, 55, 60), prescription="einstein", ms=True,
              r0=None):
    """Full two-field Einstein-frame background plus covariant MS perturbations.  See module docstring."""
    model = _TwoField(coup, xi_H, xi_S, prescription)
    N_list = tuple(float(n) for n in N_list)
    N_req = max(N_list) + MIN_EXTRA
    out = {"N": {}, "N_total": None, "ok": False, "reason": None,
           "Lambda_uni_GeV": MP / max(float(xi_H), float(xi_S), 1.0), "valley_relaxed": None,
           "prescription": prescription, "alpha0": float(alpha0), "xi_H": float(xi_H), "xi_S": float(xi_S)}
    bg = _tf_background(model, alpha0, N_req, r0=r0)
    if bg is None:
        out["reason"] = "background: could not reach epsilon_H = 1 with enough e-folds"
        return out
    sol, N_end, N_begin, rr = bg
    N_lo = N_begin + 0.5
    out["N_total"] = N_end - N_begin
    out["N_begin"] = N_begin
    out["r_start"] = rr
    if N_end - N_begin < N_req:
        out["reason"] = "N_total %.3f below required %.3f" % (N_end - N_begin, N_req)
        return out
    try:
        _tf_fill(out, model, coup, sol, N_end, N_lo, N_list, ms)
    except Exception as exc:  # keep sweeps alive: report the failure instead of raising
        out["reason"] = "two-field observables failed: %r" % (exc,)
        return out
    k55 = _nkey(55.0)
    if k55 in out["N"]:
        out["valley_relaxed"] = bool(abs(out["N"][k55]["h_over_s_star"]) < 1e-3)
    else:
        h, s = (float(v) for v in sol.sol(N_end - 55.0)[:2])
        out["valley_relaxed"] = bool(abs(h / s) < 1e-3) if s != 0.0 else False
    out["ok"] = True
    return out


def _tf_fill(out, model, coup, sol, N_end, N_lo, N_list, ms):
    for Nst in N_list:
        N_ref = N_end - Nst
        h, s, dh, ds = (float(v) for v in sol.sol(N_ref))
        eps, H2, E, EL, Mab, wev, O = _frame(model, h, s, dh, ds)
        Hstar = math.sqrt(H2)
        U, epsV, eta = model.sr(h, s)
        Om = model.omega(h, s)
        t = model.t_of(h, s)
        lam = coup(t)
        e2 = _tf_eps2(model, sol, N_ref)
        blk = {
            "h_star": h, "s_star": s, "h_over_s_star": (h / s if s != 0.0 else math.inf),
            "Omega_star": Om, "mu_star_GeV": math.exp(t), "H_star_GeV": Hstar * MP,
            "lambdas_star": [lam[0], lam[1], lam[2]],
            "A_s_sr": U / (24.0 * PI2 * epsV), "n_s_sr": 1.0 - 6.0 * epsV + 2.0 * eta, "r_sr": 16.0 * epsV,
            "A_s_hf": H2 / (8.0 * PI2 * eps), "eps_H_star": eps, "eps_star": epsV, "eta_star": eta,
            "eps2_star": e2, "n_s_hf1": 1.0 - 2.0 * eps - e2, "r_hf1": 16.0 * eps,
            "M_frame_over_H2": [[float(Mab[0, 0]), float(Mab[0, 1])], [float(Mab[1, 0]), float(Mab[1, 1])]],
            "m2_eig_over_H2": [float(wev[0]), float(wev[1])],
            "m2_iso_over_H2": float(Mab[1, 1]),
        }
        if ms:
            P = {}
            for j, kr in ((-1, math.exp(-DLNK)), (0, 1.0), (1, math.exp(DLNK))):
                P[j] = _tf_mode(model, sol, N_ref, N_end, Hstar, kr, N_lo)
            lp = {j: math.log(P[j][0]) for j in P}
            lt = {j: math.log(P[j][2]) for j in P}
            blk["A_s_ms"] = P[0][0]
            blk["n_s_ms"] = 1.0 + (lp[1] - lp[-1]) / (2.0 * DLNK)
            blk["alpha_s_ms"] = (lp[1] - 2.0 * lp[0] + lp[-1]) / (DLNK * DLNK)
            blk["r_ms"] = P[0][2] / P[0][0]
            blk["n_t_ms"] = (lt[1] - lt[-1]) / (2.0 * DLNK)
            blk["P_iso"] = P[0][1]
            blk["P_cross"] = P[0][3]
            blk["beta_iso"] = P[0][1] / (P[0][1] + P[0][0])
            blk["nfe_modes"] = [P[-1][4], P[0][4], P[1][4]]
        out["N"][_nkey(Nst)] = blk


# ----------------------------------------------------------------------------------------------
# validation (python3 -I -B inflation2f.py --validate)
# ----------------------------------------------------------------------------------------------
W48_PRINTED = {
    "couplings_at_N55": {"lH": 0.051553842331, "lHS": 3.3223147688e-4, "lS": 5.3442092821e-7},
    "xi_H": 1.0, "xi_S": 33.812109985,
    "N55": {"A_s_sr": 2.1004445619e-9, "n_s_sr": 0.96443386155, "r_sr": 0.0036611588274,
            "A_s_ms": 2.1557108773e-9, "n_s_ms": 0.96489689014, "r_ms": 0.0035674040414,
            "alpha_s_ms": -6.2048e-4, "beta_iso": 3.509e-8, "s_star": 1.4967866004, "H_star_GeV": 1.5002475979e13},
    "N50": {"n_s_ms": 0.96149317328, "r_ms": 0.0042760539126},
    "N60": {"n_s_ms": 0.96774622925, "r_ms": 0.0030216288886},
    "jordan_shift_N55": {"A_s_rel": 0.0146, "n_s_abs": 1.75e-4, "r_abs": -3.5e-5},
}


def _sr_efolds(model, s_star):
    """Slow-roll e-fold count N_SR = int G U / U_s ds from eps_V = 1 to s_star (valley model)."""
    s_e = brentq(lambda x: model.sr(x)[1] - 1.0, s_star * 1e-4, s_star, xtol=1e-14, rtol=1e-14)

    def f(x):
        G, _ = model.metric(x)
        U, Us, _ = model.pot(x)
        return G * U / Us
    return quad(f, s_e, s_star, epsabs=0.0, epsrel=1e-12, limit=400)[0]


def _rel(a, b):
    return a / b - 1.0


def _clean(obj):
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if obj is None or isinstance(obj, str):
        return obj
    raise TypeError("unserialisable %r" % (type(obj),))


def _bench_couplings():
    c = W48_PRINTED["couplings_at_N55"]
    return Couplings.constant(c["lH"], c["lHS"], c["lS"])


def validation_test1():
    """Minimal coupling lambda phi^4 (xi = 1e-6, constant lambda = 1e-13)."""
    c = Couplings.constant(0.0, 0.0, 1e-13)
    res = single_field_valley(c, 1e-6)
    model = _Valley(c, 1e-6, "einstein")
    rows = {}
    ok = res["ok"]
    for key, b in res["N"].items():
        N = float(key)
        Nsr = _sr_efolds(model, b["s_star"])
        row = {
            "N_exact": N, "N_sr_count": Nsr, "delta_N_exact_minus_sr": N - Nsr,
            "n_s_sr": b["n_s_sr"], "r_sr": b["r_sr"], "n_s_ms": b["n_s_ms"], "r_ms": b["r_ms"],
            "first_order_n_s_srN": 1.0 - 3.0 / (Nsr + 1.0), "first_order_r_srN": 16.0 / (Nsr + 1.0),
            "leading_n_s": 1.0 - 3.0 / N, "leading_r": 16.0 / N,
        }
        row["dev_n_s_sr_vs_first_order_srN"] = b["n_s_sr"] - row["first_order_n_s_srN"]
        row["dev_r_sr_vs_first_order_srN_rel"] = _rel(b["r_sr"], row["first_order_r_srN"])
        row["dev_n_s_ms_vs_leading_times_N2"] = (b["n_s_ms"] - row["leading_n_s"]) * N * N
        row["dev_r_ms_vs_leading_rel_times_N"] = _rel(b["r_ms"], row["leading_r"]) * N
        row["pass"] = bool(abs(row["dev_n_s_sr_vs_first_order_srN"]) < 1e-4
                           and abs(row["dev_r_sr_vs_first_order_srN_rel"]) < 1e-3
                           and abs(row["dev_n_s_ms_vs_leading_times_N2"]) < 3.0
                           and abs(row["dev_r_ms_vs_leading_rel_times_N"]) < 3.0)
        ok = ok and row["pass"]
        rows[key] = row
    return {"description": "lambda phi^4 limit (xi_S = 1e-6, lambda_S = 1e-13 constant). First-order slow roll "
            "with the slow-roll e-fold count N_SR (eps_V = 1 end): n_s = 1 - 3/(N_SR + 1), r = 16/(N_SR + 1); "
            "exact background count N (eps_H = 1 end) vs leading 1 - 3/N, 16/N within O(1/N^2), O(1/N).",
            "criteria": "|n_s_sr - first_order(N_SR)| < 1e-4, |r_sr/first_order(N_SR) - 1| < 1e-3, "
            "|n_s_ms - (1 - 3/N)| N^2 < 3, |r_ms/(16/N) - 1| N < 3",
            "rows": rows, "pass": bool(ok)}


def validation_test2():
    """Large-xi attractor (xi = 1e4, constant lambda = 0.1)."""
    lam, xi = 0.1, 1e4
    c = Couplings.constant(0.0, 0.0, lam)
    res = single_field_valley(c, xi)
    model = _Valley(c, xi, "einstein")
    rows = {}
    ok = res["ok"]
    for key, b in res["N"].items():
        N = float(key)
        Aest = lam * N * N / (72.0 * PI2 * xi * xi)
        row = {
            "N_exact": N, "N_sr_count": _sr_efolds(model, b["s_star"]),
            "n_s_sr": b["n_s_sr"], "r_sr": b["r_sr"], "A_s_sr": b["A_s_sr"],
            "n_s_ms": b["n_s_ms"], "r_ms": b["r_ms"], "A_s_ms": b["A_s_ms"],
            "leading_n_s": 1.0 - 2.0 / N, "leading_r": 12.0 / (N * N), "leading_A_s": Aest,
            "dev_n_s_sr_times_N2": (b["n_s_sr"] - (1.0 - 2.0 / N)) * N * N,
            "dev_n_s_ms_times_N2": (b["n_s_ms"] - (1.0 - 2.0 / N)) * N * N,
            "dev_r_sr_rel_times_N": _rel(b["r_sr"], 12.0 / (N * N)) * N,
            "dev_A_s_sr_rel_times_N": _rel(b["A_s_sr"], Aest) * N,
        }
        row["pass"] = bool(abs(row["dev_n_s_sr_times_N2"]) < 3.0 and abs(row["dev_n_s_ms_times_N2"]) < 5.0
                           and abs(row["dev_r_sr_rel_times_N"]) < 6.0 and abs(row["dev_A_s_sr_rel_times_N"]) < 6.0)
        ok = ok and row["pass"]
        rows[key] = row
    return {"description": "large-xi attractor (xi_S = 1e4, lambda_S = 0.1 constant): n_s ~ 1 - 2/N, r ~ 12/N^2, "
            "A_s ~ lambda N^2/(72 pi^2 xi^2) up to O(1/N) corrections (N = exact e-folds before eps_H = 1).",
            "criteria": "|n_s_sr - (1 - 2/N)| N^2 < 3, |n_s_ms - (1 - 2/N)| N^2 < 5 (MS carries the second-order "
            "slow-roll shift), |r_sr N^2/12 - 1| N < 6, |A_s_sr/A_lead - 1| N < 6",
            "rows": rows, "pass": bool(ok)}


def validation_test3(bench=None):
    """MS vs first-order Stewart-Lyth: A_ms / A_hf against 1 - 2(C+1) eps_1 - C eps_2."""
    cases = {
        "phi4_minimal": (Couplings.constant(0.0, 0.0, 1e-13), 1e-6),
        "large_xi_1e4": (Couplings.constant(0.0, 0.0, 0.1), 1e4),
    }
    rows = {}
    ok = True
    for name, (c, xi) in cases.items():
        res = single_field_valley(c, xi, N_list=(55,))
        rows[name] = res["N"]["55"]
    if bench is not None:
        rows["w48_benchmark_constant"] = bench["N"]["55"]
    out = {}
    for name, b in rows.items():
        sl = 1.0 - 2.0 * (C_SL + 1.0) * b["eps_H_star"] - C_SL * b["eps2_star"]
        r_ms_hf = b["A_s_ms"] / b["A_s_hf"]
        r_ms_sr = b["A_s_ms"] / b["A_s_sr"]
        row = {"eps_1": b["eps_H_star"], "eps_2": b["eps2_star"], "SL_factor": sl,
               "A_ms_over_A_hf": r_ms_hf, "dev_rel": r_ms_hf / sl - 1.0,
               "A_ms_over_A_sr_potential": r_ms_sr,
               "A_hf_over_A_sr_potential": b["A_s_hf"] / b["A_s_sr"]}
        row["pass"] = bool(abs(row["dev_rel"]) < 5e-3)
        ok = ok and row["pass"]
        out[name] = row
    return {"description": "Mukhanov-Sasaki A_s against the first-order Stewart-Lyth normalisation "
            "A_hf [1 - 2 (C+1) eps_1 - C eps_2], A_hf = H^2/(8 pi^2 eps_1) at k = aH, C = gamma_E + ln 2 - 2. "
            "The potential slow-roll A_sr = U/(24 pi^2 eps_V) differs from A_hf at first order; that ratio is listed.",
            "criteria": "|A_ms/(A_hf SL) - 1| < 5e-3 (observed size is the second-order SL term ~ eps_2^2/2)",
            "rows": out, "pass": bool(ok)}


def _cmp(a, b, keys):
    return {k: {"two_field": a[k], "single": b[k], "rel" if k.startswith("A") or k.startswith("r") else "abs":
                (_rel(a[k], b[k]) if (k.startswith("A") or k.startswith("r")) else a[k] - b[k])} for k in keys}


def validation_test4(bench_single, bench_two):
    keys = ["A_s_ms", "n_s_ms", "r_ms", "alpha_s_ms", "A_s_sr", "n_s_sr", "r_sr", "A_s_hf"]
    rows = {}
    ok = bench_two["ok"] and bench_single["ok"]
    for key in bench_two["N"]:
        a, b = bench_two["N"][key], bench_single["N"][key]
        row = _cmp(a, b, keys)
        row["pass"] = bool(abs(_rel(a["A_s_ms"], b["A_s_ms"])) < 1e-4 and abs(a["n_s_ms"] - b["n_s_ms"]) < 1e-5)
        ok = ok and row["pass"]
        rows[key] = row
    # Higgs-direction check: lambda_HS = 0, xi_S = 0, alpha0 = 0 against the s-valley code with lH <-> lS
    c = Couplings.constant(4.9e-4, 0.0, 5e-7)
    single = single_field_valley(c.swapped(), 1000.0, N_list=(55,))
    two = two_field(c, 1000.0, 0.0, alpha0=0.0, N_list=(55,))
    a, b = two["N"]["55"], single["N"]["55"]
    hrow = _cmp(a, b, keys)
    hrow["beta_iso_light_spectator"] = a["beta_iso"]
    hrow["m2_eig_over_H2"] = a["m2_eig_over_H2"]
    hrow["pass"] = bool(two["ok"] and abs(_rel(a["A_s_ms"], b["A_s_ms"])) < 1e-4
                        and abs(a["n_s_ms"] - b["n_s_ms"]) < 1e-5)
    ok = ok and hrow["pass"]
    return {"description": "two_field at alpha0 = pi/2 vs single_field_valley (W48 horizon-exit couplings held "
            "constant, xi_H = 1, xi_S = 33.812109985); Higgs check: lH = 4.9e-4, lHS = 0, xi_H = 1000, xi_S = 0, "
            "alpha0 = 0 vs the valley code with lH and lS exchanged.",
            "criteria": "|A_s_ms rel| < 1e-4 and |n_s_ms abs| < 1e-5",
            "valley_rows": rows, "higgs_N55": hrow, "pass": bool(ok)}


def _w48_rel(block, Nkey):
    ref = W48_PRINTED.get("N" + Nkey, {})
    out = {}
    for k, v in ref.items():
        if k not in block or k == "beta_iso":
            continue
        if k.startswith("n_s") or k.startswith("alpha"):
            out[k] = {"w49": block[k], "w48": v, "abs_diff": block[k] - v}
        else:
            out[k] = {"w49": block[k], "w48": v, "rel_diff": _rel(block[k], v)}
    if Nkey == "55":
        for k, kk in (("A_s_hf", "A_s_sr"), ("n_s_hf1", "n_s_sr"), ("r_hf1", "r_sr")):
            if k in block:
                v = ref[kk]
                d = block[k] - v
                out[k + "_vs_w48_" + kk] = {"w49": block[k], "w48": v,
                                             ("abs_diff" if k.startswith("n_s") else "rel_diff"):
                                             (d if k.startswith("n_s") else _rel(block[k], v))}
        if "beta_iso" in block:
            out["beta_iso"] = {"w49": block["beta_iso"], "w48": ref["beta_iso"]}
    return out


def _running_table(t_star, slope=0.0024, t_lo=math.log(1e8), t_hi=LN_MP + 3.0, n=200):
    c = W48_PRINTED["couplings_at_N55"]
    t = np.linspace(t_lo, t_hi, n)
    lS = c["lS"] * (1.0 + slope * (t - t_star))
    return Couplings(t, np.full(n, c["lH"]), np.full(n, c["lHS"]), lS)


def validation_test5(bench_single, bench_two):
    xiH, xiS = W48_PRINTED["xi_H"], W48_PRINTED["xi_S"]
    out = {"description": "Benchmark cross-check (diagnostic): constant couplings = W48 printed horizon-exit values, "
           "then lambda_S(t) = 5.3442092821e-7 (1 + 0.0024 (t - t_*)) with t_* = ln(mu_*/GeV) of the constant run "
           "at N_* = 55 (table ln 1e8 .. ln M_P + 3, lH and lHS constant). W48 'slow-roll' values are compared "
           "with both the potential (A_s_sr, n_s_sr, r_sr) and the Hubble-flow first-order (A_s_hf, n_s_hf1, "
           "r_hf1) conventions."}
    out["constant"] = {"single_field": {k: _w48_rel(v, k) for k, v in bench_single["N"].items()},
                       "two_field": {k: _w48_rel(v, k) for k, v in bench_two["N"].items()},
                       "two_field_raw": bench_two["N"], "single_field_raw": bench_single["N"]}
    t_star = math.log(bench_single["N"]["55"]["mu_star_GeV"])
    out["t_star"] = t_star
    run = _running_table(t_star)
    s_run = single_field_valley(run, xiS)
    t_run = two_field(run, xiH, xiS)
    out["running"] = {"single_field": {k: _w48_rel(v, k) for k, v in s_run["N"].items()},
                      "two_field": {k: _w48_rel(v, k) for k, v in t_run["N"].items()},
                      "two_field_raw": t_run["N"]}
    # Jordan prescription with the same running table (single field all N, two field N=55)
    s_jor = single_field_valley(run, xiS, prescription="jordan")
    t_jor = two_field(run, xiH, xiS, N_list=(55,), prescription="jordan")
    jsh = {}
    for name, ein, jor in (("single_field", s_run, s_jor), ("two_field", t_run, t_jor)):
        e, j = ein["N"]["55"], jor["N"]["55"]
        jsh[name] = {"A_s_ms_rel": _rel(j["A_s_ms"], e["A_s_ms"]), "n_s_ms_abs": j["n_s_ms"] - e["n_s_ms"],
                     "r_ms_abs": j["r_ms"] - e["r_ms"], "mu_star_einstein_GeV": e["mu_star_GeV"],
                     "mu_star_jordan_GeV": j["mu_star_GeV"]}
    jsh["w48_printed"] = W48_PRINTED["jordan_shift_N55"]
    out["jordan_shift_N55_running_table"] = jsh
    # same slope, table ending at ln M_P (clamped above): Jordan mu_* = M_P r_* > M_P sits on the clamp
    clamp = _running_table(t_star, t_hi=LN_MP)
    e = single_field_valley(clamp, xiS, N_list=(55,))["N"]["55"]
    j = single_field_valley(clamp, xiS, N_list=(55,), prescription="jordan")["N"]["55"]
    out["jordan_shift_N55_table_clamped_at_MP"] = {
        "single_field": {"A_s_ms_rel": _rel(j["A_s_ms"], e["A_s_ms"]), "n_s_ms_abs": j["n_s_ms"] - e["n_s_ms"],
                         "r_ms_abs": j["r_ms"] - e["r_ms"], "lambda_S_star_einstein": e["lambda_S_star"],
                         "lambda_S_star_jordan": j["lambda_S_star"]},
        "note": "with the table clamped at M_P the Jordan run sees a constant lambda_S(M_P) along the trajectory"}
    # xi tuning at constant lambda_S
    cst = _bench_couplings()
    out["tune_xi_constant_lambdaS"] = {conv: tune_xi_single(cst, convention=conv) for conv in ("sr", "hf", "ms")}
    out["tune_xi_constant_lambdaS"]["w48_xi_S"] = W48_PRINTED["xi_S"]
    return out


def validation_test6():
    xiH, xiS = W48_PRINTED["xi_H"], W48_PRINTED["xi_S"]
    c = _bench_couplings()
    res = two_field(c, xiH, xiS, alpha0=math.pi / 2 - 0.05, N_list=(50, 55, 60), ms=False)
    ms55 = two_field(c, xiH, xiS, alpha0=math.pi / 2 - 0.05, N_list=(55,), ms=True)
    rows = {}
    for key, b in res["N"].items():
        rows[key] = {"h_over_s": b["h_over_s_star"], "m2_iso_over_H2": b["m2_iso_over_H2"],
                     "m_iso_over_H": math.sqrt(b["m2_iso_over_H2"]) if b["m2_iso_over_H2"] > 0 else None,
                     "m2_eig_over_H2": b["m2_eig_over_H2"], "A_s_hf": b["A_s_hf"], "n_s_hf1": b["n_s_hf1"]}
    # analytic large-field estimate of the h-direction mass on the valley: 6 lHS xi_S / lS - 12 xi_H
    cc = W48_PRINTED["couplings_at_N55"]
    est = 6.0 * cc["lHS"] * xiS / cc["lS"] - 12.0 * xiH
    b55 = ms55["N"].get("55", {})
    return {"description": "Valley stability: two_field from alpha0 = pi/2 - 0.05 (released from rest) at the W48 "
            "benchmark couplings (constant); h/s at N_* and the isocurvature (h-direction) mass in Hubble units.",
            "N_total": res["N_total"], "N_begin": res.get("N_begin"), "r_start": res.get("r_start"),
            "valley_relaxed": res["valley_relaxed"], "rows": rows,
            "m2_h_over_H2_large_field_estimate": est,
            "ms_N55_offset_start": {k: b55.get(k) for k in ("A_s_ms", "n_s_ms", "r_ms", "alpha_s_ms", "beta_iso",
                                                             "h_over_s_star")},
            "pass": bool(res["ok"] and res["valley_relaxed"] is True)}


def validation_convergence():
    global BG_RTOL, BG_ATOL, MODE_RTOL, MODE_ATOL, X_START
    c = _bench_couplings()
    xiH, xiS = W48_PRINTED["xi_H"], W48_PRINTED["xi_S"]
    saved = (BG_RTOL, BG_ATOL, MODE_RTOL, MODE_ATOL, X_START)
    out = {}
    try:
        base_s = single_field_valley(c, xiS, N_list=(55,))["N"]["55"]
        base_t = two_field(c, xiH, xiS, N_list=(55,))["N"]["55"]
        BG_RTOL, BG_ATOL, MODE_RTOL, MODE_ATOL = saved[0] / 2, saved[1] / 2, saved[2] / 2, saved[3] / 2
        tight_s = single_field_valley(c, xiS, N_list=(55,))["N"]["55"]
        tight_t = two_field(c, xiH, xiS, N_list=(55,))["N"]["55"]
        BG_RTOL, BG_ATOL, MODE_RTOL, MODE_ATOL = saved[:4]
        X_START = 2.0 * saved[4]
        x2_s = single_field_valley(c, xiS, N_list=(55,))["N"]["55"]
        x2_t = two_field(c, xiH, xiS, N_list=(55,))["N"]["55"]
    finally:
        BG_RTOL, BG_ATOL, MODE_RTOL, MODE_ATOL, X_START = saved
    ok = True
    for name, base, tight, x2 in (("single_field", base_s, tight_s, x2_s), ("two_field", base_t, tight_t, x2_t)):
        row = {"halved_tolerances": {"A_s_ms_rel": _rel(tight["A_s_ms"], base["A_s_ms"]),
                                     "n_s_ms_abs": tight["n_s_ms"] - base["n_s_ms"],
                                     "r_ms_rel": _rel(tight["r_ms"], base["r_ms"])},
               "x_start_doubled": {"A_s_ms_rel": _rel(x2["A_s_ms"], base["A_s_ms"]),
                                   "n_s_ms_abs": x2["n_s_ms"] - base["n_s_ms"],
                                   "r_ms_rel": _rel(x2["r_ms"], base["r_ms"])}}
        p = all(abs(row[v]["A_s_ms_rel"]) < 1e-4 and abs(row[v]["n_s_ms_abs"]) < 1e-5 for v in row)
        row["pass"] = bool(p)
        ok = ok and p
        out[name] = row
    out["settings"] = {"BG_RTOL": saved[0], "BG_ATOL": saved[1], "MODE_RTOL": saved[2], "MODE_ATOL": saved[3],
                       "X_START": saved[4], "DLNK": DLNK}
    out["criteria"] = "halving all tolerances, and doubling the start k/(aH), move A_s by < 1e-4 rel and n_s by < 1e-5"
    out["pass"] = bool(ok)
    return out


def run_validation():
    c = _bench_couplings()
    bench_single = single_field_valley(c, W48_PRINTED["xi_S"])
    bench_two = two_field(c, W48_PRINTED["xi_H"], W48_PRINTED["xi_S"])
    res = {
        "module": "inflation2f",
        "MP_GeV": MP,
        "conventions": {
            "N_star": "e-folds of the exact background before epsilon_H = 1 (gated: first upward crossing after "
                      ">= 1 e-fold of epsilon_H < 1)",
            "pivot": "k_* = a(N_*) H(N_*)",
            "A_s_sr": "U/(24 pi^2 eps_V) at phi_* (potential slow roll); n_s_sr = 1 - 6 eps_V + 2 eta_V; r_sr = 16 eps_V",
            "A_s_hf": "H^2/(8 pi^2 eps_H) at phi_*; n_s_hf1 = 1 - 2 eps_H - eps_2; r_hf1 = 16 eps_H",
            "ms": "P_R(k) at the end of inflation from the adiabatic vacuum at k/(aH) = X_START; "
                  "n_s, alpha_s by central differences with ln k step DLNK",
            "isocurvature": "S = e_s.Q / sqrt(2 eps_H); beta_iso = P_S/(P_S + P_R) at the end of inflation",
            "rg_scale": "mu = M_P r / sqrt(Omega) (einstein) or M_P r (jordan); couplings clamped outside table",
        },
        "settings": {"BG_RTOL": BG_RTOL, "BG_ATOL": BG_ATOL, "MODE_RTOL": MODE_RTOL, "MODE_ATOL": MODE_ATOL,
                     "X_START": X_START, "DLNK": DLNK, "EXTRA_EFOLDS": EXTRA_EFOLDS, "MIN_EXTRA": MIN_EXTRA},
        "test1_minimal_coupling": validation_test1(),
        "test2_large_xi_attractor": validation_test2(),
        "test3_ms_vs_stewart_lyth": validation_test3(bench_single),
        "test4_two_field_vs_single": validation_test4(bench_single, bench_two),
        "test5_benchmark_crosscheck": validation_test5(bench_single, bench_two),
        "test6_valley_stability": validation_test6(),
        "convergence": validation_convergence(),
        "w48_printed_targets": W48_PRINTED,
    }
    res["all_pass"] = bool(all(res[k]["pass"] for k in ("test1_minimal_coupling", "test2_large_xi_attractor",
                                                         "test3_ms_vs_stewart_lyth", "test4_two_field_vs_single",
                                                         "test6_valley_stability", "convergence")))
    return res


def _main(argv):
    if "--validate" in argv:
        res = run_validation()
        here = os.path.dirname(os.path.abspath(__file__))
        path = os.path.join(here, "results", "inflation2f_validation.json")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        txt = json.dumps(_clean(res), allow_nan=False, sort_keys=True, indent=1) + "\n"
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(txt)
        print("wrote results/inflation2f_validation.json all_pass=%s" % res["all_pass"])
        return 0 if res["all_pass"] else 1
    print("usage: python3 -I -B inflation2f.py --validate")
    return 2


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
