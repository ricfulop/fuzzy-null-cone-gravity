"""Audit X17E: independent s = -2 Teukolsky radial scattering solver.

Written for this audit from the Teukolsky radial equation (Teukolsky 1973,
ApJ 185, 635) and the Teukolsky-Press flux constants. No code was copied from
Track 17E, Track 16E, X16E or any quarantined commit. Design choices that
differ from the audited solver:

* the far-field series uses the exact tortoise coordinate r* in the prefactor
  and a recursion derived in polynomial form in 1/r (see `far_series`);
* the horizon-side solutions are integrated in t = ln(r - r_+);
* matching radius r_+ + 3.0, start radius |w| r_f >= 30;
* the horizon flux-weight ratio used for |B| is checked numerically against
  the conservation and reciprocity relations of this solver (`flux_audit`).

Conventions: G = c = M = 1, exp(-i w t + i m phi), s = -2,
r* = r + (2 r_+/b) ln((r - r_+)/2) - (2 r_-/b) ln((r - r_-)/2), b = r_+ - r_-.
Horizon basis: R_in^H ~ Delta^2 exp(-i k r*), R_out^H ~ exp(+i k r*),
k = w - m Omega_H. Up mode: R_up ~ r^3 exp(i w r*) at infinity,
R_up = C_up R_out^H + C_ref R_in^H. The flux-normalized horizon-side barrier
reflection, continued analytically in k (signed flux weight), is
    B(k) = (C_ref / C_up) n(k),
    n(k) = 32 (2 r_+)^5 k (k^2 + 4 e^2)(k^2 + 16 e^2) / sqrt(|C|^2 ((4 r_+ k)^2 + 4 b^2)),
with e = b / (8 r_+) and |C|^2 the Teukolsky-Starobinsky polynomial.
"""

import math

import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.integrate import solve_ivp

S = -2


class Hole:
    def __init__(self, a):
        self.a = float(a)
        root = math.sqrt(1 - self.a ** 2)
        self.rp, self.rm = 1 + root, 1 - root
        self.b = self.rp - self.rm
        self.omega_h = self.a / (2 * self.rp)  # Omega_H
        self.eps = self.b / (8 * self.rp)

    def rstar(self, r):
        r = np.asarray(r, dtype=complex) if np.iscomplexobj(r) else r
        return (r + 2 * self.rp / self.b * np.log((r - self.rp) / 2)
                - 2 * self.rm / self.b * np.log((r - self.rm) / 2))

    def rstar_wall(self, epsilon):
        """Tortoise coordinate of r_w = r_+ (1 + epsilon), evaluated stably."""
        x = self.rp * epsilon
        return (self.rp + x + 2 * self.rp / self.b * (math.log(x) - math.log(2))
                - 2 * self.rm / self.b * math.log((self.b + x) / 2))


# --------------------------------------------------------------- angular
def angular_A(c, ell, m, size=32):
    """Spin-weighted spheroidal eigenvalue, numpy spectral, complex c allowed."""
    lmin = max(abs(m), abs(S))
    big = size + 1
    ls = np.arange(lmin, lmin + big, dtype=float)
    cosm = np.diag(-m * S / (ls * (ls + 1))).astype(complex)
    j = ls[1:]
    off = np.sqrt((j ** 2 - m ** 2) * (j ** 2 - S ** 2)) / (j * np.sqrt(4 * j ** 2 - 1))
    cosm += np.diag(off, 1) + np.diag(off, -1)
    cos2 = cosm @ cosm
    H = (np.diag(ls * (ls + 1) - S * (S + 1)) + 2 * S * c * cosm - c * c * cos2)[:size, :size]
    vals = np.linalg.eigvals(H)
    target = ell * (ell + 1) - S * (S + 1) + 2 * S * c * (-m * S / (ell * (ell + 1)))
    return vals[np.argmin(abs(vals - target))]


def separation(hole, omega, ell, m):
    c = hole.a * omega
    return angular_A(c, ell, m) + c * c - 2 * m * c


# --------------------------------------------------------------- radial ODE
def potential(hole, r, omega, lam, m):
    delta = r * r - 2 * r + hole.a ** 2
    K = (r * r + hole.a ** 2) * omega - hole.a * m
    return (K * K - 2j * S * (r - 1) * K) / delta + 4j * S * omega * r - lam


def rhs_r(r, y, hole, omega, lam, m):
    delta = r * r - 2 * r + hole.a ** 2
    R, dR = y
    return [dR, -((S + 1) * (2 * r - 2) * dR + potential(hole, r, omega, lam, m) * R) / delta]


def rhs_t(t, y, hole, omega, lam, m):
    x = math.exp(t)
    r = hole.rp + x
    d0, d1 = rhs_r(r, y, hole, omega, lam, m)
    return [x * d0, x * d1]


def horizon_solution(hole, omega, lam, m, side, x0, terms=70):
    """Frobenius solution at r_+ + x0; side -1 = ingoing (Delta^2 e^{-ikr*}), +1 = outgoing."""
    k = omega - m * hole.omega_h
    sigma = 2 * hole.rp * k / hole.b
    rho = 1j * sigma if side == 1 else -S - 1j * sigma
    xp = P([0, 1])
    r = hole.rp + xp
    delta = xp * (xp + hole.b)
    K = omega * (r * r + hole.a ** 2) - hole.a * m
    A = delta * delta
    Bp = (S + 1) * delta * delta.deriv()
    C = K * K - 2j * S * (r - 1) * K + (4j * S * omega * r - lam) * delta

    def co(poly, i):
        cf = poly.coef
        return cf[i] if 0 <= i < len(cf) else 0

    cs = [1 + 0j]
    for n in range(1, terms):
        total = 0j
        for jj in range(max(0, n - 4), n):
            e = jj + rho
            total += (co(A, n - jj + 2) * e * (e - 1) + co(Bp, n - jj + 1) * e + co(C, n - jj)) * cs[jj]
        e = n + rho
        lead = co(A, 2) * e * (e - 1) + co(Bp, 1) * e + co(C, 0)
        cs.append(-total / lead)
    cs = np.array(cs)
    powers = np.arange(terms)
    series = np.sum(cs * x0 ** powers)
    dseries = np.sum(cs[1:] * powers[1:] * x0 ** (powers[1:] - 1))
    # normalization: Delta^2 e^{-ikr*} -> b^2 e^{-ik C_H} 2^{i sigma} x^{2 - i sigma};
    # e^{ikr*} -> e^{ik C_H} 2^{-i sigma} x^{i sigma}, C_H = r_+ - (2 r_-/b) ln(b/2)
    CH = hole.rp - 2 * hole.rm / hole.b * math.log(hole.b / 2)
    if side == -1:
        norm = hole.b ** 2 * np.exp(-1j * k * CH) * np.exp(1j * sigma * math.log(2))
    else:
        norm = np.exp(1j * k * CH) * np.exp(-1j * sigma * math.log(2))
    value = norm * x0 ** rho * series
    deriv = norm * (rho * x0 ** (rho - 1) * series + x0 ** rho * dseries)
    return value, deriv


def far_series(hole, omega, lam, m, eps_sign):
    """Coefficients d_n of u = sum d_n r^{-n}, R = r^p e^{i eps w r*} u."""
    p = 3 if eps_sign == 1 else -1
    r = P([0, 1])
    a2 = hole.a ** 2
    delta = r * r - 2 * r + a2
    W = r * r + a2
    K = omega * W - hole.a * m
    ie = 1j * eps_sign * omega
    P2 = r * r * delta * delta
    P1 = 2 * (p * r * delta * delta + ie * W * r * r * delta) + (S + 1) * delta.deriv() * delta * r * r
    P0 = ((p * p - p) * delta * delta
          + ie * r * r * (W.deriv() * delta - W * delta.deriv() + (S + 1) * W * delta.deriv())
          + 2 * ie * p * r * W * delta + (S + 1) * p * delta * delta.deriv() * r
          + r * r * (K * K - omega * omega * W * W - 2j * S * (r - 1) * K)
          + (4j * S * omega * r - lam) * r * r * delta)

    def co(poly, i):
        cf = poly.coef
        return cf[i] if 0 <= i < len(cf) else 0

    top = 5
    assert abs(co(P0, 6)) < 1e-9 * (1 + abs(omega)) ** 4 and abs(co(P0, top)) < 1e-9 * (1 + abs(omega)) ** 3
    lead = co(P1, 6)  # = 2 i eps w
    return p, lead, (P2, P1, P0, co)


def far_solution(hole, omega, lam, m, eps_sign, rf, nmax=60):
    p, lead, (P2, P1, P0, co) = far_series(hole, omega, lam, m, eps_sign)
    d = [1 + 0j]
    best = None
    u, du = 1 + 0j, 0j
    last = 1.0
    for N in range(1, nmax):
        q = 5 - N
        total = 0j
        for n in range(0, N):
            total += d[n] * (n * (n + 1) * co(P2, q + n + 2) - n * co(P1, q + n + 1) + co(P0, q + n))
        dn = total / (N * lead)
        termsize = abs(dn) * rf ** (-N)
        if termsize > last and N > 4:
            break
        d.append(dn)
        u += dn * rf ** (-N)
        du += -N * dn * rf ** (-N - 1)
        last = termsize
        best = termsize
    rs = hole.rstar(rf)
    g = p / rf + 1j * eps_sign * omega * (rf * rf + hole.a ** 2) / (rf * rf - 2 * rf + hole.a ** 2)
    F = rf ** p * np.exp(1j * eps_sign * omega * rs)
    return F * u, F * (du + g * u), best


def integrate(fun, span, y0, args, rtol):
    scale = abs(y0[0]) + abs(y0[1])
    sol = solve_ivp(fun, span, np.array(y0, dtype=complex) / scale, args=args,
                    method="DOP853", rtol=rtol, atol=rtol * 1e-3)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:, -1] * scale


def wr(f, g):
    return f[0] * g[1] - f[1] * g[0]


def solve_modes(hole, omega, ell=2, m=2, rtol=1e-12, want_in=False, x0_frac=0.25, match=3.0):
    omega = complex(omega)
    lam = separation(hole, omega, ell, m)
    x0 = x0_frac * hole.b
    xm = match
    rm_ = hole.rp + xm
    rf = max(70.0, 30.0 / abs(omega))
    args = (hole, omega, lam, m)
    hin = integrate(rhs_t, (math.log(x0), math.log(xm)), horizon_solution(hole, omega, lam, m, -1, x0), args, rtol)
    hout = integrate(rhs_t, (math.log(x0), math.log(xm)), horizon_solution(hole, omega, lam, m, 1, x0), args, rtol)
    vf, df, tail = far_solution(hole, omega, lam, m, 1, rf)
    up = integrate(rhs_r, (rf, rm_), (vf, df), args, rtol)
    w0 = wr(hout, hin)
    C_up = wr(up, hin) / w0
    C_ref = wr(hout, up) / w0
    out = {"lam": lam, "C_up": C_up, "C_ref": C_ref, "far_tail": tail}
    if want_in:
        vi, di, _ = far_solution(hole, omega, lam, m, -1, rf)
        inf_in = integrate(rhs_r, (rf, rm_), (vi, di), args, rtol)
        winf = wr(inf_in, up)
        out["B_inc"] = wr(hin, up) / winf
        out["B_ref"] = wr(inf_in, hin) / winf
    return out


def starobinsky_sq(hole, omega, lam, m):
    Q = lam + 2
    uu = hole.a * omega
    return ((Q * Q + 4 * uu * (m - uu)) * ((Q - 2) ** 2 + 36 * uu * (m - uu))
            + (2 * Q - 1) * (96 * uu * uu - 48 * m * uu) + 144 * omega ** 2 * (1 - hole.a ** 2))


def flux_ratio_n(hole, omega, lam, m):
    k = omega - m * hole.omega_h
    e = hole.eps
    num = 32 * (2 * hole.rp) ** 5 * k * (k * k + 4 * e * e) * (k * k + 16 * e * e)
    den = np.sqrt(starobinsky_sq(hole, omega, lam, m) * ((4 * hole.rp * k) ** 2 + 4 * hole.b ** 2))
    return num / den


def barrier_B(hole, k, ell=2, m=2, rtol=1e-12):
    omega = m * hole.omega_h + k
    sol = solve_modes(hole, omega, ell, m, rtol)
    return complex(sol["C_ref"] / sol["C_up"] * flux_ratio_n(hole, omega, sol["lam"], m))


def flux_audit(hole, omega, ell=2, m=2):
    """Real-frequency conservation/reciprocity checks with Teukolsky-Press weights."""
    sol = solve_modes(hole, omega, ell, m, want_in=True)
    lam = sol["lam"]
    k = omega - m * hole.omega_h
    e = hole.eps
    C2 = starobinsky_sq(hole, omega, lam, m).real
    y_tp = 256 * omega ** 3 * (2 * hole.rp) ** 5 * k * (k * k + 4 * e * e) * (k * k + 16 * e * e) / C2
    x_tp = 256 * omega ** 8 / C2
    y_num = abs(sol["B_ref"] / sol["C_ref"])
    reflect_inf = abs(sol["B_ref"] / sol["B_inc"]) ** 2 / x_tp
    gamma = y_tp / (x_tp * abs(sol["B_inc"]) ** 2)
    B = sol["C_ref"] / sol["C_up"] * flux_ratio_n(hole, omega, lam, m)
    return {
        "omega": omega, "k": k,
        "weight_ratio_num_over_tp": float(y_num / abs(y_tp)),
        "infinity_conservation_residual": float(reflect_inf + gamma - 1),
        "horizon_conservation_residual": float(abs(B) ** 2 + gamma - 1),
        "greybody": float(gamma), "B": [float(B.real), float(B.imag)],
    }
