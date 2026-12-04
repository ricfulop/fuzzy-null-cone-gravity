"""High-precision radial Teukolsky (spin s) and Regge-Wheeler solvers on Kerr, written from scratch.

The radial operator is written with polynomial coefficients,
    P2(r) R'' + P1(r) R' + P0(r) R = 0,
and solved by (i) a Frobenius series at the event horizon, (ii) arbitrary-order Taylor stepping in
mpmath at working precision (default 32 digits) and (iii) asymptotic (Thome) series at infinity
whose recurrence is generated directly from the polynomial coefficients.  The large dynamic range
of the s = -2 radial function (r^3 outgoing against r^-1 ingoing at infinity) is harmless at this
precision.

Teukolsky radial equation (Teukolsky 1973 ApJ 185, 635, Eq. 4.9), M = 1:
    Delta^{-s} (Delta^{s+1} R')' + [ (K^2 - 2 i s (r-1) K)/Delta + 4 i s omega r - lambda ] R = 0,
    K = (r^2 + a^2) omega - a m,   lambda = A + a^2 omega^2 - 2 a m omega.
Multiplying by Delta gives P2 = Delta^2, P1 = (s+1) Delta Delta', P0 = K^2 - 2is(r-1)K + Delta(4is omega r - lambda).

Asymptotic normalisations (s = -2):
    in  solution: R -> Y_hole Delta^2 e^{-ik r*}            (r -> r+)
                  R -> Y_in r^-1 e^{-i omega r*} + Y_out r^3 e^{i omega r*}   (r -> inf)
    up  solution: R -> C_trans r^3 e^{i omega r*}          (r -> inf)
                  R -> C_up e^{ik r*} + C_ref Delta^2 e^{-ik r*}            (r -> r+)
with k = omega - m Omega_H and the r* convention of kerr_core.rstar.
"""
from __future__ import annotations

import math

import mpmath as mp

import kerr_core as kc

DPS = 32
mp.mp.dps = DPS


# ----------------------------------------------------------------------------------------------
# polynomial helpers (lists of mp numbers, ascending powers)
# ----------------------------------------------------------------------------------------------
def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pmul(p, q):
    out = [mp.mpc(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def pscale(p, c):
    return [c * x for x in p]


def pshift(p, r0):
    """coefficients of p(r0 + x) in powers of x."""
    n = len(p)
    out = [mp.mpc(0)] * n
    # Horner-style synthetic expansion
    for k in range(n):
        # out_k = sum_{j>=k} p_j C(j,k) r0^(j-k)
        s = mp.mpc(0)
        for j in range(k, n):
            s += p[j] * mp.binomial(j, k) * mp.power(r0, j - k)
        out[k] = s
    return out


def peval(p, r):
    s = mp.mpc(0)
    for c in reversed(p):
        s = s * r + c
    return s


# ----------------------------------------------------------------------------------------------
# equation definitions
# ----------------------------------------------------------------------------------------------
class RadialProblem:
    """Polynomial-coefficient radial ODE with metadata for horizon and infinity asymptotics."""

    def __init__(self, P2, P1, P0, rp, rho_in, rho_out, norm_in, norm_out, omega, p_out, p_in, d0_out, d0_in):
        self.P2, self.P1, self.P0 = P2, P1, P0
        self.rp = rp
        self.rho_in, self.rho_out = rho_in, rho_out
        self.norm_in, self.norm_out = norm_in, norm_out
        self.omega = omega
        self.p_out, self.p_in = p_out, p_in
        self.d0_out, self.d0_in = d0_out, d0_in


def teukolsky_problem(a, omega, s, l, m, A=None):
    a = mp.mpf(a)
    w = mp.mpf(omega)
    rp_f, rm_f = kc.horizons(float(a))
    rp, rm = mp.mpf(rp_f), mp.mpf(rm_f)
    # recompute horizons in mp for precision
    sq = mp.sqrt(1 - a * a)
    rp, rm = 1 + sq, 1 - sq
    b = rp - rm
    if A is None:
        A, _ = kc.spheroidal_A(s, l, m, a * w, dps=DPS)
    lam = A + a * a * w * w - 2 * a * m * w
    Delta = [a * a, mp.mpf(-2), mp.mpf(1)]
    dDelta = [mp.mpf(-2), mp.mpf(2)]
    K = [a * a * w - a * m, mp.mpf(0), w]
    P2 = pmul(Delta, Delta)
    P1 = pscale(pmul(Delta, dDelta), s + 1)
    rm1 = [mp.mpf(-1), mp.mpf(1)]
    P0 = padd(padd(pmul(K, K), pscale(pmul(rm1, K), -2j * s)),
              pmul(Delta, padd([-lam], [0, 4j * s * w])))
    Om = a / (2 * rp)
    k = w - m * Om
    sigma = 2 * rp * k / b
    rho_in = -s - 1j * sigma
    rho_out = 1j * sigma
    # exact leading coefficients so that the series equal Delta^{-s} e^{-ikr*} and e^{ikr*}
    phase_const = rp - (2 * rm / b) * mp.log(b / 2)
    norm_in = mp.power(b, -s) * mp.power(2, 1j * sigma) * mp.exp(-1j * k * phase_const)
    norm_out = mp.power(2, -1j * sigma) * mp.exp(1j * k * phase_const)
    p_out = -1 - 2 * s + 2j * w
    p_in = -1 - 2j * w
    d0_out = mp.power(2, -2j * w)
    d0_in = mp.power(2, 2j * w)
    prob = RadialProblem(P2, P1, P0, rp, rho_in, rho_out, norm_in, norm_out, w, p_out, p_in, d0_out, d0_in)
    prob.a, prob.s, prob.l, prob.m, prob.A, prob.lam, prob.k, prob.b, prob.rm = a, s, l, m, A, lam, k, b, rm
    return prob


def regge_wheeler_problem(omega, l, s=2):
    """Schwarzschild Regge-Wheeler: f (f X')' + (omega^2 - V) X = 0, V = f (L/r^2 + (1-s^2) 2/r^3).
    Times r^4: r^2 (r-2)^2 X'' + 2 r (r-2) X' + [omega^2 r^4 - (r-2)(L r + 2(1-s^2))] X = 0."""
    w = mp.mpf(omega)
    L = l * (l + 1)
    rr2 = [mp.mpf(0), mp.mpf(-2), mp.mpf(1)]          # r(r-2)
    P2 = pmul(rr2, rr2)
    P1 = pscale(rr2, 2)
    P0 = padd([0, 0, 0, 0, w * w], pscale(pmul([mp.mpf(-2), mp.mpf(1)], [2 * (1 - s * s), L]), -1))
    rp = mp.mpf(2)
    b = mp.mpf(2)
    sigma = 2 * rp * w / b                            # = 2 omega
    norm_in = mp.power(2, 1j * sigma) * mp.exp(-1j * w * rp)
    norm_out = mp.power(2, -1j * sigma) * mp.exp(1j * w * rp)
    prob = RadialProblem(P2, P1, P0, rp, -1j * sigma, 1j * sigma, norm_in, norm_out, w,
                         2j * w, -2j * w, mp.power(2, -2j * w), mp.power(2, 2j * w))
    prob.a, prob.s, prob.l, prob.m, prob.k, prob.b, prob.rm = mp.mpf(0), 0, l, 0, w, b, mp.mpf(0)
    return prob


# ----------------------------------------------------------------------------------------------
# Frobenius series at r+
# ----------------------------------------------------------------------------------------------
def frobenius(prob, rho, a0, x, nmax=4000):
    """Return (R, R') at r = r+ + x for the series x^rho sum a_n x^n with a_0 = a0."""
    rp = prob.rp
    P2 = pshift(prob.P2, rp)
    P1 = pshift(prob.P1, rp)
    P0 = pshift(prob.P0, rp)
    # P2 = x^2 Q2, P1 = x Q1
    assert abs(P2[0]) < mp.mpf(10) ** (-DPS + 8) and abs(P2[1]) < mp.mpf(10) ** (-DPS + 8)
    assert abs(P1[0]) < mp.mpf(10) ** (-DPS + 8)
    Q2, Q1, Q0 = P2[2:], P1[1:], P0

    def F(t):
        return Q2[0] * t * (t - 1) + Q1[0] * t + Q0[0]

    coeffs = [mp.mpc(a0)]
    Rs = a0 * mp.power(x, rho)
    dRs = a0 * rho * mp.power(x, rho - 1)
    xr = mp.power(x, rho)
    tol = mp.mpf(10) ** (-DPS - 2)
    small = 0
    for n in range(1, nmax):
        acc = mp.mpc(0)
        for j in range(1, max(len(Q2), len(Q1), len(Q0))):
            if n - j < 0:
                break
            t = n - j + rho
            cj = 0
            if j < len(Q2):
                cj += Q2[j] * t * (t - 1)
            if j < len(Q1):
                cj += Q1[j] * t
            if j < len(Q0):
                cj += Q0[j]
            acc += cj * coeffs[n - j]
        an = -acc / F(n + rho)
        coeffs.append(an)
        term = an * xr * mp.power(x, n)
        Rs += term
        dRs += (n + rho) * term / x
        if abs(term) < tol * abs(Rs):
            small += 1
            if small >= 4:
                return Rs, dRs, n
        else:
            small = 0
    raise RuntimeError("Frobenius series did not converge")


# ----------------------------------------------------------------------------------------------
# Taylor stepping
# ----------------------------------------------------------------------------------------------
def taylor_step(prob, r0, R0, dR0, h, nmax=600):
    P2 = pshift(prob.P2, r0)
    P1 = pshift(prob.P1, r0)
    P0 = pshift(prob.P0, r0)
    c = [mp.mpc(R0), mp.mpc(dR0)]
    tol = mp.mpf(10) ** (-DPS - 2)
    R = c[0] + c[1] * h
    dR = c[1]
    hp = h  # h^n for current n
    scale = abs(R0) + abs(dR0 * h)
    small = 0
    for n in range(0, nmax):
        acc = mp.mpc(0)
        for j in range(1, len(P2)):
            if n - j + 2 < 0:
                break
            acc += P2[j] * (n - j + 2) * (n - j + 1) * c[n - j + 2]
        for j in range(0, len(P1)):
            if n - j + 1 < 0:
                break
            acc += P1[j] * (n - j + 1) * c[n - j + 1]
        for j in range(0, len(P0)):
            if n - j < 0:
                break
            acc += P0[j] * c[n - j]
        cn2 = -acc / (P2[0] * (n + 2) * (n + 1))
        c.append(cn2)
        # term n+2
        term = cn2 * hp * h
        R += term
        dR += (n + 2) * cn2 * hp
        hp = hp * h
        if abs(term) < tol * max(scale, abs(R)):
            small += 1
            if small >= 4:
                return R, dR
        else:
            small = 0
    raise RuntimeError("Taylor step did not converge; reduce h")


def integrate(prob, r_start, R, dR, r_end):
    """Taylor-step from r_start to r_end (either direction)."""
    r = mp.mpf(r_start)
    r_end = mp.mpf(r_end)
    w = abs(prob.omega)
    direction = 1 if r_end > r else -1
    steps = 0
    while (r_end - r) * direction > 0:
        dist = r - prob.rp
        h = min(mp.mpf("0.45") * dist, mp.mpf(4) / max(w, mp.mpf("0.05")), abs(r_end - r))
        h = direction * h
        R, dR = taylor_step(prob, r, R, dR, h)
        r = r + h
        steps += 1
    return R, dR, steps


# ----------------------------------------------------------------------------------------------
# asymptotic series at infinity
# ----------------------------------------------------------------------------------------------
def asymptotic(prob, sign, r, nmax=400):
    """Thome series R = e^{i sign omega r} r^p sum d_n r^-n with d_0 fixed; returns (R, R', best term)."""
    w = prob.omega
    eps = sign
    p = prob.p_out if sign > 0 else prob.p_in
    d0 = prob.d0_out if sign > 0 else prob.d0_in
    P2, P1, P0 = prob.P2, prob.P1, prob.P0
    D = len(P2) - 1

    def g(P, k):
        return P[k] if 0 <= k < len(P) else 0

    def T(j, n):
        q = p - n
        return (-w * w * g(P2, j) + 2j * eps * w * q * g(P2, j + 1) + q * (q - 1) * g(P2, j + 2)
                + 1j * eps * w * g(P1, j) + q * g(P1, j + 1) + g(P0, j))

    top = D - 1
    assert abs(T(D, 0)) < mp.mpf(10) ** (-DPS + 10), "leading balance fails"
    assert abs(T(top, 0)) < mp.mpf(10) ** (-DPS + 10), "exponent p inconsistent"
    d = [mp.mpc(d0)]
    pre = mp.exp(1j * eps * w * r) * mp.power(r, p)
    S = d0
    dS = 0  # derivative of sum part
    best = abs(d0)
    prev = abs(d0)
    for N in range(1, nmax):
        acc = mp.mpc(0)
        for j in range(-2, top):
            idx = N - top + j
            if idx < 0:
                continue
            acc += d[idx] * T(j, idx)
        dN = -acc / T(top, N)
        d.append(dN)
        term = dN * mp.power(r, -N)
        if abs(term) > prev and N > 5:
            break  # optimal truncation
        S += term
        dS += -N * dN * mp.power(r, -N - 1)
        prev = abs(term)
        best = abs(term)
        if best < mp.mpf(10) ** (-DPS - 4) * abs(S):
            break
    R = pre * S
    dR = pre * ((1j * eps * w + p / r) * S + dS)
    return R, dR, float(best / abs(S))


# ----------------------------------------------------------------------------------------------
# in / up solutions and amplitudes
# ----------------------------------------------------------------------------------------------
def choose_points(prob):
    b = prob.b
    x0 = mp.mpf("0.35") * b
    w = abs(prob.omega)
    r_far = max(mp.mpf(80), mp.mpf(40) / w)
    return x0, r_far


def solve_amplitudes(prob):
    """Returns dict of complex amplitudes for the in and up solutions."""
    x0, r_far = choose_points(prob)
    rp = prob.rp
    # in-solution: pure ingoing at horizon, Y_hole = 1
    R, dR, nf = frobenius(prob, prob.rho_in, prob.norm_in, x0)
    R1, dR1, st1 = integrate(prob, rp + x0, R, dR, r_far)
    Ro, dRo, eo = asymptotic(prob, +1, r_far)
    Ri, dRi, ei = asymptotic(prob, -1, r_far)
    det = Ro * dRi - Ri * dRo
    Y_out = (R1 * dRi - Ri * dR1) / det
    Y_in = (Ro * dR1 - R1 * dRo) / det
    # up-solution: pure outgoing at infinity, C_trans = 1
    R2, dR2, st2 = integrate(prob, r_far, Ro, dRo, rp + x0)
    Fi, dFi, _ = frobenius(prob, prob.rho_in, prob.norm_in, x0)
    Fo, dFo, _ = frobenius(prob, prob.rho_out, prob.norm_out, x0)
    det2 = Fo * dFi - Fi * dFo
    C_up = (R2 * dFi - Fi * dR2) / det2
    C_ref = (Fo * dR2 - R2 * dFo) / det2
    return {"Y_in": Y_in, "Y_out": Y_out, "Y_hole": mp.mpc(1), "C_trans": mp.mpc(1), "C_up": C_up,
            "C_ref": C_ref, "asym_err": max(eo, ei), "steps": st1 + st2, "r_far": r_far, "x0": x0}


# ----------------------------------------------------------------------------------------------
# flux normalisation (Teukolsky & Press 1974; Teukolsky-Starobinsky constant) and S-matrix
# ----------------------------------------------------------------------------------------------
def ts_constant_sq(prob, variant="BCP96"):
    """|C|^2 for s = -2 (Teukolsky-Starobinsky).  Q = lambda + s(s+1) = lambda + 2 for s = -2.

    variant "BCP96" (default): (2Q-1)(96 a^2 w^2 - 48 m a w), Brito-Cardoso-Pani 1501.06570v8 Eq. (4.84).
    variant "rejected48": (2Q-1) 48 (a^2 w^2 - m a w), the form read from a text extraction of
    Huang-Li Eq. (3.5); it violates energy conservation by up to ~47% at a = 0.9 and is kept only so
    the test suite can show that the conservation check detects it (decisions.tsv)."""
    if variant not in ("BCP96", "rejected48"):
        raise ValueError(variant)
    a, w, m, lam = prob.a, prob.omega, prob.m, prob.lam
    Q = lam + 2
    B2 = Q * Q + 4 * m * a * w - 4 * a * a * w * w
    coef = 48 if variant == "rejected48" else 96
    return (B2 * ((Q - 2) ** 2 + 36 * m * a * w - 36 * a * a * w * w)
            + (2 * Q - 1) * (coef * a * a * w * w - 48 * m * a * w) + 144 * w * w * (1 - a * a))


def flux_norms(prob, variant="BCP96"):
    """Energy-flux normalisations per |amplitude|^2 (common factor 1/(4 pi omega^2) dropped):
       N_out (r^3 e^{i w r*}) = 1,  N_in (r^-1 e^{-i w r*}) = 256 w^8/|C|^2,
       N_hole (Delta^2 e^{-ik r*}) = 256 (2 r+)^5 k (k^2+4 e^2)(k^2+16 e^2) w^3/|C|^2,  e = sqrt(1-a^2)/(4 r+),
       N_hup (e^{ik r*}) fixed by reciprocity: N_out N_in |W_H|^2 / (4 w^2 N_hole),  W_H = 4 i r+ k - 2 b."""
    C2 = ts_constant_sq(prob, variant)
    w, k, rp, b = prob.omega, prob.k, prob.rp, prob.b
    e = mp.sqrt(1 - prob.a ** 2) / (4 * rp)
    N_out = mp.mpf(1)
    N_in = 256 * w ** 8 / C2
    N_hole = 256 * (2 * rp) ** 5 * k * (k * k + 4 * e * e) * (k * k + 16 * e * e) * w ** 3 / C2
    WH = 4j * rp * k - 2 * b
    N_hup = N_out * N_in * abs(WH) ** 2 / (4 * w * w * N_hole)
    return {"C2": C2, "N_out": N_out, "N_in": N_in, "N_hole": N_hole, "N_hup": N_hup, "WH": WH}


def smatrix(prob, amps=None, variant="BCP96"):
    if amps is None:
        amps = solve_amplitudes(prob)
    fn = flux_norms(prob, variant)
    sq = lambda v: mp.sqrt(abs(v))
    Yi, Yo, Yh = amps["Y_in"], amps["Y_out"], amps["Y_hole"]
    Ct, Cu, Cr = amps["C_trans"], amps["C_up"], amps["C_ref"]
    R_inf = Yo * sq(fn["N_out"]) / (Yi * sq(fn["N_in"]))
    T_inf = Yh * sq(fn["N_hole"]) / (Yi * sq(fn["N_in"]))
    R_bh = Cr * sq(fn["N_hole"]) / (Cu * sq(fn["N_hup"]))
    T_bh = Ct * sq(fn["N_out"]) / (Cu * sq(fn["N_hup"]))
    sgn = 1 if prob.k > 0 else -1
    cons_inf = abs(R_inf) ** 2 + sgn * abs(T_inf) ** 2 - 1
    cons_bh = abs(R_bh) ** 2 + sgn * abs(T_bh) ** 2 - 1
    wr = Yi * Ct * 2j * prob.omega - Yh * Cu * fn["WH"]
    return {"R_inf": R_inf, "T_inf": T_inf, "R_bh": R_bh, "T_bh": T_bh, "cons_inf": cons_inf,
            "cons_bh": cons_bh, "wronskian_mismatch": abs(wr) / abs(Yh * Cu * fn["WH"]),
            "greybody": sgn * abs(T_inf) ** 2, "amps": amps, "norms": fn}


def rw_transmission(omega, l, s=2):
    """Regge-Wheeler greybody factor |T|^2 (real potential, flux = |amplitude|^2)."""
    prob = regge_wheeler_problem(omega, l, s)
    am = solve_amplitudes(prob)
    # X -> A_in e^{-i w r*} + A_out e^{i w r*};  X -> e^{-i w r*} at horizon (normalised to 1)
    T2 = 1 / abs(am["Y_in"]) ** 2
    R2 = abs(am["Y_out"]) ** 2 / abs(am["Y_in"]) ** 2
    return {"T2": T2, "R2": R2, "cons": R2 + T2 - 1, "amps": am}
