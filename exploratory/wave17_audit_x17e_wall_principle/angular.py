"""Audit X17E: spin-weighted spheroidal separation constants at corotation.

Written for this audit from the Teukolsky angular equation, with no code
taken from Track 17E or Wave 16. Two independent routes:

* Leaver's angular continued fraction (Leaver 1985, Proc. R. Soc. A 402, 285,
  Eqs. 18-21), evaluated in mpmath at 40 digits;
* a rigorous Rayleigh-Ritz / Temple enclosure in the spin-weighted spherical
  harmonic basis, evaluated in mpmath interval arithmetic.

Conventions: G = c = M = 1, time dependence exp(-i w t + i m phi), spin weight
s = -2.  The angular eigenvalue A solves
    (L0 + 2 s c cos(theta) - c^2 cos^2(theta)) S = A S,  L0 = l(l+1) - s(s+1),
with c = a w, and the radial separation constant is lambda = A + c^2 - 2 m c.
At corotation w = m Omega_H = m a / (2 r_+).
"""

from fractions import Fraction
import math

import mpmath as mp

S_SPIN = -2
mp.mp.dps = 40


def r_plus(a):
    return 1 + mp.sqrt(1 - mp.mpf(a) ** 2)


def corotation_omega(a, m):
    a = mp.mpf(a)
    return m * a / (2 * r_plus(a))


# ---------------------------------------------------------------- Leaver CF
def leaver_terms(n, c, A, m, s=S_SPIN):
    k1 = abs(m - s) / mp.mpf(2)
    k2 = abs(m + s) / mp.mpf(2)
    alpha = -2 * (n + 1) * (n + 2 * k1 + 1)
    beta = (n * (n - 1) + 2 * n * (k1 + k2 + 1 - 2 * c)
            - (2 * c * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1))
            - (c * c + s * (s + 1) + A))
    gamma = 2 * c * (n + k1 + k2 + s)
    return alpha, beta, gamma


def leaver_residual(A, c, m, inversion=0, depth=400, s=S_SPIN):
    """Continued-fraction equation; its root in A is the angular eigenvalue."""
    tail = mp.mpf(0)
    for n in range(depth, inversion, -1):
        alpha_prev, _, _ = leaver_terms(n - 1, c, A, m, s)
        _, beta, gamma = leaver_terms(n, c, A, m, s)
        tail = alpha_prev * gamma / (beta - tail)
    head = mp.mpf(0)
    for n in range(inversion):
        alpha, beta, _ = leaver_terms(n, c, A, m, s)
        _, _, gamma_next = leaver_terms(n + 1, c, A, m, s)
        head = alpha * gamma_next / (beta - head)
    _, beta_inv, _ = leaver_terms(inversion, c, A, m, s)
    return beta_inv - head - tail


def angular_leaver(c, ell, m, s=S_SPIN):
    lmin = max(abs(m), abs(s))
    inversion = ell - lmin
    guess = ell * (ell + 1) - s * (s + 1) + 2 * s * c * (-m * s / mp.mpf(ell * (ell + 1)))
    return mp.findroot(lambda A: leaver_residual(A, mp.mpf(c), m, inversion), mp.mpf(guess))


# ------------------------------------------------- spectral matrix elements
def cos_diag(ell, m, s=S_SPIN):
    return mp.mpf(-m * s) / (ell * (ell + 1))


def cos_off(ell, m, s=S_SPIN):
    """<l+1|cos theta|l> for spin-weighted spherical harmonics."""
    j = ell + 1
    return mp.sqrt(mp.mpf((j * j - m * m) * (j * j - s * s))) / (j * mp.sqrt(mp.mpf(4 * j * j - 1)))


def operator_matrix(c, m, size, s=S_SPIN, ctx=mp):
    """Matrix of L0 + 2 s c cos - c^2 cos^2 on l = lmin..lmin+size-1.

    cos^2 is formed from the (size+1)-dimensional cos matrix so the truncated
    product is exact on the kept block.
    """
    lmin = max(abs(m), abs(s))
    big = size + 1
    cosm = ctx.matrix(big, big)
    for i in range(big):
        ell = lmin + i
        cosm[i, i] = ctx.mpf(-m * s) / (ell * (ell + 1))
        if i + 1 < big:
            j = ell + 1
            off = ctx.sqrt(ctx.mpf((j * j - m * m) * (j * j - s * s))) / (j * ctx.sqrt(ctx.mpf(4 * j * j - 1)))
            cosm[i, i + 1] = off
            cosm[i + 1, i] = off
    cos2 = cosm * cosm
    H = ctx.matrix(size, size)
    for i in range(size):
        ell = lmin + i
        for k in range(size):
            H[i, k] = 2 * s * c * cosm[i, k] - c * c * cos2[i, k]
        H[i, i] += ell * (ell + 1) - s * (s + 1)
    return H


def angular_spectral(c, ell, m, size=40, s=S_SPIN):
    H = operator_matrix(mp.mpf(c), m, size, s)
    values = sorted(mp.eigsy(H)[0])
    lmin = max(abs(m), abs(s))
    return values[ell - lmin]


def radial_lambda(A, c, m):
    return A + c * c - 2 * m * c


def frobenius_D(a, lam, m):
    """Resonant Frobenius numerator (negated) at corotation, s = -2.

    Derived in frobenius.py: D_m = lam (lam + 2) - 3 m^2 a^2 + i (4 m a lam + 12 w_c).
    """
    wc = corotation_omega(a, m)
    a = mp.mpf(a)
    return mp.mpc(lam * (lam + 2) - 3 * m * m * a * a, 4 * m * a * lam + 12 * wc)


def corotation_phase(a, ell=2, m=2):
    """arg B(0) = arg(-i D) in the adopted Teukolsky flux port."""
    wc = corotation_omega(a, m)
    c = mp.mpf(a) * wc
    A = angular_leaver(c, ell, m)
    lam = radial_lambda(A, c, m)
    D = frobenius_D(a, lam, m)
    return {"a": a, "c": c, "A": A, "lambda": lam, "D": D, "phi": mp.arg(-1j * D)}


def critical_spin(ell=2, m=2, bracket=(0.70, 0.78)):
    return mp.findroot(lambda a: corotation_phase(a, ell, m)["phi"], bracket, solver="anderson")


# ------------------------------------------------- rigorous Temple enclosure
def temple_enclosure(a_rat, ell=2, m=2, size=14):
    """Interval enclosure of the lowest corotation eigenvalue for l = m channel.

    Upper bound: Rayleigh quotient of a Galerkin trial vector (exact in interval
    arithmetic). Lower bound: Temple's inequality
        E1 >= <H> - (<H^2> - <H>^2) / (mu - <H>)
    with mu a rigorous lower bound on the second eigenvalue (Weyl: second
    unperturbed value minus the operator norm of the perturbation).
    Only valid for ell = lowest allowed l (the target is the ground state).
    """
    lmin = max(abs(m), abs(S_SPIN))
    assert ell == lmin
    iv = mp.iv
    iv.dps = 40
    a = iv.mpf([a_rat.numerator, a_rat.numerator]) / a_rat.denominator
    rp = 1 + iv.sqrt(1 - a * a)
    wc = m * a / (2 * rp)
    c = a * wc
    # trial vector from a floating Galerkin solve (any vector is admissible)
    c_float = mp.mpf(Fraction(a_rat).numerator) / Fraction(a_rat).denominator
    c_float = c_float * (m * c_float / (2 * (1 + mp.sqrt(1 - c_float ** 2))))
    Hf = operator_matrix(c_float, m, size)
    vals, vecs = mp.eigsy(Hf)
    idx = min(range(size), key=lambda i: vals[i])
    v = [vecs[i, idx] for i in range(size)]
    # extended interval operator on size+2 (H couples l to l+-2)
    big = size + 2
    Hext = operator_matrix(c, m, big, ctx=iv)
    vi = [iv.mpf([x, x]) for x in v] + [iv.mpf(0), iv.mpf(0)]
    norm2 = sum(x * x for x in vi)
    Hv = [sum(Hext[i, k] * vi[k] for k in range(big)) for i in range(big)]
    # Hext rows beyond size are exact images only if v has zero tail, which holds;
    # but the last row of Hext needs l up to lmin+big for cos^2; operator_matrix
    # builds cos on big+1 levels, so rows 0..big-1 are exact.
    mean = sum(vi[i] * Hv[i] for i in range(big)) / norm2
    second = sum(x * x for x in Hv) / norm2
    variance = second - mean * mean
    v_norm = 4 * c + c * c  # sup |2 s c x - c^2 x^2| on [-1,1] for s=-2
    second_unperturbed = (lmin + 1) * (lmin + 2) - S_SPIN * (S_SPIN + 1)
    mu = second_unperturbed - v_norm
    lower = mean - variance / (mu - mean)
    return {"A_interval": (lower.a, mean.b), "c": c, "mu": mu, "variance": variance}


def certified_re_d_sign(a_rat, ell=2, m=2, size=14):
    """Return (Re D lower, Re D upper) as an interval using the Temple enclosure."""
    iv = mp.iv
    enc = temple_enclosure(a_rat, ell, m, size)
    A = iv.mpf([enc["A_interval"][0], enc["A_interval"][1]])
    c = enc["c"]
    lam = A + c * c - 2 * m * c
    a = iv.mpf([a_rat.numerator, a_rat.numerator]) / a_rat.denominator
    re_d = lam * (lam + 2) - 3 * m * m * a * a
    return re_d, lam, enc


if __name__ == "__main__":
    for a in ("0.69", "0.79"):
        out = corotation_phase(mp.mpf(a))
        print(a, mp.nstr(out["lambda"], 15), mp.nstr(out["D"], 12), mp.nstr(out["phi"], 12))
        print("  spectral A", mp.nstr(angular_spectral(out["c"], 2, 2), 20), "leaver A", mp.nstr(out["A"], 20))
    print("a_c", critical_spin())
