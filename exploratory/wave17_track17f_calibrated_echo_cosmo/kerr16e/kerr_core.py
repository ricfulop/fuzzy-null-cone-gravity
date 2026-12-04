# Provenance: verbatim copy of exploratory/wave16_track16e_kerr_wall_response/kerr_core.py at commit 7ae8031 (Wave 16 Track 16E, allowed source); only this line was added.
"""Kerr geometry, spin-weighted spheroidal eigenvalues and Leaver continued-fraction QNMs.

Written from scratch for Wave 16 Track 16E (no code from earlier Kerr tracks is imported or copied).
Units: G = c = M = 1 unless stated.  Time dependence exp(-i omega t + i m phi).

Sources (page-level, see sources.md):
  * Teukolsky 1973, ApJ 185, 635, Eqs. (4.9)-(4.10): radial and angular equations.
  * Leaver 1985, Proc. R. Soc. Lond. A 402, 285, Eqs. (18)-(26): angular and radial
    three-term recurrences (units 2M = 1 there; converted below).
  * Berti, Cardoso & Starinets 2009, CQG 26, 163001, Sec. 4.6, Eqs. (78)-(82), pp. 30-31.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np


# ----------------------------------------------------------------------------------------------
# Geometry (M = 1)
# ----------------------------------------------------------------------------------------------
def horizons(a):
    s = math.sqrt(1.0 - a * a)
    return 1.0 + s, 1.0 - s


def omega_h(a):
    rp, _ = horizons(a)
    return a / (2.0 * rp)


def surface_gravity(a):
    rp, rm = horizons(a)
    return (rp - rm) / (2.0 * (rp * rp + a * a))


def hawking_temperature(a):
    return surface_gravity(a) / (2.0 * math.pi)


def rstar(r, a):
    """Tortoise coordinate with the fixed additive convention
    r* = r + (2 r+/(r+-r-)) ln((r-r+)/2) - (2 r-/(r+-r-)) ln((r-r-)/2)   (M = 1)."""
    rp, rm = horizons(a)
    b = rp - rm
    return r + (2 * rp / b) * mp.log((r - rp) / 2) - (2 * rm / b) * mp.log((r - rm) / 2)


def rstar_wall(eps, a):
    """r* at r_wall = r+ (1 + eps), evaluated with logarithms so eps may be 1e-80."""
    rp, rm = horizons(a)
    b = rp - rm
    x = mp.mpf(eps) * rp
    return rp + x + (2 * rp / b) * mp.log(x / 2) - (2 * rm / b) * mp.log((b + x) / 2)


# ----------------------------------------------------------------------------------------------
# Spin-weighted spheroidal eigenvalue A_{slm}(c), c = a*omega.
# Angular equation (Teukolsky 1973 Eq. 4.10):
#   (1/sin)(sin S')' + [c^2 cos^2 - m^2/sin^2 - 2 c s cos - 2 m s cos/sin^2 - s^2 cot^2 + s + A] S = 0
# A(c = 0) = l(l+1) - s(s+1).   lambda (radial) = A + c^2 - 2 m c.
# ----------------------------------------------------------------------------------------------
def _cos_matrix(s, m, lmin, lmax):
    n = lmax - lmin + 1
    C = np.zeros((n, n))
    for i, l in enumerate(range(lmin, lmax + 1)):
        if l > 0:
            C[i, i] = -m * s / (l * (l + 1.0))
        if i + 1 < n:
            lp = l + 1
            v = math.sqrt((lp * lp - m * m) * (lp * lp - s * s)) / (lp * math.sqrt((2 * l + 1.0) * (2 * l + 3.0)))
            C[i, i + 1] = v
            C[i + 1, i] = v
    return C


def spheroidal_A_spectral(s, l, m, c, nextra=25):
    """Spectral (spin-weighted spherical harmonic basis) eigenvalue; complex c allowed."""
    lmin = max(abs(s), abs(m))
    lmax = l + nextra
    pad = 3
    Cbig = _cos_matrix(s, m, lmin, lmax + pad)
    C2 = (Cbig @ Cbig)[: lmax - lmin + 1, : lmax - lmin + 1]
    C1 = Cbig[: lmax - lmin + 1, : lmax - lmin + 1]
    A0 = np.diag([ll * (ll + 1.0) - s * (s + 1.0) for ll in range(lmin, lmax + 1)]).astype(complex)
    Mx = A0 - c * c * C2 + 2 * c * s * C1
    w, v = np.linalg.eig(Mx)
    idx = l - lmin
    k = int(np.argmax(np.abs(v[idx, :])))
    return complex(w[k])


def _angular_cf(A, s, m, c, nterms=300):
    """Leaver angular continued fraction (Leaver 1985 Eqs. 19-21); zero at the eigenvalue."""
    k1 = mp.mpf(abs(m - s)) / 2
    k2 = mp.mpf(abs(m + s)) / 2
    c = mp.mpc(c)

    def al(n):
        return -2 * (n + 1) * (n + 2 * k1 + 1)

    def be(n):
        return (n * (n - 1) + 2 * n * (k1 + k2 + 1 - 2 * c)
                - (2 * c * (2 * k1 + s + 1) - (k1 + k2) * (k1 + k2 + 1))
                - (c * c + s * (s + 1) + A))

    def ga(n):
        return 2 * c * (n + k1 + k2 + s)

    tail = mp.mpc(0)
    for n in range(nterms, 0, -1):
        tail = al(n - 1) * ga(n) / (be(n) - tail)
    return be(0) - tail


def spheroidal_A(s, l, m, c, dps=30):
    """Eigenvalue refined with Leaver's angular continued fraction, seeded by the spectral value.
    For l > lowest allowed l the plain CF has the right root nearby; root polishing uses secant."""
    seed = spheroidal_A_spectral(s, l, m, complex(c))
    with mp.workdps(dps):
        f = lambda A: _angular_cf(A, s, m, c)
        try:
            root = mp.findroot(f, mp.mpc(seed), tol=mp.mpf(10) ** (-dps + 6))
        except Exception:
            root = mp.mpc(seed)
    return root, seed


# ----------------------------------------------------------------------------------------------
# Leaver radial continued fraction (units 2M = 1 in Leaver; we convert at the interface).
# ----------------------------------------------------------------------------------------------
def _radial_cf(wL, aL, s, m, A, nterms):
    b = mp.sqrt(1 - 4 * aL * aL)
    w = wL
    t = (w / 2 - aL * m)
    c0 = 1 - s - 1j * w - (2j / b) * t
    c1 = -4 + 2j * w * (2 + b) + (4j / b) * t
    c2 = s + 3 - 3j * w - (2j / b) * t
    c3 = (w * w * (4 + 2 * b - aL * aL) - 2 * aL * m * w - s - 1 + (2 + b) * 1j * w - A
          + ((4 * w + 2j) / b) * t)
    c4 = s + 1 - 2 * w * w - (2 * s + 3) * 1j * w - ((4 * w + 2j) / b) * t

    def al(n):
        return n * n + (c0 + 1) * n + c0

    def be(n):
        return -2 * n * n + (c1 + 2) * n + c3

    def ga(n):
        return n * n + (c2 - 3) * n + c4 - c2 + 2

    tail = mp.mpc(0)
    for n in range(nterms, 0, -1):
        tail = al(n - 1) * ga(n) / (be(n) - tail)
    return be(0) - tail


def qnm_leaver(a, l, m, s=-2, guess=0.5 - 0.09j, nterms=600, dps=30):
    """Fundamental QNM M*omega (M = 1) from the coupled angular/radial continued fractions."""
    with mp.workdps(dps):
        aL = mp.mpf(a) / 2

        def F(wM):
            c = mp.mpf(a) * wM
            A, _ = spheroidal_A(s, l, m, c, dps=dps)
            return _radial_cf(2 * wM, aL, s, m, A, nterms)

        w = mp.findroot(F, mp.mpc(guess), tol=mp.mpf(10) ** (-dps + 8))
        A, Aseed = spheroidal_A(s, l, m, mp.mpf(a) * w, dps=dps)
        resid = abs(F(w))
        # tail-depth stability: re-solve with a deeper fraction
        w2 = mp.findroot(lambda z: _radial_cf(2 * z, aL, s, m, spheroidal_A(s, l, m, mp.mpf(a) * z, dps=dps)[0],
                                              2 * nterms), w, tol=mp.mpf(10) ** (-dps + 8))
    return complex(w), {"A": complex(A), "A_spectral_seed": complex(Aseed), "cf_residual": float(resid),
                        "depth_change": float(abs(w2 - w))}
