"""Closed-form l->infinity limit C_inf(b) = int_0^1 phi(p) J0(b p) dp via Bessel/Struve recursion (numerical, mpmath)."""
import mpmath as mp


def moments_j0(b, nmax=6):
    J0, J1 = mp.besselj(0, b), mp.besselj(1, b)
    I = [None] * (nmax + 1)
    I[0] = (b * J0 + mp.pi * b / 2 * (J1 * mp.struveh(0, b) - J0 * mp.struveh(1, b))) / b
    I[1] = J1 / b
    for n in range(2, nmax + 1):
        I[n] = J1 / b + (n - 1) * J0 / b**2 - (n - 1) ** 2 / b**2 * I[n - 2]
    return I


def phi_poly(c1):
    inner = [0, c1, (2100 - 51 * c1) / 8, 63 * (c1 - 60) / 8]
    cube = [1, -3, 3, -1]
    out = [mp.mpf(0)] * 7
    for i, a in enumerate(cube):
        for j, bb in enumerate(inner):
            out[i + j] += a * bb
    return out


def c_inf(c1, b):
    I = moments_j0(mp.mpf(b))
    return sum(a * I[n] for n, a in enumerate(phi_poly(mp.mpf(c1))))
