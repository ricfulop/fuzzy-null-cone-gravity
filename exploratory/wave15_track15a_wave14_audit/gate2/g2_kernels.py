"""Independent re-implementation of the Wave 14 Gate 2 restricted B3/reference rows.

Written from the mathematical definitions stated in the Gate 2 report and
code comments (commit 285d3e7); nothing is imported from the audited folder.

Conventions (gap-squared units): q = p^2, t = -q, u = q - s, reference q0.
Smearing basis: Phi_k(p) = T_k(2p/p_max - 1) (p_max - p)^4, k = 0..R, with
measure p dp on [p_min, p_max].  The 11 retained rows are the R+1 = 9 smeared
B3 moments followed by the two unsmeared reference moments (cf3, cf5).
"""

from math import pi

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from numpy.polynomial.legendre import leggauss

P_MIN, P_MAX, Q0, R = 0.01, 0.995, 1e-4, 8
LAM = 0.02173661619638152          # G_N M^2 of the SM benchmark (report, Formulation)


def p_quadrature(n_geo=40, n_lin=400, order=24, p_min=P_MIN, p_max=P_MAX):
    """Composite Gauss-Legendre on [p_min, p_max]; much denser than the audited 61x28 rule."""
    edges = np.unique(np.r_[np.geomspace(p_min, 0.1, n_geo), np.linspace(0.1, p_max, n_lin)])
    x, w = leggauss(order)
    a, b = edges[:-1], edges[1:]
    mid, half = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def p_quadrature_gate2_rule(p_min=P_MIN, p_max=P_MAX, order=28):
    """The coarser rule stated in the Gate 2 grid description (61 panels x 28 Gauss points)."""
    edges = np.unique(np.r_[np.geomspace(p_min, 0.1, 13), np.linspace(0.1, p_max, 49)])
    x, w = leggauss(order)
    a, b = edges[:-1], edges[1:]
    mid, half = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def smearing_matrix(p, w, r=R, p_max=P_MAX):
    """phi[k, i] = Phi_k(p_i) * p_i * w_i so that phi @ f approximates the smeared moment."""
    raw = chebvander(2 * p / p_max - 1, r) * (p_max - p[:, None]) ** 4
    return (raw * (p * w)[:, None]).T


def legendre_stack(z, jmax):
    """P_0..P_jmax at the points z (any shape) by the Bonnet recurrence."""
    out = np.empty((jmax + 1,) + np.shape(z))
    out[0] = 1.0
    if jmax >= 1:
        out[1] = z
    for n in range(1, jmax):
        out[n + 1] = ((2 * n + 1) * z * out[n] - n * out[n - 1]) / (n + 1)
    return out


def jacobi08_stack(z, nmax):
    """P^{(0,8)}_0..P^{(0,8)}_nmax at z by the standard three-term recurrence."""
    a, b = 0.0, 8.0
    out = np.empty((nmax + 1,) + np.shape(z))
    out[0] = 1.0
    if nmax >= 1:
        out[1] = (a + 1) + (a + b + 2) * (z - 1) / 2
    for n in range(1, nmax):
        c = 2 * n + a + b
        a1 = 2 * (n + 1) * (n + a + b + 1) * c
        a2 = (c + 1) * (a * a - b * b)
        a3 = c * (c + 1) * (c + 2)
        a4 = 2 * (n + a) * (n + b) * (c + 2)
        out[n + 1] = ((a2 + a3 * z) * out[n] - a4 * out[n - 1]) / a1
    return out


def mass_grid(refinement, heavy_min=1.0):
    """Mass-squared nodes and Voronoi cell widths, as specified in the Gate 2 grid description."""
    breaks = [heavy_min, 1.4 * heavy_min, 30 * heavy_min, 4000 * heavy_min]
    counts = [5, 9, 4]
    nodes = np.concatenate([np.geomspace(a, b, n * refinement + 1)[:-1]
                            for a, b, n in zip(breaks[:-1], breaks[1:], counts)] + [breaks[-1:]])
    edges = np.r_[nodes[0], np.sqrt(nodes[1:] * nodes[:-1]), nodes[-1]]
    return nodes, np.diff(edges)


def spin_set(refinement):
    return sorted(set(range(12 * refinement + 1)) | {16, 24, 40, 60, 80, 81})


def cap(j, width, x, lam=LAM):
    """Per-cell unitarity cap 2(2J+1) dx / (pi lam x^4) (report: scalar and block caps)."""
    return 2 * (2 * j + 1) * width / (pi * lam * x ** 4)


def same_helicity_rows(x, jmax, phi, p, q0=Q0):
    """Rows (J, mass, 11) for the even/odd Legendre ray with B3 and reference moments."""
    q = p * p
    x = np.asarray(x, float)
    z = 1 - 2 * q[None, :] / x[:, None]                        # (M, P)
    z0 = 1 - 2 * q0 / x
    PJ = legendre_stack(z, jmax)                                # (J, M, P)
    PJ0 = legendre_stack(z0, jmax)                              # (J, M)
    kern = PJ / x[None, :, None] ** 2 - (q[None, None, :] * PJ0[:, :, None]
                                         / (x[None, :, None] ** 2 * (x[None, :, None] - q[None, None, :])))
    b3 = np.einsum("jmp,kp->jmk", kern, phi)
    cf3 = PJ0 / x[None, :] ** 2
    cf5 = PJ0 / x[None, :] ** 4
    return np.concatenate([b3, cf3[..., None], cf5[..., None]], axis=2)


def opposite_helicity_rows(x, jmax, phi, p, q0=Q0):
    """Rows (J, mass, 11) for the P^{(0,8)}_{J-4} ray; entries for J < 4 are zero."""
    q = p * p
    x = np.asarray(x, float)
    out = np.zeros((jmax + 1, len(x), phi.shape[0] + 2))
    if jmax < 4:
        return out
    z = 1 - 2 * q[None, :] / x[:, None]
    z0 = 1 - 2 * q0 / x
    A = jacobi08_stack(z, jmax - 4)                             # index n = J-4
    A0 = jacobi08_stack(z0, jmax - 4)
    cut = q0 - x                                                # (M,)
    sub = A0[:, :, None] / (x[None, :, None] * cut[None, :, None] * (cut[None, :, None] - q[None, None, :]))
    kern = A / (x[None, :, None] * (x[None, :, None] - q[None, None, :])) + q[None, None, :] * sub
    b3 = np.einsum("jmp,kp->jmk", kern, phi)
    cf3 = -A0 / (x[None, :] * cut[None, :])
    cf5 = -A0 / (x[None, :] * cut[None, :] ** 3)
    out[4:] = np.concatenate([b3, cf3[..., None], cf5[..., None]], axis=2)
    return out


def contact_rows(phi, p, q0=Q0):
    """B3 and reference rows of the four local contacts g0, g2, g3, g4 (crossing-symmetric polynomials in s)."""
    from numpy.polynomial import Polynomial
    s = Polynomial([0, 1])
    q = p * p

    def poly(name, qq):
        t, u = -qq, qq - s
        k = s * s + t * t + u * u
        return {"g0": Polynomial([1]), "g2": k, "g3": s * t * u, "g4": k * k}[name]

    cols = []
    for name in ("g0", "g2", "g3", "g4"):
        ref = poly(name, q0)
        sub = Polynomial(ref.coef[1:]) if len(ref.coef) > 1 else Polynomial([0])
        left = np.array([poly(name, v)(0) for v in q])
        b3 = left - q * sub(q)
        cf3 = ref(0)
        cf5 = ref.coef[2] if len(ref.coef) > 2 else 0.0
        cols.append(np.r_[phi @ b3, cf3, cf5])
    return np.column_stack(cols)
