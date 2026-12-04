"""Independent evaluation of the Gate 2 low-energy arc moments (B3 rows and reference rows).

The amplitude pieces are written out from the formulas quoted in the Gate 2
report (soft Weinberg piece, BKZ F35 graviton remainder, Dunbar-Norridge
matter).  The contour, its quadrature and the moment assembly are
re-implemented here from the stated definitions:

  arc(q): s = q/2 + (1 - q/2) e^{i theta}, theta in [0, pi] (upper half), and
  <f>_q = Re (1/(i pi)) int_upper f(s) ds  (= full-circle (1/2 pi i) oint f ds
  under hermitian analyticity).

  B3(q)  = <f(s,-q)/s>_q  - q <f(s,-q0)/(s (s-q))>_{q0}
  cf3    = <f(s,-q0)/s>_{q0},   cf5 = <f(s,-q0)/s^3>_{q0}

The theta rule here is an adaptive-by-construction composite Gauss rule with
a different segmentation from the audited one (log-clustered at both ends).
"""

from math import pi, log

import numpy as np
from numpy.polynomial.legendre import leggauss


def theta_rule(n_seg=40, order=32):
    # geometric clustering towards both endpoints, symmetric
    half = np.r_[0.0, np.geomspace(1e-5, pi / 2, n_seg)]
    edges = np.unique(np.r_[half, pi - half[::-1]])
    x, w = leggauss(order)
    a, b = edges[:-1], edges[1:]
    mid, h = (a + b) / 2, (b - a) / 2
    return (mid[:, None] + h[:, None] * x).ravel(), (h[:, None] * w).ravel()


def arc(q, th, wt):
    q = np.asarray(q, float)[..., None]
    r = 1 - q / 2
    e = np.exp(1j * th)
    s = q / 2 + r * e
    ds = 1j * r * e * wt            # ds = i r e^{i theta} d theta
    return s, ds / (1j * pi)        # weight for <.>


def mhv_pieces(s, t, gn, E, spectrum):
    """(soft, gr_remainder, matter) of the stripped one-loop MHV amplitude / (8 pi G s^4)."""
    s = np.asarray(s, complex)
    t = np.asarray(t, complex) + 0 * s
    u = -s - t
    Lt, Lu = np.log(-t), np.log(-u)
    X = Lt - Lu
    box = X ** 2 + pi ** 2
    P = t * u
    hard = ((4 * s ** 6 - 10 * P * s ** 4 + 8 * P ** 2 * s ** 2 - P ** 3) * box / s ** 8
            + (t - u) * (261 * s ** 4 - 235 * P * s ** 2 + 30 * P ** 2) * X / (30 * s ** 7)
            + (1682 * s ** 4 - 1425 * P * s ** 2 + 180 * P ** 2) / (180 * s ** 6))
    ls = np.log(-s / E ** 2)
    lt = Lt - 2 * log(E)
    lu = Lu - 2 * log(E)
    soft = 2 * (s * lt * lu + t * ls * lu + u * ls * lt) / (s * t * u)
    sc = ((t - u) * (s ** 4 + 5 * P * s ** 2 + 30 * P ** 2) * X / (30 * s ** 7)
          + (2 * s ** 4 + 15 * P * s ** 2 + 180 * P ** 2) / (180 * s ** 6) - P ** 3 * box / s ** 8)
    n1 = -(-(s ** 2 + 12 * P) / (24 * s ** 4) + P ** 2 * box / (2 * s ** 6)
           - (t - u) * (s ** 2 + 6 * P) * X / (12 * s ** 5))
    n4 = ((t - u) * s * X - P * box + s ** 2) / (2 * s ** 4)
    n6 = -box / (2 * s ** 2)
    ns, nw, nv, ng = spectrum
    matter = ns * sc / 2 + nw * (n1 - sc) + nv * (n4 - 4 * n1 + sc) + ng * (n6 - 6 * n4 + 9 * n1 - sc)
    f = gn / (2 * pi)
    return f * soft, f * hard, f * matter


SPECTRA = {"GR": (0, 0, 0, 0), "SM": (4, 45, 12, 0), "MSSM": (98, 61, 12, 0), "MSSM_SUGRA": (98, 61, 12, 1)}


def b3_reference_moments(phi, p, gn, E=0.01, spectrum="SM", q0=1e-4, n_seg=40, order=32):
    """Return dict piece -> 11-vector (phi @ B3(q), cf3, cf5)."""
    th, wt = theta_rule(n_seg, order)
    q = p * p
    s, w = arc(q, th, wt)                 # (P, T)
    sf, wf = arc(np.array(q0), th, wt)    # (T,)
    out = {}
    pieces = zip(mhv_pieces(s, -q[:, None], gn, E, SPECTRA[spectrum]),
                 mhv_pieces(sf, -q0, gn, E, SPECTRA[spectrum]))
    for name, (f, ff) in zip(("soft", "gr_remainder", "matter"), pieces):
        improve = np.real(np.sum(wf * ff / (sf * (sf - q[:, None])), axis=1))
        b3 = np.real(np.sum(w * f / s, axis=1)) - q * improve
        cf3 = np.real(np.sum(wf * ff / sf))
        cf5 = np.real(np.sum(wf * ff / sf ** 3))
        out[name] = np.r_[phi @ b3, cf3, cf5]
    return out
