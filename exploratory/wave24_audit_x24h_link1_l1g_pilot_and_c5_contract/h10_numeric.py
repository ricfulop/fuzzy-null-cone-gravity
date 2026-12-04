"""H10 cost probe (numerical, float): how loose may a rigorous hard-arc bound be?

Own implementation of the finite part of BKZ (F35) (coefficients read through
alphaXiv) on the gap arc z = q/2 + (1 - q/2) e^{i theta}, s_B = -q, t_B = z,
u_B = q - z, kernel z^-3 (R1, R2) or z^-5 (R3, R4), Beta(3,3) smearing in q on
[1/2500, 1/4] or [1/2500, 1/16].  Returns, per row, the signed integral and the
triangle-inequality integral of |integrand|: a rigorous per-arc magnitude
enclosure (interval evaluation on sub-arcs) converges to the latter, so the
latter decides whether such a cheap enclosure can certify a piece.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss


P6 = (4, 14, 28, 35, 28, 14, 4)
P4A = (261, 809, 1126, 809, 261)
P4B = (1682, 5303, 7422, 5303, 1682)
UPPER = (1 / 4, 1 / 16, 1 / 4, 1 / 16)
KERNEL = (3, 3, 5, 5)


def homogeneous(coeffs, s, u):
    n = len(coeffs) - 1
    return sum(c * s ** (n - i) * u ** i for i, c in enumerate(coeffs))


def integrand(q, theta, power):
    z = q / 2 + (1 - q / 2) * np.exp(1j * theta)
    s, t, u = -q + 0j, z, q - z
    d = np.log(q) - np.log(-u)
    bracket = (homogeneous(P6, s, u) / t ** 8 * (d * d + np.pi ** 2)
               + (s - u) * homogeneous(P4A, s, u) / (30 * t ** 7) * d
               + homogeneous(P4B, s, u) / (180 * t ** 6))
    # (1/2 pi i) dz = (1/2 pi) (1 - q/2) e^{i theta} d theta on the circle
    jac = (1 - q / 2) * np.exp(1j * theta)
    return bracket / (2 * np.pi) * jac / z ** power


def row_integrals(row, q_nodes=64, theta_nodes=256):
    a, b = 1 / 2500, UPPER[row]
    xq, wq = leggauss(q_nodes)
    xt, wt = leggauss(theta_nodes)
    # split q at small values where the bump is flat but logs vary
    edges = np.array([0, .001, .01, .05, .2, .5, 1])
    signed, absolute = 0.0, 0.0
    theta = np.pi * (xt + 1) / 2
    wtheta = wt * np.pi / 2
    for lo, hi in zip(edges[:-1], edges[1:]):
        x = lo + (hi - lo) * (xq + 1) / 2
        wx = wq * (hi - lo) / 2 * 30 * x ** 2 * (1 - x) ** 2
        q = a + (b - a) * x
        values = integrand(q[:, None], theta[None, :], KERNEL[row])
        # upper half arc; the lower half is the complex conjugate (real-analytic integrand)
        signed += float(np.sum(wx[:, None] * wtheta[None, :] * values.real)) / np.pi
        absolute += float(np.sum(wx[:, None] * wtheta[None, :] * np.abs(values))) / np.pi
    return signed, absolute


def run():
    out = []
    for row in range(4):
        coarse = row_integrals(row, 48, 192)
        fine = row_integrals(row, 64, 256)
        out.append({'row': f'R{row + 1}', 'signed': fine[0], 'abs_integral': fine[1],
                    'signed_change_48_to_64': abs(fine[0] - coarse[0]),
                    'abs_change_48_to_64': abs(fine[1] - coarse[1])})
    return out


if __name__ == '__main__':
    import json
    print(json.dumps(run(), indent=1))
