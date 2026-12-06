"""Probe 2 (float cross-check): the full universal dressing -(1/2pi) P sum_x x (log(-x) - ell)^2
on C1 at two IR scales, split as A + ell B.  It uses neither the S1/S2 decomposition nor the
closed form; numpy Gauss-Legendre in theta (upper half-circle) and v (signed weight)."""
import argparse
import math

import numpy as np

import common as c
import dressed_exact as dx

POLYS = {"X2": dx.X2, "XY": dx.CONTACTS["h_xy"], "X3": dx.CONTACTS["h_x3"],
         "Y2": dx.CONTACTS["h_y2"], "X2Y": dx.CONTACTS["h_x2y"], "X4": dx.CONTACTS["h_x4"],
         "XY2": dx.CONTACTS["h_xy2"], "Y": dx.Y}


def gl(lo, hi, panels, order):
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(lo, hi, panels + 1)
    mid, half = (edges[:-1] + edges[1:]) / 2, (edges[1:] - edges[:-1]) / 2
    return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()


def column(poly, ell, order=24):
    d, coeffs = poly
    th, wth = gl(0.0, math.pi, 16, order)
    v, wv = gl(0.0, 1.0, 8, order)
    wc, low = c.weight_poly_v()
    wpoly = sum(float(ck) * v ** (low + k) for k, ck in enumerate(wc))
    q = float(c.A_MIN) + float(c.B_C1 - c.A_MIN) * v
    r, cc = 1 - q / 2, q / 2
    z = r[:, None] * np.exp(1j * th)[None, :]
    s, u, t = cc[:, None] + z, cc[:, None] - z, -q[:, None] + 0 * z
    logs = {"s": np.log(-1j * s) - 1j * math.pi / 2, "t": np.log(-t + 0j), "u": np.log(1j * u) + 1j * math.pi / 2}
    total = sum(x * (logs[k] - ell) ** 2 for k, x in (("s", s), ("t", t), ("u", u)))
    pz = sum(float(cm) * q[:, None] ** (d - m) * z ** m for m, cm in coeffs.items())
    integrand = -(1 / (2 * math.pi)) * pz * total / z ** 6
    inner = np.real(integrand @ wth) / math.pi
    return float(np.dot(wpoly * inner, wv))


def main():
    e1, e2 = float(c.ELL_WINDOW[0]), float(c.ELL_WINDOW[1])
    out = {}
    for name, poly in POLYS.items():
        v1, v2 = column(poly, e1), column(poly, e2)
        b = (v1 - v2) / (e1 - e2)
        out[name] = {"A": v1 - e1 * b, "B": b}
    return {"ells": [e1, e2], "order": 24, "panels_theta": 16, "panels_v": 8, "split": out}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    c.wait_load()
    res = main()
    if args.write:
        c.write_json("results/dressed_float.json", res)
    else:
        print(c.dumps(res), end="")
