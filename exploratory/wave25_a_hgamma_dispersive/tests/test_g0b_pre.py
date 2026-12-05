"""A3b G0b-pre: beta W F F in the engine; closed forms (cross-checked with @basalt #1369) and serialized scan."""
import json
import math
import os

import pytest

import compton_feynman as C

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = (0.7, 2.0, 1.3)
SP = ("g", "h", "g", "h")


def _mandelstam(E, th):
    return 4 * E * E, -2 * E * E * (1 - math.cos(th)), -2 * E * E * (1 + math.cos(th))


def _split(lam, beta_sign=1.0):
    a = {}
    try:
        for b in (0.0, 1.0, -1.0):
            C.BETA = beta_sign * b
            a[b] = C.amplitude(*P, SP, lam)
    finally:
        C.BETA = 0.0
    return a[0.0], (a[1.0] - a[-1.0]) / 2, (a[1.0] + a[-1.0]) / 2 - a[0.0]


def test_elastic_closed_form_live():
    s, t, u = _mandelstam(P[0], P[1])
    a0, a1, a2 = _split((1, 2, 1, 2))
    assert abs(abs(a0) / (s * s / -t) - 1) < 1e-12
    assert abs(a1) < 1e-10
    assert abs(a2 / a0 - (-4 * t * u)) < 1e-12 * abs(4 * t * u)


def test_flip_closed_form_live_and_sign_mutation():
    s, t, u = _mandelstam(P[0], P[1])
    a0, a1, a2 = _split((1, 2, -1, -2))
    assert abs(a0) < 1e-10 and abs(abs(a1) / (2 * t * t) - 1) < 1e-12
    ratio = 2 * (s * s + u * u) / t
    assert abs(a2 / a1 - ratio) < 1e-12 * abs(ratio)
    _, m1, m2 = _split((1, 2, -1, -2), beta_sign=-1.0)  # wrong beta sign flips A1, keeps A2
    assert abs(m2 / m1 + ratio) < 1e-12 * abs(ratio)


def test_serialized_scan():
    with open(os.path.join(HERE, "results", "a3b_g0b_pre.json")) as f:
        d = json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert len(d["rows"]) == 32  # 16 helicity configs x 2 channels
    assert d["gauge_xi_3p7_max_rel_err_A1_A2"] < 1e-12 and d["quadratic_in_beta_max_rel_residual"] < 1e-12
    lin = {tuple(x) for x in d["linear_beta_lambda_pairs"]["ghgh"]}
    quad = {tuple(x) for x in d["quadratic_beta_lambda_pairs"]["ghgh"]}
    assert lin == {(-1, 1), (1, -1), (-1, -3), (-3, -1), (1, 3), (3, 1)}
    assert quad == {(-1, -1), (1, 1), (3, 3), (-3, -3), (-1, 1), (1, -1)}
    assert not any(p in lin for p in ((-1, -1), (3, 3), (-1, 3), (3, -3)))
