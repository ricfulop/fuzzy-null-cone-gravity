"""A3b G0b-pre: beta W F F in the engine; closed forms (cross-checked with @basalt #1369) and serialized scan."""
import hashlib
import json
import math
import sys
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


def test_minus1_minus3_flip_live():
    """Sixth channel (-1 <-> -3, @swift-pumice #1573): pure O(beta), |A1| = 2 s (-u), nonzero at t -> 0."""
    s, t, u = _mandelstam(P[0], P[1])
    a0, a1, a2 = _split((1, 2, -1, 2))
    assert (1 - 2, -1 - 2) == (-1, -3)
    assert abs(a0) < 1e-10 and abs(a2) < 1e-10
    assert abs(abs(a1) / (2 * s * -u) - 1) < 1e-12
    assert abs(abs(a1) / (2 * t * t) - 1) > 0.1  # mutation: the -1 <-> +1 form does not fit


def test_relabel_separates_gghh_like_helicity_states():
    """D29 (@swift-vertex #1629): helicity sums split the lambda_in = 0 gamma gamma -> h h states."""
    sys.path.insert(0, os.path.join(HERE, "a3b"))
    import relabel_g0b_pre as R
    live = R.build()
    with open(os.path.join(HERE, "results", "a3b_g0b_pre_labels.json")) as f:
        stored = json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert stored == live
    with open(os.path.join(HERE, "results", "a3b_g0b_pre.json"), "rb") as f:
        assert stored["source_sha256"] == hashlib.sha256(f.read()).hexdigest()
    zero = {tuple(r["helicity_sum_in_out"]): r["nonzero_A0_A1_A2"] for r in stored["rows"]
            if r["channel"] == "gghh" and r["lambda_in_out"] == [0, 0]}
    assert len(zero) == 4  # collapsed to one label (0, 0) before D29
    assert zero[(2, 4)] == zero[(-2, -4)] == [False, False, False]
    assert zero[(2, -4)] == zero[(-2, 4)] == [False, True, True]
