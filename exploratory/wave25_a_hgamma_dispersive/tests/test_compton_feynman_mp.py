"""A3b G0b prep (D42): multiprecision engine derived from the float engine by declared substitutions only."""
import mpmath as mp
import numpy as np
import pytest

import compton_feynman as C
import compton_feynman_mp as M


def _items(mod, f):
    a, b = (f("0.4"), f("0.3")), (f("1.1"), f("0.2"))
    k1, k2 = mod.mom(f("1"), *a), mod.mom(f("1"), *b)
    return [("g", k1, mod.pol_vec(*a, 1)), ("g", -k2, np.conj(mod.pol_vec(*b, 1))), ("h", k2 - k1, np.eye(4))]


def test_mp_vertex_matches_float_and_carries_digits():
    E, text = M.build()
    assert "dtype=complex" not in text and "math." not in text and "np.linalg.solve" not in text
    old = mp.mp.dps
    try:
        mp.mp.dps = 40
        vm = E.vertex(_items(E, mp.mpf))
        mp.mp.dps = 60
        vm60 = E.vertex(_items(E, mp.mpf))
    finally:
        mp.mp.dps = old
    vf = C.vertex(_items(C, float))
    assert abs(complex(vm) - vf) < 1e-13
    assert abs(vm60 - vm) < mp.mpf(10) ** -35  # consistency only; cannot detect a binary64 leak (@helix #1982)


def _vertex_theta(E, th):
    f = mp.mpf
    a, b = (th, f("0.3")), (f("1.1"), f("0.2"))
    k1, k2 = E.mom(f(1), *a), E.mom(f(1), *b)
    return E.vertex([("g", k1, E.pol_vec(*a, 1)), ("g", -k2, np.conj(E.pol_vec(*b, 1))), ("h", k2 - k1, np.eye(4))])


def test_no_binary64_leak_tiny_perturbation():
    """@helix #1982: a 1e-30 shift at dps 60 must move the vertex by delta * derivative; a float leak gives 0."""
    E, _ = M.build()
    old = mp.mp.dps
    try:
        mp.mp.dps = 60
        th, d, h = mp.mpf("0.4"), mp.mpf(10) ** -30, mp.mpf(10) ** -15
        v0 = _vertex_theta(E, th)
        dv = _vertex_theta(E, th + d) - v0
        deriv = (_vertex_theta(E, th + h) - _vertex_theta(E, th - h)) / (2 * h)
        assert dv != 0
        assert abs(dv / (d * deriv) - 1) < mp.mpf(10) ** -20
    finally:
        mp.mp.dps = old


def test_missing_anchor_is_refused(monkeypatch):
    monkeypatch.setattr(M, "SUBS", M.SUBS + [("this text is not in the engine", "x")])
    with pytest.raises(ValueError):
        M.build()


def test_fast_path_elastic_closed_form_30_digits():
    E, _ = M.build()
    old = mp.mp.dps
    try:
        mp.mp.dps = 30
        en, th = mp.mpf("0.7"), mp.mpf("1.2")
        a = E.amplitude(en, th, mp.mpf(0), ("g", "h", "g", "h"), (1, 2, 1, 2))
        s, t = 4 * en ** 2, -2 * en ** 2 * (1 - mp.cos(th))
        assert abs(a - s * s / -t) < mp.mpf(10) ** -27
    finally:
        mp.mp.dps = old


def test_sparse_nilmul_matches_dense():
    E, _ = M.build()
    E.set_nb(3)
    a = np.array([mp.mpf(k + 1) * (1 if k % 3 else 0) for k in range(8)], dtype=object)
    b = np.array([mp.mpc(k, 1 - k) for k in range(8)], dtype=object)
    dense = np.einsum("i,j,ijk->k", a, b, E.S)
    assert all(abs(x - y) == 0 for x, y in zip(E.nilmul(a, b), dense))
    A = np.array([[a, b], [b, a]], dtype=object)
    assert all(abs(x - y) == 0 for x, y in zip(E.nm("ab,bc->ac", A, A).ravel(),
                                                np.einsum("abX,bcY,XYZ->acZ", A, A, E.S).ravel()))


def test_leak_detector_catches_a_float_cast():
    """Mutation: casting theta to binary64 inside the momentum makes the 1e-30 response vanish or go wrong."""
    E, _ = M.build()
    real_mom = E.mom
    E.mom = lambda en, th, ph: real_mom(en, mp.mpf(float(th)), ph)
    old = mp.mp.dps
    try:
        mp.mp.dps = 60
        th, d, h = mp.mpf("0.4"), mp.mpf(10) ** -30, mp.mpf(10) ** -15
        dv = _vertex_theta(E, th + d) - _vertex_theta(E, th)
        deriv = (_vertex_theta(E, th + h) - _vertex_theta(E, th - h)) / (2 * h)
        assert dv == 0 or abs(dv / (d * deriv) - 1) > mp.mpf(10) ** -20
    finally:
        mp.mp.dps = old
        E.mom = real_mom
