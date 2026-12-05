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
    assert abs(vm60 - vm) < mp.mpf(10) ** -35  # precision is real, not float-limited


def test_missing_anchor_is_refused(monkeypatch):
    monkeypatch.setattr(M, "SUBS", M.SUBS + [("this text is not in the engine", "x")])
    with pytest.raises(ValueError):
        M.build()
