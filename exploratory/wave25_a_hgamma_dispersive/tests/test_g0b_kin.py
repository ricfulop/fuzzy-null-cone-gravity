"""A3b G0b (D46): the mp engine on exact complex spinor kinematics equals the kit up to the constant -1/8."""
import random

import mpmath as mp

import compton_feynman_mp as M
import contact_basis as CB
import g0b_kin as K
import treekit as T


def test_complex_kinematics_engine_over_kit_constant():
    E, _ = M.build()
    old = mp.mp.dps
    try:
        mp.mp.dps = 40
        lam, lt = CB.kinematics(random.Random(7))
        sp, hels = ("g", "h", "g", "h"), (-1, -2, 1, 2)
        a = E.amplitude_ext(K.externals(sp, hels, lam, lt, K.default_refs(lam, lt)))
        k = T.amp4(list(sp), list(hels), *K.spinors_mp(lam, lt))
        assert abs(a / k + mp.mpf(1) / 8) < mp.mpf(10) ** -30  # (1/sqrt 2)^6 normalization; ~6 digits lost to cancellation
        wrong = E.amplitude_ext(K.externals(sp, (-1, -2, 1, -2), lam, lt, K.default_refs(lam, lt)))
        assert abs(wrong / k + mp.mpf(1) / 8) > mp.mpf(10) ** -3  # mutation: a flipped graviton helicity differs
    finally:
        mp.mp.dps = old
