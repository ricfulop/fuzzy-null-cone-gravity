"""A3b G0b machinery (D48): BCFW shift invariants, residue quadrature, stored graviton-pole factorization probe."""
import json
import os
import random

import mpmath as mp
import pytest

import contact_basis as CB
import g0b_bcfw as B
import g0b_kin as K

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_shift_keeps_momentum_conservation_and_s12():
    mp.mp.dps = 30
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(11)))
    z = mp.mpc("0.37", "-1.2")
    L, Lt = B.shift(lam, lt, 0, 1, z)
    tot = [sum(B.momentum(L[i], Lt[i])[m] for i in range(4)) for m in range(4)]
    assert max(abs(x) for x in tot) < mp.mpf(10) ** -25
    assert abs(B.sab(L, Lt, 0, 1) - B.sab(lam, lt, 0, 1)) < mp.mpf(10) ** -25
    assert abs(B.sab(L, Lt, 0, 2) - B.sab(lam, lt, 0, 2)) > 1  # mutation guard: s13 does move


def test_circle_residue_exact_on_simple_pole():
    mp.mp.dps = 30
    z0, c = mp.mpc(2, 1), mp.mpc("0.5", "-3")
    f = lambda z: c / (z - z0) + 7 * z ** 2 + 1 / (z - 10)  # noqa: E731
    assert abs(B.residue(f, z0, mp.mpf("1e-3"), N=8) - c) < mp.mpf(10) ** -25


def _nodup(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate JSON key in {keys}")
    return dict(pairs)


def test_dup_key_hook_refuses():
    with pytest.raises(ValueError, match="duplicate"):
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=_nodup)


def test_stored_probe():
    with open(os.path.join(HERE, "results", "a3b_g0b_bcfw_probe.json")) as f:
        d = json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)), object_pairs_hook=_nodup)
    assert d["pass_1e-20"] is True and mp.mpf(d["residue_times_minus8_over_cut_minus_1_abs"]) < mp.mpf(10) ** -20
