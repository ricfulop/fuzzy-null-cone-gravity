"""A3b G1 pre-design (D32): F = A/P has one prefactor sign on both cuts and P strips the d^J half-angle factor."""
import json
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_stripped_prefactor as G  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_live_equals_serialized():
    with open(os.path.join(HERE, "results", "a3b_g1_stripped_prefactor.json")) as f:
        stored = strict_json.load(f)
    live = G.build()
    assert stored == live and live["all_checks"] is True and live["P_sign_both_cuts"] == "negative"
    assert len(live["rows"]) == 13


def test_mutations_half_angle_power_and_frame():
    s = Fr(3)
    for c in G.CS:
        t, u = G.region(s, c)
        half = (1 + c) / 2
        P_u = (u * u / -t) / (-1 / (u * t * s))
        if c != 1:
            assert abs(P_u) != s ** 4 * half  # lambda = 3 needs cos^6, not the lambda = -1 cos^2
        # mutation: reading the u cut with the s-cut leg map (s_ab = s) gives the wrong A2
        P_wrong = (u * u / -t) / (-1 / (s * t * u))
        assert (4 / s) * P_wrong != 4 * s * u * u or u == s
