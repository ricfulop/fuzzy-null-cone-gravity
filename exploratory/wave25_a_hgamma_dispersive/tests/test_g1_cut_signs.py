"""A3b G1 (D34): cut orientation, elastic sum-rule signs, flip-channel Regge-safe content."""
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_cut_signs as G  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_live_equals_serialized_and_findings():
    with open(os.path.join(HERE, "results", "a3b_g1_cut_signs.json")) as f:
        stored = strict_json.load(f)
    live = G.build()
    assert stored == live
    assert all(live["toy_cut_formula_checks"].values())
    assert live["elastic"]["n1"]["u_cut_weight_sign_large_u"] == "positive"
    assert live["elastic"]["n0"]["u_cut_weight_sign_large_u"] == "negative"
    odd = live["flip_regge_safe"]["(2s+t)/(su)^2"]
    assert odd["crossing_parity"] == -1 and odd["cut_weight_signs_s_u"] == [1, 1]  # @helix #1814, D36
    assert live["flip_regge_safe"]["1/(su)^2"]["crossing_parity"] == 1
    assert live["flip_regge_safe"]["1/(su)^2"]["cut_weight_signs_s_u"] == [1, -1]
    for k, v in live["flip_regge_safe"].items():
        assert v["constant_part_low_side"] == "0"
        assert "c1" not in v["low_side"] and "beta/" not in v["low_side"].replace("beta**2", "")


def test_mutation_wrong_u_cut_orientation_fails(monkeypatch):
    monkeypatch.setattr(G, "U_SIGN", +1)
    assert not G.toy_check(G.s)
