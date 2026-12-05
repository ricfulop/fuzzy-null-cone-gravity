"""A3b G1 (D40): exact spinor check of the D38 prefactor column."""
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_prefactor_check as G  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_live_equals_serialized():
    with open(os.path.join(HERE, "results", "a3b_g1_prefactor_check.json")) as f:
        stored = strict_json.load(f)
    live = G.build()
    assert stored == live and live["all_pass"] is True and len(live["classes"]) == 6


def test_mutations_fail(monkeypatch):
    cl = dict(G.CLASSES)
    hel, brs, target = cl["flip_-1_-3"]
    cl["flip_-1_-3"] = (hel, [b if b[:3] != ("s", 4, 1) else ("s", 4, 1, 1) for b in brs], target)  # wrong weight
    cl["elastic_3"] = (cl["elastic_3"][0], cl["elastic_3"][1], lambda s, t, u: (s ** 3 * u) ** 2)  # el -1 modulus
    monkeypatch.setattr(G, "CLASSES", cl)
    d = G.build()
    assert d["classes"]["flip_-1_-3"]["weights_match"] is False
    assert d["classes"]["elastic_3"]["constant_sign"] is False and d["all_pass"] is False
