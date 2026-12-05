"""A3b G1 (D33): exact elastic low-energy sides; tree n = 1 arc at infinity is nonzero (@helix #1767)."""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import g1_low_side as L  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)

NS = {"beta": L.beta, "s": L.s, "t": L.t}


def _expr(x):
    return sp.sympify(x, locals=NS)


def test_live_equals_serialized_and_values():
    with open(os.path.join(HERE, "results", "a3b_g1_low_side.json")) as f:
        stored = strict_json.load(f)
    live = L.build()
    assert stored == live
    r = live["sum_rules"]
    assert _expr(r["n0"]["low_side_small_arc"]) - 4 * L.beta ** 2 == 0
    assert sp.simplify(_expr(r["n1"]["low_side_small_arc"]) - 1 / L.t) == 0
    assert r["n0"]["tree_large_arc_beta0"] == "0" and r["n1"]["tree_large_arc_beta0"] == r["n1"]["low_side_small_arc"]


def test_mutation_wrong_beta2_pole_changes_n0(monkeypatch):
    monkeypatch.setattr(L, "F", L.F0 + L.beta ** 2 * 4 / (-L.s - L.t))  # pole at u instead of s_ab
    assert sp.simplify(_expr(L.build()["sum_rules"]["n0"]["low_side_small_arc"]) - 4 * L.beta ** 2) != 0
