"""A3b frozen gate: strict JSON, required fields, verdict reachability and single-grade mutations."""
import itertools
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import verdict as V  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)

GATE = os.path.join(HERE, "a3b", "design_gate.json")


def _strict(path):
    with open(path) as f:
        return strict_json.load(f)


def test_gate_strict_and_complete():
    g = _strict(GATE)
    assert g["frozen"] is True and g["base_commit"] == "7cf6eea"
    assert set(g["gates"]) == {"G0_exact_low_energy", "G1_sum_rule", "G2_functional", "G3_sm_positive_control"}
    assert all("pass_rule" in v for v in g["gates"].values())
    assert g["budget"]["remote_spend_usd"] == 0 and "local" in g["budget"]["backend"]
    assert "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc" in g["inputs_frozen"]["beta_value"]


def test_pinned_handoff_hash_matches_disk():
    import hashlib
    with open(os.path.join(HERE, "results", "beta_g2_handoff.json"), "rb") as f:
        assert hashlib.sha256(f.read()).hexdigest() == "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc"


def test_every_verdict_reachable():
    seen = {V.verdict(*c) for c in itertools.product(sorted(V.GRADES), repeat=4)}
    assert seen == set(V.VERDICTS)


def test_single_grade_mutations_flip_pass():
    base = ("PASS", "PASS", "PASS", "PASS")
    assert V.verdict(*base) == "A3B-PASS"
    for i in range(4):
        for g in sorted(V.GRADES - {"PASS"}):
            mut = list(base)
            mut[i] = g
            assert V.verdict(*mut) != "A3B-PASS"


def test_unknown_grade_rejected():
    with pytest.raises(ValueError):
        V.verdict("PASS", "PASS", "PASS", "pass")
