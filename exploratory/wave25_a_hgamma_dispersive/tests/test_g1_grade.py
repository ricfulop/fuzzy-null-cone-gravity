"""A3b G1 grade (D41): computed from the frozen pass rule; every evidence key is load-bearing."""
import copy
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import run_g1 as G  # noqa: E402


def test_serialized_equals_live_and_pass():
    with open(os.path.join(HERE, "results", "a3b_g1.json")) as f:
        stored = json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)), object_pairs_hook=G._no_dup)
    ev = G.evidence()
    assert stored["evidence"] == ev and stored["G1_grade"] == G.grade_from(ev) == "PASS"
    assert ev["zero_transfer_beta_part_at_t0"] == "4*a*beta**2"


def test_every_key_tamper_fails():
    ev = G.evidence()
    for k in ("low_side_exact", "kernels_regular_all_classes", "prefactors_verified", "psd_by_construction_control",
              "zero_transfer_beta_part_nonzero", "cut_weights_positive_inside_window", "forward_offdiagonal_kernels_vanish"):
        for bad in (False, "true", 1, None):
            e = copy.deepcopy(ev)
            e[k] = bad
            assert G.grade_from(e) == "FAIL", (k, bad)
        e = copy.deepcopy(ev)
        del e[k]
        assert G.grade_from(e) == "FAIL", k


def test_strict_loader_rejects_duplicates():
    import pytest
    with pytest.raises(ValueError):
        G._no_dup([("x", 1), ("x", 2)])
