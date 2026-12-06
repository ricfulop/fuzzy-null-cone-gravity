"""A3b G1 grade (D41): computed from the frozen pass rule; every evidence key is load-bearing."""
import copy
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "a3b"))
import run_g1 as G  # noqa: E402
import strict_json  # noqa: E402  (src on sys.path via conftest)


def test_serialized_equals_live_and_pass():
    with open(os.path.join(HERE, "results", "a3b_g1.json")) as f:
        stored = strict_json.load(f)
    ev = G.evidence()
    assert stored["evidence"] == ev and stored["G1_grade"] == G.grade_from(ev) == "PASS"
    assert ev["zero_transfer_beta_part_at_t0"] == "4*a*beta**2"
    # @xenon #3122 G1-m1: only the off-diagonal flip_-1_+1 kernel keeps a t-pole at t -> 0; elastic kernels strip exactly
    assert ev["kernel_t_pole_classes_at_t0"] == ["flip_-1_+1"] and ev["elastic_kernels_strip_exactly"] is True


def test_every_key_tamper_fails():
    ev = G.evidence()
    for k in ("low_side_exact", "kernels_regular_all_classes", "prefactors_verified", "psd_by_construction_control",
              "zero_transfer_beta_part_nonzero", "cut_weights_positive_inside_window", "forward_offdiagonal_kernels_vanish",
              "elastic_kernels_strip_exactly"):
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
