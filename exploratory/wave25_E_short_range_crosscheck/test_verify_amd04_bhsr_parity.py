"""Tests for verify_amd04_bhsr_parity.py. Every assertion is pinned to 8261930 or to the 7887dd4 blob."""

import copy
from decimal import Decimal

import verify_amd04_bhsr_parity as v


def _exact_gate(module):
    return module.loads_strict_json_decimal((v.ARTIFACTS / v.GATE_REL).read_bytes().decode("utf-8"))


def test_scratch_gate_is_the_7887dd4_blob():
    scratch = (v.ARTIFACTS / v.GATE_REL).read_bytes()
    blob = v.git_show(v.GATE_COMMIT, v.GATE_GIT)
    assert v.hashlib.sha256(scratch).hexdigest() == v.hashlib.sha256(blob).hexdigest()


def test_nine_of_nine_fixtures_pass_on_the_exact_decode():
    module = v.load_classifier()
    rows = v.run_fixtures(module, _exact_gate(module))
    assert len(rows) == v.EXPECTED_FIXTURES
    assert all(row["ok"] for row in rows), [row["id"] for row in rows if not row["ok"]]


def test_a_flipped_expectation_is_reported_as_a_failure():
    module = v.load_classifier()
    mutant = copy.deepcopy(_exact_gate(module))
    mutant["synthetic_reachability_fixtures"][0]["expected"]["overall_status"] = "OPEN"
    rows = v.run_fixtures(module, mutant)
    assert [row["ok"] for row in rows].count(False) == 1


def test_binary64_decode_gives_the_same_fixture_results():
    # Scope check: these fixtures sit far from every decision boundary, so they do not test precision.
    module = v.load_classifier()
    exact = v.run_fixtures(module, _exact_gate(module))
    float_gate = module.loads_strict_json((v.ARTIFACTS / v.GATE_REL).read_bytes().decode("utf-8"))
    binary64 = v.run_fixtures(module, float_gate)
    assert [(a["ok"], a["overall"], a["sub"]) for a in exact] == [
        (b["ok"], b["overall"], b["sub"]) for b in binary64
    ]


def test_pinned_constants_match_the_gate_exactly():
    module = v.load_classifier()
    total, bad = v.constant_mismatches(module, _exact_gate(module))
    assert total == 80
    assert bad == []


def test_exact_comparator_rejects_a_21_digit_perturbation_and_bool_for_int():
    assert v.exact_equal(Decimal("0.5"), 0.5)
    assert not v.exact_equal(Decimal("0.999999999999999999999"), 1.0)
    assert not v.exact_equal(True, 1)
