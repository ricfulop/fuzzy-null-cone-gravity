"""Tests for verify_amd04_intake.py. Every assertion is pinned to 8261930 or to a digest."""

import json
from decimal import Decimal

import verify_amd04_intake as v

# Digests are not pinned here: the scratch inputs are live. verify_amd04_intake.py reports which
# manifest pins no longer match (B2 changed 2026-12-04 20:58:54, C3 at 21:05:58).


def test_build_all_decode_calls_are_exact():
    source = v.git_show(v.REPRODUCE).decode("utf-8")
    calls = [c for c in v.decode_calls(v.REPRODUCE, source) if c[2] == "build_all"]
    assert calls and all(c[4] == "decimal" for c in calls)


def test_production_decode_gives_the_exact_outcome_on_every_probe():
    module = v.load_classifier()
    for probe_id, text, exact, _ in v.PROBES:
        assert v.outcome_production(module, text) == exact, probe_id
        assert v.outcome_raw(module, text) == exact, probe_id


def test_float_reference_still_collapses_so_the_loader_is_what_matters():
    module = v.load_classifier()
    for probe_id, text, _, float_reference in v.PROBES:
        assert v.outcome_float(module, text) == float_reference, probe_id


def test_intake_fails_closed_as_named():
    module = v.load_classifier()
    for case_id, text, expected in v.INTAKE:
        assert v.outcome_raw(module, text) == expected, case_id


def test_siblings_are_named_by_the_manifest_and_have_no_float_collapse():
    module = v.load_classifier()
    manifest = json.loads(v.git_show(v.SURVIVAL))["ingested_artifacts"]
    rel_paths = v.ingested_paths(v.git_show(v.REPRODUCE).decode("utf-8"))
    assert set(manifest) == set(rel_paths)
    for key, rel in rel_paths.items():
        scan = v.scan_sibling(module, rel)
        assert manifest[key]["path"] == rel, key
        assert scan["collapsed"] == [], key


def test_decode_checker_detects_a_float_decode_inside_build_all():
    # Mutation control: the AST check must tell a float decode from an exact one.
    float_src = "def build_all():\n    return loads_strict_json(text)\n"
    exact_src = "def build_all():\n    return loads_strict_json(text, parse_float=Decimal)\n"
    decimal_src = "def build_all():\n    return loads_strict_json_decimal(text)\n"
    assert [c[4] for c in v.decode_calls("x.py", float_src)] == ["float"]
    assert [c[4] for c in v.decode_calls("x.py", exact_src)] == ["decimal"]
    assert [c[4] for c in v.decode_calls("x.py", decimal_src)] == ["decimal"]


def test_collapse_helper_flags_the_calcite_inputs_only():
    assert v.collapses(Decimal("0.999999999999999999999"))
    assert v.collapses(Decimal("100.0000000000000000001"))
    assert not v.collapses(Decimal("38.6"))
    assert not v.collapses(Decimal("1"))
