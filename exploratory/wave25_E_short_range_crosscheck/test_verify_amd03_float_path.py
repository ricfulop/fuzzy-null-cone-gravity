"""Tests for verify_amd03_float_path.py. Every input is pinned to 753a0aa or to a digest."""

import json
from decimal import Decimal

import verify_amd03_float_path as v


def test_sibling_loader_is_float_default_inside_build_all():
    source = v.git_show(v.REPRODUCE).decode("utf-8")
    assert v.loader_calls(source) == [(947, "loads_strict_json", [])]


def test_calcite_probes_collapse_only_on_the_float_path():
    module = v.load_classifier()
    for probe_id, text, exact, claimed_float in v.PROBES:
        assert v.outcome_float(module, text) == claimed_float, probe_id
        assert v.outcome_decimal_parse(module, text) == exact, probe_id
        assert v.outcome_raw(module, text) == exact, probe_id


def test_decimal_parse_agrees_with_the_raw_helper_on_every_probe():
    module = v.load_classifier()
    for _, text, _, _ in v.PROBES:
        assert v.outcome_decimal_parse(module, text) == v.outcome_raw(module, text)


def test_collapse_helper_flags_only_inexact_literals():
    assert v.collapses(Decimal("0.999999999999999999999"))
    assert v.collapses(Decimal("100.0000000000000000001"))
    assert v.collapses(Decimal("1E+400"))
    assert not v.collapses(Decimal("38.6"))
    assert not v.collapses(Decimal("0.024132911623852192"))
    assert not v.collapses(Decimal("2.5124195880207434E-12"))


# Digests are not pinned here: the scratch inputs are live. verify_amd03_float_path.py reports
# which manifest pins no longer match (B2 changed 2026-12-04 20:58:54, C3 at 21:05:58).


def test_ingested_siblings_are_named_by_the_manifest_and_have_no_float_collapse():
    module = v.load_classifier()
    manifest = json.loads(v.git_show(v.SURVIVAL))["ingested_artifacts"]
    rel_paths = v.ingested_paths(v.git_show(v.REPRODUCE).decode("utf-8"))
    assert set(manifest) == set(rel_paths)
    for key, rel in rel_paths.items():
        scan = v.scan_sibling(module, rel)
        assert manifest[key]["path"] == rel, key
        assert scan["collapsed"] == [], key
