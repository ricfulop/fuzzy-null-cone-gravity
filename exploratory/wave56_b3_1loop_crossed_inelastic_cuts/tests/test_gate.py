import json
import math

import pytest

from verdict import ANCHORS, BLOCKS, CLOSED, INVALID, OBSTRUCTED, PARTIAL, classify


def evidence():
    anchors = [dict(alpha=a, mass=m, impact=b, tree_drift=0, toy_delay=-1, physical=dict(
        drift=0, delay=1, delay_low=1, delay_high=1, norm=1, elastic_delay=1,
        elastic_norm=1, origin="other")) for a, m, b in sorted(ANCHORS)]
    blocks = [dict(alpha=a, sector=sector, two_j=j, tree_min=0, control_deficit=0, physical=dict(
        gram_error=0, optical_error=0, minimum_flux=0, norm=1)) for a, sector, j in sorted(BLOCKS)]
    return dict(anchors=anchors, blocks=blocks, triangle={"coefficient": 15 * math.pi / 4},
                proofs=dict(theorems=24, axioms=0, mutations_killed=24, pins=3, tamper_kills=21),
                prerequisites=dict(cuts=True, crossing=True, subtractions=True, iteration=True,
                                   inelastic=True, triangle_extractor=True))


BAD = [
    (("proofs", "axioms"), False), (("proofs", "pins"), -3), (("proofs", "tamper_kills"), 21.0),
    (("proofs", "other"), 1), (("anchors", 0, "alpha"), True), (("anchors", 0, "impact"), 1.0),
    (("anchors", 0, "tree_drift"), 1j), (("anchors", 0, "mass"), 0.25),
    (("anchors", 0, "physical", "drift"), "1e-20"), (("anchors", 0, "physical", "drift"), -1),
    (("anchors", 0, "physical", "delay"), math.inf), (("anchors", 0, "physical", "delay"), math.nan),
    (("anchors", 0, "physical", "delay_high"), -1), (("anchors", 0, "physical", "norm"), -1),
    (("anchors", 0, "physical", "elastic_norm"), False), (("anchors", 0, "physical", "origin"), "bump"),
    (("blocks", 0, "two_j"), False), (("blocks", 0, "tree_min"), "-1"),
    (("blocks", 0, "physical", "gram_error"), -1), (("blocks", 0, "physical", "unknown"), 0),
    (("triangle", "coefficient"), True), (("triangle", "ratio"), 1),
    (("prerequisites", "crossing"), 1), (("anchors", 0, "unknown"), 0),
]


@pytest.mark.parametrize(("path", "value"), BAD)
def test_reject_tampering(path, value):
    doc = evidence()
    row = doc
    for key in path[:-1]:
        row = row[key]
    row[path[-1]] = value
    assert classify(json.dumps(doc, default=str))["verdict"] == INVALID


@pytest.mark.parametrize("bad", [
    '{"proofs":{"pins":3,"pins":3}}', '{"value":1e999}', '{"value":Infinity}', '[1]', 'not json',
])
def test_reject_malformed_serialization(bad):
    assert "error" in classify(bad)


def test_reject_duplicate_anchor():
    doc = evidence()
    doc["anchors"][0] = doc["anchors"][1]
    assert "error" in classify(json.dumps(doc))


def test_three_verdict_tiers_and_dynamic_tree_flag():
    doc = evidence()
    assert classify(json.dumps(doc))["verdict"] == CLOSED
    doc["anchors"][0]["physical"].update(delay=-1, delay_low=-1, delay_high=-1, origin="strong")
    assert classify(json.dumps(doc))["verdict"] == PARTIAL
    doc["blocks"][0]["tree_min"] = -1
    result = classify(json.dumps(doc))
    assert result["verdict"] == OBSTRUCTED
    assert result["certified_tree_order_optical_obstruction"] is True


def test_null_physics_fails_closed():
    doc = evidence()
    for row in doc["anchors"]:
        row["physical"] = None
    assert classify(json.dumps(doc))["verdict"] == INVALID
