"""Frozen tests of the state machine and its adversarial inputs."""
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import BLOCKED, DESIGN, FULL, INVALID, PART, classify  # noqa: E402


def fixture():
    row = dict(low_spin=1e-7, excited=1e-7, entangled=1e-7)
    return dict(schema="5", revision="4", track=DESIGN["track"],
                diamond=dict(local_derivation=True, exact_finite_variation=True,
                             microscopic_tidal_correction=True, independent_regulators=True),
                boost=dict(slab_dimension=480, hard_baseline=101300.0, scalar_floor=1.0,
                           constraint_defect=0.0, adjoint_defect=0.0, nontrivial=True,
                           faithful=row.copy(), tapered=row.copy(), factorized=row.copy()))


@pytest.mark.parametrize("mode,expected", [("full", FULL), ("partial", PART), ("blocked", BLOCKED)])
def test_valid_labels(mode, expected):
    doc = fixture()
    if mode != "full":
        doc["boost"]["faithful"]["excited"] = 1e-5
    if mode == "blocked":
        doc["diamond"] = dict.fromkeys(doc["diamond"], False)
        for field in ("factorized", "tapered"):
            doc["boost"][field]["entangled"] = 1.0
    assert classify(json.dumps(doc)) == expected


@pytest.mark.parametrize("section,key,value", [
    ("diamond", "local_derivation", 0), ("diamond", "exact_finite_variation", 0.0),
    ("diamond", "microscopic_tidal_correction", "true"), ("diamond", "independent_regulators", None),
    ("diamond", "unknown", False), ("diamond", "local_derivation", False),
    ("diamond", "exact_finite_variation", False), ("boost", "slab_dimension", 480.0),
    ("boost", "slab_dimension", False), ("boost", "hard_baseline", 100000.0),
    ("boost", "scalar_floor", True), ("boost", "scalar_floor", 1),
    ("boost", "constraint_defect", False), ("boost", "constraint_defect", 1e-11),
    ("boost", "adjoint_defect", 1e-9), ("boost", "nontrivial", 1),
    ("boost", "nontrivial", False), ("boost", "unknown", 0),
    ("boost", "faithful", {"low_spin": 1e-8, "excited": 1e-8, "entangled": 1e-8, "extra": 0}),
    ("boost", "faithful", {"low_spin": 1e-8, "excited": 1e-8}),
    ("boost", "faithful", {"low_spin": 1e-8, "excited": True, "entangled": 1e-8}),
    ("boost", "faithful", {"low_spin": 1e-8, "excited": -1e-8, "entangled": 1e-8}),
])
def test_bad_field(section, key, value):
    doc = fixture()
    doc[section][key] = value
    assert classify(json.dumps(doc)) == INVALID


@pytest.mark.parametrize("edit", [
    lambda s: s.replace('"revision": "4"', '"revision": "3"'),
    lambda s: s.replace('"schema": "5"', '"schema":"5","schema":"5"'),
    lambda s: s.replace('"schema": "5"', r'"schema":"5","\u0073chema":"5"'),
    lambda s: s.replace("101300.0", "NaN"), lambda s: s.replace("101300.0", "Infinity"),
    lambda s: s.replace("101300.0", "-Infinity"), lambda s: s.replace("101300.0", "1e999"),
    lambda s: s[:-1], lambda s: "[]", lambda s: s + "{}",
])
def test_invalid_wire_format(edit):
    assert classify(edit(json.dumps(fixture()))) == INVALID
