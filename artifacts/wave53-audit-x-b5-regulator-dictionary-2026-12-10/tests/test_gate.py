from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import classify


@pytest.mark.parametrize(
    ("changes", "answer"),
    [
        ({}, "VERIFIED"),
        ({"material_amendments": ["coverage gap"]}, "AMENDED"),
        ({"central_failures": ["exact contradiction"]}, "REFUTED"),
        ({"central_failures": ["contradiction"], "material_amendments": ["gap"]}, "REFUTED"),
        ({"custody": False, "central_failures": ["contradiction"]}, "INVALID"),
        ({"controls": 1}, "INVALID"),
        ({"probes": {"A": True, "B": True, "C": True}}, "INVALID"),
        ({"probes": dict(A=True, B=True, C=True, D=False)}, "INVALID"),
        ({"material_amendments": "gap"}, "INVALID"),
        ({"central_failures": [" "]}, "INVALID"),
    ],
)
def test_classification(changes, answer):
    evidence = dict(
        custody=True,
        controls=True,
        probes=dict(A=True, B=True, C=True, D=True),
        central_failures=[],
        material_amendments=[],
    )
    assert classify(evidence | changes) == answer
