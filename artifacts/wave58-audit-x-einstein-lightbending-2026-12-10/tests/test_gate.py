"""Preregistered live mutations of serialized evidence."""
from copy import deepcopy
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import DESIGN, check_imports, classify


def fixture():
    metrics = {name: float((lo + hi) / 2) for name, (lo, hi) in DESIGN["ranges"].items()}
    metrics["born_channels"] = 12
    counts = {**DESIGN["target"], **DESIGN["minima"], "target_mutations": 26, "new_mutations": 24}
    return {
        "schema_version": 1, "baseline": DESIGN["baseline"], "metrics": metrics, "counts": counts,
        "flags": dict.fromkeys(("target_replay", "target_mirror", "scope_flags_accurate",
                               "regulators_distinct", "massless_feeds_dispersion"), True)
        | {"target_proof_semantic_gap": False},
        "stress": {"bare_projected": 0, "one_sided": 0, "two_sided": -1,
                   "positive_generator_shift": 0},
        "budget": DESIGN["budget"].copy(), "evidence_sha256": "a" * 64,
        "tamper": [{"case": f"test_{i}", "accepted": False} for i in range(counts["tamper_cases"])],
    }


def encoded(data):
    return json.dumps(data, sort_keys=True)


def test_controls():
    assert classify(encoded(fixture()))["verdict"] == "CONFIRMED"
    data = fixture()
    data["flags"]["massless_feeds_dispersion"] = False
    assert classify(encoded(data))["verdict"] == "AMENDED"
    data["metrics"]["forward_error"] = 0.1
    assert classify(encoded(data))["verdict"] == "REFUTED"


@pytest.mark.parametrize("section,key,value", [
    (None, "schema_version", True), (None, "baseline", ""), (None, "extra", 0),
    (None, "metrics", []), (None, "counts", None), (None, "flags", False),
    (None, "stress", 0), (None, "budget", {}), (None, "tamper", {}),
    (None, "evidence_sha256", "z" * 64), (None, "evidence_sha256", 7),
    ("metrics", "born_channels", 12.0), ("metrics", "symmetry", -1),
    ("metrics", "forward_error", float("nan")), ("metrics", "forward_error", float("inf")),
    ("metrics", "ward_error", "-1"), ("metrics", "klt_error", False),
    ("metrics", "soft_error", -1e-20), ("metrics", "cross_error", float("-inf")),
    ("metrics", "ref_error", {"nested": 0}), ("counts", "lean", True),
    ("counts", "tamper_cases", 26), ("counts", "new_mutations", 25),
    ("counts", "target_mutations", 27), ("counts", "ews_cases", -1),
    ("flags", "target_replay", 1), ("flags", "scope_flags_accurate", "true"),
    ("stress", "two_sided", None), ("stress", "one_sided", False),
    ("budget", "paid_api", True), ("budget", "spark", 1),
])
def test_invalid_tamper(section, key, value):
    data = deepcopy(fixture())
    (data if section is None else data[section])[key] = value
    assert classify(encoded(data))["reason"] == "invalid evidence"


@pytest.mark.parametrize("transform", [
    lambda raw: raw.replace('"schema_version": 1', '"schema_version":1,"schema_version":1'),
    lambda raw: raw.replace('"symmetry": 0.0', '"symmetry":1e-501'),
    lambda raw: raw.replace('"symmetry": 0.0', '"symmetry":1e501'),
    lambda raw: raw.replace('"test_1"', '"test_0"'),
    lambda raw: raw.replace('"accepted": false', '"accepted": 0'),
    lambda raw: raw[:-1],
])
def test_raw_tamper(transform):
    raw = encoded(fixture())
    mutated = transform(raw)
    assert mutated != raw
    assert classify(mutated)["reason"] == "invalid evidence"


def test_import_boundary(tmp_path):
    check_imports()
    solver = tmp_path / "kernel.py"
    for source in ("import reproduce", "from pillar_l2 import run_l2", "__import__('reproduce')"):
        solver.write_text(source)
        with pytest.raises(ValueError):
            check_imports(tmp_path)
