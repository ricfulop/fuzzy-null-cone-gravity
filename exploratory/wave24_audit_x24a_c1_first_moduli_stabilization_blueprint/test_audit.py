import copy
import json
import re
from collections import Counter

import pytest

from reproduce import GATES, ROOT, SEVERITIES, build, candidate_verdict, load_json, pilot_verdict, table


@pytest.fixture(scope="session", autouse=True)
def clear_python_cache():
    yield
    for cache in ROOT.rglob("__pycache__"):
        for path in cache.glob("*.pyc"):
            path.unlink()
        if not list(cache.iterdir()):
            cache.rmdir()
    for path in ROOT.rglob("*.pyc"):
        path.unlink()


def strict_equal(left, right):
    return json.dumps(left, sort_keys=True, allow_nan=False) == json.dumps(right, sort_keys=True, allow_nan=False)


def field_paths(value):
    if isinstance(value, dict):
        for key, child in value.items():
            yield (key,)
            for rest in field_paths(child):
                yield (key, *rest)
    if isinstance(value, list):
        for index, child in enumerate(value):
            yield (index,)
            for rest in field_paths(child):
                yield (index, *rest)


HANDOFF = ROOT / "wave24_handoff.json"


@pytest.mark.parametrize("path", list(field_paths(load_json(HANDOFF))),
                         ids=lambda path: "/".join(map(str, path)))
def test_every_serialized_field_has_mutation_coverage(path):
    expected = build()
    actual = copy.deepcopy(load_json(HANDOFF))
    assert strict_equal(actual, expected)
    slot = actual
    for key in path[:-1]:
        slot = slot[key]
    slot[path[-1]] = "__mutated_field__"
    assert not strict_equal(actual, expected)


def test_erratum_51_grade_flip_and_all_verdict_classes():
    grade = dict.fromkeys(GATES, "PASS")
    assert candidate_verdict(grade) == "GO"
    grade["G4"] = "OPEN"
    assert candidate_verdict(grade) == "HOLD"
    grade["G4"] = "FAIL"
    assert candidate_verdict(grade) == "NO-GO (scoped)"
    aule = load_json(ROOT / "track_grades.json")["K2"]
    assert candidate_verdict(aule) == "NO-GO (scoped)"
    aule["G3"] = "CONDITIONAL"
    assert candidate_verdict(aule) == "HOLD"
    pilot = {"pilot feasibility": "CONDITIONAL", "dispatch as written": "FAIL"}
    assert pilot_verdict(pilot) == "GO-WITH-AMENDMENTS"
    pilot["pilot feasibility"] = "FAIL"
    assert pilot_verdict(pilot) == "NO-GO"
    pilot.update({"pilot feasibility": "PASS", "dispatch as written": "PASS"})
    assert pilot_verdict(pilot) == "GO"


def test_headlines_and_archive():
    v = build()
    n = v["numerics"]
    assert n["k1_split_rays"] == [50, 51, 52]
    assert n["k1_d51_action"] == pytest.approx(297.59, abs=.02)
    assert (n["k1x_mobile_d3"], n["k1x_min_divisors_met"], n["aule_mobile"]) == (4, 2, -1)
    assert n["aule_window"] == pytest.approx([.006652, .665235], rel=2e-4)
    assert n["aule_m32_GeV"] == pytest.approx(7.88748e10, rel=1e-5)
    assert n["22b_grid_floor_GeV"] == pytest.approx(1.05e15, rel=.01)
    assert n["bhop_grid_floor_GeV"] == pytest.approx(1.73e15, rel=.01)
    assert n["lg_flux_scaling"] == {"gs": .25, "tadpole": 36}
    assert n["known_seed_slots"] == 7
    assert v["scoped_no_go"] == {"K1": "NARROWED", "K2": "UPHELD", "A1": "UPHELD",
                                  "A2": "NARROWED", "A3": "NARROWED"}
    assert v["candidate_original"]["L0"] == "NO-GO (scoped)"
    assert Counter(v["candidate_original"].values()) == {"HOLD": 6, "NO-GO (scoped)": 6}
    assert v["mj4"] == "NUMERICAL-ON-GRID"


def test_contract_and_live_lean_results():
    illegal = bytes((111, 114, 120))
    for path in ROOT.rglob("*"):
        if path.is_dir():
            continue
        data = path.read_bytes()
        assert illegal not in data.lower(), path
        assert not re.search(rb"[\x00-\x08\x0b-\x1f\x7f]", data), path
        if path.suffix == ".json":
            load_json(path)
    decisions = table(ROOT / "decisions.tsv")
    assert len({r["id"] for r in decisions}) == len(decisions)
    findings = table(ROOT / "findings.tsv")
    assert len({r["id"] for r in findings}) == len(findings)
    assert {r["severity"] for r in findings} <= set(SEVERITIES)
    report = (ROOT / "report.md").read_text()
    assert report.rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")
    assert "native_decide" not in (ROOT / "Audit.lean").read_text()
    lean = load_json(ROOT / "lean.json")
    assert lean["theorems"] == 11 and lean["warnings"] == lean["sorry"] == 0
    assert set(lean["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len(lean["mutations"]) == 3 and set(lean["mutations"].values()) == {"killed"}
    for row in table(ROOT / "compute.tsv"):
        assert float(row["load1"]) <= 16 and int(row["threads_cap"]) <= 2
        assert float(row["cpu_seconds"]) <= 1800
    assert sum(float(r["cpu_seconds"]) for r in table(ROOT / "compute.tsv")) <= 21600
