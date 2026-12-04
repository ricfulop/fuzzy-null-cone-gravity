"""Task 0 design-gate tests: freeze hashes, reachability controls, grade flips."""
import csv
import hashlib
import json

import pytest

import verdict as V
from conftest import FOLDER


def _strict(path):
    def bad(x):
        raise ValueError(f"non-RFC-8259 constant {x}")
    return json.loads((FOLDER / path).read_text(), parse_constant=bad)


def _d01():
    with open(FOLDER / "decisions.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return next(r for r in rows if r["id"] == "D01")["decision"]


@pytest.mark.parametrize("name", ["design_gate.json", "rubric.json"])
def test_frozen_hash_matches_d01(name):
    h = hashlib.sha256((FOLDER / name).read_bytes()).hexdigest()
    assert h in _d01(), f"{name} changed after the freeze"


def test_frozen_files_are_strict_json():
    for name in ["design_gate.json", "rubric.json"]:
        _strict(name)


def test_window_over_planck_mass():
    g = V.load_gate()
    lo, hi = g["gates"]["G7"]["window_GeV"]
    mp_ = g["conventions"]["planck_mass_reduced_GeV"]
    assert g["gates"]["G7"]["window_over_MP"] == pytest.approx([lo / mp_, hi / mp_], rel=1e-12)


def test_budget_split_sums_to_cap():
    b = V.load_gate()["budget"]
    assert sum(b["split_core_hours"].values()) == pytest.approx(b["cap_core_hours"])


@pytest.fixture(scope="module")
def ctrl():
    return V.controls()


def test_positive_control_passes_g1_g4(ctrl):
    p = ctrl["positive_kklt_toy"]
    assert p["grades"] == {"G1": "PASS", "G2": "PASS", "G3": "PASS", "G4": "PASS"}
    assert p["verdict"] == "GO"
    assert abs(p["grad_check"]) < 1e-12
    assert min(p["hessian_eigs_over_absV0"]) > 0.5
    assert p["sigma"] > 100 and p["t_min_str"] > 1


def test_negative_controls_fail(ctrl):
    n = ctrl["negative_kklt_W0_order_one"]
    assert n["grades"]["G2"] == "FAIL" and n["verdict"] == "NO-GO (scoped)"
    for r in ctrl["negative_dp5_model_I"]:
        assert r["G2"] == "FAIL" and r["verdict"] == "NO-GO (scoped)"
        assert r["t_min_str"] < 1


ALLPASS = {g: "PASS" for g in V.GATES}


def test_every_verdict_class_reachable():
    assert V.verdict_for_grades(ALLPASS)[0] == "GO"
    assert V.verdict_for_grades({**ALLPASS, "G4": "OPEN"})[0] == "HOLD"
    assert V.verdict_for_grades({**ALLPASS, "G2": "FAIL"})[0] == "NO-GO (scoped)"


@pytest.mark.parametrize("gate", V.GATES)
def test_grade_flip_changes_verdict(gate):
    base = V.verdict_for_grades(ALLPASS)[0]
    flipped = V.verdict_for_grades({**ALLPASS, gate: "FAIL"})[0]
    assert base == "GO" and flipped != base


def test_conditional_does_not_block_go_but_open_core_does():
    assert V.verdict_for_grades({**ALLPASS, "G3": "CONDITIONAL"})[0] == "GO"
    assert V.verdict_for_grades({**ALLPASS, "G8": "OPEN"})[0] == "GO"
    assert V.verdict_for_grades({**ALLPASS, "G5": "OPEN"})[0] == "HOLD"


def test_g2_rule_edges():
    e = {k: 0.05 for k in V.EPS_KEYS}
    assert V.grade_g2(1.0, "none", e) == "PASS"
    assert V.grade_g2(0.99, "none", e) == "FAIL"
    assert V.grade_g2(0.3, "computed_convergent", e) == "PASS"
    assert V.grade_g2(0.3, "computed_convergent", {**e, "loop": None}) == "CONDITIONAL"
    assert V.grade_g2(2.0, "none", {**e, "warping": 1.01}) == "FAIL"
    assert V.grade_g2(2.0, "none", {**e, "warping": 0.2}) == "CONDITIONAL"
    assert V.grade_g2(None, "none", e) == "OPEN"
    assert V.grade_g2(3.0, "computed_divergent", e) == "FAIL"


def test_g1_g3_g4_edges():
    assert [V.grade_g1(x) for x in (0.3, 0.31, 1.0, None)] == ["PASS", "CONDITIONAL", "FAIL", "OPEN"]
    assert [V.grade_g3(m, c) for m, c in ((0, True), (0, False), (-0.5, True), (None, True))] == [
        "PASS", "CONDITIONAL", "FAIL", "OPEN"]
    c = {"status": "computed", "min_eig": 1.0}
    assert V.grade_g4({"a": c}) == "PASS"
    assert V.grade_g4({"a": c, "b": {"status": "mechanism_named", "min_eig": None}}) == "CONDITIONAL"
    assert V.grade_g4({"a": c, "b": {"status": "unknown", "min_eig": None}}) == "OPEN"
    assert V.grade_g4({"a": {"status": "computed", "min_eig": -1e-3}}) == "FAIL"
    assert V.grade_g4({"a": c, "b": {"status": "flat_unlifted", "min_eig": None}}) == "FAIL"


def test_mechanism_verdict_is_best_candidate():
    assert V.mechanism_verdict(["NO-GO (scoped)", "HOLD"]) == "HOLD"
    assert V.mechanism_verdict(["NO-GO (scoped)", "GO", "HOLD"]) == "GO"
    assert V.mechanism_verdict(["NO-GO (scoped)"]) == "NO-GO (scoped)"
