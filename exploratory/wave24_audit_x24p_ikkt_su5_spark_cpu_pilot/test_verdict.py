"""Task 0 tests: erratum 33 reachability of every label, erratum 51 live grade flips."""
import copy
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import verdict as V  # noqa: E402

BASE = {
    "dynamics": {"b_reversibility": "PASS", "b_scaling": "PASS", "b_singular": "PASS", "b_replay": "PASS"},
    "radial": {"c_identity": "PASS", "c_robust": "ROBUST", "c_assoc": "PASS", "c_equil": "PASS"},
    "procedural": {"e_freeze": "PASS", "d10": "CLEAN", "d11": "CLEAN"},
    "overall": {"a_fixed": "PASS", "a_chain": "PASS", "d_phase": "PASS", "e_ledger": "PASS", "regrade": "SAME"},
    "strategy": {"su6_cost": "HIGH", "llr_pilot": "CPU-FEASIBLE"},
}


def with_(**changes):
    g = copy.deepcopy(BASE)
    for path, value in changes.items():
        block, item = path.split("__")
        g[block][item] = value
    return g


# concrete synthetic witnesses, one per label (erratum 33)
WITNESS = {
    ("dynamics", "BENIGN-ENDPOINT-ARTIFACT"): with_(),
    ("dynamics", "REAL-HMC-INTEGRATION-DEFECT"): with_(dynamics__b_reversibility="FAIL"),
    ("dynamics", "UNRESOLVED"): with_(dynamics__b_scaling="OPEN"),
    ("radial", "PHYSICAL-TAIL-OVERLAP"): with_(),
    ("radial", "EQUILIBRATION-DEFICIT"): with_(radial__c_assoc="FAIL", radial__c_equil="FAIL"),
    ("radial", "ESTIMATOR-ARTIFACT"): with_(radial__c_robust="FRAGILE"),
    ("radial", "COMBINED-TAIL-AND-EQUILIBRATION"): with_(radial__c_equil="FAIL"),
    ("radial", "UNRESOLVED"): with_(radial__c_assoc="OPEN"),
    ("procedural", "CLEAN"): with_(),
    ("procedural", "GRADE-NEUTRAL"): with_(procedural__d10="GRADE-NEUTRAL"),
    ("procedural", "GRADE-CHANGING"): with_(procedural__d11="GRADE-CHANGING"),
    ("overall", "CONFIRMED"): with_(dynamics__b_scaling="FAIL", radial__c_assoc="FAIL", radial__c_equil="FAIL"),
    ("overall", "CONFIRMED-WITH-SCOPE"): with_(),
    ("overall", "AMENDED"): with_(overall__e_ledger="FAIL"),
    ("overall", "REFUTED"): with_(overall__a_chain="FAIL"),
    ("strategy", "(a)"): with_(strategy__su6_cost="LOW"),
    ("strategy", "(b)"): with_(),
    ("strategy", "(c)"): with_(strategy__llr_pilot="CPU-INFEASIBLE"),
    ("strategy", "(d)"): with_(overall__d_phase="FAIL"),
}


@pytest.mark.parametrize("key", sorted(WITNESS))
def test_every_label_reachable(key):
    field, label = key
    assert V.reduce_all(WITNESS[key])[field] == label


def test_label_sets_complete():
    labels = {
        "overall": V.OVERALL_LABELS, "dynamics": V.DYNAMICS_LABELS, "radial": V.RADIAL_LABELS,
        "procedural": V.PROCEDURAL_LABELS, "strategy": V.STRATEGY_LABELS}
    for field, names in labels.items():
        assert {lab for (f, lab) in WITNESS if f == field} == set(names)


# erratum 51: a single item-grade mutation flips each verdict field
FLIPS = [
    ("dynamics", "dynamics__b_singular", "FAIL"),
    ("dynamics", "dynamics__b_replay", "FAIL"),
    ("radial", "radial__c_identity", "FAIL"),
    ("radial", "radial__c_equil", "FAIL"),
    ("procedural", "procedural__e_freeze", "FAIL"),
    ("procedural", "procedural__d11", "GRADE-NEUTRAL"),
    ("overall", "overall__a_fixed", "FAIL"),
    ("overall", "overall__d_phase", "TENSION"),
    ("overall", "overall__regrade", "DIFFERENT-GRADES"),
    ("overall", "overall__regrade", "DIFFERENT-VERDICT"),
    ("strategy", "strategy__su6_cost", "LOW"),
    ("strategy", "strategy__llr_pilot", "CPU-INFEASIBLE"),
]


@pytest.mark.parametrize("field,path,value", FLIPS)
def test_single_grade_flip(field, path, value):
    before = V.reduce_all(BASE)[field]
    after = V.reduce_all(with_(**{path: value}))[field]
    assert before != after


def test_cross_dimension_flips():
    # a dynamics defect without an independent phase PASS amends the overall verdict
    g = with_(dynamics__b_reversibility="FAIL", overall__d_phase="OPEN")
    assert V.reduce_all(g)["overall"] == "AMENDED"
    # the same defect with an independent phase PASS and a deficit radial label confirms
    assert V.reduce_all(WITNESS[("overall", "CONFIRMED")])["overall"] == "CONFIRMED"
    # a dynamics defect always sends the strategy to HOLD
    assert V.reduce_all(with_(dynamics__b_reversibility="FAIL"))["strategy"] == "(d)"
    # an identity failure amends an otherwise scoped confirmation
    assert V.reduce_all(with_(radial__c_identity="FAIL"))["overall"] == "AMENDED"


@pytest.mark.parametrize("block,item,bad", [("dynamics", "b_scaling", "MAYBE"),
                                            ("overall", "d_phase", "PASSED"),
                                            ("strategy", "su6_cost", "MEDIUM")])
def test_invalid_grades_rejected(block, item, bad):
    g = copy.deepcopy(BASE)
    g[block][item] = bad
    with pytest.raises(ValueError):
        V.reduce_all(g)


def test_missing_or_extra_items_rejected():
    g = copy.deepcopy(BASE)
    del g["radial"]["c_equil"]
    with pytest.raises(ValueError):
        V.reduce_all(g)
    g = copy.deepcopy(BASE)
    g["procedural"]["d12"] = "CLEAN"
    with pytest.raises(ValueError):
        V.reduce_all(g)
