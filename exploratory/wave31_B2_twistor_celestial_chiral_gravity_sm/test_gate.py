import pytest

from verdict import EVIDENCE, INPUTS, OBSTRUCTION, SURVIVOR, Verdict, grade


def record(**updates):
    return dict.fromkeys(INPUTS, False) | dict.fromkeys(EVIDENCE, True) | updates


@pytest.mark.parametrize("field", OBSTRUCTION)
def test_each_obstruction_independently_closes_scoped_row(field):
    assert grade(record(**{field: True})) is Verdict.OBSTRUCTION


@pytest.mark.parametrize("field", EVIDENCE)
def test_required_evidence_blocks_obstruction_if_missing_or_false(field):
    inputs = record(**{OBSTRUCTION[0]: True, field: False})
    assert grade(inputs) is Verdict.HOLD
    del inputs[field]
    assert grade(inputs) is Verdict.HOLD


@pytest.mark.parametrize("field", SURVIVOR)
def test_survivor_requires_every_condition(field):
    inputs = record(**dict.fromkeys(SURVIVOR, True))
    assert grade(inputs) is Verdict.SURVIVOR
    inputs[field] = False
    assert grade(inputs) is Verdict.HOLD


@pytest.mark.parametrize("value", [None, 1, 0, "false", [], {}])
def test_reject_nonbooleans(value):
    assert grade(record(**{OBSTRUCTION[0]: value})) is Verdict.HOLD


def test_hold_on_inconsistency_or_extra_input():
    inputs = record(**dict.fromkeys(SURVIVOR + OBSTRUCTION, True))
    assert grade(inputs) is Verdict.HOLD
    assert grade(record(unknown=True)) is Verdict.HOLD
    assert grade(record()) is Verdict.HOLD
