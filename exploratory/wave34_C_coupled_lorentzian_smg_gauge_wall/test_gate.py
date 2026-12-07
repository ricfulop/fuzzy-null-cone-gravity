"""Frozen fail-closed classifier acceptance tests."""

import pytest

from verdict import DESIGN, HOLD, OBSTRUCTION, VIABLE, classify


def test_hold_without_evidence():
    assert classify({}) == HOLD


@pytest.mark.parametrize("missing", DESIGN["constructive_required"])
def test_constructive_requires_every_premise(missing):
    flags = {key: True for key in DESIGN["constructive_required"]}
    assert classify(flags) == VIABLE
    flags[missing] = 1
    assert classify(flags) == HOLD


def test_scoped_obstruction_requires_target():
    flags = dict(exact_obstruction=True)
    assert classify(flags) == HOLD
    flags["obstruction_applies_to_target"] = True
    assert classify(flags) == OBSTRUCTION
    flags.update(dict.fromkeys(DESIGN["constructive_required"], True))
    assert classify(flags) == HOLD
