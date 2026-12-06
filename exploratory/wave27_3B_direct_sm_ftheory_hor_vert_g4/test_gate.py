"""Reachability and live decision flips for the frozen gate."""
import pytest

from verdict import OBSTRUCTIONS, REQUIRED, grade, score_links

ALL_PASS = dict.fromkeys(REQUIRED, "PASS")
NO_OBSTRUCTIONS = dict.fromkeys(OBSTRUCTIONS, False)


@pytest.mark.parametrize("key", sorted(REQUIRED))
@pytest.mark.parametrize("change", ["OPEN", "FAIL"])
def test_every_required_gate_flips_a_live_witness(key, change):
    records = {"candidate": dict(ALL_PASS)}
    assert grade(records, NO_OBSTRUCTIONS) == "UNIFIED_VACUUM"
    records["candidate"][key] = change
    assert grade(records, NO_OBSTRUCTIONS) == "OPEN"
    proven = dict(NO_OBSTRUCTIONS, bulk_axion_flatness=True)
    assert grade(records, proven) == "SCOPED_OBSTRUCTION"
    records["candidate"][key] = "PASS"
    assert grade(records, proven) == "UNIFIED_VACUUM"


@pytest.mark.parametrize("key", sorted(OBSTRUCTIONS))
def test_each_obstruction_flips_open_gate(key):
    assert grade({}, NO_OBSTRUCTIONS) == "OPEN"
    proven = {**NO_OBSTRUCTIONS, key: True}
    outcome = grade({}, proven)
    assert outcome == "SCOPED_OBSTRUCTION"
    assert not score_links(outcome)
    assert not score_links("OPEN")
    assert score_links("UNIFIED_VACUUM")


def test_passes_on_different_candidates_do_not_combine():
    first, second = sorted(REQUIRED)[:2]
    candidates = {
        "A": {**ALL_PASS, first: "FAIL"},
        "B": {**ALL_PASS, second: "OPEN"},
    }
    assert grade(candidates, NO_OBSTRUCTIONS) == "OPEN"


def test_gate_rejects_missing_keys_and_boolean_impostors():
    with pytest.raises(ValueError):
        grade({"candidate": {}}, NO_OBSTRUCTIONS)
    with pytest.raises(ValueError):
        grade({}, dict(NO_OBSTRUCTIONS, bulk_axion_flatness=1))
    with pytest.raises(ValueError):
        grade({"candidate": dict(ALL_PASS, controlled_ds_uplift=True)},
              NO_OBSTRUCTIONS)
