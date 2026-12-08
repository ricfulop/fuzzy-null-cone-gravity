import pytest

from verdict import CLOSED, CONSTRUCTIVE, HOLD, KEYS, REQUIRED, classify


@pytest.mark.parametrize("label", [CONSTRUCTIVE, CLOSED])
def test_every_requirement_is_necessary(label):
    complete = {key: key in REQUIRED[label] for key in KEYS}
    assert classify(complete) == label
    for key in REQUIRED[label]:
        assert classify(complete | {key: False}) == HOLD


def test_all_open():
    assert classify(dict.fromkeys(KEYS, False)) == HOLD


@pytest.mark.parametrize("case", [{}, dict.fromkeys(KEYS, 1), dict.fromkeys(KEYS, True)])
def test_invalid_evidence(case):
    with pytest.raises(ValueError):
        classify(case)
