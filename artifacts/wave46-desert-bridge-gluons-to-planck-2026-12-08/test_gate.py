import pytest

from verdict import FULL, NOGO, PARTIAL, REQUIREMENTS, verdict


def empty_rows():
    return {name: dict.fromkeys(REQUIREMENTS, False) for name in "ABCD"}


@pytest.mark.parametrize("name", "ABCD")
def test_single_complete_row(name):
    evidence = empty_rows()
    evidence[name] = dict.fromkeys(REQUIREMENTS, True)
    assert verdict(evidence, False, True) == FULL
    with pytest.raises(ValueError, match="conflicting"):
        verdict(evidence, True, True)


@pytest.mark.parametrize("missing", sorted(REQUIREMENTS))
def test_one_missing_requirement_cannot_be_pooled(missing):
    evidence = empty_rows()
    evidence["A"] = dict.fromkeys(REQUIREMENTS, True)
    evidence["A"][missing] = False
    evidence["B"][missing] = True
    assert verdict(evidence, False, True) == PARTIAL


def test_proof_and_missing_or_malformed_data():
    evidence = empty_rows()
    assert verdict(evidence, True, False) == NOGO
    with pytest.raises(ValueError, match="unresolved"):
        verdict(evidence, False, False)
    with pytest.raises(TypeError):
        verdict(evidence, 1, True)
    del evidence["D"]
    with pytest.raises(ValueError, match="through D"):
        verdict(evidence, False, True)
