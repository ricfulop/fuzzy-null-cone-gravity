import pytest

from verdict import BRANCHES, GATES, HOLD, OBSTRUCTION, SAVE, Evidence, classify


def assess(*evidence):
    return classify(dict(zip(BRANCHES, evidence, strict=True)),
                    fabricated_proxy_spectrum_used=False)


OPEN = Evidence(open_input="Unevaluated Lorentzian one-loop Hessian integral")
FAIL = Evidence(hard_failure="stationarity", exact_algebra=True,
                exact_finite_n=True, lean_checked=True)


@pytest.mark.parametrize("index", range(3))
def test_any_complete_branch_saves(index):
    branches = [OPEN, FAIL, OPEN]
    branches[index] = Evidence(passes=frozenset(GATES))
    assert assess(*branches) == SAVE


def test_every_branch_must_fail():
    assert assess(FAIL, FAIL, FAIL) == OBSTRUCTION
    assert assess(FAIL, OPEN, FAIL) == HOLD


@pytest.mark.parametrize("missing", ("exact_algebra", "exact_finite_n", "lean_checked"))
def test_certification_cannot_be_partial(missing):
    evidence = vars(FAIL) | {"open_input": OPEN.open_input, missing: False}
    assert assess(FAIL, Evidence(**evidence), FAIL) == HOLD


@pytest.mark.parametrize("proxy", (True, None, 0))
def test_proxy_pin_is_strict(proxy):
    with pytest.raises(ValueError, match="proxy"):
        classify(dict.fromkeys(BRANCHES, FAIL), fabricated_proxy_spectrum_used=proxy)


def test_unknown_basis_cannot_be_graded():
    with pytest.raises(ValueError, match="open input"):
        assess(FAIL, Evidence(), FAIL)
    with pytest.raises(ValueError, match="contradictory"):
        assess(FAIL, Evidence(passes=frozenset({"newton"}), hard_failure="newton"), FAIL)
    with pytest.raises(ValueError, match="all three"):
        classify({"A": FAIL}, fabricated_proxy_spectrum_used=False)
