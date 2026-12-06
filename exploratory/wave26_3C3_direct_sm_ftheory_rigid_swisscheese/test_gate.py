import pytest

from verdict import DESIGN, REQUIRED, grade


def complete(**updates):
    return dict.fromkeys(REQUIRED, True) | updates


def decide(*rows, proxy=False):
    return grade(rows, fabricated_proxy_spectrum_used=proxy)


def test_verdict_reachability():
    actual = [
        decide(complete(positive_integer_d3=False)),
        decide(complete(full_shifted_quantization=None)),
        decide(complete()),
    ]
    assert [record["verdict"] for record in actual] == DESIGN["verdicts"]
    assert [record["link4"] for record in actual] == [False, False, True]


@pytest.mark.parametrize("gate", REQUIRED)
def test_each_gate_live_flip(gate):
    row = complete()
    assert decide(row)["verdict"] == "SURVIVING_VACUUM"
    row[gate] = None
    assert decide(row)["verdict"] == "HOLD"
    row[gate] = False
    assert decide(row)["verdict"] == "SCOPED_OBSTRUCTION"
    row[gate] = True
    assert decide(row)["link4"]


def test_two_half_candidates_cannot_be_combined():
    assert decide(complete(visible_disjoint=False), complete(exact_chirality=False))["verdict"] == "SCOPED_OBSTRUCTION"
    assert decide(complete(visible_disjoint=False), complete(exact_chirality=None))["verdict"] == "HOLD"
    assert decide(complete(visible_disjoint=False), complete())["link4"]


def test_proxy_veto_and_strict_intake():
    assert decide(complete(), proxy=True)["verdict"] == "HOLD"
    with pytest.raises(ValueError):
        decide(complete(exact_chirality=1))
    with pytest.raises(ValueError):
        decide({})
    with pytest.raises(ValueError):
        decide()
    with pytest.raises(ValueError):
        decide(complete(), proxy=1)
