import pytest

from verdict import GATE, classify


def evidence(status):
    return dict.fromkeys(GATE["required_checks"], status)


@pytest.mark.parametrize("key", GATE["required_checks"])
def test_each_open_check_blocks_survivor(key):
    checks = evidence("PASS")
    checks[key] = "OPEN"
    assert classify(checks, fabricated_proxy_spectrum_used=False) == {
        "verdict": GATE["hold"], "link4": "OPEN"
    }


def test_all_checks_pass():
    assert classify(evidence("PASS"), fabricated_proxy_spectrum_used=False) == {
        "verdict": GATE["survivor"], "link4": "PASS"
    }


def test_exclusion_overrides_open():
    checks = evidence("OPEN")
    checks["microscopic_link3"] = "EXCLUDED"
    assert classify(checks, fabricated_proxy_spectrum_used=False) == {
        "verdict": GATE["obstruction"], "link4": "EXCLUDED"
    }


@pytest.mark.parametrize("flag", [True, None, 0, "false"])
def test_proxy_veto(flag):
    with pytest.raises(ValueError):
        classify(evidence("PASS"), fabricated_proxy_spectrum_used=flag)


@pytest.mark.parametrize("mutation", ["missing", "extra", "invalid"])
def test_ledger_mutations(mutation):
    checks = evidence("PASS")
    if mutation == "missing":
        del checks["matched_link1"]
    elif mutation == "extra":
        checks["extra"] = "PASS"
    else:
        checks["matched_link1"] = True
    with pytest.raises(ValueError):
        classify(checks, fabricated_proxy_spectrum_used=False)
