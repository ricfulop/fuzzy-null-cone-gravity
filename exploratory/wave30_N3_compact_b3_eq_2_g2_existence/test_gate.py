import pytest

from verdict import DESIGN, HOLD, OBSTRUCTION, SURVIVOR, classify


def evidence(default=False):
    return dict.fromkeys(DESIGN["closures"], default) | {
        "fabricated_proxy_spectrum_used": False,
    }


@pytest.mark.parametrize("value", [True, 0, 1, "false", None, [], {}])
def test_requires_literal_false_for_proxy_attestation(value):
    assert classify(evidence(True) | {"fabricated_proxy_spectrum_used": value})["verdict"] == HOLD


def test_missing_proxy_attestation_fails():
    no_attestation = evidence(True)
    del no_attestation["fabricated_proxy_spectrum_used"]
    assert classify(no_attestation)["link4"] == "OPEN"


@pytest.mark.parametrize("closure", DESIGN["closures"])
@pytest.mark.parametrize("value", [False, 1, "true", None])
def test_every_individual_closure_necessary(closure, value):
    assert classify(evidence(True) | {closure: value})["link4"] == "OPEN"


def test_scoped_branch_requires_obstruction_to_full_target():
    assert classify(evidence() | {
        "obstruction_proved": True, "obstruction_scope": "proportional_racetrack_alone",
    })["verdict"] == HOLD
    assert classify(evidence() | {
        "obstruction_proved": True, "obstruction_scope": "entire_frozen_target",
    })["verdict"] == OBSTRUCTION


def test_verified_target_and_conflicting_claims():
    assert classify(evidence(True))["verdict"] == SURVIVOR
    assert classify(evidence(True) | {
        "obstruction_proved": True, "obstruction_scope": "entire_frozen_target",
    })["verdict"] == HOLD
