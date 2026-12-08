import pytest

from verdict import GATE, HOLD, OBSTRUCTION, SURVIVOR, evaluate


@pytest.mark.parametrize("value", [None, 0, 1, True, "false"])
def test_no_proxy_must_be_literal_false(value):
    with pytest.raises(ValueError):
        evaluate({"fabricated_proxy_spectrum_used": value})


def test_missing_proxy_attestation_is_invalid():
    with pytest.raises(ValueError):
        evaluate({})


def complete_packet():
    model = "test model"
    return {
        "microscopic_model": model,
        "fabricated_proxy_spectrum_used": False,
        **{
            key: {"model": model, "passed": True}
            for key in GATE["survivor_requires_same_model"]
        },
    }


@pytest.mark.parametrize("key", GATE["survivor_requires_same_model"])
def test_survivor_requires_each_same_model_result(key):
    packet = complete_packet()
    assert evaluate(packet) == {"verdict": SURVIVOR, "link4": "PASS"}
    packet[key]["model"] = "different model"
    assert evaluate(packet) == {"verdict": HOLD, "link4": "OPEN"}
    packet[key] = {"model": "test model", "passed": 1}
    assert evaluate(packet)["verdict"] == HOLD
    del packet[key]
    assert evaluate(packet)["verdict"] == HOLD


def test_obstruction_requires_falsified_necessary_condition_and_scope():
    packet = {
        "microscopic_model": "test model",
        "fabricated_proxy_spectrum_used": False,
        "obstruction": {"model": "test model", "necessary_condition_falsified": True},
    }
    assert evaluate(packet)["verdict"] == HOLD
    packet["obstruction"]["declared_domain"] = "test domain"
    assert evaluate(packet) == {"verdict": OBSTRUCTION, "link4": "EXCLUDED"}
    packet.update(complete_packet())
    with pytest.raises(ValueError):
        evaluate(packet)
