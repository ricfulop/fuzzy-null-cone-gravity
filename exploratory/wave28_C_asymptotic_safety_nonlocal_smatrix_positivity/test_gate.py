from pathlib import Path

import pytest

from verdict import HOLD, OBSTRUCTION, SURVIVOR, grade, load_json

DESIGN = load_json(Path(__file__).with_name("design_gate.json"))


def packet(candidates=(), obstruction=None):
    return {"fabricated_proxy_spectrum_used": False, "candidates": list(candidates),
            "obstruction": {} if obstruction is None else obstruction}


@pytest.mark.parametrize("value", [True, None, "false", 0, [], {}])
def test_reject_proxy_flag(value):
    evidence = packet()
    evidence["fabricated_proxy_spectrum_used"] = value
    with pytest.raises(ValueError, match="proxy"):
        grade(evidence, DESIGN)


def test_missing_proxy_flag_rejects():
    evidence = packet()
    del evidence["fabricated_proxy_spectrum_used"]
    with pytest.raises(ValueError, match="proxy"):
        grade(evidence, DESIGN)


@pytest.mark.parametrize("missing", DESIGN["proof_requirements"]["survivor"])
def test_survivor_demands_each_certificate(missing):
    model = dict.fromkeys(DESIGN["proof_requirements"]["survivor"], True)
    model.update({"id": "logic-test-only", missing: 1})
    assert grade(packet([model]), DESIGN)["verdict"] == HOLD


def test_survivor():
    model = dict.fromkeys(DESIGN["proof_requirements"]["survivor"], True)
    model["id"] = "logic-test-only"
    result = grade(packet([model]), DESIGN)
    assert (result["verdict"], result["link4"]) == (SURVIVOR, "PASS")


def test_link_evidence_cannot_be_spliced():
    link3 = {"concrete_microscopic_model": True, "link3_complete_matching": True}
    link1 = {"concrete_microscopic_model": True, "link1_full_pass": True}
    assert grade(packet([link3, link1]), DESIGN)["link4"] == "OPEN"
    assert grade(packet([{**link3, **link1, "concrete_microscopic_model": False}]),
                 DESIGN)["link4"] == "OPEN"


def test_obstruction_scope():
    obstruction = dict.fromkeys(DESIGN["proof_requirements"]["scoped_obstruction"], True)
    obstruction["scope"] = "one action"
    assert grade(packet(obstruction=obstruction), DESIGN)["verdict"] == HOLD
    obstruction["scope"] = DESIGN["global_obstruction_scope"]
    result = grade(packet(obstruction=obstruction), DESIGN)
    assert (result["verdict"], result["link4"]) == (OBSTRUCTION, "EXCLUDED")


@pytest.mark.parametrize("raw", ['{"a": true, "a": false}', '{"a": NaN}', '{"a": Infinity}'])
def test_strict_json(tmp_path, raw):
    source = tmp_path / "test.json"
    source.write_text(raw, encoding="utf-8")
    with pytest.raises(ValueError):
        load_json(source)
