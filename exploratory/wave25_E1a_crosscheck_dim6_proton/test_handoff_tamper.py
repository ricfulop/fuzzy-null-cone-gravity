"""Handoff tamper tests for the Lane E1a cross-check. Run through reproduce.py with -W error.

Each test edits an in-memory copy of the committed outputs, or a string copy of
decisions.tsv, and checks that handoff_check reports the change. No committed file is written.
"""
import copy
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import handoff_check as hc  # noqa: E402

MSSM_ALPHA1_ALPHA2 = "anchors[MSSM_1TeV:alpha1=alpha2]"


def _committed():
    text = (HERE / "verification.json").read_text(encoding="utf-8")
    return json.loads(text, parse_constant=hc._reject)


def _tampered(mutate):
    data = copy.deepcopy(_committed())
    mutate(data)
    return hc.validate_handoff(data)


def test_committed_handoff_is_clean():
    assert hc.validate_handoff(_committed()) == []


def test_committed_decisions_are_clean():
    assert hc.validate_decisions((HERE / "decisions.tsv").read_text(encoding="utf-8")) == []


def test_tampered_class_label_is_detected():
    problems = _tampered(lambda d: d["anchors"][3].__setitem__("class_physical", "EXCLUDED_NOW"))
    assert MSSM_ALPHA1_ALPHA2 + ".class_physical" in problems


def test_tampered_tau_by_one_part_in_a_thousand_is_detected():
    def mutate(d):
        d["anchors"][3]["tau_physical_yr"] *= 1.001
    assert MSSM_ALPHA1_ALPHA2 + ".tau_physical_yr" in _tampered(mutate)


def test_nan_tau_is_detected():
    def mutate(d):
        d["anchors"][3]["tau_physical_yr"] = float("nan")
    assert MSSM_ALPHA1_ALPHA2 + ".tau_physical_yr" in _tampered(mutate)


def test_tampered_scaling_flag_is_detected():
    problems = _tampered(lambda d: d["anchors"][3].__setitem__("flag_scaling", False))
    assert MSSM_ALPHA1_ALPHA2 + ".flag_scaling" in problems


def test_dropped_corridor_row_is_detected():
    assert "corridor.count" in _tampered(lambda d: d["corridor"].pop())


def test_dropped_anchor_is_detected():
    assert "anchors.count" in _tampered(lambda d: d["anchors"].pop())


def test_anchors_not_a_list_is_detected():
    assert "anchors.count" in _tampered(lambda d: d.__setitem__("anchors", "oops"))


def test_tampered_input_echo_is_detected():
    problems = _tampered(lambda d: d["inputs"].__setitem__("tau_superK_yr", 2.5e34))
    assert "inputs.tau_superK_yr" in problems


def test_tampered_gate_hash_is_detected():
    assert "design_gate_sha256" in _tampered(lambda d: d.__setitem__("design_gate_sha256", "0" * 64))


def test_extra_top_level_key_is_detected():
    assert "payload.unexpected.notes" in _tampered(lambda d: d.__setitem__("notes", "added"))


def test_tampered_corridor_value_is_detected():
    def mutate(d):
        d["corridor"][10]["M_superK_physical_GeV"] *= 0.5
    assert any(p.startswith("corridor[") for p in _tampered(mutate))


def test_non_object_anchor_is_reported_not_crashed():
    problems = _tampered(lambda d: d["anchors"].__setitem__(0, "not an object"))
    assert problems


def test_non_object_payload_is_reported():
    assert hc.validate_handoff([1, 2]) == ["payload not an object"]


def test_duplicated_decisions_row_is_detected():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    tampered = "\n".join(lines + [lines[1]]) + "\n"
    assert hc.validate_decisions(tampered)


def test_edited_decisions_row_is_detected():
    text = (HERE / "decisions.tsv").read_text(encoding="utf-8")
    tampered = text.replace("EXCLUDED_NOW", "BEYOND_HYPERK_10YR", 1)
    assert tampered != text
    assert hc.validate_decisions(tampered)


def test_nonfinite_constants_are_rejected_by_the_loader():
    for token in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError):
            json.loads(token, parse_constant=hc._reject)
