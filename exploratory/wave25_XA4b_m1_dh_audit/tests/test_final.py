import copy
import glob
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import final_verdict as FV  # noqa: E402


@pytest.fixture(autouse=True)
def no_bytecode():
    yield
    for d in glob.glob(os.path.join(HERE, "**", "__pycache__"), recursive=True):
        shutil.rmtree(d, ignore_errors=True)


def load(name):
    import strict_json
    return strict_json.load_path(HERE, name)


def test_handoff_recompute_and_verdict():
    h = load("handoff.json")
    assert FV.run() == h
    assert h["verdict"] == "AUDITED_FIRST_PRINCIPLES_DERIVATION" and h["p5_w_exact"] is True
    assert h["grades"] == {"P0": "VERIFIED_PASS", "P1": "VERIFIED_PASS", "P2": "VERIFIED_PASS",
                           "P3": "VERIFIED_PASS", "P4": "AMENDED", "P5": "VERIFIED_PASS"}
    assert h["w_boson_alpha_over_pi_mW2"]["bds08_mostly_plus_L_MP"] == {
        "RF2": "xi_H/48 + 3/32", "RicFF": "-41/120", "RiemFF": "-1/240", "divF2": "-37/240"}
    assert FV.verify(h) == []


def test_handoff_tamper_caught(tmp_path):
    h = load("handoff.json")
    for name in h["result_sha256"]:
        shutil.copy(os.path.join(HERE, name), tmp_path / name)
    assert FV.verify(h, str(tmp_path)) == []
    for name in h["result_sha256"]:
        p = tmp_path / name
        orig = p.read_bytes()
        p.write_bytes(orig + b"\n")
        assert FV.verify(h, str(tmp_path)) == [name]
        p.write_bytes(orig)


def test_grade_mutation_changes_verdict(monkeypatch):
    real = FV.load

    def fake(name):
        d = copy.deepcopy(real(name))
        if name == "p5_a6_results.json":
            d["w_matches_claim"]["RiemFF"] = False
        return d
    monkeypatch.setattr(FV, "load", fake)
    assert FV.run()["verdict"] == "REJECTED"


def test_strict_json_refuses_overflow_nan_and_duplicates():
    import pytest
    import strict_json
    for doc in ('[1e999]', '{"a": -1e999}', '[NaN]', '[Infinity]', '{"a": 1, "a": 2}', '[{"b": 0, "b": 0}]',
                '[1e-400]', '[-1e-400]', '[2.4703282292062327e-324]'):
        with pytest.raises(ValueError):
            strict_json.loads(doc)
    assert strict_json.loads('{"a": [1, 2.5, -3e-7, 1.7976931348623157e308]}') == {"a": [1, 2.5, -3e-7, 1.7976931348623157e308]}
    assert strict_json.loads('[5e-324, 0.0, -0.0e+9999999, 0e5]') == [5e-324, 0.0, 0.0, 0.0]
    assert str(strict_json.loads('[-0.0]')[0]) == "-0.0"


def test_strict_json_caps_integer_digits_even_when_the_interpreter_limit_is_off():
    import sys
    import pytest
    import strict_json
    assert strict_json.loads("[" + "9" * 4300 + "]")[0] == int("9" * 4300)
    assert strict_json.loads("[-" + "9" * 4300 + "]")[0] == -int("9" * 4300)
    old = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(0)
    try:
        for doc in ("[" + "9" * 4301 + "]", '{"a": -' + "1" * 5000 + "}"):
            with pytest.raises(ValueError, match="longer than 4300 digits"):
                strict_json.loads(doc)
    finally:
        sys.set_int_max_str_digits(old)
