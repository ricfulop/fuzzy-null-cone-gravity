import glob
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import verdict as V  # noqa: E402

ALL = {p: "VERIFIED_PASS" for p in V.PROBES}


@pytest.fixture(autouse=True)
def no_bytecode():
    yield
    for d in glob.glob(os.path.join(HERE, "**", "__pycache__"), recursive=True):
        shutil.rmtree(d, ignore_errors=True)


def test_gate_strict_and_pins():
    g = V.gate()
    assert g["target"]["commit"] == "1d3ac89" and len(g["target"]["files"]) == 2
    assert all(len(h) == 64 for h in g["target"]["files"].values())
    assert set(g["probes"]) == set(V.PROBES)


def test_reachability():
    assert V.verdict(ALL, True) == "AUDITED_FIRST_PRINCIPLES_DERIVATION"
    assert V.verdict({**ALL, "P4": "AMENDED"}, True) == "AUDITED_FIRST_PRINCIPLES_DERIVATION"
    assert V.verdict({**ALL, "P1": "MAJOR_DEFECT"}, True) == "CONFIRMED_WITH_CORRECTIONS"
    assert V.verdict({**ALL, "P1": "MAJOR_DEFECT"}, True, True) == "REJECTED"
    assert V.verdict({**ALL, "P2": "CRITICAL_DEFECT"}, True) == "REJECTED"
    assert V.verdict(ALL, False) == "REJECTED"
    assert V.verdict({**ALL, "P3": "OPEN"}, True) == "INCOMPLETE"
    assert V.verdict({**ALL, "P5": "OPEN"}, False) == "INCOMPLETE"


def test_fail_closed_inputs():
    with pytest.raises(ValueError):
        V.verdict({**ALL, "P9": "VERIFIED_PASS"}, True)
    with pytest.raises(ValueError):
        V.verdict({**ALL, "P1": "PASS"}, True)
    with pytest.raises(TypeError):
        V.verdict(ALL, 1)


def test_strict_json_rejects_nan_and_duplicate_keys():
    import strict_json
    assert strict_json.loads('{"a": 1}') == {"a": 1}
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": 1, "a": 2}', '{"x": {"b": 1, "b": 1}}'):
        with pytest.raises(ValueError):
            strict_json.loads(bad)
