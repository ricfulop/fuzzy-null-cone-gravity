"""A3b G0a: external-graviton Feynman engine (actions only) vs spinor tree kit; gauge and mutations."""
import copy
import json
import os

import pytest

import compton_feynman as C

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a3b_g0a.json")
P = ((1.1, 0.9, 0.4),)
CFG = (("g", "h", "g", "h"), (1, 2, 1, 2))


def _rel(a, b):
    return abs(abs(a) - abs(b)) / max(1.0, abs(b))


def test_live_point_matches_kit():
    a = C.amplitude(*P[0], *CFG)
    assert _rel(a, C.kit_amplitude(*P[0], *CFG)) < 1e-12


@pytest.mark.parametrize("attr,val", [("XI", 3.7), ("S_EH", 1.0)])
def test_gauge_parameter_and_eh_sign_cancel(monkeypatch, attr, val):
    ref = C.amplitude(*P[0], *CFG)
    monkeypatch.setattr(C, attr, val)
    assert abs(C.amplitude(*P[0], *CFG) - ref) < 1e-12 * max(1.0, abs(ref))


@pytest.mark.parametrize("attr", ["INCLUDE_CONTACT", "INCLUDE_HHH"])
def test_mutation_dropping_a_diagram_detected(monkeypatch, attr):
    monkeypatch.setattr(C, attr, False)
    assert _rel(C.amplitude(*P[0], *CFG), C.kit_amplitude(*P[0], *CFG)) > 1e-3


def _strict(path):
    def no_dup(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError("duplicate key")
        return dict(pairs)
    with open(path) as f:
        return json.load(f, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)), object_pairs_hook=no_dup)


def _grade_from():
    import importlib.util
    spec = importlib.util.spec_from_file_location("run_g0a", os.path.join(HERE, "a3b", "run_g0a.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.grade_from


def test_serialized_sweep_and_tamper():
    data = _strict(RESULT)
    grade = _grade_from()
    assert data["G0a_grade"] == grade(data) == "PASS"
    sw = data["sweep"]
    assert sw["n_points"] >= 32 and sw["n_nonzero"] > 0 and sw["max_rel_err_modulus"] < 1e-12
    tampers = [(("sweep", "max_rel_err_modulus"), 1e-3), (("sweep", "n_points"), 8), (("sweep", "n_nonzero"), 0),
               (("gauge_xi_3p7_max_rel_err",), 1e-6), (("eh_sign_flip_max_rel_err",), 1e-6),
               (("mutation_no_contact_max_rel_err",), 1e-14), (("mutation_no_hhh_max_rel_err",), 1e-14),
               (("sweep", "n_nonzero"), True), (("sweep", "n_points"), 128.0)]  # D29: bool/float counts rejected
    for path, val in tampers:
        bad = copy.deepcopy(data)
        tgt = bad
        for k in path[:-1]:
            tgt = tgt[k]
        tgt[path[-1]] = val
        assert grade(bad) == "FAIL", path


def test_strict_loader_rejects_duplicates_and_nonfinite(tmp_path):
    for text in ('{"a": 1, "a": 2}', '{"a": NaN}'):
        p = tmp_path / "x.json"
        p.write_text(text)
        with pytest.raises(ValueError):
            _strict(str(p))
