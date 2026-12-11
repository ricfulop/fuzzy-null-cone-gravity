import ast
import importlib.util
import json
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("frozen_classifier", ROOT / "verdict.py")
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def design():
    return json.loads((ROOT / "design_gate.json").read_text())


def fixture():
    e = {"schema": 1, "panel": {}, "physics": {},
         "doom": dict(w=-.99, doom_factor=5, analytic_exponent=150, measured_exponent=150,
                      log_gain=100, stable_sign_log_gain=1, integrated=True),
         "integrity": dict(lean_theorems=24, lean_mutations=24, live_pins=4, input_hashes=True,
                           counterfactuals=4, figures=2),
         "scope": dict.fromkeys(gate.SCOPES, True)}
    for s in gate.SAMPLES:
        e["panel"][s], e["physics"][s] = {}, {}
        for mode in gate.MODES:
            e["panel"][s][mode] = rows = {}
            for m in gate.MODELS:
                p = {"omega_c": .12, "h": .68}
                if mode == "background":
                    p["rd"] = 147.
                else:
                    p.update(omega_b=.022, sigma8=.8)
                if m == "CPL":
                    p.update(w0=-.8, wa=-.4)
                elif m != "LCDM":
                    p["beta"] = .05
                k, n = len(p) + 1, 60
                score = 100 if m == "LCDM" else 91 if m == "C-I" or m == "CPL" else 95
                parts = {"bao": 10, "sn": score - 10}
                if mode == "joint":
                    parts.update(cmb=0., rsd=0.)
                rows[m] = dict(chi2=score, aic=score+2*k, bic=score+k*math.log(n),
                               n=n, k=k, parameters=p, converged=True, components=parts)
        for m in gate.MODELS[2:]:
            e["physics"][s][m] = dict(beta=.05, gamma=1, ppn_beta=1, gdot=0,
                                      baryon_coupling=0, conformal_coupling=0, gsl_min=0,
                                      density_min=.01, w_vacuum=-1, vacuum_momentum=0,
                                      vacuum_pressure_rest=0, cs2_min=0, constraint=0,
                                      refinement=0, growth_ratio=1, k_min=.0001, k_max=.2,
                                      a_min=.0001, a_max=1, modes=9, z_gsl_max=1100,
                                      crossings=[.6] if m == "C-III" else [])
    return e


def test_standalone():
    tree = ast.parse((ROOT / "verdict.py").read_text())
    assert not any(isinstance(node, (ast.Import, ast.ImportFrom)) for node in ast.walk(tree))
    assert not any(isinstance(node, ast.Name) and node.id in
                   {"eval", "exec", "__import__", "open", "globals"} for node in ast.walk(tree))


def test_valid_and_partial():
    e = fixture()
    assert gate.classify(e, design()) == gate.FULL
    e["scope"]["local_completion"] = False
    assert gate.classify(e, design()) == gate.PARTIAL


@pytest.mark.parametrize("path,value", [
    (("schema",), True),
    (("doom", "integrated"), False),
    (("doom", "w"), -1),
    (("doom", "doom_factor"), -.1),
    (("doom", "analytic_exponent"), 19),
    (("doom", "measured_exponent"), 1),
    (("doom", "log_gain"), 19),
    (("doom", "stable_sign_log_gain"), 10),
    (("doom", "log_gain"), float("nan")),
    (("integrity", "lean_theorems"), 23),
    (("integrity", "lean_mutations"), 25),
    (("integrity", "live_pins"), 3),
    (("integrity", "input_hashes"), False),
    (("integrity", "counterfactuals"), 3),
    (("integrity", "figures"), 1),
    (("scope", "radiation_hierarchy"), 1),
    (("panel", "DESY5"), {}),
    (("panel", "DESY5", "joint", "LCDM", "chi2"), -1),
    (("panel", "DESY5", "joint", "LCDM", "n"), 59),
    (("panel", "DESY5", "joint", "CPL", "k"), 1),
    (("panel", "DESY5", "joint", "CPL", "aic"), 10000),
    (("panel", "DESY5", "joint", "CPL", "bic"), 10000),
    (("panel", "DESY5", "joint", "CPL", "converged"), False),
    (("panel", "DESY5", "joint", "CPL", "parameters"), {}),
    (("panel", "DESY5", "joint", "C-I", "parameters", "beta"), 0),
    (("panel", "DESY5", "joint", "C-I", "components", "rsd"), -1),
    (("panel", "DESY5", "joint", "C-I", "components", "cmb"), 1),
    (("physics", "Union3", "C-III", "beta"), 0),
    (("physics", "Union3", "C-III", "crossings"), "0.6"),
    (("physics", "Union3", "C-III", "density_min"), float("inf")),
    (("physics", "Union3", "C-III", "modes"), 9.0),
    (("physics", "Union3", "C-III", "cs2_min"), None),
])
def test_tamper_killed(path, value):
    e = fixture()
    node = e
    for part in path[:-1]:
        node = node[part]
    node[path[-1]] = value
    assert gate.classify(e, design()) == gate.BLOCKED


@pytest.mark.parametrize("key,value", [
    ("gsl_min", -1), ("density_min", 0), ("gamma", .99), ("ppn_beta", 0),
    ("gdot", .1), ("baryon_coupling", .01), ("conformal_coupling", .01),
    ("vacuum_momentum", .01), ("vacuum_pressure_rest", .01), ("cs2_min", -.1),
    ("constraint", .001), ("refinement", .01), ("growth_ratio", 21), ("k_min", .001),
    ("k_max", .1), ("a_min", .001), ("a_max", .9), ("z_gsl_max", 1099),
])
def test_shared_physics_tamper_killed(key, value):
    e = fixture()
    for model in gate.MODELS[2:]:
        e["physics"]["DESY5"][model][key] = value
    assert gate.classify(e, design()) == gate.BLOCKED


def test_design_tamper_killed():
    d = design()
    d["thresholds"]["constraint_max"] = 1
    assert gate.classify(fixture(), d) == gate.BLOCKED
