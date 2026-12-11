import ast
from copy import deepcopy
from pathlib import Path

import pytest


SOURCE = Path(__file__).resolve().parents[1] / "verdict.py"
NAMESPACE = {}
exec(compile(SOURCE.read_text(), str(SOURCE), "exec"), NAMESPACE)
classify = NAMESPACE["classify"]


def allowed_evidence():
    return {
        "schema": 1, "baseline": "dcb589b52578da2f167aea38dc118fdf794c2d74",
        "W": 411, "regulators": ["R1", "R2", "R3", "R4"],
        "b1": {"spin_cap": 60, "mp_digits": 50, "full_helicity": True,
               "continuum_mass": True, "all_spin": True, "two_sided": True,
               "full_crossing": True, "vs_margin": 0.1, "negative_g2_margin": 0.1,
               "finite_spin_fail": True},
        "b2": {"width_domain": [0.1, 1], "onset_domain": [1, 4], "no_narrow_poles": True,
               "normalized_model": True, "full_class": False, "covered_witness": True,
               "strict_separation": None, "null_residual": 1e-10},
        "b3": {"cut_relative_error": 1e-10, "full_nonfactorized": True,
               "matching": False, "c2_unique": False, "reference_interval": [-1, 1],
               "prescription_table": [{"mIR": x, "bounds": None}
                                      for x in (0.01, 0.0001, 0.000001, 0.00000001)]},
        "audit": {"lean_axiom_free": 24, "lean_mutations": 24, "gigalean_get_pins": 4,
                  "paid_spend": 0, "github_publication": False, "vbm_writes": 0},
    }


def test_zero_import_hygiene():
    tree = ast.parse(SOURCE.read_text())
    forbidden = {"__import__", "open", "eval", "exec", "compile", "globals", "getattr"}
    assert not any(isinstance(node, (ast.Import, ast.ImportFrom)) for node in ast.walk(tree))
    assert not {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)} & forbidden


def test_all_three_states():
    e = allowed_evidence()
    pristine = deepcopy(e)
    assert classify(e) == NAMESPACE["ALLOWED"]
    assert e == pristine
    e["b2"].update(full_class=True, covered_witness=False, strict_separation=0.1)
    assert classify(e) == NAMESPACE["OBSTRUCTED"]
    e["b1"]["all_spin"] = False
    assert classify(e) == NAMESPACE["PARTIAL"]


@pytest.mark.parametrize("path,value,raises", [
    (("schema",), True, True), (("schema",), 2, True),
    (("baseline",), "wrong", True), (("W",), 410, True),
    (("regulators", 3), "R3", True),
    (("b1", "spin_cap"), 58, True), (("b1", "spin_cap"), 61, True),
    (("b1", "mp_digits"), 44, True),
    (("b1", "full_helicity"), False, False), (("b1", "all_spin"), False, False),
    (("b1", "continuum_mass"), False, False), (("b1", "two_sided"), False, False),
    (("b1", "full_crossing"), False, False), (("b1", "finite_spin_fail"), False, False),
    (("b1", "finite_spin_fail"), 1, True),
    (("b1", "vs_margin"), 0, False), (("b1", "vs_margin"), float("inf"), True),
    (("b1", "negative_g2_margin"), None, False),
    (("b2", "width_domain", 0), 0.2, True), (("b2", "onset_domain", 1), 3, True),
    (("b2", "no_narrow_poles"), False, True), (("b2", "normalized_model"), False, True),
    (("b2", "covered_witness"), False, False), (("b2", "strict_separation"), 0.1, True),
    (("b2", "null_residual"), 1e-7, True), (("b2", "null_residual"), float("nan"), True),
    (("b3", "matching"), True, True), (("b3", "c2_unique"), True, True),
    (("b3", "reference_interval", 1), 0.9, True),
    (("b3", "cut_relative_error"), 1e-5, True),
    (("b3", "prescription_table", 0, "mIR"), 0.02, True),
    (("b3", "prescription_table", 0, "bounds"), [-1, 1], True),
    (("audit", "lean_axiom_free"), 23, False), (("audit", "lean_mutations"), 23, False),
    (("audit", "gigalean_get_pins"), 3, False), (("audit", "paid_spend"), 0.01, True),
    (("audit", "github_publication"), True, True), (("audit", "vbm_writes"), 1, True),
])
def test_live_tamper(path, value, raises):
    e = allowed_evidence()
    field = e
    for key in path[:-1]:
        field = field[key]
    field[path[-1]] = value
    if raises:
        with pytest.raises(ValueError):
            classify(e)
    else:
        assert classify(e) == NAMESPACE["PARTIAL"]


@pytest.mark.parametrize("unexpected", [False, True])
def test_record_shape(unexpected):
    e = allowed_evidence()
    if unexpected:
        e["b1"]["extra"] = 0
    else:
        del e["b1"]["all_spin"]
    with pytest.raises(ValueError):
        classify(e)
