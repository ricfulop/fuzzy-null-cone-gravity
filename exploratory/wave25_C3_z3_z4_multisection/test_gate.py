from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from verdict import derive_handoff, validate_handoff, v5_geometry_arithmetic, z3_nontrivial_order_two_residues, z4_charge_ledger


HERE = Path(__file__).resolve().parent
LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


@pytest.fixture(scope="session", autouse=True)
def clean_generated_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink(missing_ok=True)
    for path in sorted(HERE.rglob("__pycache__"), key=lambda item: len(item.parts), reverse=True):
        if path.is_dir():
            shutil.rmtree(path)


def load_gate():
    return json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))


def load_handoff():
    return json.loads((HERE / "handoff.json").read_text(encoding="utf-8"))


def test_strict_json_and_frozen_baseline():
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    gate = json.loads(raw, parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute"]["runs_authorized"] == 0
    assert gate["compute"]["remote_spend_usd"] == 0


def test_group_and_operator_arithmetic():
    charges = load_gate()["target_z4_charge_assignment_mod4"]
    assert z3_nontrivial_order_two_residues() == []
    assert z4_charge_ledger(charges) == load_gate()["target_operator_charge_mod4"]
    assert [charges[k] % 2 for k in ("10_matter", "5bar_matter", "5_Hu", "5bar_Hd")] == [1, 1, 0, 0]
    assert v5_geometry_arithmetic() == {
        "ambient_dimension": 6,
        "codimension": 2,
        "fourfold_dimension": 4,
        "p3_adjunction_coefficient": 0,
        "v5_adjunction_coefficient": 0,
        "fiber_adjunction_coefficient": 0,
        "fiber_degree": 4,
    }


def test_handoff_matches_derived_headlines():
    gate = load_gate()
    data = load_handoff()
    assert data == derive_handoff(gate)
    assert validate_handoff(data, gate)


def test_each_serialized_handoff_headline_is_tamper_evident():
    gate = load_gate()
    data = load_handoff()
    for key, value in data.items():
        altered = copy.deepcopy(data)
        altered[key] = {"tampered": True} if isinstance(value, dict) else "tampered"
        assert not validate_handoff(altered, gate), key


def test_handoff_charge_mutation_is_rejected():
    gate = load_gate()
    altered = copy.deepcopy(gate)
    altered["target_z4_charge_assignment_mod4"]["10_matter"] = 2
    assert not validate_handoff(load_handoff(), altered)


def test_lean_pure_init_certificate():
    env = dict(os.environ)
    env.update({"ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    result = subprocess.run([str(LEAN), str(HERE / "ChargeGate.lean")], capture_output=True, text=True, env=env, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    output = result.stdout + result.stderr
    assert "sorry" not in output
    assert "warning:" not in output.lower()
    assert output.count("does not depend on any axioms") == 15
    assert "depends on axioms" not in output


def test_three_live_lean_mutations_fail():
    source = (HERE / "ChargeGate.lean").read_text(encoding="utf-8")
    mutations = [
        source.replace("(2 * q) % 3", "(2 * q) % 4", 1),
        source.replace("chargeSumMod4 [1, 1, 1] = 3", "chargeSumMod4 [1, 1, 1] = 0", 1),
        source.replace("chargeSumMod4 [1, 1, 1, 1] = 0", "chargeSumMod4 [1, 1, 1, 1] = 1", 1),
    ]
    assert all(mutant != source for mutant in mutations)
    env = dict(os.environ)
    env.update({"ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    for index, mutant in enumerate(mutations):
        path = HERE / f"_lean_mutation_{index}.lean"
        try:
            path.write_text(mutant, encoding="utf-8")
            result = subprocess.run([str(LEAN), str(path)], capture_output=True, text=True, env=env, check=False)
            assert result.returncode != 0, f"mutation {index} unexpectedly compiled"
        finally:
            path.unlink(missing_ok=True)


def test_no_generated_bytecode_remains():
    assert not list(HERE.rglob("*.pyc"))
    assert not list(HERE.rglob("__pycache__"))
