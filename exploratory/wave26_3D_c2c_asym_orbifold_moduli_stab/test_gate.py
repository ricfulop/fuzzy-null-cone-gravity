"""Frozen Task 0 contract and mutation tests for W26-3D (sealed with design_gate.json).

These tests use synthetic records only; they check that the verdict logic accepts
a record meeting every gate condition and rejects each single-condition mutation.
"""

from __future__ import annotations

import copy
import math
import sys
from pathlib import Path
from typing import Any, Dict

import pytest

LANE_DIR = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import (  # noqa: E402
    GateValidationError,
    VERDICT_OBSTRUCTION,
    VERDICT_PASS,
    evaluate_verdict,
    load_gate,
    strict_json_loads,
)

BANNED = chr(111) + chr(114) + chr(120)


def _passing_record() -> Dict[str, Any]:
    eig = [0.5 + 0.1 * k for k in range(14)]
    return {
        "branch_id": "B1_in_model_condensation:synthetic_pass",
        "model_class": "DFP_CLASS_0",
        "control_classification": "physical",
        "mechanism_in_model": True,
        "vacuum_class": "DS",
        "V0": 1e-3,
        "n_real_dof": 14,
        "mass_eigenvalues": eig,
        "lambda_min": min(eig),
        "stationarity_rel_residual": 1e-30,
        "g_s": 0.7,
        "min_im_tau": 1.2,
        "modular_invariance_ok": True,
        "level_matching_ok": True,
        "sm_gauge_preserved": True,
        "three_generations_preserved": True,
        "obstruction_codes": [],
    }


def _filler(bid: str) -> Dict[str, Any]:
    return {
        "branch_id": f"{bid}:filler",
        "model_class": "DFP_CLASS_0",
        "control_classification": "physical",
        "mechanism_in_model": True,
        "vacuum_class": "RUNAWAY",
        "obstruction_codes": ["DINE_SEIBERG_RUNAWAY"],
    }


def _results(main: Dict[str, Any]) -> Dict[str, Any]:
    gate = load_gate()
    others = [_filler(b) for b in gate["pre_registered_branches"] if b != "B1_in_model_condensation"]
    return {"branches": [main] + others}


def test_gate_is_strict_json_and_clean():
    with open(LANE_DIR / "design_gate.json", "r", encoding="utf-8") as fh:
        text = fh.read()
    gate = strict_json_loads(text)
    assert gate["verdict_enum"] == [VERDICT_PASS, VERDICT_OBSTRUCTION]
    assert BANNED not in text.lower()


def test_gate_field_basis_counts():
    gate = load_gate()
    classes = gate["field_basis"]["classes"]
    for name, c in classes.items():
        assert sum(c["real_moduli_per_plane"]) == 2 * c["n_mod_complex"], name
        assert c["n_real_dof_with_dilaton"] == 2 * (c["n_mod_complex"] + 1), name
        assert len(c["complex_moduli"]) == c["n_mod_complex"], name
    assert classes["DFP_CLASS_0"]["n_real_dof_with_dilaton"] == 14
    assert gate["mutation_requirements"]["min_verdict_mutations"] >= 8
    assert gate["lean_requirements"]["min_theorems"] >= 12
    assert gate["lean_requirements"]["min_live_mutations_killed"] >= 8
    assert len(gate["pre_registered_branches"]) == 8


def test_baseline_synthetic_pass_record_passes():
    out = evaluate_verdict(_results(_passing_record()))
    assert out["verdict"] == VERDICT_PASS


def test_all_obstructed_gives_scoped_obstruction():
    rec = _passing_record()
    rec["vacuum_class"] = "ADS"
    rec["V0"] = -1e-3
    rec["obstruction_codes"] = ["ADS_ONLY_NO_CONTROLLED_UPLIFT"]
    out = evaluate_verdict(_results(rec))
    assert out["verdict"] == VERDICT_OBSTRUCTION
    assert "ADS_ONLY_NO_CONTROLLED_UPLIFT" in out["obstruction_codes"]


FLIP_MUTATIONS = {
    "M01_gs_ge_1": lambda r: r.update(g_s=1.0),
    "M02_im_tau_le_1": lambda r: r.update(min_im_tau=1.0),
    "M03_lambda_min_nonpositive": lambda r: (r["mass_eigenvalues"].__setitem__(0, 0.0),
                                             r.update(lambda_min=0.0)),
    "M04_ads_class": lambda r: r.update(vacuum_class="ADS", V0=-1e-3),
    "M06_residual_too_big": lambda r: r.update(stationarity_rel_residual=1e-12),
    "M07_synthetic": lambda r: r.update(control_classification="synthetic"),
    "M08_modular_invariance_false": lambda r: r.update(modular_invariance_ok=False),
    "M09_level_matching_false": lambda r: r.update(level_matching_ok=False),
    "M10_sm_gauge_false": lambda r: r.update(sm_gauge_preserved=False),
    "M14_mechanism_not_in_model": lambda r: r.update(mechanism_in_model=False),
    "M15_three_generations_false": lambda r: r.update(three_generations_preserved=False),
}


@pytest.mark.parametrize("name", sorted(FLIP_MUTATIONS))
def test_flip_mutation_is_not_pass(name):
    rec = copy.deepcopy(_passing_record())
    FLIP_MUTATIONS[name](rec)
    rec["obstruction_codes"] = ["CONTROL_VIOLATION"]
    out = evaluate_verdict(_results(rec))
    assert out["verdict"] == VERDICT_OBSTRUCTION, name


def _raise_dof(r):
    r["n_real_dof"] = 26
    r["mass_eigenvalues"] = [1.0] * 26
    r["lambda_min"] = 1.0


def _raise_sign(r):
    r["V0"] = -1e-3


def _raise_nan(r):
    r["mass_eigenvalues"][3] = math.nan


RAISE_MUTATIONS = {
    "M05_dof_26_premise": _raise_dof,
    "M11_v0_sign_inconsistent": _raise_sign,
    "M12_nan_eigenvalue": _raise_nan,
}


@pytest.mark.parametrize("name", sorted(RAISE_MUTATIONS))
def test_raise_mutation(name):
    rec = copy.deepcopy(_passing_record())
    RAISE_MUTATIONS[name](rec)
    with pytest.raises(GateValidationError):
        evaluate_verdict(_results(rec))


def test_M13_missing_branch_raises():
    res = _results(_passing_record())
    res["branches"] = [b for b in res["branches"] if not b["branch_id"].startswith("B6_")]
    with pytest.raises(GateValidationError):
        evaluate_verdict(res)


def test_M16_unregistered_branch_raises():
    res = _results(_passing_record())
    extra = _filler("B9_unregistered")
    res["branches"].append(extra)
    with pytest.raises(GateValidationError):
        evaluate_verdict(res)


def test_M17_obstruction_without_code_raises():
    rec = _passing_record()
    rec["vacuum_class"] = "ADS"
    rec["V0"] = -1e-3
    rec["obstruction_codes"] = []
    with pytest.raises(GateValidationError):
        evaluate_verdict(_results(rec))


def test_M18_unknown_code_raises():
    rec = _passing_record()
    rec["obstruction_codes"] = ["NOT_A_CODE"]
    with pytest.raises(GateValidationError):
        evaluate_verdict(_results(rec))


def test_nan_json_constant_rejected():
    with pytest.raises(GateValidationError):
        strict_json_loads('{"x": NaN}')


def test_mutation_count_meets_gate():
    gate = load_gate()
    n = len(FLIP_MUTATIONS) + len(RAISE_MUTATIONS) + 4
    assert n >= gate["mutation_requirements"]["min_verdict_mutations"]
