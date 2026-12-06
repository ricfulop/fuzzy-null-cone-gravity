"""Frozen Task 0 verdict logic for Wave 26 Track W26-3D (sealed with design_gate.json).

The verdict is a pure function of the branch records in results/branches.json.
It returns one of two values:

* MODULI_STABILIZED_PASS: some physical, in-model branch gives a Minkowski or dS
  vacuum with a positive-definite mass matrix over the full enumerated basis,
  inside perturbative control, with the SM gauge group and three generations kept.
* SCOPED_OBSTRUCTION: every pre-registered branch is reported and none passes.

Malformed or incomplete input raises GateValidationError; it never returns a verdict.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"

VERDICT_PASS = "MODULI_STABILIZED_PASS"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION"

VACUUM_CLASSES = ("MINKOWSKI", "DS", "ADS", "RUNAWAY", "NO_STATIONARY_POINT")
MINKOWSKI_ABS_TOL = 1e-40


class GateValidationError(ValueError):
    """Raised for malformed, incomplete or self-inconsistent input."""


def _reject_constant(token: str) -> float:
    raise GateValidationError(f"non-finite JSON constant {token!r}")


def strict_json_loads(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_constant)


def load_gate() -> Dict[str, Any]:
    with open(GATE_PATH, "r", encoding="utf-8") as fh:
        return strict_json_loads(fh.read())


def _finite(x: Any, name: str) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise GateValidationError(f"{name} must be a number, got {x!r}")
    xf = float(x)
    if not math.isfinite(xf):
        raise GateValidationError(f"{name} is not finite")
    return xf


def _check_record(rec: Dict[str, Any], gate: Dict[str, Any]) -> None:
    """Structural and self-consistency checks applied to every branch record."""
    for key in ("branch_id", "model_class", "control_classification", "vacuum_class",
                "mechanism_in_model", "obstruction_codes"):
        if key not in rec:
            raise GateValidationError(f"record missing {key}")
    classes = gate["field_basis"]["classes"]
    if rec["model_class"] not in classes:
        raise GateValidationError(f"unknown model class {rec['model_class']}")
    if rec["control_classification"] not in ("physical", "synthetic"):
        raise GateValidationError("control_classification must be physical or synthetic")
    if rec["vacuum_class"] not in VACUUM_CLASSES:
        raise GateValidationError(f"unknown vacuum class {rec['vacuum_class']}")
    allowed = set(gate["obstruction_codes"])
    for code in rec["obstruction_codes"]:
        if code not in allowed:
            raise GateValidationError(f"unknown obstruction code {code}")
    if rec["vacuum_class"] in ("MINKOWSKI", "DS", "ADS"):
        n_expected = classes[rec["model_class"]]["n_real_dof_with_dilaton"]
        n = rec.get("n_real_dof")
        if n != n_expected:
            raise GateValidationError(f"n_real_dof {n} != enumerated {n_expected}")
        eig = rec.get("mass_eigenvalues")
        if not isinstance(eig, list) or len(eig) != n_expected:
            raise GateValidationError("mass_eigenvalues must list one value per real DOF")
        vals = [_finite(v, "mass eigenvalue") for v in eig]
        lam_min = _finite(rec.get("lambda_min"), "lambda_min")
        if abs(lam_min - min(vals)) > 1e-9 * max(1.0, max(abs(v) for v in vals)):
            raise GateValidationError("lambda_min disagrees with the eigenvalue list")
        v0 = _finite(rec.get("V0"), "V0")
        if rec["vacuum_class"] == "DS" and not v0 > MINKOWSKI_ABS_TOL:
            raise GateValidationError("DS record with V0 not positive")
        if rec["vacuum_class"] == "ADS" and not v0 < -MINKOWSKI_ABS_TOL:
            raise GateValidationError("ADS record with V0 not negative")
        if rec["vacuum_class"] == "MINKOWSKI" and abs(v0) > MINKOWSKI_ABS_TOL:
            raise GateValidationError("MINKOWSKI record with |V0| above tolerance")
        _finite(rec.get("stationarity_rel_residual"), "stationarity_rel_residual")
        _finite(rec.get("g_s"), "g_s")
        _finite(rec.get("min_im_tau"), "min_im_tau")


def record_passes(rec: Dict[str, Any], gate: Dict[str, Any]) -> bool:
    """True only if this single record meets every pass condition of the gate."""
    if rec["control_classification"] != "physical":
        return False
    if rec["mechanism_in_model"] is not True:
        return False
    if rec["vacuum_class"] not in ("MINKOWSKI", "DS"):
        return False
    cb = gate["control_bounds"]
    if not float(rec["stationarity_rel_residual"]) <= cb["stationarity_rel_residual_max"]:
        return False
    if not float(rec["lambda_min"]) > 0.0:
        return False
    if not float(rec["g_s"]) < cb["g_s_max_exclusive"]:
        return False
    if not float(rec["min_im_tau"]) > cb["min_im_tau_exclusive"]:
        return False
    for flag in ("modular_invariance_ok", "level_matching_ok", "sm_gauge_preserved",
                 "three_generations_preserved"):
        if rec.get(flag) is not True:
            return False
    return True


def evaluate_verdict(results: Dict[str, Any]) -> Dict[str, Any]:
    gate = load_gate()
    branches: List[Dict[str, Any]] = results.get("branches")
    if not isinstance(branches, list) or not branches:
        raise GateValidationError("results must carry a non-empty branches list")
    for rec in branches:
        if not isinstance(rec, dict):
            raise GateValidationError("each branch record must be an object")
        _check_record(rec, gate)
    required = set(gate["pre_registered_branches"].keys())
    seen = {rec["branch_id"].split(":")[0] for rec in branches}
    missing = sorted(required - seen)
    if missing:
        raise GateValidationError(f"pre-registered branches missing: {missing}")
    extra = sorted(seen - required)
    if extra:
        raise GateValidationError(f"unregistered branches present: {extra}")
    passing = [rec["branch_id"] for rec in branches if record_passes(rec, gate)]
    if passing:
        return {"verdict": VERDICT_PASS, "passing_branches": passing}
    for rec in branches:
        if not rec["obstruction_codes"]:
            raise GateValidationError(
                f"branch {rec['branch_id']} neither passes nor names an obstruction code")
    codes = sorted({c for rec in branches for c in rec["obstruction_codes"]})
    return {"verdict": VERDICT_OBSTRUCTION, "passing_branches": [], "obstruction_codes": codes}


def evaluate_from_file(path: Path) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as fh:
        return evaluate_verdict(strict_json_loads(fh.read()))
