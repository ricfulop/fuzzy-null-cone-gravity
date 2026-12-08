"""Frozen Task-0 3-way verdict reducer for Wave 36 Track W36-A.

This module is sealed with design_gate.json, test_gate.py, and conftest.py
before any domain computation code is written.

Verdict enum:
  - CONSTRUCTIVE_NONGEOMETRIC_ISLAND_CANDIDATE:
      At least one physical, modular-invariant, level-matched, tachyon-free 4D
      non-geometric worldsheet CFT candidate simultaneously satisfies all four
      gates: zero geometric moduli (n_geom = 0), controlled 1-loop and 2-loop
      CC, 3-generation chiral SM with asymptotically free QCD and no light
      exotics, and weakly coupled (g_s < 1) positive-definite Minkowski/dS
      dilaton stabilization passing fifth-force and KK bounds.
  - HOLD_EXACT_OPEN_GAP:
      Zero candidates pass all four gates simultaneously, AND at least one
      pre-registered in-scope candidate/repair carries status OPEN_GAP (or
      UNCLOSED_IN_SCOPE_GAP) rather than a verified obstruction.
  - SCOPED_OBSTRUCTION_NONGEOMETRIC_ISLAND:
      Zero candidates pass all four gates simultaneously, every pre-registered
      candidate/repair is evaluated with verified obstruction codes (zero open
      in-scope gaps), and the audited Wave 25 Link-1 floor verifies 5/5 files.

Malformed, missing, non-finite, or self-inconsistent inputs raise
GateValidationError (fail closed).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
GATE_PATH = LANE_DIR / "design_gate.json"

VERDICT_CONSTRUCTIVE = "CONSTRUCTIVE_NONGEOMETRIC_ISLAND_CANDIDATE"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION_NONGEOMETRIC_ISLAND"
ALLOWED_VERDICTS = (VERDICT_CONSTRUCTIVE, VERDICT_HOLD, VERDICT_OBSTRUCTION)

ALLOWED_STATUSES = ("PASS_ALL", "OBSTRUCTED", "OPEN_GAP")
ALLOWED_VACUUM_CLASSES = ("MINKOWSKI", "DS", "ADS", "RUNAWAY", "SADDLE", "NO_VACUUM")


class GateValidationError(ValueError):
    """Raised whenever input payload violates frozen gate invariants."""


def _reject_nonfinite_constant(token: str) -> float:
    raise GateValidationError(f"Non-finite RFC-8259 JSON token rejected: {token!r}")


def strict_json_loads(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_nonfinite_constant)


def strict_json_dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def load_gate(gate_path: Path | None = None) -> dict[str, Any]:
    path = GATE_PATH if gate_path is None else gate_path
    return strict_json_loads(path.read_text(encoding="utf-8"))


def _require_bool(val: Any, name: str) -> bool:
    if not isinstance(val, bool):
        raise GateValidationError(f"{name} must be bool, got {type(val).__name__}")
    return val


def _require_int(val: Any, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise GateValidationError(f"{name} must be int, got {val!r}")
    return val


def _require_finite(val: Any, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise GateValidationError(f"{name} must be finite number, got {val!r}")
    out = float(val)
    if not math.isfinite(out):
        raise GateValidationError(f"{name} must be finite, got {val!r}")
    return out


def _validate_honesty_floor(honesty: dict[str, Any], gate: dict[str, Any]) -> None:
    if not isinstance(honesty, dict):
        raise GateValidationError("honesty_floor must be a dict")
    req = gate["honesty_floor_required"]
    for key, expected in req.items():
        if key not in honesty:
            raise GateValidationError(f"honesty_floor missing required key {key!r}")
        if honesty[key] != expected:
            raise GateValidationError(
                f"honesty_floor[{key!r}] = {honesty[key]!r} violates frozen floor {expected!r}"
            )


def _validate_link1_floor(link1: dict[str, Any], gate: dict[str, Any]) -> None:
    if not isinstance(link1, dict):
        raise GateValidationError("link1_floor must be a dict")
    expected_keys = set(gate["pinned_wave25_link1_files"].keys())
    verified_files = link1.get("verified_files")
    if not isinstance(verified_files, dict):
        raise GateValidationError("link1_floor.verified_files must be a dict")
    if set(verified_files.keys()) != expected_keys:
        raise GateValidationError(
            f"link1_floor.verified_files keys mismatch: got {sorted(verified_files.keys())}, "
            f"expected {sorted(expected_keys)}"
        )
    for key, spec in gate["pinned_wave25_link1_files"].items():
        entry = verified_files[key]
        if not isinstance(entry, dict):
            raise GateValidationError(f"link1_floor.verified_files[{key!r}] must be dict")
        if entry.get("sha256") != spec["sha256"]:
            raise GateValidationError(
                f"Link-1 SHA-256 mismatch on {key}: got {entry.get('sha256')!r}, "
                f"expected {spec['sha256']!r}"
            )
        if _require_bool(entry.get("exact_fraction_checks_passed"), f"link1.{key}.exact_fraction_checks_passed") is not True:
            raise GateValidationError(f"Link-1 exact Fraction check failed on {key}")
    if _require_bool(link1.get("all_5_files_verified"), "link1_floor.all_5_files_verified") is not True:
        raise GateValidationError("link1_floor.all_5_files_verified must be True")


def candidate_passes_all_gates(rec: dict[str, Any], gate: dict[str, Any]) -> bool:
    """Evaluate whether a validated candidate record passes all four W36-A gates."""
    thr = gate["simultaneous_pass_thresholds"]
    if rec["control_classification"] != "physical":
        return False
    if rec["mechanism_in_model"] is not True:
        return False
    if rec["n_geom_moduli"] != thr["n_geom_moduli_exact"]:
        return False
    if rec["modular_invariance_ok"] is not True:
        return False
    if rec["modular_invariance_rel_err"] > thr["modular_invariance_max_rel_err"]:
        return False
    if rec["level_matched"] is not True:
        return False
    if rec["tachyon_free"] is not True:
        return False
    v1_ok = (rec["v1_pointwise_zero"] is True) or (
        abs(rec["v1_over_mp4"]) <= thr["cc_v1_over_mp4_max"]
    )
    if not v1_ok:
        return False
    if rec["two_loop_v2_suppressed"] is not True:
        return False
    if rec["sm_gauge_group"] is not True:
        return False
    if rec["chiral_generations"] != thr["chiral_generations_exact"]:
        return False
    if rec["no_light_exotics"] is not True:
        return False
    if rec["qcd_asymptotically_free"] is not True:
        return False
    if rec["vacuum_class"] not in ("MINKOWSKI", "DS"):
        return False
    if rec["dilaton_stabilized_min"] is not True:
        return False
    if not (0.0 < rec["g_s"] < thr["g_s_max_exclusive"]):
        return False
    if not (rec["lambda_min_mass2"] > 0.0):
        return False
    if rec["fifth_force_and_kk_pass"] is not True:
        return False
    return True


def _validate_candidate(rec: dict[str, Any], gate: dict[str, Any]) -> None:
    if not isinstance(rec, dict):
        raise GateValidationError("Each candidate record must be a dict")
    required = (
        "candidate_id",
        "control_classification",
        "mechanism_in_model",
        "status",
        "n_geom_moduli",
        "modular_invariance_ok",
        "modular_invariance_rel_err",
        "level_matched",
        "tachyon_free",
        "v1_pointwise_zero",
        "v1_over_mp4",
        "two_loop_v2_suppressed",
        "sm_gauge_group",
        "chiral_generations",
        "no_light_exotics",
        "qcd_asymptotically_free",
        "vacuum_class",
        "dilaton_stabilized_min",
        "g_s",
        "lambda_min_mass2",
        "fifth_force_and_kk_pass",
        "obstruction_codes",
    )
    for key in required:
        if key not in rec:
            raise GateValidationError(f"Candidate {rec.get('candidate_id')!r} missing {key!r}")

    cid = rec["candidate_id"]
    if rec["control_classification"] not in ("physical", "synthetic"):
        raise GateValidationError(f"{cid}: invalid control_classification")
    _require_bool(rec["mechanism_in_model"], f"{cid}.mechanism_in_model")
    if rec["status"] not in ALLOWED_STATUSES:
        raise GateValidationError(f"{cid}: invalid status {rec['status']!r}")
    n_geom = _require_int(rec["n_geom_moduli"], f"{cid}.n_geom_moduli")
    if n_geom < 0:
        raise GateValidationError(f"{cid}: n_geom_moduli must be >= 0")

    _require_bool(rec["modular_invariance_ok"], f"{cid}.modular_invariance_ok")
    mod_err = _require_finite(rec["modular_invariance_rel_err"], f"{cid}.modular_invariance_rel_err")
    if mod_err < 0.0:
        raise GateValidationError(f"{cid}: modular_invariance_rel_err must be >= 0")
    _require_bool(rec["level_matched"], f"{cid}.level_matched")
    _require_bool(rec["tachyon_free"], f"{cid}.tachyon_free")
    v1_zero = _require_bool(rec["v1_pointwise_zero"], f"{cid}.v1_pointwise_zero")
    v1_val = _require_finite(rec["v1_over_mp4"], f"{cid}.v1_over_mp4")
    if v1_zero and v1_val != 0.0:
        raise GateValidationError(f"{cid}: v1_pointwise_zero=True requires v1_over_mp4 == 0.0")
    _require_bool(rec["two_loop_v2_suppressed"], f"{cid}.two_loop_v2_suppressed")
    _require_bool(rec["sm_gauge_group"], f"{cid}.sm_gauge_group")
    ngen = _require_int(rec["chiral_generations"], f"{cid}.chiral_generations")
    if ngen < 0:
        raise GateValidationError(f"{cid}: chiral_generations must be >= 0")
    _require_bool(rec["no_light_exotics"], f"{cid}.no_light_exotics")
    _require_bool(rec["qcd_asymptotically_free"], f"{cid}.qcd_asymptotically_free")

    if rec["vacuum_class"] not in ALLOWED_VACUUM_CLASSES:
        raise GateValidationError(f"{cid}: invalid vacuum_class {rec['vacuum_class']!r}")
    _require_bool(rec["dilaton_stabilized_min"], f"{cid}.dilaton_stabilized_min")
    g_s = _require_finite(rec["g_s"], f"{cid}.g_s")
    if g_s < 0.0:
        raise GateValidationError(f"{cid}: g_s must be >= 0")
    _require_finite(rec["lambda_min_mass2"], f"{cid}.lambda_min_mass2")
    _require_bool(rec["fifth_force_and_kk_pass"], f"{cid}.fifth_force_and_kk_pass")

    codes = rec["obstruction_codes"]
    if not isinstance(codes, list):
        raise GateValidationError(f"{cid}: obstruction_codes must be a list")
    allowed_codes = set(gate["obstruction_codes"])
    for code in codes:
        if code not in allowed_codes:
            raise GateValidationError(f"{cid}: unknown obstruction code {code!r}")

    passes = candidate_passes_all_gates(rec, gate)
    if rec["status"] == "PASS_ALL":
        if not passes:
            raise GateValidationError(f"{cid}: status=PASS_ALL contradicts failed gate checks")
        if len(codes) != 0:
            raise GateValidationError(f"{cid}: status=PASS_ALL must have empty obstruction_codes")
    elif rec["status"] == "OBSTRUCTED":
        if passes:
            raise GateValidationError(f"{cid}: status=OBSTRUCTED contradicts passing all gates")
        if len(codes) == 0:
            raise GateValidationError(f"{cid}: status=OBSTRUCTED must provide >= 1 obstruction_codes")
        if "UNCLOSED_IN_SCOPE_GAP" in codes:
            raise GateValidationError(f"{cid}: OBSTRUCTED record cannot contain UNCLOSED_IN_SCOPE_GAP")
    elif rec["status"] == "OPEN_GAP":
        if passes:
            raise GateValidationError(f"{cid}: status=OPEN_GAP contradicts passing all gates")
        if "UNCLOSED_IN_SCOPE_GAP" not in codes:
            raise GateValidationError(f"{cid}: status=OPEN_GAP must include UNCLOSED_IN_SCOPE_GAP")


def evaluate_verdict(payload: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compute the certified 3-way W36-A verdict from a structured evidence payload."""
    g = load_gate() if gate is None else gate
    if not isinstance(payload, dict):
        raise GateValidationError("Payload must be a JSON object")

    _validate_honesty_floor(payload.get("honesty_floor"), g)
    _validate_link1_floor(payload.get("link1_floor"), g)

    candidates = payload.get("candidates")
    if not isinstance(candidates, list) or len(candidates) == 0:
        raise GateValidationError("candidates must be a non-empty list")

    seen_ids: list[str] = []
    passing_ids: list[str] = []
    open_gap_ids: list[str] = []
    obstructed_ids: list[str] = []

    for rec in candidates:
        _validate_candidate(rec, g)
        cid = rec["candidate_id"]
        if cid in seen_ids:
            raise GateValidationError(f"Duplicate candidate_id {cid!r}")
        seen_ids.append(cid)
        if candidate_passes_all_gates(rec, g):
            passing_ids.append(cid)
        elif rec["status"] == "OPEN_GAP":
            open_gap_ids.append(cid)
        else:
            obstructed_ids.append(cid)

    required_ids = set(g["pre_registered_candidates"])
    missing = sorted(required_ids - set(seen_ids))
    if missing:
        raise GateValidationError(f"Missing pre-registered candidates: {missing}")

    if passing_ids:
        verdict = VERDICT_CONSTRUCTIVE
        reason = f"{len(passing_ids)} candidate(s) passed all four simultaneous W36-A gates"
    elif open_gap_ids:
        verdict = VERDICT_HOLD
        reason = f"0 passing candidates; {len(open_gap_ids)} pre-registered candidate(s) remain OPEN_GAP"
    else:
        verdict = VERDICT_OBSTRUCTION
        reason = (
            f"0/{len(seen_ids)} candidates pass all four W36-A gates simultaneously; "
            f"all {len(obstructed_ids)} pre-registered classes and repairs closed by verified obstructions"
        )

    return {
        "track": g["track"],
        "gate_id": g["gate_id"],
        "verdict": verdict,
        "reason": reason,
        "passing_candidates": passing_ids,
        "open_gap_candidates": open_gap_ids,
        "obstructed_candidates": obstructed_ids,
        "total_candidates_evaluated": len(seen_ids),
        "honesty_floor": dict(g["honesty_floor_required"]),
    }
