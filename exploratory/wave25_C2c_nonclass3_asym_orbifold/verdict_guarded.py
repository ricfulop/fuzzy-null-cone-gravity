"""Acyclic guarded verdict wrapper for Wave 25 Lane C2c (D01).

Preserves all frozen Task-0 (3869d89d) files 100% byte-identical and adds:
- D00_M1: hard-coded SHA-256 verification of frozen design_gate.json, verdict.py,
  test_gate.py, and provenance_record.json.
- D00_m2: exact rational enforcement of certified_ReS_exact inside the frozen
  inclusive racetrack window [1/2, 7/2] (from design_gate.json).
"""

from __future__ import annotations

import hashlib
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, Mapping

from verdict import (
    GateValidationError,
    VERDICT_INCOMPLETE_OR_FAILED,
    evaluate_from_result_files,
    evaluate_verdict,
    strict_json_loads,
)


FROZEN_TASK0_SHA256: Dict[str, str] = {
    "design_gate.json": "6c2214a1593786b7554b70b96d344e691a083b5fb1523e3fafeaf71b4ae7af42",
    "verdict.py": "972037cb5089721404ad7f0dd4916944dce9c9cb7a7f3a6e8052ba6ef1f555f0",
    "test_gate.py": "cd960daf84e3b59c3c8d73f338fd7180e6e9531d7c8df6acc7528686df44c59d",
    "provenance_record.json": "4434d6c73219ce3e90707516f16943541cc4dd38cfdf73ff7b94f279d57ca018",
}


def verify_frozen_task0_custody(lane_dir: Path) -> Dict[str, str]:
    """Fail-closed check that all 4 frozen Task-0 files match commit 3869d89d."""
    actual: Dict[str, str] = {}
    for fname, expected in FROZEN_TASK0_SHA256.items():
        fpath = lane_dir / fname
        if not fpath.is_file():
            raise GateValidationError(f"Frozen Task-0 file missing: {fname}")
        digest = hashlib.sha256(fpath.read_bytes()).hexdigest()
        if digest != expected:
            raise GateValidationError(
                f"Frozen Task-0 custody violation on {fname}: {digest} != {expected}"
            )
        actual[fname] = digest
    return actual


def evaluate_guarded_from_records(
    probe_records: Mapping[str, Mapping[str, Any]],
    lane_dir: Path,
    *,
    manifest_witness_hashes: Mapping[str, str] | None = None,
) -> Dict[str, Any]:
    """Verify frozen D00 custody, enforce P4 exact [1/2, 7/2] window, then call frozen verdict.py."""
    custody = verify_frozen_task0_custody(lane_dir)
    gate = strict_json_loads((lane_dir / "design_gate.json").read_text(encoding="utf-8"))

    # D00_m2: enforce certified_ReS_exact inside frozen inclusive window [1/2, 7/2]
    win_lo = Fraction(gate["primary_candidate"]["racetrack_ReS_window"][0])
    win_hi = Fraction(gate["primary_candidate"]["racetrack_ReS_window"][1])
    p4 = probe_records.get("P4_holomorphic_masses_and_dilaton_racetrack")
    if isinstance(p4, Mapping) and "certified_ReS_exact" in p4 and type(p4["certified_ReS_exact"]) is str:
        try:
            re_s = Fraction(p4["certified_ReS_exact"])
        except Exception as exc:
            return {
                "verdict": VERDICT_INCOMPLETE_OR_FAILED,
                "link3_full_pass_granted": False,
                "derived_grades": {},
                "errors": [f"P4 certified_ReS_exact invalid Fraction: {exc}"],
                "task0_custody": custody,
            }
        if not (win_lo <= re_s <= win_hi):
            return {
                "verdict": VERDICT_INCOMPLETE_OR_FAILED,
                "link3_full_pass_granted": False,
                "derived_grades": {},
                "errors": [
                    f"P4 certified_ReS_exact={re_s} outside frozen racetrack_ReS_window [{win_lo}, {win_hi}]"
                ],
                "task0_custody": custody,
            }

    out = evaluate_verdict(probe_records, gate, manifest_witness_hashes=manifest_witness_hashes)
    out["task0_custody"] = custody
    return out


def evaluate_guarded_from_manifest(manifest_path: Path, lane_dir: Path) -> Dict[str, Any]:
    """Production guarded entry point verifying frozen D00 custody + manifest SHAs + D00_m2."""
    custody = verify_frozen_task0_custody(lane_dir)
    gate_path = lane_dir / "design_gate.json"
    gate = strict_json_loads(gate_path.read_text(encoding="utf-8"))
    res = evaluate_from_result_files(manifest_path, gate_path)
    # Re-check D00_m2 directly from the pinned P4 file
    manifest = strict_json_loads(manifest_path.read_text(encoding="utf-8"))
    p4_rel = manifest["probes"]["P4_holomorphic_masses_and_dilaton_racetrack"]["file"]
    p4_rec = strict_json_loads((manifest_path.parent / p4_rel).read_text(encoding="utf-8"))
    win_lo = Fraction(gate["primary_candidate"]["racetrack_ReS_window"][0])
    win_hi = Fraction(gate["primary_candidate"]["racetrack_ReS_window"][1])
    re_s = Fraction(p4_rec["certified_ReS_exact"])
    if not (win_lo <= re_s <= win_hi):
        return {
            "verdict": VERDICT_INCOMPLETE_OR_FAILED,
            "link3_full_pass_granted": False,
            "derived_grades": res.get("derived_grades", {}),
            "errors": [
                f"P4 certified_ReS_exact={re_s} outside frozen racetrack_ReS_window [{win_lo}, {win_hi}]"
            ],
            "task0_custody": custody,
        }
    res["task0_custody"] = custody
    return res
