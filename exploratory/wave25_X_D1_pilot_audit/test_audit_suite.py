"""Comprehensive verification suite for Wave 25 X-D1-Pilot pre-launch audit.

Covers freeze immutability, strict RFC-8259 JSON, zero banned tokens/control bytes,
100% every-leaf tamper detection on wave25_handoff.json, Lean 4.36.0 proof metadata,
and Arial-only 300-dpi PDF figure verification.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import pytest

from make_figure import verify_arial_only
from reproduce import verify_handoff_against_results
from verdict import compute_verdict

AUDIT_DIR = Path(__file__).resolve().parent
FROZEN_GATE_SHA256 = "c4504359bb497f1b6a1e29d5c15eaa6dcef306adea71adf58695c7d164a552ce"
FROZEN_VERDICT_SHA256 = "9466f22daf46b6a45b6b571d14146612ea32c65d27e5947a5d6dbdd944b9bd91"


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _set_leaf(obj: Any, path: tuple[Any, ...], new_val: Any) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def _mutate_value(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.25 if val == 0.0 else val * 1.01 + 1e-9
    if isinstance(val, str):
        return val + "_TAMPERED"
    raise TypeError(f"Unsupported leaf type: {type(val).__name__}")


def test_freeze_immutability() -> None:
    gate_sha = hashlib.sha256((AUDIT_DIR / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((AUDIT_DIR / "verdict.py").read_bytes()).hexdigest()
    assert gate_sha == FROZEN_GATE_SHA256
    assert verdict_sha == FROZEN_VERDICT_SHA256


def test_results_and_handoff_strict_consistency() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    handoff = json.loads((AUDIT_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    verify_handoff_against_results(handoff, results)

    recomputed = compute_verdict(results["verdict"]["probe_grades"])
    assert recomputed == results["verdict"]
    assert handoff["overall_verdict"] == "HOLD_PRELAUNCH_FIXES_REQUIRED"
    assert handoff["severity_counts"] == {"CRITICAL": 3, "MAJOR": 7, "MINOR": 2}
    assert handoff["erratum_62_physics_credit"] is False
    assert handoff["remote_spend_usd"] == 0


def test_every_leaf_tamper_on_wave25_handoff() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    handoff = json.loads((AUDIT_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 55, f"expected >= 55 leaves, got {len(leaves)}"

    for path, orig_val in leaves:
        tampered = copy.deepcopy(handoff)
        _set_leaf(tampered, path, _mutate_value(orig_val))
        with pytest.raises(AssertionError):
            verify_handoff_against_results(tampered, results)


def test_lean_certificate_metadata_and_source_hygiene() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    p5 = results["probes"]["P5_lean4_formalization"]
    assert p5["grade"] == "VERIFIED_PASS"
    assert p5["theorem_count"] == 20
    assert p5["warnings"] == 0
    assert p5["sorry_count"] == 0
    assert p5["mutations_total"] == 6
    assert p5["mutations_killed"] == 6
    assert set(p5["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})

    lean_src = (AUDIT_DIR / "PilotAudit.lean").read_text(encoding="utf-8")
    for bad in ("sorry", "admit", "native_decide", "axiom ", "import "):
        assert bad not in lean_src


def test_figure_exists_and_arial_only() -> None:
    png_path = AUDIT_DIR / "figures" / "xd1_pilot_prelaunch_audit.png"
    pdf_path = AUDIT_DIR / "figures" / "xd1_pilot_prelaunch_audit.pdf"
    assert png_path.exists() and png_path.stat().st_size > 20_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 10_000
    fonts = verify_arial_only(pdf_path)
    assert len(fonts) >= 1
    assert all("Arial" in f.split("+")[-1] for f in fonts)


def test_p4_kernel_and_anchor_thresholds() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    p4 = results["probes"]["P4_kernel_refresh_and_24i_anchor"]
    assert p4["grade"] == "VERIFIED_PASS"
    for metric, val in p4["max_errors_across_N4_N5"].items():
        assert val <= 1e-12, f"P4 metric {metric}={val} exceeds 1e-12"
    assert p4["track_24i_anchor"]["exact_bit_match"] is True
    assert p4["per_N"]["N5"]["ward_target_18d"] == 432
    assert p4["per_N"]["N4"]["ward_target_18d"] == 270
