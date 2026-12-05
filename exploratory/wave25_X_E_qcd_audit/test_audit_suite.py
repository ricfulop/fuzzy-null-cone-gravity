"""Comprehensive verification suite for Wave 25 X-E-QCD pre-sweep audit."""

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
FROZEN_GATE_SHA256 = "d8ff6a8fcb3072a44845701cfb26f3440922acee0ecabb3aaaf61b9775277d5b"
FROZEN_VERDICT_SHA256 = "f13378bee800ae30a4742ab470032e7bf08897cb5855bd7f3970d157ffee423c"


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
    assert hashlib.sha256((AUDIT_DIR / "design_gate.json").read_bytes()).hexdigest() == FROZEN_GATE_SHA256
    assert hashlib.sha256((AUDIT_DIR / "verdict.py").read_bytes()).hexdigest() == FROZEN_VERDICT_SHA256


def test_results_and_handoff_strict_consistency() -> None:
    results = json.loads((AUDIT_DIR / "results.json").read_text(encoding="utf-8"))
    handoff = json.loads((AUDIT_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    verify_handoff_against_results(handoff, results)

    recomputed = compute_verdict(results["verdict"]["probe_grades"])
    assert recomputed == results["verdict"]
    assert handoff["overall_verdict"] == "HOLD_PRESWEEP_FIXES_REQUIRED"
    assert handoff["severity_counts_pinned_0b6a2d4"] == {"CRITICAL": 3, "MAJOR": 2, "MINOR": 2}
    assert handoff["severity_counts_live_b5df557"] == {"CRITICAL": 1, "MAJOR": 1, "MINOR": 2}
    assert handoff["gate_5_open"] is True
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
    q5 = results["probes"]["Q5_lean4_formalization"]
    assert q5["grade"] == "VERIFIED_PASS"
    assert q5["theorem_count"] == 20
    assert q5["warnings"] == 0
    assert q5["sorry_count"] == 0
    assert q5["mutations_total"] == 6
    assert q5["mutations_killed"] == 6
    assert set(q5["axioms_used"]).issubset({"propext", "Classical.choice", "Quot.sound"})

    lean_src = (AUDIT_DIR / "QcdAxionAudit.lean").read_text(encoding="utf-8")
    for bad in ("sorry", "admit", "native_decide", "axiom ", "import "):
        assert bad not in lean_src


def test_figure_exists_and_arial_only() -> None:
    png_path = AUDIT_DIR / "figures" / "xe_qcd_prelaunch_audit.png"
    pdf_path = AUDIT_DIR / "figures" / "xe_qcd_prelaunch_audit.pdf"
    assert png_path.exists() and png_path.stat().st_size > 20_000
    assert pdf_path.exists() and pdf_path.stat().st_size > 10_000
    fonts = verify_arial_only(pdf_path)
    assert len(fonts) >= 1
    assert all("Arial" in f.split("+")[-1] for f in fonts)
