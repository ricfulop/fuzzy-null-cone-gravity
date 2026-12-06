"""Verification and mutation tests for Wave 25 A4a Task M4 (pure-Init Lean 4.36.0 proofs)."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import verdict as v

ROOT = Path(__file__).resolve().parent
LEAN_STATUS = ROOT / "results" / "lean_status.json"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def _load_lean() -> dict:
    raw = LEAN_STATUS.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def test_m4_lean_clean_and_certified():
    st = _load_lean()
    assert st["pure_init_no_imports"] is True
    assert st["compiles_clean"] is True
    assert st["zero_sorry"] is True
    assert st["zero_native_decide"] is True
    assert st["returncode"] == 0
    assert st["warnings_or_errors"] == []
    assert st["theorem_count"] >= 16
    assert set(st["unique_axioms_used"]).issubset(ALLOWED_AXIOMS)
    assert len(st["axioms_by_theorem"]) == st["theorem_count"]
    assert st["axioms_allowed"] is True
    assert st["mutations_killed"] == st["mutations_total"]
    assert st["mutations_killed"] >= 5
    for m in st["mutations"]:
        assert m["killed"] is True and m["returncode"] != 0
    assert v.grade_m4_lean(**st["gate_booleans"]) == "CERTIFIED"


def test_m4_grade_mutations():
    st = _load_lean()
    base = st["gate_booleans"]
    for key in ("compiles_clean", "zero_sorry", "axioms_allowed"):
        mut = copy.deepcopy(base)
        mut[key] = False
        assert v.grade_m4_lean(**mut) == "FAIL"
    mut_open = copy.deepcopy(base)
    mut_open["mutations_killed"] = 2
    assert v.grade_m4_lean(**mut_open) == "OPEN"
