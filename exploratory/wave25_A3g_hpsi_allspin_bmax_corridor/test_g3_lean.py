"""Unit G3 tests for Pure-Init Lean 4.36.0 formalization of Wave 25 Lane A3g."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
import tempfile

LANE_DIR = Path(__file__).resolve().parent
LEAN_DIR = LANE_DIR / "lean"
LEAN_SRC = LEAN_DIR / "A3gHpsiAllSpin.lean"
G3_JSON = LANE_DIR / "results" / "g3_lean.json"

if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))
if str(LEAN_DIR) not in sys.path:
    sys.path.insert(0, str(LEAN_DIR))

import lean_verify  # noqa: E402
import verdict  # noqa: E402


def test_g3_json_strict_schema_and_frozen_grade() -> None:
    data = json.loads(G3_JSON.read_text(encoding="utf-8"))
    assert data["schema_version"] == "wave25-a3g-g3-lean-v1"
    assert data["unit_id"] == "G3_lean4_formalization"
    assert data["lean_source_relpath"] == "lean/A3gHpsiAllSpin.lean"
    assert data["lean_source_sha256"] == hashlib.sha256(LEAN_SRC.read_bytes()).hexdigest()
    assert data["pure_init_zero_imports"] is True
    assert data["forbidden_token_hits"] == {}
    assert data["compiles_clean"] is True
    assert data["zero_warnings"] is True
    assert data["zero_sorry_and_forbidden"] is True
    assert data["theorem_count"] == 27
    assert data["theorem_count"] >= 22
    assert data["axioms_subset_allowed"] is True
    assert data["zero_classical_choice"] is True
    assert set(data["observed_axioms_union"]).issubset({"propext", "Quot.sound"})
    assert "Classical.choice" not in data["observed_axioms_union"]
    assert len(data["theorem_axioms"]) == data["theorem_count"]
    for thm, axs in data["theorem_axioms"].items():
        assert set(axs).issubset({"propext", "Quot.sound"}), f"{thm} used {axs}"
    assert data["mutations_total"] == 8
    assert data["mutations_killed"] == 8
    assert all(m["killed"] is True and m["lean_returncode"] != 0 for m in data["mutation_results"])
    grade = verdict.grade_g3_lean(
        compiles_clean=data["compiles_clean"],
        zero_warnings=data["zero_warnings"],
        zero_sorry_and_forbidden=data["zero_sorry_and_forbidden"],
        theorem_count=data["theorem_count"],
        axioms_subset_allowed=data["axioms_subset_allowed"],
        zero_classical_choice=data["zero_classical_choice"],
        mutations_killed=data["mutations_killed"],
    )
    assert grade == "VERIFIED_PASS"
    assert data["grade"] == "VERIFIED_PASS"


def test_g3_live_lean_compile_axioms_and_mutation_spot_check() -> None:
    """Live Lean 4.36.0 clean build, axiom check on all 27 theorems, and live mutation kill."""
    live = lean_verify.verify_lean_all(run_mutations=False)
    stored = json.loads(G3_JSON.read_text(encoding="utf-8"))
    for key in (
        "lean_version",
        "lean_source_sha256",
        "pure_init_zero_imports",
        "forbidden_token_hits",
        "compiles_clean",
        "zero_warnings",
        "zero_sorry_and_forbidden",
        "theorem_count",
        "zero_axiom_theorem_count",
        "observed_axioms_union",
        "axioms_subset_allowed",
        "zero_classical_choice",
        "theorem_axioms",
    ):
        assert live[key] == stored[key], f"Mismatch on {key}: live={live[key]!r} vs stored={stored[key]!r}"

    # Live mutation check on M5 (bPure6 inflated 16812 -> 16813) and M8 (Erratum-60 link1FullPassGranted := true)
    lean_bin = lean_verify.find_lean_bin()
    src = LEAN_SRC.read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="a3g_test_mut_") as td:
        for mut_id, old, new in (lean_verify.LIVE_MUTATIONS[4], lean_verify.LIVE_MUTATIONS[7]):
            assert src.count(old) == 1
            mut_file = Path(td) / f"{mut_id}.lean"
            mut_file.write_text(src.replace(old, new, 1), encoding="utf-8")
            res = lean_verify.run_lean(lean_bin, mut_file)
            assert res.returncode != 0, f"Mutation {mut_id} unexpectedly compiled!"
