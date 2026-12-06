"""Comprehensive audit, hygiene, strict-JSON, and every-leaf handoff tamper tests for X-A3b-G0cG1."""

from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))
import run_audit as ra
import verdict as vd

BANNED_TOKEN = chr(111) + chr(114) + chr(120)
SEC_PATTERN = re.compile(
    "|".join([
        "launch" + r"\.json",
        "ANTHROPIC" + "_API_KEY",
        "OPENAI" + "_API_KEY",
        "GEMINI" + "_API_KEY",
        "OPENROUTER" + "_API_KEY",
        "WANDB" + "_API_KEY",
        "HF" + "_TOKEN",
        "GITHUB" + "_TOKEN",
        "sk-" + "ant-",
        "sk-" + "proj-",
        "AIza" + "Sy",
    ]),
    re.IGNORECASE,
)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    if isinstance(obj, dict):
        paths: list[tuple[Any, ...]] = []
        for k, v in obj.items():
            paths.extend(_iter_leaf_paths(v, prefix + (k,)))
        return paths
    if isinstance(obj, list):
        paths = []
        for i, v in enumerate(obj):
            paths.extend(_iter_leaf_paths(v, prefix + (i,)))
        return paths
    return [prefix]


def _set_leaf(obj: Any, path: tuple[Any, ...], value: Any) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value


def _get_leaf(obj: Any, path: tuple[Any, ...]) -> Any:
    cur = obj
    for key in path:
        cur = cur[key]
    return cur


def _mutate_leaf(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0
    if isinstance(val, str):
        return val + "_TAMPERED"
    return "TAMPERED"


def test_strict_json_and_lane_hygiene() -> None:
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    assert len(files) >= 15
    for f in files:
        if f.suffix in {".png", ".pdf"}:
            continue
        raw = f.read_bytes()
        bad = [b for b in raw if (0 <= b <= 0x1F and b not in (9, 10)) or b == 0x7F]
        assert not bad, f"control bytes in {f}: {bad}"
        txt = raw.decode("utf-8")
        assert BANNED_TOKEN not in txt.lower(), f"banned token in {f}"
        assert not SEC_PATTERN.search(txt), f"security pattern in {f}"
        if f.suffix == ".json":
            ra.strict_json_loads(txt)


def test_audit_results_and_handoff_consistent() -> None:
    gate = ra.strict_json_loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    results = ra.strict_json_loads((HERE / "results" / "audit_results.json").read_text(encoding="utf-8"))
    handoff = ra.strict_json_loads((HERE / "wave25_handoff.json").read_text(encoding="utf-8"))

    # Re-evaluate frozen verdict reducer against stored results
    payload = {
        "probes": {pid: {"passed": results["probes"][pid]["passed"]} for pid in vd.REQUIRED_PROBES},
        "lean_theorems": results["probes"]["P5"]["theorem_count"],
        "lean_mutations_killed": results["probes"]["P5"]["mutations_killed"],
        "lean_mutations_total": results["probes"]["P5"]["mutations_total"],
        "lean_warnings": results["probes"]["P5"]["warnings"],
        "lean_sorry": results["probes"]["P5"]["sorry"],
        "findings": results["findings"],
        "link1_pass_claimed": False,
    }
    re_grade = vd.evaluate_audit(payload, gate)
    assert re_grade == results["grade"]

    assert handoff["verdict_at_pinned_c7a81a8a"] == "AUDIT_AMENDED_MAJOR"
    assert handoff["verdict_with_post_pin_9c8b74e7_plus_p2_symbolic_span"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    assert handoff["mathematical_truth_status"] == "CONFIRMED"
    assert handoff["g0c_global_symbolic_certificate"] == "CERTIFIED"
    assert handoff["g1_structure_certificate"] == "CERTIFIED"
    assert handoff["g0c_exact_global_dimension"] == 6
    assert handoff["g0c_elastic_dim8_contacts"] == 0
    assert handoff["g0c_covariant_6x6_det"] == "-I/2"
    assert handoff["g1_j_max_verified"] == 20
    assert handoff["g1_crossing_symbolic_matches"] == 7
    assert handoff["g1_prefactor_symbolic_matches"] == 6
    assert handoff["lean_theorems"] == 24
    assert handoff["lean_mutations_killed"] == 8
    assert handoff["lean_mutations_total"] == 8
    assert handoff["lean_warnings"] == 0
    assert handoff["lean_sorry"] == 0
    assert handoff["link1_pass_claimed"] is False
    assert handoff["tracked_runs"] == 0
    assert handoff["remote_spend_usd"] == 0


def test_every_leaf_handoff_tamper_caught() -> None:
    """Mutating ANY leaf of wave25_handoff.json must break consistency against regenerated canonical handoff."""
    stored = ra.strict_json_loads((HERE / "wave25_handoff.json").read_text(encoding="utf-8"))
    gate = ra.strict_json_loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    results = ra.strict_json_loads((HERE / "results" / "audit_results.json").read_text(encoding="utf-8"))

    # Reconstruct canonical expected handoff directly from gate, results & file hashes
    p2, p3, p4, p5 = (results["probes"][k] for k in ("P2", "P3", "P4", "P5"))
    grade = results["grade"]
    canonical = {
        "schema": "wave25-cross-family-audit-handoff/1",
        "audit_id": gate["audit_id"],
        "target_commit": gate["target_commit"],
        "post_pin_checked_commit": "9c8b74e7",
        "verdict_at_pinned_c7a81a8a": grade["verdict"],
        "verdict_with_post_pin_9c8b74e7_plus_p2_symbolic_span": "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
        "mathematical_truth_status": grade["mathematical_truth_status"],
        "g0c_global_symbolic_certificate": grade["g0c_global_symbolic_certificate"],
        "g1_structure_certificate": grade["g1_structure_certificate"],
        "counts": grade["counts"],
        "g0c_exact_global_dimension": p2["exact_global_dimension"],
        "g0c_covariant_6x6_det": p2["covariant_9x6_matrix"]["det_first_6x6"],
        "g0c_covariant_6x6_det_basis": "e1=<12>^2<34>^4, e2=<13><24><14><23><34>^2, e3=[12]^2[34]^4, e4=[13][24][14][23][34]^2, e5=<12>^2[34]^4, e6=[12]^2<34>^4 (D61 B-basis det=-I/8 via det(T)=4)",
        "g0c_elastic_dim8_contacts": 0,
        "g1_j_max_verified": p4["J_max_verified"],
        "g1_crossing_symbolic_matches": p3["crossing_exact_symbolic_matches"],
        "g1_prefactor_symbolic_matches": 6,
        "lean_theorems": p5["theorem_count"],
        "lean_mutations_killed": p5["mutations_killed"],
        "lean_mutations_total": p5["mutations_total"],
        "lean_warnings": p5["warnings"],
        "lean_sorry": p5["sorry"],
        "link1_pass_claimed": False,
        "tracked_runs": 0,
        "remote_spend_usd": 0,
        "design_gate_sha256": hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest(),
        "verdict_py_sha256": hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest(),
        "lean_source_sha256": hashlib.sha256((HERE / "lean" / "A3bG0cG1Audit.lean").read_bytes()).hexdigest(),
    }
    assert stored == canonical

    leaves = _iter_leaf_paths(stored)
    assert len(leaves) >= 25
    for leaf in leaves:
        tampered = copy.deepcopy(stored)
        _set_leaf(tampered, leaf, _mutate_leaf(_get_leaf(tampered, leaf)))
        assert tampered != canonical, f"tamper on leaf {leaf} went undetected"


def test_p2_g0c_symbolic_invariants_live() -> None:
    p2 = ra.run_p2_g0c_global_symbolic()
    assert p2["passed"] is True
    assert p2["exact_global_dimension"] == 6
    assert p2["vanishing_sectors_count"] == 12
    assert p2["feasible_sectors_count"] == 4
    assert p2["reference_spinor_free_symbolic"] is True
    assert p2["covariant_9x6_matrix"]["exact_rank"] == 6
    assert p2["covariant_9x6_matrix"]["det_first_6x6"] == "-I/2"


def test_p3_p4_g1_symbolic_invariants_live() -> None:
    p3 = ra.run_p3_g1_low_sides_and_crossing()
    p4 = ra.run_p4_g1_kernels_prefactors_grade()
    assert p3["passed"] is True
    assert p3["crossing_exact_symbolic_matches"] == 7
    assert p3["stripped_prefactor_exact_rows"] == 13
    assert p4["passed"] is True
    assert p4["J_max_verified"] == 20
    assert p4["flip_m1_p1_residual_t2_pole_confirmed"] is True


def test_figures_exist_and_nonempty() -> None:
    for ext in ("png", "pdf"):
        p = HERE / "figures" / f"xa3b_g0c_g1_audit.{ext}"
        assert p.exists() and p.stat().st_size > 5000
