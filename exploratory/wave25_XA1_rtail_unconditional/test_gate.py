"""Frozen gate & hygiene test suite for Wave 25 X-A1-Rtail-Unconditional."""
from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path

import pytest

from verdict import REQUIRED_LADDER, VALID_OVERALL, compute_verdict, grade_rung

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
SKIP_BINARY_EXTS = {".png", ".pdf", ".jpg", ".jpeg", ".gif", ".ico", ".olean", ".ilean"}


def _strict_json_load(path: Path) -> object:
    def _reject_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {c}")

    def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
        out: dict[str, object] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_no_dup_pairs,
    )


def _sample_passing_payload() -> dict:
    rungs = {}
    for label in REQUIRED_LADDER:
        if label == "28.0033":
            rungs[label] = {
                "certified_negative_witness": True,
                "t1_low_l_large_m_ig1_certified": False,
                "t1_low_l_large_m_ig2_certified": False,
                "t2_high_l_large_x_ig1_certified": False,
                "t2_high_l_large_x_ig2_certified": False,
                "t3_high_l_small_x_ig1_certified": False,
                "t3_high_l_small_x_ig2_certified": False,
            }
        else:
            rungs[label] = {
                "certified_negative_witness": False,
                "t1_low_l_large_m_ig1_certified": True,
                "t1_low_l_large_m_ig2_certified": True,
                "t2_high_l_large_x_ig1_certified": True,
                "t2_high_l_large_x_ig2_certified": True,
                "t3_high_l_small_x_ig1_certified": True,
                "t3_high_l_small_x_ig2_certified": True,
            }
    return {
        "ladder_rungs": rungs,
        "t4_crosscheck": {
            "all_direct_spotchecks_above_lower_bound": True,
            "c1_28p0033_negative_control_detected": True,
        },
        "t5_lean": {
            "returncode": 0,
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "theorem_count": 18,
            "mutations_total": 6,
            "mutations_rejected": 6,
            "used_axioms": ["Classical.choice", "Quot.sound", "propext"],
        },
        "provenance": {"clean_ancestry_no_quarantine": True},
        "figure": {"png_exists": True, "pdf_exists": True, "arial_only_pass": True},
    }


def test_design_gate_strict_rfc8259_and_schema() -> None:
    gate = _strict_json_load(HERE / "design_gate.json")
    assert isinstance(gate, dict)
    assert gate["frozen"] is True
    assert gate["base_commit"].startswith("70cee3f")
    assert tuple(gate["preregistered_ladder"]) == REQUIRED_LADDER
    assert gate["scope_disclosure"]["link1_pass_claimed"] is False
    assert gate["scope_disclosure"]["full_gravitational_consistency_claimed"] is False
    assert gate["budget"]["remote_spend_usd"] == 0
    assert gate["budget"]["tracked_compute_runs"] == 0


def test_all_four_verdict_classes_reachable() -> None:
    seen = set()

    # 1. RTAIL_UNCONDITIONAL_CERTIFIED
    p1 = _sample_passing_payload()
    v1 = compute_verdict(p1)
    assert v1["overall_verdict"] == "RTAIL_UNCONDITIONAL_CERTIFIED"
    assert v1["smallest_certified_c1"] == "28.01"
    seen.add(v1["overall_verdict"])

    # 2. RTAIL_PARTIAL_ONLY (flip t3_ig2 off on all passing rungs)
    p2 = _sample_passing_payload()
    for l in ("28.01", "28.1", "29", "30"):
        p2["ladder_rungs"][l]["t3_high_l_small_x_ig2_certified"] = False
    v2 = compute_verdict(p2)
    assert v2["overall_verdict"] == "RTAIL_PARTIAL_ONLY"
    seen.add(v2["overall_verdict"])

    # 3. RTAIL_REFUTED (all rungs exhibit certified negative witness)
    p3 = _sample_passing_payload()
    for l in REQUIRED_LADDER:
        p3["ladder_rungs"][l] = {
            "certified_negative_witness": True,
            "t1_low_l_large_m_ig1_certified": False,
            "t1_low_l_large_m_ig2_certified": False,
            "t2_high_l_large_x_ig1_certified": False,
            "t2_high_l_large_x_ig2_certified": False,
            "t3_high_l_small_x_ig1_certified": False,
            "t3_high_l_small_x_ig2_certified": False,
        }
    v3 = compute_verdict(p3)
    assert v3["overall_verdict"] == "RTAIL_REFUTED"
    seen.add(v3["overall_verdict"])

    # 4. AUDIT_INCOMPLETE (missing Lean theorem count)
    p4 = _sample_passing_payload()
    p4["t5_lean"]["theorem_count"] = 17
    v4 = compute_verdict(p4)
    assert v4["overall_verdict"] == "AUDIT_INCOMPLETE"
    seen.add(v4["overall_verdict"])

    assert seen == set(VALID_OVERALL)


def test_single_mutations_flip_verdict_fail_closed() -> None:
    base = _sample_passing_payload()
    assert compute_verdict(base)["overall_verdict"] == "RTAIL_UNCONDITIONAL_CERTIFIED"

    # Flipping 28.0033 control fails closed
    m1 = copy.deepcopy(base)
    m1["t4_crosscheck"]["c1_28p0033_negative_control_detected"] = False
    assert compute_verdict(m1)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Extra Lean axiom fails closed
    m2 = copy.deepcopy(base)
    m2["t5_lean"]["used_axioms"].append("Lean.ofReduceBool")
    assert compute_verdict(m2)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Unrejected Lean mutation fails closed
    m3 = copy.deepcopy(base)
    m3["t5_lean"]["mutations_rejected"] = 5
    assert compute_verdict(m3)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Non-Arial figure fails closed
    m4 = copy.deepcopy(base)
    m4["figure"]["arial_only_pass"] = False
    assert compute_verdict(m4)["overall_verdict"] == "AUDIT_INCOMPLETE"

    # Contradictory rung flags raise ValueError
    m5 = copy.deepcopy(base)
    m5["ladder_rungs"]["28.01"]["certified_negative_witness"] = True
    with pytest.raises(ValueError, match="contradictory"):
        grade_rung(m5["ladder_rungs"]["28.01"], "28.01")


def test_decisions_tsv_no_duplicates() -> None:
    lines = [
        ln.strip()
        for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert lines[0].startswith("decision_id\t")
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"


def test_hygiene_no_control_bytes_or_banned_token() -> None:
    for path in sorted(HERE.rglob("*")):
        if path.is_dir():
            assert "__pycache__" not in path.parts, f"Bytecode dir found: {path}"
            continue
        assert BANNED_TOKEN not in path.name.lower(), f"Banned token in filename: {path}"
        if path.suffix.lower() in SKIP_BINARY_EXTS:
            continue
        raw = path.read_bytes()
        for b in raw:
            if b < 32 and b not in (9, 10, 13):
                raise AssertionError(f"Control byte {b} in {path}")
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"
        if path.suffix == ".json":
            _strict_json_load(path)


def test_quarantine_non_ancestry() -> None:
    for bad in ("c3c4dca", "a0a5f68", "417c8be"):
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        ).returncode
        assert rc == 1, f"Quarantined commit {bad} must not be ancestor of HEAD"
