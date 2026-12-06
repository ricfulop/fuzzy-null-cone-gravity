"""Frozen Task 0 gate tests: reachability, grade-flip mutations, JSON & hygiene checks."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verdict  # noqa: E402

BANNED = "".join(map(chr, (111, 114, 120)))


def _strict_json(path: Path):
    def bad(val):
        raise ValueError(f"non-RFC-8259 JSON constant: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


def test_design_gate_strict_json_and_fields():
    gate = _strict_json(ROOT / "design_gate.json")
    assert gate["status"] == "FROZEN"
    assert gate["target"]["final_commit"] == "d959b639f8d21dc77ebb24cdbba831818578071b"
    assert gate["guardrails"]["remote_spend_usd"] == 0
    assert set(gate["probes"].keys()) == set(verdict.ALL_PROBES)


def test_all_overall_verdicts_reachable():
    all_pass = {p: "VERIFIED_PASS" for p in verdict.ALL_PROBES}
    assert verdict.compute_verdict(all_pass)["overall_verdict"] == "CONFIRMED"

    p5_open = dict(all_pass, P5_spark_su5_throughput="OPEN")
    assert verdict.compute_verdict(p5_open)["overall_verdict"] == "CONFIRMED"

    amended = dict(all_pass, P3_stress_and_variance_physics="AMENDED")
    assert verdict.compute_verdict(amended)["overall_verdict"] == "CONFIRMED-WITH-AMENDMENTS"

    incomplete = dict(all_pass, P2_independent_ladder_recompute="OPEN")
    assert verdict.compute_verdict(incomplete)["overall_verdict"] == "INCOMPLETE"

    refuted = dict(all_pass, P2_independent_ladder_recompute="FAIL")
    assert verdict.compute_verdict(refuted)["overall_verdict"] == "REFUTED"


@pytest.mark.parametrize("probe", verdict.ALL_PROBES)
def test_single_grade_flip_changes_verdict(probe):
    base = {p: "VERIFIED_PASS" for p in verdict.ALL_PROBES}
    assert verdict.compute_verdict(base)["overall_verdict"] == "CONFIRMED"

    flipped_fail = dict(base)
    flipped_fail[probe] = "FAIL"
    assert verdict.compute_verdict(flipped_fail)["overall_verdict"] == "REFUTED"

    flipped_amend = dict(base)
    flipped_amend[probe] = "AMENDED"
    assert verdict.compute_verdict(flipped_amend)["overall_verdict"] == "CONFIRMED-WITH-AMENDMENTS"

    if probe in verdict.CORE_PROBES:
        flipped_open = dict(base)
        flipped_open[probe] = "OPEN"
        assert verdict.compute_verdict(flipped_open)["overall_verdict"] == "INCOMPLETE"


def test_decisions_tsv_no_duplicate_keys():
    lines = (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 2
    keys = [ln.split("\t")[0] for ln in lines[1:] if ln.strip()]
    assert len(keys) == len(set(keys))


def test_hygiene_no_banned_token():
    for p in ROOT.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc":
            data = p.read_bytes().lower()
            assert BANNED.encode() not in data, f"banned token in {p}"
