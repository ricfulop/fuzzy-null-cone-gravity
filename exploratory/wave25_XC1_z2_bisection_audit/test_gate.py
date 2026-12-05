"""Pre-registration gate, reachability, provenance, and hygiene tests for Wave 25 X-C1."""

from __future__ import annotations

import csv
import hashlib
import json
import subprocess
from pathlib import Path

import pytest

from verdict import (
    AUDIT_INTEGRITY_GATES,
    PHYSICS_KILL_GATES,
    REQUIRED_GATES,
    VALID_VERDICTS,
    compute_verdict,
)

HERE = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def strict_load_json(path: Path) -> object:
    def _reject_constant(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant: {val}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constant)


def test_design_gate_strict_json_and_schema():
    gate = strict_load_json(HERE / "design_gate.json")
    assert isinstance(gate, dict)
    assert gate["audit_id"] == "wave25_XC1_z2_bisection_audit"
    assert gate["compute"]["remote_spend_usd"] == 0
    gate_ids = tuple(g["id"] for g in gate["gates"])
    assert gate_ids == REQUIRED_GATES
    assert set(gate["verdict_classes"]) == VALID_VERDICTS


def test_quarantine_ancestry_clean():
    gate = strict_load_json(HERE / "design_gate.json")
    for bad_sha in gate["quarantine_policy"]["forbidden_ancestors"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad_sha, "HEAD"],
            cwd=HERE,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, f"Quarantined commit {bad_sha} is an ancestor of HEAD"


def test_audited_input_sha256_pins():
    gate = strict_load_json(HERE / "design_gate.json")
    mirror = Path(gate["audited_inputs"]["mirror_dir"])
    assert mirror.is_dir(), f"Missing audited mirror directory: {mirror}"
    for fname, expected_sha in gate["audited_inputs"]["files_sha256"].items():
        fpath = mirror / fname
        assert fpath.is_file(), f"Missing audited file: {fpath}"
        actual = hashlib.sha256(fpath.read_bytes()).hexdigest()
        assert actual == expected_sha, f"SHA-256 mismatch for {fname}"


def test_decisions_tsv_unique_and_well_formed():
    with (HERE / "decisions.tsv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 6
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), "Duplicate decision IDs in decisions.tsv"
    for row in rows:
        assert row["id"].startswith("D")
        assert row["stage"] and row["choice"] and row["rationale"] and row["status"]


def test_no_banned_token_or_control_bytes():
    allowed_ctrl = {0x09, 0x0A, 0x0D}
    for fpath in sorted(HERE.rglob("*")):
        if fpath.is_dir() or "__pycache__" in fpath.parts or fpath.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = fpath.read_bytes()
        for idx, b in enumerate(raw):
            assert b >= 0x20 or b in allowed_ctrl, f"Control byte 0x{b:02x} at {fpath}:{idx}"
            assert b != 0x7F, f"DEL byte 0x7f at {fpath}:{idx}"
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token found in {fpath}"


def test_all_five_verdict_classes_reachable_and_grade_driven():
    base = {g: "VERIFIED_PASS" for g in REQUIRED_GATES}
    res_confirmed = compute_verdict(base)
    assert res_confirmed["verdict"] == "CONFIRMED"
    assert res_confirmed["tally"] == {
        "VERIFIED_PASS": 7,
        "PASS_WITH_CORRECTION": 0,
        "FAIL": 0,
        "OPEN": 0,
    }

    # Single-grade flip to PASS_WITH_CORRECTION -> CONFIRMED_WITH_CORRECTIONS
    for g in REQUIRED_GATES:
        if g == "A6_hygiene":
            with pytest.raises(ValueError):
                compute_verdict({**base, g: "PASS_WITH_CORRECTION"})
            continue
        res = compute_verdict({**base, g: "PASS_WITH_CORRECTION"})
        assert res["verdict"] == "CONFIRMED_WITH_CORRECTIONS"
        assert res["correction_gates"] == [g]

    # Single-grade flip on any physics kill gate -> OBSTRUCTED_SCOPED
    for g in PHYSICS_KILL_GATES:
        res = compute_verdict({**base, g: "FAIL"})
        assert res["verdict"] == "OBSTRUCTED_SCOPED"
        assert res["failed_gates"] == [g]

    # Single-grade flip on any audit integrity gate -> AUDIT_FAIL
    for g in AUDIT_INTEGRITY_GATES:
        res = compute_verdict({**base, g: "FAIL"})
        assert res["verdict"] == "AUDIT_FAIL"
        assert res["failed_gates"] == [g]

    # Single-grade flip to OPEN -> INCOMPLETE_OPEN
    for g in REQUIRED_GATES:
        res = compute_verdict({**base, g: "OPEN"})
        assert res["verdict"] == "INCOMPLETE_OPEN"
        assert res["open_gates"] == [g]

    # Integrity failure takes precedence over physics failure and OPEN
    res_prec = compute_verdict({
        **base,
        "A1_p1_algebra": "FAIL",
        "A2a_node_fibre_smoothness": "FAIL",
        "A3_p3_dp_enumeration": "OPEN",
    })
    assert res_prec["verdict"] == "AUDIT_FAIL"


def test_invalid_verdict_inputs_rejected():
    base = {g: "VERIFIED_PASS" for g in REQUIRED_GATES}
    with pytest.raises(ValueError):
        compute_verdict({k: v for k, v in base.items() if k != "A1_p1_algebra"})
    with pytest.raises(ValueError):
        compute_verdict({**base, "extra_gate": "VERIFIED_PASS"})
    with pytest.raises(ValueError):
        compute_verdict({**base, "A1_p1_algebra": "BOGUS"})
