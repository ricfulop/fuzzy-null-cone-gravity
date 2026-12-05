"""Pre-registration gate, provenance, hygiene, and verdict reachability tests."""

from __future__ import annotations

import copy
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import pytest

import verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
QUARANTINE_COMMITS = ("c3c4dca", "a0a5f68", "417c8be")


def _strict_constant(name: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {name}")


def _load_strict_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")
    obj = json.loads(raw, parse_constant=_strict_constant)
    assert "NaN" not in raw and "Infinity" not in raw, f"Forbidden constant in {path}"
    return obj


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for p in list(HERE.rglob("*.pyc")):
        p.unlink(missing_ok=True)
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)


def test_quarantine_ancestry() -> None:
    gate = _load_strict_json(HERE / "design_gate.json")
    targets = ["HEAD", gate["target"]["commits"]["final"]]
    for ref in targets:
        for bad in QUARANTINE_COMMITS:
            proc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", bad, ref],
                cwd=REPO_ROOT,
                capture_output=True,
                check=False,
            )
            assert proc.returncode == 1, f"Quarantined {bad} is ancestor of {ref}"


def test_strict_rfc8259_and_no_control_bytes() -> None:
    text_suffixes = {".json", ".py", ".md", ".tsv", ".lean"}
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        data = path.read_bytes()
        bad_bytes = [
            (idx, b)
            for idx, b in enumerate(data)
            if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F
        ]
        assert not bad_bytes, f"Control byte(s) in {path.name}: {bad_bytes[:5]}"
    gate = _load_strict_json(HERE / "design_gate.json")
    assert gate["frozen"] is True
    assert gate["remote_spend_usd" if "remote_spend_usd" in gate else "hygiene"]["remote_spend_usd"] == 0


def test_no_banned_token_in_folder() -> None:
    hits = []
    text_suffixes = {".json", ".py", ".md", ".tsv", ".lean"}
    for path in HERE.rglob("*"):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore").lower()
        if BANNED_TOKEN in text:
            hits.append(path.name)
    assert hits == [], f"Banned token found in: {hits}"


def test_decisions_tsv_unique_ids() -> None:
    tsv_path = HERE / "decisions.tsv"
    assert tsv_path.is_file()
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["id", "decision", "reason"]
    ids = [r[0] for r in rows[1:]]
    assert len(ids) >= 5
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"
    assert all(len(r) == 3 and all(cell.strip() for cell in r) for r in rows[1:])


def test_pinned_target_commits_and_blob_digests_resolve() -> None:
    gate = _load_strict_json(HERE / "design_gate.json")
    target = gate["target"]
    commits = target["commits"]
    final_sha = commits["final"]
    gate_sha_v3 = commits["amendment_gate_v3"]

    for label, sha in commits.items():
        proc = subprocess.run(
            ["git", "cat-file", "-t", sha],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0 and proc.stdout.strip() == "commit", (label, sha)

    folder = target["folder"]
    for filename, expected_digest in target["file_sha256_at_final"].items():
        blob = subprocess.run(
            ["git", "show", f"{final_sha}:{folder}/{filename}"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=True,
        ).stdout
        actual = hashlib.sha256(blob).hexdigest()
        assert actual == expected_digest, f"{filename}: {actual} != {expected_digest}"

    v3_gate_blob = subprocess.run(
        ["git", "show", f"{gate_sha_v3}:{folder}/design_gate.json"],
        cwd=REPO_ROOT,
        capture_output=True,
        check=True,
    ).stdout
    assert (
        hashlib.sha256(v3_gate_blob).hexdigest()
        == target["file_sha256_at_final"]["design_gate.json"]
    )


def test_all_five_verdicts_reachable() -> None:
    gate = _load_strict_json(HERE / "design_gate.json")
    observed = verdict.check_reachability(gate["reachability_witnesses"])
    assert set(observed.values()) == set(verdict.VALID_VERDICTS)


@pytest.mark.parametrize("probe_id", verdict.PROBE_IDS)
def test_grade_flip_mutations_and_validation(probe_id: str) -> None:
    gate = _load_strict_json(HERE / "design_gate.json")
    base = copy.deepcopy(gate["reachability_witnesses"]["CONFIRMED"])
    assert verdict.compute_audit_verdict(base)["overall_verdict"] == "CONFIRMED"

    transitions = (
        ("CONFIRMED_WITH_CORRECTIONS", "CONFIRMED-WITH-CORRECTIONS"),
        ("MAJOR_DEFECT", "AMENDED"),
        ("OPEN", "HOLD"),
        ("CRITICAL_DEFECT", "REFUTED"),
    )
    for grade, expected in transitions:
        mutated = copy.deepcopy(base)
        mutated[probe_id] = grade
        assert verdict.compute_audit_verdict(mutated)["overall_verdict"] == expected

    # Precedence flips: AMENDED -> HOLD, HOLD -> REFUTED
    amended = copy.deepcopy(gate["reachability_witnesses"]["AMENDED"])
    other_id = next(pid for pid in verdict.PROBE_IDS if pid != probe_id)
    amended[probe_id] = "MAJOR_DEFECT"
    amended[other_id] = "OPEN"
    assert verdict.compute_audit_verdict(amended)["overall_verdict"] == "HOLD"

    held = copy.deepcopy(gate["reachability_witnesses"]["HOLD"])
    held[probe_id] = "CRITICAL_DEFECT"
    assert verdict.compute_audit_verdict(held)["overall_verdict"] == "REFUTED"

    # Missing, extra, and invalid grades must fail loudly
    missing = copy.deepcopy(base)
    missing.pop(probe_id)
    with pytest.raises(ValueError, match="key mismatch"):
        verdict.compute_audit_verdict(missing)

    extra = copy.deepcopy(base)
    extra["P99_bogus"] = "VERIFIED_PASS"
    with pytest.raises(ValueError, match="key mismatch"):
        verdict.compute_audit_verdict(extra)

    invalid = copy.deepcopy(base)
    invalid[probe_id] = "BOGUS_GRADE"
    with pytest.raises(ValueError, match="invalid grade"):
        verdict.compute_audit_verdict(invalid)
