"""Pre-audit gate freeze, hygiene, and verdict-reachability tests."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict as vmod  # noqa: E402

GATE_PATH = HERE / "design_gate.json"
DECISIONS_PATH = HERE / "decisions.tsv"
BANNED = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache_after_session():
    yield
    for d in list(HERE.rglob("__pycache__")):
        shutil.rmtree(d, ignore_errors=True)
    for f in list(HERE.rglob("*.pyc")):
        f.unlink(missing_ok=True)


def _zero_tally(**overrides: int) -> dict[str, int]:
    base = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0, "VERIFIED_PASS": 6, "OPEN": 0}
    base.update(overrides)
    return base


def test_gate_strict_json_and_hygiene():
    gate = vmod.load_strict_json(GATE_PATH)
    assert gate["schema_version"] == 1
    assert gate["baseline"]["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["heavy_jobs"] == 0
    assert len(gate["probes"]) == 6
    assert set(gate["verdict_classes"]) == set(vmod.VERDICT_CLASSES)

    for path in (GATE_PATH, HERE / "verdict.py", DECISIONS_PATH, Path(__file__)):
        raw = path.read_bytes()
        assert BANNED.encode("ascii") not in raw.lower(), f"Banned token in {path.name}"
        for b in raw:
            if (0 <= b <= 0x1F and b not in (9, 10)) or b == 0x7F:
                raise AssertionError(f"Control byte 0x{b:02x} in {path.name}")


def test_decisions_tsv_unique_ids():
    lines = [ln for ln in DECISIONS_PATH.read_text(encoding="utf-8").splitlines() if ln.strip()]
    header = lines[0].split("\t")
    assert header == ["id", "date", "decision", "rationale", "alternative_rejected"]
    ids = []
    for ln in lines[1:]:
        cols = ln.split("\t")
        assert len(cols) == 5
        ids.append(cols[0])
    assert len(ids) == len(set(ids))
    assert len(ids) >= 6


def test_strict_json_rejects_nan_inf_and_duplicate_keys(tmp_path: Path):
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}'):
        p = tmp_path / "bad.json"
        p.write_text(bad, encoding="utf-8")
        with pytest.raises(ValueError):
            vmod.load_strict_json(p)


def test_all_five_verdict_classes_reachable_and_single_grade_flips():
    gate = vmod.load_strict_json(GATE_PATH)
    pids = [p["id"] for p in gate["probes"]]
    all_pass = {pid: "PASS" for pid in pids}

    assert vmod.compute_verdict(all_pass, _zero_tally(), pids) == "AUDIT_CONFIRMED"

    # Single-grade flip -> AUDIT_CONFIRMED_WITH_MINOR_NOTES
    g_minor = dict(all_pass)
    g_minor[pids[0]] = "MINOR_NOTE"
    assert (
        vmod.compute_verdict(g_minor, _zero_tally(MINOR=1, VERIFIED_PASS=5), pids)
        == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    )
    assert (
        vmod.compute_verdict(all_pass, _zero_tally(MINOR=1), pids)
        == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    )

    # Single-grade flip -> AUDIT_AMENDED_MAJOR
    g_major = dict(all_pass)
    g_major[pids[1]] = "MAJOR_DEFECT"
    assert (
        vmod.compute_verdict(g_major, _zero_tally(MAJOR=1, VERIFIED_PASS=5), pids)
        == "AUDIT_AMENDED_MAJOR"
    )
    assert (
        vmod.compute_verdict(all_pass, _zero_tally(MAJOR=1), pids)
        == "AUDIT_AMENDED_MAJOR"
    )

    # Single-grade flip -> AUDIT_REJECTED_CRITICAL
    g_crit = dict(all_pass)
    g_crit[pids[2]] = "CRITICAL_FAIL"
    assert (
        vmod.compute_verdict(g_crit, _zero_tally(CRITICAL=1, VERIFIED_PASS=5), pids)
        == "AUDIT_REJECTED_CRITICAL"
    )
    assert (
        vmod.compute_verdict(all_pass, _zero_tally(CRITICAL=1), pids)
        == "AUDIT_REJECTED_CRITICAL"
    )

    # Single-grade flip or missing probe -> AUDIT_INCOMPLETE
    for incomplete_grade in ("OPEN", "NOT_RUN"):
        g_inc = dict(all_pass)
        g_inc[pids[-1]] = incomplete_grade
        assert (
            vmod.compute_verdict(g_inc, _zero_tally(OPEN=1, VERIFIED_PASS=5), pids)
            == "AUDIT_INCOMPLETE"
        )
    missing_one = {pid: "PASS" for pid in pids[:-1]}
    assert vmod.compute_verdict(missing_one, _zero_tally(), pids) == "AUDIT_INCOMPLETE"


def test_verdict_rejects_bool_and_invalid_inputs():
    gate = vmod.load_strict_json(GATE_PATH)
    pids = [p["id"] for p in gate["probes"]]
    all_pass = {pid: "PASS" for pid in pids}

    with pytest.raises(ValueError):
        vmod.compute_verdict(all_pass, _zero_tally(CRITICAL=True), pids)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        vmod.compute_verdict(all_pass, _zero_tally(MAJOR=-1), pids)
    bad_grade = dict(all_pass)
    bad_grade[pids[0]] = "UNKNOWN_GRADE"
    with pytest.raises(ValueError):
        vmod.compute_verdict(bad_grade, _zero_tally(), pids)
    extra = dict(all_pass)
    extra["EXTRA_PROBE"] = "PASS"
    with pytest.raises(ValueError):
        vmod.compute_verdict(extra, _zero_tally(), pids)

    assert vmod.compute_verdict_from_gate(GATE_PATH, all_pass, _zero_tally()) == "AUDIT_CONFIRMED"
    assert json.dumps(gate, allow_nan=False)
