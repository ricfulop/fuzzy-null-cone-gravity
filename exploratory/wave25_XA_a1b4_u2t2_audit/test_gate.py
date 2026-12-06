"""Task 0 frozen gate tests for Wave 25 X-A1b4-U2T2."""
from __future__ import annotations

import pathlib
import subprocess
import sys

import pytest

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

import verdict as V  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
GATE_PATH = AUDIT_DIR / "design_gate.json"


def _all_completed() -> dict[str, str]:
    return {p: "COMPLETED" for p in V.REQUIRED_PROBES}


def test_gate_strict_json_and_schema():
    gate = V.loads_strict_json(GATE_PATH.read_text(encoding="utf-8"))
    assert gate["schema"] == "wave25_XA_a1b4_u2t2_audit_gate_v1"
    assert gate["frozen"] is True
    assert set(gate["audit_probes"].keys()) == set(V.REQUIRED_PROBES)
    assert set(gate["verdict_classes"]) == set(V.VALID_VERDICTS)
    assert set(gate["severity_levels"]) == set(V.VALID_SEVERITIES)
    t1 = gate["audited_targets"]["T1_photon_A1b4"]
    t2 = gate["audited_targets"]["T2_swift_quasar_U2T2"]
    assert len(t1["pinned_files"]) == 7
    assert len(t2["pinned_files"]) == 5


def test_strict_json_rejects_nan_and_duplicates():
    with pytest.raises(ValueError):
        V.loads_strict_json('{"x": NaN}')
    with pytest.raises(ValueError):
        V.loads_strict_json('{"x": Infinity}')
    with pytest.raises(ValueError):
        V.loads_strict_json('{"a": 1, "a": 2}')


def test_all_five_verdict_classes_reachable():
    res_pass = V.reduce_audit_verdict(
        _all_completed(),
        [{"id": "VP-1", "severity": "VERIFIED_PASS"}],
    )
    assert res_pass["verdict"] == "AUDIT_VERIFIED_PASS"

    res_corr = V.reduce_audit_verdict(
        _all_completed(),
        [{"id": "VP-1", "severity": "VERIFIED_PASS"}, {"id": "m-1", "severity": "MINOR"}],
    )
    assert res_corr["verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    res_major = V.reduce_audit_verdict(
        _all_completed(),
        [{"id": "m-1", "severity": "MINOR"}, {"id": "M-1", "severity": "MAJOR"}],
    )
    assert res_major["verdict"] == "AUDIT_AMENDED_MAJOR"

    res_crit = V.reduce_audit_verdict(
        _all_completed(),
        [{"id": "M-1", "severity": "MAJOR"}, {"id": "C-1", "severity": "CRITICAL"}],
    )
    assert res_crit["verdict"] == "AUDIT_REFUTED_CRITICAL"

    incomplete = _all_completed()
    incomplete[V.REQUIRED_PROBES[0]] = "PENDING"
    res_blocked = V.reduce_audit_verdict(
        incomplete,
        [{"id": "C-1", "severity": "CRITICAL"}],
    )
    assert res_blocked["verdict"] == "AUDIT_BLOCKED"


def test_invalid_severity_rejected():
    with pytest.raises(ValueError):
        V.reduce_audit_verdict(_all_completed(), [{"id": "BAD", "severity": "UNKNOWN"}])


def test_quarantine_and_banned_token_hygiene():
    gate = V.loads_strict_json(GATE_PATH.read_text(encoding="utf-8"))
    for bad in gate["quarantine_forbidden_ancestors"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=AUDIT_DIR,
            check=False,
        ).returncode
        assert rc != 0, f"Forbidden ancestor {bad} in HEAD"
    for p in AUDIT_DIR.rglob("*"):
        if p.is_file() and "__pycache__" not in p.parts:
            assert BANNED not in p.name.lower(), p.name
            if p.suffix in {".py", ".json", ".tsv", ".md", ".lean"}:
                text = p.read_text(encoding="utf-8")
                assert BANNED not in text.lower(), f"Banned token in {p}"
