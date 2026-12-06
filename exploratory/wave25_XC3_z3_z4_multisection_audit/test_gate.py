"""Pre-registration gate reachability, mutation, and hygiene tests for X-C3."""

from __future__ import annotations

import pytest

from verdict import (
    FOLDER,
    GATE_PATH,
    REQUIRED_PROBES,
    reduce_audit_verdict,
    strict_loads,
)


@pytest.fixture(scope="session", autouse=True)
def clean_pycache():
    yield
    for pyc in FOLDER.rglob("*.pyc"):
        pyc.unlink()
    for d in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        d.rmdir()


def _all_pass() -> dict[str, str]:
    return {p: "PASS" for p in REQUIRED_PROBES}


def test_design_gate_schema_and_strict_json():
    gate = strict_loads(GATE_PATH.read_bytes())
    assert isinstance(gate, dict)
    assert gate["schema_version"] == 1
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert tuple(gate["probes"]) == REQUIRED_PROBES
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["push_or_pr_allowed"] is False


def test_all_five_verdict_classes_reachable():
    base = _all_pass()
    assert reduce_audit_verdict(base) == "AUDIT_CONFIRMED"
    assert reduce_audit_verdict(dict(base, XC3_P1_provenance_freeze_and_errata_compliance="PASS_WITH_MINOR")) == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    assert reduce_audit_verdict(dict(base, XC3_P4_target_lean_replay_and_ftheory_scope="OPEN")) == "AUDIT_INCOMPLETE"
    assert reduce_audit_verdict(dict(base, XC3_P3_exhaustive_zk_charge_and_anomaly_classification="MAJOR_DEFECT")) == "AUDIT_AMENDED_MAJOR"
    assert reduce_audit_verdict(dict(base, XC3_P2_verdict_reachability_and_tamper_audit="CRITICAL_FAIL")) == "AUDIT_REJECTED"


@pytest.mark.parametrize("probe", REQUIRED_PROBES)
def test_single_grade_mutation_flips_verdict(probe: str):
    base = _all_pass()
    assert reduce_audit_verdict(base) == "AUDIT_CONFIRMED"
    mutated = dict(base)
    mutated[probe] = "MAJOR_DEFECT"
    assert reduce_audit_verdict(mutated) == "AUDIT_AMENDED_MAJOR"
    mutated[probe] = "CRITICAL_FAIL"
    assert reduce_audit_verdict(mutated) == "AUDIT_REJECTED"


def test_reducer_rejects_invalid_grade_and_missing_probe():
    base = _all_pass()
    with pytest.raises(ValueError, match="Invalid grade"):
        reduce_audit_verdict(dict(base, XC3_P1_provenance_freeze_and_errata_compliance="BOGUS"))
    missing = {k: v for k, v in base.items() if k != REQUIRED_PROBES[0]}
    with pytest.raises(ValueError, match="Probe set mismatch"):
        reduce_audit_verdict(missing)


@pytest.mark.parametrize("bad", ["NaN", "Infinity", "-Infinity", '{"a": 1, "a": 2}'])
def test_strict_json_rejects_non_rfc8259(bad: str):
    with pytest.raises(ValueError):
        strict_loads(bad)


def test_preregistration_hygiene():
    banned = "".join(map(chr, (111, 114, 120)))
    for path in sorted(FOLDER.iterdir()):
        if path.is_file():
            raw = path.read_bytes()
            for byte in raw:
                assert not (byte < 0x20 and byte not in (0x09, 0x0A)) and byte != 0x7F
            assert banned not in raw.decode("utf-8").casefold(), path
    rows = (FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows))
    assert all(line.count("\t") == 2 for line in rows)
    ids = [line.split("\t")[0] for line in rows[1:]]
    assert len(ids) == len(set(ids))
