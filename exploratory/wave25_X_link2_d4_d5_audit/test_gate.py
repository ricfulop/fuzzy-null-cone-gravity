"""Pre-registration gate integrity, reachability, and grade-flip mutation tests."""

from __future__ import annotations

from pathlib import Path

import pytest

from verdict import (
    FOLDER,
    GATE_PATH,
    REQUIRED_D4_PROBES,
    REQUIRED_D5_PROBES,
    reduce_joint_verdict,
    reduce_target_verdict,
    strict_loads,
)


@pytest.fixture(scope="session", autouse=True)
def clean_pycache():
    yield
    for pyc in FOLDER.rglob("*.pyc"):
        pyc.unlink()
    for d in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        d.rmdir()


def _all_pass(probes: tuple[str, ...]) -> dict[str, str]:
    return {p: "PASS" for p in probes}


def test_design_gate_strict_rfc8259_and_schema():
    gate = strict_loads(GATE_PATH.read_bytes())
    assert isinstance(gate, dict)
    assert gate["schema_version"] == 1
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert tuple(gate["probes"]["D5"]) == REQUIRED_D5_PROBES
    assert tuple(gate["probes"]["D4"]) == REQUIRED_D4_PROBES
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["push_or_pr_allowed"] is False


def test_every_verdict_class_reachable():
    d5_pass = _all_pass(REQUIRED_D5_PROBES)
    d4_pass = _all_pass(REQUIRED_D4_PROBES)

    assert reduce_joint_verdict(d5_pass, d4_pass) == {
        "D5_verdict": "CONFIRMED",
        "D4_verdict": "CONFIRMED",
        "joint_verdict": "AUDIT_CONFIRMED",
    }

    d5_minor = dict(d5_pass, D5_P1_provenance_freeze_hygiene="PASS_WITH_MINOR")
    assert reduce_joint_verdict(d5_minor, d4_pass) == {
        "D5_verdict": "CONFIRMED_WITH_MINOR_NOTES",
        "D4_verdict": "CONFIRMED",
        "joint_verdict": "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
    }

    d4_open = dict(d4_pass, D4_P4_lean_identities_and_bound_formalization="OPEN")
    assert reduce_joint_verdict(d5_minor, d4_open) == {
        "D5_verdict": "CONFIRMED_WITH_MINOR_NOTES",
        "D4_verdict": "INCOMPLETE",
        "joint_verdict": "AUDIT_INCOMPLETE",
    }

    d5_major = dict(d5_pass, D5_P2_independent_minimax_and_oracle="MAJOR_DEFECT")
    assert reduce_joint_verdict(d5_major, d4_open) == {
        "D5_verdict": "REJECTED",
        "D4_verdict": "INCOMPLETE",
        "joint_verdict": "AUDIT_REJECTED",
    }

    d4_crit = dict(d4_pass, D4_P3_noncommuting_bound_sharpness_and_adversarial="CRITICAL_FAIL")
    assert reduce_joint_verdict(d5_pass, d4_crit) == {
        "D5_verdict": "CONFIRMED",
        "D4_verdict": "REJECTED",
        "joint_verdict": "AUDIT_REJECTED",
    }


@pytest.mark.parametrize("probe", REQUIRED_D5_PROBES)
def test_single_grade_mutation_flips_d5_verdict(probe: str):
    base = _all_pass(REQUIRED_D5_PROBES)
    assert reduce_target_verdict(base, REQUIRED_D5_PROBES) == "CONFIRMED"
    mutated = dict(base)
    mutated[probe] = "MAJOR_DEFECT"
    assert reduce_target_verdict(mutated, REQUIRED_D5_PROBES) == "REJECTED"


@pytest.mark.parametrize("probe", REQUIRED_D4_PROBES)
def test_single_grade_mutation_flips_d4_verdict(probe: str):
    base = _all_pass(REQUIRED_D4_PROBES)
    assert reduce_target_verdict(base, REQUIRED_D4_PROBES) == "CONFIRMED"
    mutated = dict(base)
    mutated[probe] = "CRITICAL_FAIL"
    assert reduce_target_verdict(mutated, REQUIRED_D4_PROBES) == "REJECTED"


def test_reducer_rejects_unknown_grades_and_missing_probes():
    base = _all_pass(REQUIRED_D5_PROBES)
    bad_grade = dict(base, D5_P1_provenance_freeze_hygiene="MAYBE")
    with pytest.raises(ValueError, match="Invalid grade"):
        reduce_target_verdict(bad_grade, REQUIRED_D5_PROBES)
    missing = {k: v for k, v in base.items() if k != REQUIRED_D5_PROBES[0]}
    with pytest.raises(ValueError, match="Probe set mismatch"):
        reduce_target_verdict(missing, REQUIRED_D5_PROBES)


@pytest.mark.parametrize("bad_json", ["NaN", "Infinity", "-Infinity", '{"x": 1, "x": 2}'])
def test_strict_json_rejects_extensions(bad_json: str):
    with pytest.raises(ValueError):
        strict_loads(bad_json)


def test_preregistration_hygiene():
    banned = "".join(map(chr, (111, 114, 120)))
    for path in sorted(FOLDER.iterdir()):
        if path.is_file():
            raw = path.read_bytes()
            for byte in raw:
                assert not (byte < 0x20 and byte not in (0x09, 0x0A)) and byte != 0x7F, (
                    f"Control byte 0x{byte:02x} in {path}"
                )
            assert banned not in raw.decode("utf-8").casefold(), path
    rows = (FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows))
    assert all(line.count("\t") == 2 for line in rows)
    ids = [line.split("\t")[0] for line in rows[1:]]
    assert len(ids) == len(set(ids))
