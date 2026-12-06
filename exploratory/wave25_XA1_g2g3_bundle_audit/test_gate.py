"""Task 0 frozen gate & verdict engine tests for X-A1-G2G3."""

from __future__ import annotations

import copy
from pathlib import Path

import pytest

from verdict import (
    ALL_VERDICTS,
    REQUIRED_PROBES,
    VERDICT_CONFIRMED,
    VERDICT_CRITICAL,
    VERDICT_INCOMPLETE,
    VERDICT_MAJOR,
    VERDICT_MINOR,
    compute_verdict,
    dumps_json_strict,
    find_disallowed_control_bytes,
    has_banned_token,
    load_json_strict,
)

LANE_DIR = Path(__file__).resolve().parent


def _all_pass_findings() -> list[dict[str, str]]:
    return [
        {"id": f"F-{p}", "probe": p, "grade": "PASS", "summary": f"Probe {p} passed"}
        for p in REQUIRED_PROBES
    ]


def test_all_five_verdict_classes_reachable_and_single_grade_flips() -> None:
    base = _all_pass_findings()
    r_conf = compute_verdict(base, REQUIRED_PROBES)
    assert r_conf["verdict"] == VERDICT_CONFIRMED
    assert r_conf["counts"] == {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0, "PASS": 6, "OPEN": 0}

    # Single OPEN addition preserves AUDIT_CONFIRMED
    with_open = copy.deepcopy(base) + [{"id": "F-OPEN", "probe": "P2", "grade": "OPEN"}]
    assert compute_verdict(with_open, REQUIRED_PROBES)["verdict"] == VERDICT_CONFIRMED

    # Single MINOR flip -> AUDIT_CONFIRMED_WITH_MINOR_NOTES
    with_minor = copy.deepcopy(base)
    with_minor[0]["grade"] = "MINOR"
    assert compute_verdict(with_minor, REQUIRED_PROBES)["verdict"] == VERDICT_MINOR

    # Single MAJOR flip -> AUDIT_AMENDED_MAJOR (overrides MINOR)
    with_major = copy.deepcopy(with_minor)
    with_major[1]["grade"] = "MAJOR"
    assert compute_verdict(with_major, REQUIRED_PROBES)["verdict"] == VERDICT_MAJOR

    # Single CRITICAL flip -> AUDIT_REFUTED_CRITICAL (overrides MAJOR + MINOR)
    with_crit = copy.deepcopy(with_major)
    with_crit[2]["grade"] = "CRITICAL"
    assert compute_verdict(with_crit, REQUIRED_PROBES)["verdict"] == VERDICT_CRITICAL

    # Missing required probe -> AUDIT_INCOMPLETE (overrides CRITICAL)
    r_inc_probe = compute_verdict(with_crit, REQUIRED_PROBES[:-1])
    assert r_inc_probe["verdict"] == VERDICT_INCOMPLETE
    assert r_inc_probe["missing_probes"] == ["P6"]

    # Probe listed as completed but zero findings -> AUDIT_INCOMPLETE
    r_inc_empty = compute_verdict(base[:-1], REQUIRED_PROBES)
    assert r_inc_empty["verdict"] == VERDICT_INCOMPLETE
    assert r_inc_empty["empty_probes"] == ["P6"]

    # All OPEN and zero PASS -> AUDIT_INCOMPLETE
    all_open = [{"id": f"O-{p}", "probe": p, "grade": "OPEN"} for p in REQUIRED_PROBES]
    assert compute_verdict(all_open, REQUIRED_PROBES)["verdict"] == VERDICT_INCOMPLETE

    reached = {
        r_conf["verdict"],
        compute_verdict(with_minor, REQUIRED_PROBES)["verdict"],
        compute_verdict(with_major, REQUIRED_PROBES)["verdict"],
        compute_verdict(with_crit, REQUIRED_PROBES)["verdict"],
        r_inc_probe["verdict"],
    }
    assert reached == set(ALL_VERDICTS)


def test_invalid_findings_and_malformed_inputs_rejected() -> None:
    base = _all_pass_findings()

    with pytest.raises(ValueError, match="Duplicate finding id"):
        compute_verdict(base + [base[0]], REQUIRED_PROBES)

    bad_grade = copy.deepcopy(base)
    bad_grade[0]["grade"] = "WARN"
    with pytest.raises(ValueError, match="Invalid finding grade"):
        compute_verdict(bad_grade, REQUIRED_PROBES)

    bad_probe = copy.deepcopy(base)
    bad_probe[0]["probe"] = "P99"
    with pytest.raises(ValueError, match="Invalid finding probe"):
        compute_verdict(bad_probe, REQUIRED_PROBES)

    with pytest.raises(ValueError, match="Unknown probe"):
        compute_verdict(base, list(REQUIRED_PROBES) + ["P99"])

    with pytest.raises(TypeError, match="not str/bytes"):
        compute_verdict(base, "P1P2P3P4P5P6")


def test_strict_rfc8259_json_rejects_nan_infinity_and_duplicate_keys() -> None:
    with pytest.raises(ValueError, match="Duplicate JSON object key"):
        load_json_strict('{"a": 1, "a": 2}')

    for bad in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError, match="Non-RFC-8259"):
            load_json_strict(bad)

    with pytest.raises(ValueError, match="Non-finite float"):
        dumps_json_strict({"x": float("nan")})
    with pytest.raises(ValueError, match="Non-finite float"):
        dumps_json_strict({"x": float("inf")})

    ok = load_json_strict('{"a": 1, "b": true, "c": [0.5, null]}')
    assert ok == {"a": 1, "b": True, "c": [0.5, None]}


def test_frozen_design_gate_schema_and_pinned_hashes() -> None:
    gate = load_json_strict(LANE_DIR / "design_gate.json")
    assert gate["frozen"] is True
    assert gate["auditor"]["handle"] == "cobalt"
    assert gate["target"]["builder_handle"] == "cipher"
    assert gate["target"]["base_commit_origin_main"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["target"]["pinned_commits"]["target_head_commit"] == (
        "8471cb2fb6b6f96a288df2bf2483f02ca353983a"
    )
    assert len(gate["target"]["pinned_file_sha256_at_target_head"]) == 20
    for rel, digest in gate["target"]["pinned_file_sha256_at_target_head"].items():
        assert len(digest) == 64 and all(c in "0123456789abcdef" for c in digest), rel
    assert [p["id"] for p in gate["probes"]] == list(REQUIRED_PROBES)
    assert gate["verdict_precedence"] == list(ALL_VERDICTS)
    assert gate["compute_budget"]["remote_spend_usd"] == 0
    assert gate["compute_budget"]["heavy_compute_jobs"] == 0
    assert gate["compute_budget"]["max_threads"] <= 2


def test_decisions_tsv_unique_ids_and_lane_hygiene() -> None:
    tsv_path = LANE_DIR / "decisions.tsv"
    lines = tsv_path.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "id\tutc_date\tdecision\trationale"
    ids: list[str] = []
    for line in lines[1:]:
        cols = line.split("\t")
        assert len(cols) == 4
        ids.append(cols[0])
    assert len(ids) == len(set(ids)) >= 8

    for path in sorted(LANE_DIR.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in (".pdf", ".png"):
            continue
        raw = path.read_bytes()
        assert find_disallowed_control_bytes(raw) == [], f"Control bytes in {path.name}"
        text = raw.decode("utf-8")
        assert not has_banned_token(text), f"Banned token in {path.name}"
