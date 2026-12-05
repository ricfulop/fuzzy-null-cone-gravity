"""Task 0 frozen gate and verdict-reducer unit tests for X-U2-T2b."""

from __future__ import annotations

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

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
DECISIONS_PATH = HERE / "decisions.tsv"


def _base_pass_findings() -> list[dict[str, str]]:
    return [{"id": f"F-{p}", "probe": p, "grade": "PASS"} for p in REQUIRED_PROBES]


def test_all_five_verdict_classes_reachable_and_precedence() -> None:
    base = _base_pass_findings()
    assert compute_verdict(base, REQUIRED_PROBES)["verdict"] == VERDICT_CONFIRMED
    assert compute_verdict(base, REQUIRED_PROBES[:-1])["verdict"] == VERDICT_INCOMPLETE
    assert compute_verdict(base[:-1], REQUIRED_PROBES)["verdict"] == VERDICT_INCOMPLETE

    with_minor = base + [{"id": "F-m1", "probe": "P5", "grade": "MINOR"}]
    assert compute_verdict(with_minor, REQUIRED_PROBES)["verdict"] == VERDICT_MINOR

    with_major = with_minor + [{"id": "F-M1", "probe": "P3", "grade": "MAJOR"}]
    assert compute_verdict(with_major, REQUIRED_PROBES)["verdict"] == VERDICT_MAJOR

    with_crit = with_major + [{"id": "F-C1", "probe": "P2", "grade": "CRITICAL"}]
    assert compute_verdict(with_crit, REQUIRED_PROBES)["verdict"] == VERDICT_CRITICAL
    assert compute_verdict(with_crit, REQUIRED_PROBES[:-1])["verdict"] == VERDICT_INCOMPLETE

    with_open = base + [{"id": "F-O1", "probe": "P6", "grade": "OPEN"}]
    assert compute_verdict(with_open, REQUIRED_PROBES)["verdict"] == VERDICT_CONFIRMED

    only_open = [{"id": f"O-{p}", "probe": p, "grade": "OPEN"} for p in REQUIRED_PROBES]
    assert compute_verdict(only_open, REQUIRED_PROBES)["verdict"] == VERDICT_INCOMPLETE

    reached = {
        VERDICT_INCOMPLETE,
        VERDICT_CRITICAL,
        VERDICT_MAJOR,
        VERDICT_MINOR,
        VERDICT_CONFIRMED,
    }
    assert reached == set(ALL_VERDICTS)


def test_malformed_findings_and_inputs_rejected() -> None:
    with pytest.raises(ValueError):
        compute_verdict([{"id": "F1", "probe": "P1", "grade": "BOGUS"}], REQUIRED_PROBES)
    with pytest.raises(ValueError):
        compute_verdict([{"id": "F1", "probe": "P9", "grade": "PASS"}], REQUIRED_PROBES)
    with pytest.raises(ValueError):
        compute_verdict(
            [{"id": "DUP", "probe": "P1", "grade": "PASS"}, {"id": "DUP", "probe": "P2", "grade": "PASS"}],
            REQUIRED_PROBES,
        )
    with pytest.raises(TypeError):
        compute_verdict(_base_pass_findings(), "P1P2P3P4P5P6")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        compute_verdict(_base_pass_findings(), [*REQUIRED_PROBES, "P99"])


def test_strict_rfc8259_json_guards() -> None:
    assert load_json_strict('{"a": 1, "b": [2.5, true, null]}') == {"a": 1, "b": [2.5, True, None]}
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1e999}', '{"a": 1, "a": 2}'):
        with pytest.raises(ValueError):
            load_json_strict(bad)
    with pytest.raises(ValueError):
        load_json_strict('{"\\ud800": 1}')
    with pytest.raises(ValueError):
        dumps_json_strict({"bad": float("nan")})
    with pytest.raises(ValueError):
        dumps_json_strict({"\ud800": 1})


def test_frozen_design_gate_schema_and_pinned_hashes() -> None:
    gate = load_json_strict(GATE_PATH)
    assert gate["frozen"] is True
    assert gate["auditor"]["handle"] == "cobalt"
    assert gate["target"]["builder_handle"] == "swift-quasar"
    assert gate["target"]["builder_model_family"] == "haiku"
    assert gate["target"]["base_commit_origin_main"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["target"]["pinned_commits"]["target_head_commit"] == "c73b2188ba693875cbb395a06809f43f10033282"
    pins = gate["target"]["pinned_file_sha256_at_target_head"]
    assert len(pins) == 12
    for rel, digest in pins.items():
        assert isinstance(rel, str) and len(digest) == 64
        int(digest, 16)
    assert [p["id"] for p in gate["probes"]] == list(REQUIRED_PROBES)
    assert gate["verdict_precedence"] == list(ALL_VERDICTS)
    assert gate["compute_budget"]["heavy_compute_jobs"] == 0
    assert gate["compute_budget"]["remote_spend_usd"] == 0


def test_decisions_tsv_and_task0_hygiene() -> None:
    lines = DECISIONS_PATH.read_text(encoding="utf-8").strip().splitlines()
    assert lines[0] == "id\tutc_date\tdecision\trationale"
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids)) and len(ids) >= 8

    for p in sorted(HERE.iterdir()):
        if not p.is_file():
            continue
        assert not has_banned_token(p.name)
        if p.suffix in {".json", ".py", ".tsv", ".md"}:
            raw = p.read_bytes()
            assert find_disallowed_control_bytes(raw) == []
            assert not has_banned_token(raw.decode("utf-8"))
