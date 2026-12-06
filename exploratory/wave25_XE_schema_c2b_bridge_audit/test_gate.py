"""Frozen Task 0 design-gate reachability, mutation, and hygiene tests for X-E-Schema + C2b Bridge Audit."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict as v


def _all_pass() -> dict[str, str]:
    gate = v.load_gate()
    return {k: "VERIFIED_PASS" for k in gate["probes"]}


def test_gate_strict_rfc8259_and_structure():
    gate = v.load_gate()
    json.dumps(gate, allow_nan=False)
    assert len(gate["probes"]) == 6
    assert gate["compute_guardrails"]["remote_spend_usd"] == 0
    assert gate["compute_guardrails"]["tracked_runs_requested"] == 0
    with pytest.raises(ValueError):
        v.strict_json_loads('{"a": NaN}')
    with pytest.raises(ValueError):
        v.strict_json_loads('{"a": 1, "a": 2}')


def test_all_five_verdict_classes_reachable():
    gate = v.load_gate()
    reached = set()

    g_pass = _all_pass()
    reached.add(v.compute_verdict(g_pass, gate)["verdict"])

    g_minor = dict(g_pass, P1_provenance_and_hygiene="CONFIRMED_WITH_MINOR_NOTES")
    reached.add(v.compute_verdict(g_minor, gate)["verdict"])

    g_major = dict(g_pass, P2_eschema_adversarial_semantics="AMENDED_MAJOR")
    reached.add(v.compute_verdict(g_major, gate)["verdict"])

    g_crit = dict(g_pass, P3_c2b_gravity_adapter_adversarial="CRITICAL_FAIL")
    reached.add(v.compute_verdict(g_crit, gate)["verdict"])

    g_open = dict(g_pass, P6_lean_formal_verification="OPEN")
    reached.add(v.compute_verdict(g_open, gate)["verdict"])

    assert reached == set(gate["verdict_classes"])


def test_every_single_probe_mutation_flips_verdict():
    gate = v.load_gate()
    base = _all_pass()
    assert v.compute_verdict(base, gate)["verdict"] == "AUDIT_VERIFIED_PASS"
    for key in gate["probes"]:
        mut_major = dict(base, **{key: "AMENDED_MAJOR"})
        res_major = v.compute_verdict(mut_major, gate)
        expected = "AUDIT_INCOMPLETE" if key == "P6_lean_formal_verification" else "AUDIT_AMENDED_MAJOR"
        assert res_major["verdict"] == expected

        mut_crit = dict(base, **{key: "CRITICAL_FAIL"})
        assert v.compute_verdict(mut_crit, gate)["verdict"] == "AUDIT_CRITICAL_FAIL"

        mut_open = dict(base, **{key: "OPEN"})
        assert v.compute_verdict(mut_open, gate)["verdict"] == "AUDIT_INCOMPLETE"


def test_per_target_verdicts_decoupled_correctly():
    gate = v.load_gate()
    g_a_only = dict(_all_pass(), P2_eschema_adversarial_semantics="AMENDED_MAJOR")
    r_a = v.compute_verdict(g_a_only, gate)
    assert r_a["target_A_eschema_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert r_a["target_B_c2b_gravity_verdict"] == "AUDIT_VERIFIED_PASS"

    g_b_only = dict(_all_pass(), P3_c2b_gravity_adapter_adversarial="AMENDED_MAJOR")
    r_b = v.compute_verdict(g_b_only, gate)
    assert r_b["target_A_eschema_verdict"] == "AUDIT_VERIFIED_PASS"
    assert r_b["target_B_c2b_gravity_verdict"] == "AUDIT_AMENDED_MAJOR"


def test_invalid_or_missing_grades_rejected():
    gate = v.load_gate()
    with pytest.raises(ValueError):
        v.compute_verdict({}, gate)
    bad = dict(_all_pass(), P2_eschema_adversarial_semantics="PASS")
    with pytest.raises(ValueError):
        v.compute_verdict(bad, gate)


def test_freeze_hygiene_no_banned_token_or_control_bytes():
    banned = bytes((111, 114, 120)).decode("ascii")
    for p in HERE.rglob("*"):
        if not p.is_file() or p.suffix in (".pyc", ".png", ".pdf"):
            continue
        raw = p.read_bytes()
        for idx, b in enumerate(raw):
            assert not ((b < 32 and b not in (9, 10, 13)) or b == 127), f"Control byte at {p.name}:{idx}"
        assert banned not in raw.decode("utf-8").casefold(), f"Banned token in {p.name}"

    rows = [r for r in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if r.strip()]
    assert len(rows) == len(set(rows))
