"""Reachability, mutation, and hygiene tests for frozen Task 0 design gate and verdict reducer."""
from __future__ import annotations

import json
from pathlib import Path
import pytest

from verdict import (
    REQUIRED_HOLOFLOW_KEYS,
    REQUIRED_SU5_KEYS,
    reduce_all,
    reduce_holoflow_verdict,
    reduce_su5_verdict,
)

HERE = Path(__file__).resolve().parent
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).lower()


def _base_passing_grades() -> dict[str, str]:
    g = {k: "PASS" for k in REQUIRED_SU5_KEYS}
    g.update({k: "PASS" for k in REQUIRED_HOLOFLOW_KEYS})
    return g


def test_design_gate_strict_rfc8259_and_schema() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    # Re-serialize strictly without NaN/Infinity to confirm RFC-8259 validity.
    dumped = json.dumps(data, allow_nan=False)
    assert json.loads(dumped) == data
    assert data["track"] == "wave25_D_ikkt_su5_readiness"
    assert data["task5_dgx_spark_spec"]["remote_spend_usd"] == 0
    assert set(data["verdict_classes"]["top_level"]) == {
        "SU5-REWEIGHT-GO",
        "SU5-REWEIGHT-MARGINAL-PREP-SOLVER",
        "SU5-SIGN-DECAY-SWITCH-TO-SOLVER",
        "SU5-INCOMPLETE",
        "SU5-KERNEL-FAIL",
    }
    assert set(data["verdict_classes"]["holoflow"]) == {
        "HOLOFLOW-VIABLE-PREFLIGHT",
        "HOLOFLOW-COST-LIMITED",
        "HOLOFLOW-STOKES-OR-PHASE-BLOCKED",
        "HOLOFLOW-FAIL",
    }


def test_every_su5_verdict_class_is_reachable() -> None:
    # 1. SU5-REWEIGHT-GO
    g_go = _base_passing_grades()
    assert reduce_su5_verdict(g_go) == "SU5-REWEIGHT-GO"

    # 2. SU5-REWEIGHT-MARGINAL-PREP-SOLVER (via marginal phase SNR)
    g_marg = dict(g_go, su5_phase_snr="MARGINAL")
    assert reduce_su5_verdict(g_marg) == "SU5-REWEIGHT-MARGINAL-PREP-SOLVER"

    # 3. SU5-SIGN-DECAY-SWITCH-TO-SOLVER (via phase SNR FAIL after mobility PASS)
    g_decay = dict(g_go, su5_phase_snr="FAIL")
    assert reduce_su5_verdict(g_decay) == "SU5-SIGN-DECAY-SWITCH-TO-SOLVER"

    # 4. SU5-INCOMPLETE (via missing mobility or failed Ward)
    g_inc = dict(g_go, su5_ward="FAIL")
    assert reduce_su5_verdict(g_inc) == "SU5-INCOMPLETE"

    # 5. SU5-KERNEL-FAIL (via kernel cross-check FAIL)
    g_kfail = dict(g_go, kernel_cross_check="FAIL")
    assert reduce_su5_verdict(g_kfail) == "SU5-KERNEL-FAIL"


def test_every_holoflow_verdict_class_is_reachable() -> None:
    g = _base_passing_grades()
    assert reduce_holoflow_verdict(g) == "HOLOFLOW-VIABLE-PREFLIGHT"
    assert reduce_holoflow_verdict(dict(g, holoflow_n5_cost_viable="FAIL")) == "HOLOFLOW-COST-LIMITED"
    assert reduce_holoflow_verdict(dict(g, holoflow_n3_cauchy_stability="FAIL")) == "HOLOFLOW-STOKES-OR-PHASE-BLOCKED"
    assert reduce_holoflow_verdict(dict(g, holoflow_exact_control="FAIL")) == "HOLOFLOW-FAIL"


@pytest.mark.parametrize(
    "mutated_key,mutated_val,expected_verdict",
    [
        ("negative_fermion", "FAIL", "SU5-KERNEL-FAIL"),
        ("calibration_su2_su3", "FAIL", "SU5-KERNEL-FAIL"),
        ("su5_start_agreement", "FAIL", "SU5-SIGN-DECAY-SWITCH-TO-SOLVER"),
        ("su5_cutoff_stability", "FAIL", "SU5-REWEIGHT-MARGINAL-PREP-SOLVER"),
        ("su5_mobility", "INCOMPLETE", "SU5-INCOMPLETE"),
    ],
)
def test_single_grade_mutation_flips_verdict(
    mutated_key: str, mutated_val: str, expected_verdict: str
) -> None:
    base = _base_passing_grades()
    assert reduce_su5_verdict(base) == "SU5-REWEIGHT-GO"
    mutated = dict(base, **{mutated_key: mutated_val})
    assert reduce_su5_verdict(mutated) == expected_verdict
    assert reduce_su5_verdict(mutated) != reduce_su5_verdict(base)


def test_reduce_all_rejects_missing_or_invalid_grade() -> None:
    base = _base_passing_grades()
    bad_missing = dict(base)
    bad_missing.pop("su5_ward")
    with pytest.raises(ValueError):
        reduce_all(bad_missing)
    with pytest.raises(ValueError):
        reduce_all(dict(base, su5_ward="BOGUS"))


def test_hygiene_banned_token_and_control_bytes() -> None:
    text_suffixes = {".json", ".py", ".tsv", ".md", ".lean"}
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or path.suffix not in text_suffixes:
            continue
        raw_bytes = path.read_bytes()
        for idx, b in enumerate(raw_bytes):
            if b == 0x7F or (b < 0x20 and b not in (0x09, 0x0A)):
                raise AssertionError(f"Disallowed control byte 0x{b:02x} at {path.name}:{idx}")
        text = raw_bytes.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token found in {path.name}"
