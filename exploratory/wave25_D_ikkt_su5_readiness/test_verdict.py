"""Reachability, mutation, and hygiene tests for frozen Task 0 design gate and verdict reducer."""
from __future__ import annotations

import json
from pathlib import Path
import pytest

from verdict import (
    REQUIRED_SPARK_KEYS,
    REQUIRED_SU5_KEYS,
    reduce_all,
    reduce_spark_verdict,
    reduce_su5_verdict,
)

HERE = Path(__file__).resolve().parent
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).lower()


def _base_passing_grades() -> dict[str, str]:
    g = {k: "PASS" for k in REQUIRED_SU5_KEYS}
    g.update({k: "PASS" for k in REQUIRED_SPARK_KEYS})
    return g


def test_design_gate_strict_rfc8259_and_schema() -> None:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    dumped = json.dumps(data, allow_nan=False)
    assert json.loads(dumped) == data
    assert data["track"] == "wave25_D_ikkt_su5_readiness"
    assert data["guard"]["remote_cloud_spend_usd"] == 0
    assert data["task3_dgx_spark_benchmark"]["remote_spend_usd"] == 0
    assert set(data["verdict_classes"]["top_level"]) == {
        "SU5-REWEIGHT-GO",
        "SU5-REWEIGHT-MARGINAL-PREP-SOLVER",
        "SU5-SIGN-DECAY-SWITCH-TO-SOLVER",
        "SU5-BLOCKED-MIXING",
        "SU5-INCOMPLETE",
        "SU5-KERNEL-FAIL",
    }
    assert set(data["verdict_classes"]["spark_benchmark"]) == {
        "SPARK-FP64-VERIFIED-SPEEDUP",
        "SPARK-FP64-VERIFIED-CPU-FASTER",
        "SPARK-BENCH-UNAVAILABLE",
        "SPARK-FP64-PARITY-FAIL",
    }


def test_every_su5_verdict_class_is_reachable() -> None:
    g_go = _base_passing_grades()
    assert reduce_su5_verdict(g_go) == "SU5-REWEIGHT-GO"
    assert reduce_su5_verdict(dict(g_go, su5_phase_snr="MARGINAL")) == "SU5-REWEIGHT-MARGINAL-PREP-SOLVER"
    assert reduce_su5_verdict(dict(g_go, su5_phase_snr="FAIL")) == "SU5-SIGN-DECAY-SWITCH-TO-SOLVER"
    assert reduce_su5_verdict(dict(g_go, su5_mixing_checkpoint="FAIL")) == "SU5-BLOCKED-MIXING"
    assert reduce_su5_verdict(dict(g_go, su5_ward="FAIL")) == "SU5-INCOMPLETE"
    assert reduce_su5_verdict(dict(g_go, kernel_cross_check="FAIL")) == "SU5-KERNEL-FAIL"


def test_every_spark_verdict_class_is_reachable() -> None:
    g = _base_passing_grades()
    assert reduce_spark_verdict(g) == "SPARK-FP64-VERIFIED-SPEEDUP"
    assert reduce_spark_verdict(dict(g, spark_gpu_beats_cpu_at_n5="FAIL")) == "SPARK-FP64-VERIFIED-CPU-FASTER"
    assert reduce_spark_verdict(dict(g, spark_fp64_parity="FAIL")) == "SPARK-FP64-PARITY-FAIL"
    assert reduce_spark_verdict(dict(g, spark_run_completed="INCOMPLETE")) == "SPARK-BENCH-UNAVAILABLE"


@pytest.mark.parametrize(
    "mutated_key,mutated_val,expected_verdict",
    [
        ("negative_fermion", "FAIL", "SU5-KERNEL-FAIL"),
        ("d4_exporter_control", "FAIL", "SU5-KERNEL-FAIL"),
        ("su5_mixing_checkpoint", "FAIL", "SU5-BLOCKED-MIXING"),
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
