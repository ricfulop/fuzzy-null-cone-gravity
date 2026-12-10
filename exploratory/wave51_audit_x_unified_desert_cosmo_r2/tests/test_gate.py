from copy import deepcopy
from hashlib import sha256
import importlib.util
from json import dumps
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "audit_verdict", Path(__file__).resolve().parents[1] / "verdict.py"
)
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)


@pytest.fixture
def valid():
    cfg = gate.GATE
    payload = dumps({"grid_counts": {"2": 125, "3": 343}}).encode()
    repairs = {
        name: {"isolated_exit": 0, "input_sha256": sha256(name.encode()).hexdigest(),
               "source_verdict": "SOURCE_FULL_CLOSURE" if not changed else "SOURCE_PARTIAL",
               "pillars": {key: key not in changed for key in ("R1", "R2", "R3", "R4")}}
        for name, changed in cfg["repairs"].items()
    }
    return {
        "custody": {"baseline": cfg["baseline"], "source_freeze": cfg["source_freeze"],
                    "source_commit": cfg["source_commit"], "ancestor_codes": [1, 1, 1, 1],
                    "checks": dict.fromkeys(cfg["custody_checks"], True)},
        "replay": deepcopy(cfg["replay"]),
        "spark": {"host": "spark-0808", "paid_usd": 0, "elapsed_s": 20,
                  "expId": "00000000-0000-0000-0000-000000000001",
                  "runId": "00000000-0000-0000-0000-000000000002", "workers": 3,
                  "MemAvailable_KiB": 4194304, "peak_RSS_KiB": 120000, "gzip_bytes": 19000,
                  "OMP_NUM_THREADS": 2, "OPENBLAS_NUM_THREADS": 2,
                  "files": {"spark_sweep.json": {"sha256": sha256(payload).hexdigest(),
                                                  "bytes": len(payload), "chunks": 1}}},
        "repairs": repairs,
        "coverage": dict.fromkeys(cfg["coverage"], True),
        "findings": {"canonical_counterexample": False, "scope_correction": False},
    }, payload


def test_valid_and_scientific_outcomes(valid):
    evidence, payload = valid
    assert gate.reduce(evidence, payload) == gate.VERIFIED
    evidence["coverage"]["all_scale_bfb"] = False
    assert gate.reduce(evidence, payload) == gate.AMENDED
    evidence["findings"]["canonical_counterexample"] = True
    assert gate.reduce(evidence, payload) == gate.REFUTED


@pytest.mark.parametrize("trigger,value", [
    (("replay", "check"), False),
    (("replay", "pytest"), 30),
    (("replay", "theorems"), 19),
    (("replay", "mutations_killed"), 19),
    (("replay", "warnings"), 1),
    (("spark", "MemAvailable_KiB"), 4194303),
    (("spark", "workers"), 4),
    (("spark", "peak_RSS_KiB"), 2350000),
    (("spark", "gzip_bytes"), 2500000),
    (("spark", "paid_usd"), 0.01),
    (("spark", "elapsed_s"), float("nan")),
    (("spark", "runId"), "untracked"),
    (("spark", "host"), "different-host"),
    (("spark", "OMP_NUM_THREADS"), 1),
    (("spark", "OPENBLAS_NUM_THREADS"), True),
    (("spark", "files", "spark_sweep.json", "sha256"), "f" * 64),
    (("spark", "files", "spark_sweep.json", "bytes"), 0),
    (("spark", "files", "spark_sweep.json", "chunks"), 0),
    (("custody", "baseline"), "bad"),
    (("custody", "ancestor_codes"), [1, 1, 1, 128]),
    (("repairs", "F0", "isolated_exit"), 1),
    (("repairs", "F1", "pillars", "R1"), True),
    (("repairs", "F2", "pillars", "R3"), True),
    (("repairs", "F3", "pillars", "R4"), True),
    (("repairs", "F123", "pillars", "R2"), False),
    (("repairs", "F3", "source_verdict"), "SOURCE_FULL_CLOSURE"),
    (("repairs", "F1", "input_sha256"), sha256(b"F0").hexdigest()),
])
def test_tampered_trigger(valid, trigger, value):
    evidence, payload = valid
    item = evidence
    for field in trigger[:-1]:
        item = item[field]
    item[trigger[-1]] = value
    assert gate.reduce(evidence, payload) == gate.INVALID


@pytest.mark.parametrize("trigger", gate.GATE["custody_checks"])
def test_missing_custody_trigger(valid, trigger):
    evidence, payload = valid
    del evidence["custody"]["checks"][trigger]
    assert gate.reduce(evidence, payload) == gate.INVALID


def test_mutated_payload_and_wrong_grid_with_valid_hash(valid):
    evidence, payload = valid
    assert gate.reduce(evidence, payload + b" ") == gate.INVALID
    payload = dumps({"grid_counts": {"2": 124, "3": 343}}).encode()
    evidence["spark"]["files"]["spark_sweep.json"].update(
        sha256=sha256(payload).hexdigest(), bytes=len(payload))
    assert gate.reduce(evidence, payload) == gate.INVALID
