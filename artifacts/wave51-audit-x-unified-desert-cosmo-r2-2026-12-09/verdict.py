"""Frozen audit rules. Validate evidence before considering physical findings."""

from hashlib import sha256
from json import loads
from math import isfinite
from pathlib import Path
from re import fullmatch
from uuid import UUID

GATE = loads(Path(__file__).with_name("design_gate.json").read_bytes())
VERIFIED, AMENDED, REFUTED, INVALID = GATE["verdicts"]


def require(condition):
    if not condition:
        raise ValueError("audit trigger failed")


def bounded(value, lower, upper):
    return type(value) in (int, float) and isfinite(value) and lower <= value < upper


def digest(value):
    return isinstance(value, str) and fullmatch("[0-9a-f]{64}", value) is not None


def check_spark(ledger, payload):
    limits = GATE["spark"]
    require(ledger["host"] == limits["host"])
    require(type(ledger["paid_usd"]) in (int, float) and ledger["paid_usd"] == 0)
    require(bounded(ledger["elapsed_s"], 1e-9, float("inf")))
    for key in ("expId", "runId"):
        require(str(UUID(ledger[key])) == ledger[key])
    for key, lower, upper in (
        ("workers", 1, limits["workers_max"] + 1),
        ("MemAvailable_KiB", limits["memory_min_KiB"], float("inf")),
        ("peak_RSS_KiB", 1, limits["rss_abort_KiB"]),
        ("gzip_bytes", 1, limits["gzip_max_bytes"]),
    ):
        require(type(ledger[key]) is int and bounded(ledger[key], lower, upper))
    require(all(type(ledger[key]) is int and ledger[key] == limits["threads"]
                for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")))
    files = ledger["files"]
    require(set(files) == {limits["payload"]})
    info = files[limits["payload"]]
    require(digest(info["sha256"]) and sha256(payload).hexdigest() == info["sha256"])
    require(type(info["bytes"]) is int and info["bytes"] == len(payload))
    require(type(info["chunks"]) is int and info["chunks"] > 0)
    require(loads(payload)["grid_counts"] == limits["unique_grid_counts"])


def check_repairs(repairs):
    require(set(repairs) == set(GATE["repairs"]))
    originals = repairs["F0"]["pillars"]
    pillars = {"R1", "R2", "R3", "R4"}
    full = repairs["F0"]["source_verdict"]
    require(isinstance(full, str) and full.endswith("_FULL_CLOSURE"))
    require(set(originals) == pillars and all(value is True for value in originals.values()))
    for name, expected_keys in GATE["repairs"].items():
        row = repairs[name]
        require(row["isolated_exit"] == 0 and type(row["isolated_exit"]) is int)
        require(digest(row["input_sha256"]))
        require(set(row["pillars"]) == pillars)
        require(all(type(value) is bool for value in row["pillars"].values()))
        changes = {key for key in pillars if row["pillars"][key] != originals[key]}
        require(changes == set(expected_keys))
        require(isinstance(row["source_verdict"], str) and len(row["source_verdict"]) > 0)
        require((row["source_verdict"] == full) == (name == "F0"))
    require(len({row["input_sha256"] for row in repairs.values()}) == len(repairs))


def reduce(evidence, spark_payload):
    try:
        custody = evidence["custody"]
        require(custody["baseline"] == GATE["baseline"])
        require(custody["source_freeze"] == GATE["source_freeze"])
        require(custody["source_commit"] == GATE["source_commit"])
        require(custody["ancestor_codes"] == GATE["forbidden_ancestor_exit_codes"])
        require(set(custody["checks"]) == set(GATE["custody_checks"]))
        require(all(x is True for x in custody["checks"].values()))
        replay = evidence["replay"]
        require(replay == GATE["replay"] and all(type(v) is int for v in replay.values()))
        check_spark(evidence["spark"], spark_payload)
        check_repairs(evidence["repairs"])
        coverage = evidence["coverage"]
        require(set(coverage) == set(GATE["coverage"]))
        require(all(type(v) is bool for v in coverage.values()))
        findings = evidence["findings"]
        require(set(findings) == {"canonical_counterexample", "scope_correction"})
        require(all(type(v) is bool for v in findings.values()))
        if findings["canonical_counterexample"]:
            return REFUTED
        if findings["scope_correction"] or not all(coverage.values()):
            return AMENDED
        return VERIFIED
    except (AttributeError, KeyError, OverflowError, TypeError, ValueError):
        return INVALID
