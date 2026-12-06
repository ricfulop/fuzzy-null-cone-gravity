"""Recompute archived analyses without a fresh Spark run."""
import argparse
import json
from collections import defaultdict
import math

from analysis import analyze
from handoff import construct
from storage import DESIGN, ROOT, OUT


def strict_json(raw):
    def reject(value):
        raise ValueError(f"non-JSON constant {value}")

    def unique(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("duplicate JSON key")
        return result

    def finite(value):
        parsed = float(value)
        if not math.isfinite(parsed):
            raise ValueError("out-of-range numeric value")
        return parsed

    return json.loads(raw, parse_constant=reject, parse_float=finite, object_pairs_hook=unique)


def validate_ledger():
    caps = DESIGN["cpu_caps_s"]
    summary = defaultdict(float, dict.fromkeys(("task0", "analysis", *DESIGN["starts"]), 0.))
    seen = set()
    run_series = {}
    for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines():
        row = strict_json(line)
        assert {"host", "arch", "load1", "mem_avail_gb", "peak_rss_mb", "threads",
                "wall_s", "core_s", "exp_run_id", "paid_usd"} <= row.keys()
        cpu, stage = row["core_s"], row["stage"]
        assert 0 <= cpu <= caps["total"] and row["paid_usd"] == 0
        if stage in ("estimate", "connection"):
            assert cpu == 0 and row["exp_run_id"] is None
            continue
        identity = row["exp_run_id"]
        if identity:
            key = (identity, stage, row.get("start"), row.get("chunk"))
            assert key not in seen and row["threads"] == 1
            seen.add(key)
            if identity in run_series:
                previous_stage, previous_start, previous_chunk = run_series[identity]
                assert previous_stage == stage == "chain" and previous_start == row["start"]
                assert previous_chunk + 1 == row["chunk"]
            run_series[identity] = (stage, row.get("start"), row.get("chunk"))
            if row.get("admitted"):
                assert row["arch"] == "aarch64" and row["host"] == DESIGN["host"]["hostname"]
                assert row["load1"] <= DESIGN["load"]["max_load1"]
                assert row["mem_avail_gb"] >= max(1., 2*DESIGN["load"]["peak_est_GB"])
                assert row["peak_rss_mb"] > 0 and row["wall_s"] > 0
            if row["status"] == "submitting-stall":
                assert row["wall_s"] > DESIGN["load"]["submit_limit_wall_s"]
                assert not row.get("admitted")
                assert row["arch"] is row["peak_rss_mb"] is row["load1"] is row["mem_avail_gb"] is None
                assert row.get("application_started") is False
        if stage == "chain":
            assert identity and row["start"] in DESIGN["starts"]
            limit = caps["warmup"] if row["chunk"] == 0 else caps["measurement_chunk"]
            assert cpu <= limit
            summary[row["start"]] += cpu
        else:
            assert stage in ("task0", "analysis")
            summary[stage] += cpu
    assert summary["task0"] <= caps["task0"] and summary["analysis"] <= caps["analysis"]
    assert all(summary[start] <= caps["start"] for start in DESIGN["starts"])
    assert sum(summary.values()) <= caps["total"]
    return dict(summary)


def compare(actual, expected):
    assert type(actual) is type(expected)
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(actual, list):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            compare(a, b)
    elif isinstance(actual, float):
        assert math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-13), (actual, expected)
    else:
        assert actual == expected, (actual, expected)


def check():
    summary = validate_ledger()
    calculated = analyze()
    compare(strict_json((OUT/"analysis.json").read_bytes()), calculated)
    compare(strict_json((ROOT/"wave24_handoff.json").read_bytes()), construct(calculated))
    return calculated, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", required=True, action="store_true")
    parser.parse_args()
    result, cpu = check()
    print(result["verdict"], result["grades"])
    print("Validated CPU core seconds", cpu)
