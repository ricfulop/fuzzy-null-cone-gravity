"""Verify the archived chain data and derived handoff without launching HMC."""
import argparse
from decimal import Decimal
from hashlib import sha256
import json

from handoff import construct, report
from analysis import analyze
from storage import ROOT, OUT, DESIGN


def strict_json(raw):
    def pairs(entries):
        result = {}
        for key, value in entries:
            if key in result:
                raise ValueError(f"duplicate JSON key {key}")
            result[key] = value
        return result

    def invalid(value):
        raise ValueError(f"invalid JSON constant {value}")

    return json.loads(raw, object_pairs_hook=pairs, parse_constant=invalid)


def compare(candidate, expected):
    assert json.dumps(candidate, sort_keys=True, allow_nan=False) == json.dumps(expected, sort_keys=True,
                                                                                allow_nan=False)


def validate_ledger():
    records = [json.loads(l, parse_float=Decimal) for l in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    caps = DESIGN["cpu_caps_s"]
    time = {"task0": Decimal(0), "analysis": Decimal(0)}
    time.update(dict.fromkeys(DESIGN["starts"], Decimal(0)))
    for row in records:
        assert row["cpu_s"] >= 0
        if row["stage"] == "chain":
            cap = caps["warmup"] if row["chunk"] == 0 else caps["measurement_chunk"]
            assert row["cpu_s"] <= cap
            if row["load1"] is not None:
                assert row["load1"] <= DESIGN["load"]["max_load1"]
            else:
                assert row["status"] == "load-blocked"
                assert row["load_samples"] and min(row["load_samples"]) > DESIGN["load"]["max_load1"]
            time[row["start"]] += row["cpu_s"]
        else:
            time[row["stage"]] += row["cpu_s"]
    assert time["task0"] <= caps["task0"]
    assert time["analysis"] <= caps["analysis"]
    assert all(time[name] <= caps["start"] for name in DESIGN["starts"])
    assert sum(time.values()) <= caps["total"]
    return time


def check():
    result = analyze()
    compare(strict_json((OUT/"analysis.json").read_text()), result)
    expected = construct(result)
    compare(strict_json((ROOT/"wave24_handoff.json").read_text()), expected)
    assert (ROOT / "report.md").read_text() == report(result, expected)
    time = validate_ledger()
    observed = OUT / "observed_budget.json"
    if observed.exists():
        proof = strict_json(observed.read_text())
        raw = (OUT / "cpu_ledger.jsonl").read_bytes()
        prefix = raw[:proof["ledger_prefix_byte_count"]]
        assert sha256(prefix).hexdigest() == proof["ledger_prefix_sha256"]
    starts = ", ".join(f"{k} {v['n_post']} post-warm-up sweeps" for k,v in result["starts"].items())
    print(f"{result['verdict']}; {starts}; archive and handoff replayed; {sum(time.values())} CPU seconds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    check()
