"""Frozen classification for the finite-model audit."""
from decimal import Decimal
import json
from pathlib import Path
import sys


def strict_json(payload):
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"duplicate key: {key}")
            result[key] = value
        return result

    def reject(value):
        raise ValueError(f"non-finite number: {value}")

    return json.loads(payload, object_pairs_hook=pairs, parse_float=Decimal,
                      parse_constant=reject)


DESIGN = strict_json(Path(__file__).with_name("design_gate.json").read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def classify(data):
    require(set(data) == {"counts", "budget", "metrics", "amendments", "regulators"},
            "evidence field set")
    counts = data["counts"]
    require(set(counts) == set(DESIGN["minimum_counts"]), "count field set")
    for name, minimum in DESIGN["minimum_counts"].items():
        require(type(counts[name]) is int and counts[name] >= minimum, name)
    budget = data["budget"]
    require(set(budget) == {"paid_usd", "remote_launches", "vbm_writes"}, "budget field set")
    require(all(type(value) is int and value == 0 for value in budget.values()), "budget")
    amendments = data["amendments"]
    require(set(amendments) == set(DESIGN["scope_amendments"]), "amendment field set")
    require(all(type(value) is bool for value in amendments.values()), "amendment flag type")
    require(type(data["regulators"]) is bool, "regulator flag type")
    metrics = data["metrics"]
    require(set(metrics) == set(DESIGN["benchmark_intervals"]), "metric field set")
    outside = []
    for name, (low, high) in DESIGN["benchmark_intervals"].items():
        value = metrics[name]
        require(type(value) in (Decimal, int) and Decimal(value).is_finite(), name)
        if not low <= value <= high:
            outside.append(name)
    # These witnesses govern the existence of the sampled interior effect.
    core = {"area_slope", "ir_slope", "regge", "smooth_ews", "fixed_rank_slope"}
    if core.intersection(outside) or not data["regulators"]:
        verdict = "REFUTED"
    elif outside or any(amendments.values()):
        verdict = "AMENDED"
    else:
        verdict = "VERIFIED"
    return {"verdict": verdict, "outside_intervals": outside,
            "amendments": sorted(name for name, flag in amendments.items() if flag)}


if __name__ == "__main__":
    try:
        print(json.dumps(classify(strict_json(Path(sys.argv[1]).read_bytes())), sort_keys=True))
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise SystemExit(f"INVALID: {exc}") from exc
