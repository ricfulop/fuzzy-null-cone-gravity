"""Frozen audit reducer with byte-bound probe records."""
import hashlib
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
VERIFIED, AMENDED, REFUTED, INVALID = GATE["verdicts"]


def strict_json(raw):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key")
            result[key] = value
        return result

    def reject(value):
        raise ValueError(value)

    return json.loads(raw, object_pairs_hook=unique, parse_constant=reject)


def reduce(manifest, payloads):
    """Classify a complete audit. Hashes bind bytes, not the truth of measurements."""
    if type(manifest) is not dict or set(manifest) != {"schema", "baseline", "sha256"}:
        return INVALID
    if type(manifest["schema"]) is not int or manifest["schema"] != GATE["schema"]:
        return INVALID
    if manifest["baseline"] != GATE["baseline"]:
        return INVALID
    hashes = manifest["sha256"]
    if type(hashes) is not dict or type(payloads) is not dict:
        return INVALID
    if set(hashes) != set(payloads) or set(payloads) != set(GATE["checks"]):
        return INVALID
    failures = set()
    for probe, raw in payloads.items():
        if type(raw) is not bytes or hashes[probe] != hashlib.sha256(raw).hexdigest():
            return INVALID
        try:
            record = strict_json(raw)
        except (ValueError, UnicodeError, RecursionError):
            return INVALID
        if type(record) is not dict or set(record) != {"probe", "checks", "measurements"}:
            return INVALID
        checks = record["checks"]
        if record["probe"] != probe or type(checks) is not dict:
            return INVALID
        if set(checks) != set(GATE["checks"][probe]):
            return INVALID
        measurements = record["measurements"]
        if type(measurements) is not dict or set(measurements) != set(checks):
            return INVALID
        for name, status in checks.items():
            if status not in ("pass", "fail") or not measurements[name]:
                return INVALID
            if status == "fail":
                failures.add(f"{probe}.{name}")
    if failures.intersection(GATE["core_failures"]):
        return REFUTED
    return AMENDED if failures else VERIFIED
